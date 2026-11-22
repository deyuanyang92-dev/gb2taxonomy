"""g2t-lookup --fetch: network stages are mocked; what matters is that stored evidence is never made worse."""
import fcntl
import json
import multiprocessing
import time

import pandas as pd
import pytest

from g2t import download, genomeasm, litmethods, lookup, lookup_fetch, methodmerge, mitostats, sramap


def _stats(acc="AB000001.1", **kw):
    row = {"accession": acc, "organism": "Sp x", "seq_platforms": "", "seq_category": "Unknown", "assemblers": "",
           "assembler_group": "No assembly info in record", "sra_runs": "", "biosample": "SAMN1", "lit_pmid": ""}
    row.update(kw)
    return pd.DataFrame([row])


@pytest.fixture
def env(tmp_path, monkeypatch):
    db = tmp_path / "lib" / "lookup.sqlite"
    db.parent.mkdir()
    con = lookup.connect(db)
    st = {"resolved": (["AB000001.1"], []), "stats": _stats(), "sra": None, "genome": None,
          "lit": (pd.DataFrame(), set()), "sra_exc": None}
    monkeypatch.setattr(download, "resolve_accessions", lambda ids, **k: st["resolved"])
    monkeypatch.setattr(download, "fetch_genbank_text", lambda ids: "TEXT")
    monkeypatch.setattr(mitostats, "build_table_from_text", lambda text, **k: st["stats"].copy())

    def sra(row, cache, **k):
        if st["sra_exc"]:
            raise st["sra_exc"]
        return st["sra"] if st["sra"] is not None else pd.DataFrame()

    monkeypatch.setattr(sramap, "build", sra)

    def genome(row, cache, **k):  # a healthy genomeasm run caches the BioSample's assembly list (here: none)
        cache.d[f"{litmethods.CACHE_VERSION}:ga:SAMN1"] = []
        return st["genome"] if st["genome"] is not None else pd.DataFrame()

    monkeypatch.setattr(genomeasm, "build", genome)
    monkeypatch.setattr(litmethods, "lookup", lambda todo, cache, delay: st["lit"])
    return con, db, st


def _fetch(env, accs=("AB000001"), **kw):
    con, db, _ = env
    return lookup_fetch.fetch(con, db, list(accs), **kw)


def _runs(con, acc="AB000001", ver="1"):
    return [c["id"] for c in lookup._children(con, "runs", acc, ver) if not c["placeholder"]]


def test_not_found(env):
    con, db, st = env
    st["resolved"] = ([], ["ZZ999999"])
    rep = _fetch(env, ["ZZ999999"])
    assert rep.not_found == ["ZZ999999"] and rep.stored == []


def test_stores_record_runs_and_replayable_dir(env):
    con, db, st = env
    st["sra"] = pd.DataFrame([{"accession": "AB000001.1", "run": "SRR1", "genomic": "yes", "platform": "ILLUMINA",
                               "model": "x", "run_link": "l"}])
    rep = _fetch(env)
    assert rep.stored == ["AB000001.1"] and not rep.failed
    assert _runs(con) == ["SRR1"]
    assert (rep.out_dir / "methods_final.csv").is_file() and (rep.out_dir / "sra_runs.csv").is_file()
    con2 = lookup.connect(db.parent / "replay.sqlite")  # the CSV set alone rebuilds the same answer
    lookup.ingest(con2, rep.out_dir, force=True)
    assert _runs(con2) == ["SRR1"]


def test_fetched_at_is_recorded(env):
    con, db, st = env
    st["stats"] = _stats()
    rep = _fetch(env)
    data = json.loads(con.execute("SELECT data FROM records").fetchone()[0])
    assert data["fetched_at"].endswith("Z")
    assert rep.out_dir.name


def test_sra_failure_keeps_stored_runs_and_methods(env):
    con, db, st = env
    st["stats"] = _stats(seq_platforms="Illumina", seq_category="NGS")
    st["sra"] = pd.DataFrame([{"accession": "AB000001.1", "run": "SRR1", "genomic": "yes", "platform": "ILLUMINA",
                               "model": "x", "run_link": "l"}])
    _fetch(env)
    st["stats"] = _stats(seq_platforms="")  # record now says less; SRA layer then fails
    st["sra_exc"] = RuntimeError("ENA down")
    rep = _fetch(env)
    assert "AB000001.1" in rep.failed and "SRA" in rep.failed["AB000001.1"][0]
    assert _runs(con) == ["SRR1"]
    data = json.loads(con.execute("SELECT data FROM records").fetchone()[0])
    assert data["platform"] == "Illumina"  # old derived column kept


def test_empty_sra_does_not_replace_stored_real_runs(env):
    con, db, st = env
    st["sra"] = pd.DataFrame([{"accession": "AB000001.1", "run": "SRR1", "genomic": "yes", "platform": "ILLUMINA",
                               "model": "x", "run_link": "l"}])
    _fetch(env)
    st["sra"] = pd.DataFrame([{"accession": "AB000001.1", "run": "", "run_link": "none"}])  # placeholder only
    rep = _fetch(env)
    assert rep.kept_old["AB000001.1"] == ["runs"] and _runs(con) == ["SRR1"]


def test_literature_failure_keeps_old_and_is_reported(env):
    con, db, st = env
    st["stats"] = _stats(lit_pmid="123")
    st["lit"] = (pd.DataFrame([{"accession": "AB000001.1", "lit_pmid": "123", "lit_doi": "", "lit_role": "reports",
                                "lit_assemblers": "MitoZ", "lit_seq_platforms": ""}]), set())
    monkeypatch_needs = lambda r: True  # noqa: E731
    litmethods.needs_lookup, orig = monkeypatch_needs, litmethods.needs_lookup
    try:
        _fetch(env)
        st["lit"] = (pd.DataFrame([{"accession": "AB000001.1", "lit_pmid": "", "lit_doi": ""}]), {"AB000001.1"})
        rep = _fetch(env)
    finally:
        litmethods.needs_lookup = orig
    assert any("literature" in x for x in rep.failed["AB000001.1"])
    assert [c["id"] for c in lookup._children(con, "papers", "AB000001", "1") if not c["placeholder"]] == ["123"]


def test_bare_accession_new_version_is_added_not_overwritten(env):
    con, db, st = env
    _fetch(env)
    st["resolved"] = (["AB000001.2"], [])
    st["stats"] = _stats("AB000001.2")
    rep = _fetch(env)
    assert rep.stored == ["AB000001.2"]
    vers = sorted(r[0] for r in con.execute("SELECT version FROM records"))
    assert vers == ["1", "2"]


def test_genomeasm_swallowed_failure_is_detected(env, monkeypatch):
    con, db, st = env

    def build(row, cache, **k):  # genomeasm swallows network errors: nothing is cached for the BioSample
        return pd.DataFrame()

    monkeypatch.setattr(genomeasm, "build", build)
    rep = _fetch(env)
    assert any("genome" in x for x in rep.failed["AB000001.1"])


def _hold(path, started, secs):
    with open(path, "w") as fh:
        fcntl.flock(fh, fcntl.LOCK_EX)
        started.set()
        time.sleep(secs)


def test_lock_times_out_while_another_process_holds_it_and_is_released_after_exception(tmp_path):
    db = tmp_path / "lookup.sqlite"
    ev = multiprocessing.Event()
    p = multiprocessing.Process(target=_hold, args=(str(tmp_path / "fetch.lock"), ev, 3))
    p.start()
    try:
        assert ev.wait(5)
        with pytest.raises(TimeoutError), lookup_fetch.locked(db, timeout=0.6):
            pass
    finally:
        p.join()
    with pytest.raises(ValueError), lookup_fetch.locked(db, timeout=1):
        raise ValueError("boom")
    with lookup_fetch.locked(db, timeout=1):  # released
        pass


def test_methods_merge_still_imported():
    assert methodmerge.merge


def test_unknown_accession_in_a_batch_does_not_hide_the_valid_ones(monkeypatch):
    """NCBI esummary fails the whole request on one unknown id ('Invalid uid'); that must neither be retried for
    minutes nor turn valid accessions into 'not found'."""
    from Bio import Entrez

    calls = []

    def fake(fn, parse, retries=10, **kw):
        calls.append(kw["id"])
        if "ZZ999999" in kw["id"].split(","):
            if kw["id"] != "ZZ999999":
                raise RuntimeError("Invalid uid ZZ999999 at position= 9")
            raise RuntimeError("Invalid uid ZZ999999 at position= 0")
        return [{"AccessionVersion": f"{kw['id']}.1"}]

    monkeypatch.setattr(download, "_call", fake)
    monkeypatch.setattr(Entrez, "esummary", lambda **k: None)
    ok, unknown = download.resolve_accessions(["OZ504400", "ZZ999999"], batch=100, delay=0)
    assert ok == ["OZ504400.1"] and unknown == ["ZZ999999"]

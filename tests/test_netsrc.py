"""g2t.netsrc / ena_meta / ddbj_meta / multi-source scan: HTTP mocked (no network, no sleeping)."""
import sqlite3
import urllib.parse

import pytest

from g2t import ddbj_meta, ena_meta, lookup_scan, netsrc
from tests.test_lookup_scan import GB


class Clock:
    def __init__(self):
        self.t = 0.0

    def __call__(self):
        return self.t

    def sleep(self, s):
        self.t += s


@pytest.fixture(autouse=True)
def _fresh(monkeypatch):
    netsrc.reset()
    monkeypatch.setattr(netsrc.time, "sleep", lambda s: None)
    yield
    netsrc.reset()


def _posts(monkeypatch, handler):
    calls = []

    def fake(req, proxy, timeout):
        body = urllib.parse.parse_qs(req.data.decode()) if req.data else {}
        calls.append((req.full_url, {k: v[0] for k, v in body.items()}, proxy))
        return handler(req.full_url, {k: v[0] for k, v in body.items()}).encode()

    monkeypatch.setattr(netsrc, "_urlopen", fake)
    return calls


# ---- ENA ----

def test_ena_tsv_and_multivalues(monkeypatch):
    tsv = "accession\tsequence_version\tbase_count\ttopology\tspecimen_voucher\tsample_accession\tstudy_accession\n" \
          "AB1\t1\t15000\tcircular\tV;1\tSAMN1\tPRJNA1\n"
    _posts(monkeypatch, lambda url, d: tsv)
    rows, st = ena_meta.fetch_meta(["AB1.1", "AB2.1"])
    assert st == {"AB1.1": "ok", "AB2.1": "absent"}
    c = ena_meta.to_columns(rows["AB1.1"])
    assert c["Length"] == "15000 bp" and c["Topology"] == "Circular" and c["BioProject"] == "PRJNA1"
    assert ena_meta.split_ids("SAMN1;SAMN2, SAMN3") == ["SAMN1", "SAMN2", "SAMN3"]


def test_ena_filters_refseq_before_the_request_and_goes_direct(monkeypatch):
    calls = _posts(monkeypatch, lambda url, d: "accession\tsequence_version\n")
    _, st = ena_meta.fetch_meta(["NC_012920.1", "NZ_CP1.1", "AB1.1"])
    assert st["NC_012920.1"] == st["NZ_CP1.1"] == "skipped" and st["AB1.1"] == "absent"
    assert len(calls) == 1 and "NC_" not in calls[0][1]["includeAccessions"] and calls[0][2] == "direct"
    assert netsrc.get("ncbi").proxy == "proxy"


def test_ena_posts_2000_ids_at_a_time(monkeypatch):
    calls = _posts(monkeypatch, lambda url, d: "accession\n")
    ena_meta.fetch_meta([f"AB{i:06d}.1" for i in range(4500)])
    assert [len(c[1]["includeAccessions"].split(",")) for c in calls] == [2000, 2000, 500]


def test_read_runs_splits_multi_values(monkeypatch):
    tsv = "run_accession\tsample_accession\tsecondary_sample_accession\tstudy_accession\n" \
          "SRR1\tSAMN1;SAMN2\t\tPRJ1\nSRR2\tSAMN3\t\tPRJ1\n"
    calls = _posts(monkeypatch, lambda url, d: tsv)
    got, bad = ena_meta.read_runs(["SAMN1;SAMN2", "SAMN3", "SAMN9"], "sample")
    assert "SAMN1;SAMN2" not in calls[0][1]["query"] and "sample_accession=SAMN2" in calls[0][1]["query"]
    assert [r["run_accession"] for r in got["SAMN2"]] == ["SRR1"] and "SAMN9" not in got and not bad


# ---- DDBJ ----

def test_ddbj_getentry_ten_per_call(monkeypatch):
    seen = []

    def fake(req, proxy, timeout):
        seen.append((req.full_url, proxy))
        return b"LOCUS x\n//\n"

    monkeypatch.setattr(netsrc, "_urlopen", fake)
    texts, bad = ddbj_meta.fetch_text([f"AB{i:06d}.1" for i in range(25)])
    assert [u.split("/na/")[1].split("?")[0].count(",") + 1 for u, _ in seen] == [10, 10, 5]
    assert len(texts) == 3 and not bad and seen[0][1] == "direct" and ".1" not in seen[0][0].split("?")[0]


# ---- bisect / breaker ----

def test_bisect_finds_one_bad_id_in_few_calls():
    ids = [f"A{i}" for i in range(200)]
    calls = []

    def fn(part):
        calls.append(len(part))
        if "A77" in part:
            raise ValueError("bad")
        return part

    res, bad = netsrc.bisect_fetch(ids, fn)
    assert bad == ["A77"] and sum(len(r) for r in res) == 199
    assert len(calls) <= 17


def test_bisect_honours_the_budget():
    clock = Clock()

    def fn(part):
        clock.t += 50
        raise ValueError("slow failure")

    res, bad = netsrc.bisect_fetch([str(i) for i in range(200)], fn, budget=120, clock=clock)
    assert not res and len(bad) == 200 and clock.t <= 50 * 4  # stops after ~3 calls, the rest is failed at once


def test_breaker_opens_after_five_failures_and_recovers():
    clock = Clock()
    s = netsrc.Source("x", rate=1000, clock=clock, sleep=clock.sleep)

    def boom():
        raise ConnectionResetError("tls eof")

    for _ in range(5):
        with pytest.raises(ConnectionError):
            s.call(boom)
    with pytest.raises(netsrc.SourceDown):
        s.call(lambda: 1)
    clock.t += 601
    assert s.call(lambda: 1) == 1


def test_connection_errors_retry_and_http_400_does_not_trip_the_breaker():
    import urllib.error

    clock = Clock()
    s = netsrc.Source("x", rate=1000, clock=clock, sleep=clock.sleep)
    n = {"c": 0}

    def flaky():
        n["c"] += 1
        if n["c"] < 3:
            raise ConnectionResetError("eof")
        return "ok"

    assert s.call(flaky) == "ok" and n["c"] == 3 and 1.0 <= clock.t <= 2.1

    def bad():
        raise urllib.error.HTTPError("u", 400, "bad", None, None)

    for _ in range(8):
        with pytest.raises(netsrc.HTTPFail):
            s.call(bad)
    assert s.available()


def test_rate_limiter_spaces_requests():
    clock = Clock()
    s = netsrc.Source("x", rate=2, clock=clock, sleep=clock.sleep)
    for _ in range(5):
        s.call(lambda: 1)
    assert clock.t == pytest.approx(2.0)


# ---- scan over several sources ----

ENA_ROW = {"accession": "AB000001", "sequence_version": "1", "base_count": "15409", "topology": "circular",
           "tax_id": "99", "specimen_voucher": "V1", "sample_accession": "SAMN1", "study_accession": "PRJNA1"}


def _env(monkeypatch, ena="ok", ncbi="ok", ddbj_text=None, runs=None):
    """Mock the three sources; returns the call log."""
    log = {"ena": [], "ncbi": [], "ddbj": [], "runs": []}

    def fetch_meta(accs):
        log["ena"].append(list(accs))
        if ena == "failed":
            return {}, dict.fromkeys(accs, "failed")
        return ({a: ENA_ROW for a in accs if a.startswith("AB")},
                {a: "ok" if a.startswith("AB") else "absent" for a in accs})

    def efetch(ids, header_only=False):
        log["ncbi"].append(list(ids))
        if ncbi == "failed":
            raise OSError("down")
        return GB

    def read_runs(ids, by="sample"):
        log["runs"].append((by, list(ids)))
        return (runs or {}).get(by, {}), set()

    monkeypatch.setattr(ena_meta, "fetch_meta", fetch_meta)
    monkeypatch.setattr(ena_meta, "read_runs", read_runs)
    monkeypatch.setattr(lookup_scan.download, "_efetch_text", efetch)
    monkeypatch.setattr(lookup_scan.download, "setup_entrez", lambda email=None: 0)
    monkeypatch.setattr(ddbj_meta, "fetch_text",
                        lambda ids: (log["ddbj"].append(list(ids)) or [ddbj_text] if ddbj_text else [], []))
    monkeypatch.setattr(ddbj_meta, "biosample_runs", lambda smp: [])
    return log


def test_scan_ena_gives_length_and_no_esummary(monkeypatch):
    log = _env(monkeypatch)
    monkeypatch.setattr(lookup_scan, "_real_size", lambda rows: pytest.fail("esummary must not be called"))
    tab, failed = lookup_scan.scan(sqlite3.connect(":memory:"), ["AB000001.1"])
    r = tab.iloc[0]
    assert not failed and r["Length"] == "15409 bp" and r["Topology"] == "Circular" and r["meta_source"] == "ena"
    assert r["source_status"].startswith("ena:ok;ncbi:ok;ddbj:skipped") and r["Assembly Method"] == "SPAdes v. 3.1"
    assert log["ena"] == [["AB000001.1"]]


def test_failed_source_falls_to_ddbj_and_failed_is_retried_not_cached(monkeypatch):
    log = _env(monkeypatch, ncbi="failed", ddbj_text=GB)
    con = sqlite3.connect(":memory:")
    tab, failed = lookup_scan.scan(con, ["AB000001.1"])
    assert not failed and "ncbi:failed" in tab.iloc[0]["source_status"] and "ddbj:ok" in tab.iloc[0]["source_status"]
    assert log["ddbj"]


def test_failed_vs_absent_vs_empty(monkeypatch):
    _env(monkeypatch, ena="failed", ncbi="failed")
    con = sqlite3.connect(":memory:")
    tab, failed = lookup_scan.scan(con, ["AB000001.1"])  # no source answered ok: unknown, not 'none'
    assert failed == ["AB000001.1"] and tab.empty
    got = {r[0]: r[1] for r in con.execute("SELECT source, status FROM src_cache")}
    assert got["ena"] == got["ncbi"] == "failed"
    _env(monkeypatch)  # sources are back: the failed ones are asked again
    tab, failed = lookup_scan.scan(con, ["AB000001.1"])
    assert not failed and len(tab) == 1
    assert tab.iloc[0]["isolate"] == ""  # empty = none, because sources answered ok
    _env(monkeypatch)
    tab, failed = lookup_scan.scan(con, ["ZZ1.1"])  # every source answers 'absent': not in the table, listed
    assert failed == ["ZZ1.1"]
    assert {r[0] for r in con.execute("SELECT status FROM src_cache WHERE accession='ZZ1.1'")} == {"absent"}


def test_rerun_skips_answered_sources(monkeypatch):
    log = _env(monkeypatch)
    con = sqlite3.connect(":memory:")
    lookup_scan.scan(con, ["AB000001.1"])
    lookup_scan.scan(con, ["AB000001.1"])
    assert len(log["ena"]) == 1 and len(log["ncbi"]) == 1
    lookup_scan.scan(con, ["AB000001.1"], refresh=True)
    assert len(log["ena"]) == 2 and len(log["ncbi"]) == 2


def test_source_ncbi_only_is_the_old_scan(monkeypatch):
    log = _env(monkeypatch)
    monkeypatch.setattr(lookup_scan, "_real_size", lambda rows: [r.update(Length="9 bp", Topology="Circular")
                                                                 for r in rows])
    tab, _ = lookup_scan.scan(sqlite3.connect(":memory:"), ["AB000001.1"], sources=("ncbi",))
    assert not log["ena"] and tab.iloc[0]["Length"] == "9 bp" and tab.iloc[0]["meta_source"] == "ncbi"
    assert tab.iloc[0]["SRA_source"] == ""


GB_SRA = GB.replace("BioSample: SAMN1", "BioSample: SAMN1\n            Sequence Read Archive: SRR9")


def test_sra_levels(monkeypatch):
    con = sqlite3.connect(":memory:")
    _env(monkeypatch)
    monkeypatch.setattr(lookup_scan.download, "_efetch_text", lambda ids, header_only=False: GB_SRA)
    r = lookup_scan.scan(con, ["AB000001.1"])[0].iloc[0]
    assert (r["SRA"], r["SRA_source"], r["SRA_level"]) == ("SRR9", "record", "record")

    run = {"run_accession": "SRR5", "sample_accession": "SAMN1"}
    _env(monkeypatch, runs={"sample": {"SAMN1": [run]}})
    r = lookup_scan.scan(sqlite3.connect(":memory:"), ["AB000001.1"])[0].iloc[0]
    assert (r["SRA"], r["SRA_source"], r["SRA_level"], r["SRA_n_samples"]) == ("SRR5", "ena_read_run", "sample", "1")

    runs = [{"run_accession": "SRR6", "sample_accession": "SAMN1"},
            {"run_accession": "SRR7", "sample_accession": "SAMN2"}]
    log = _env(monkeypatch, runs={"project": {"PRJNA1": runs}})
    r = lookup_scan.scan(sqlite3.connect(":memory:"), ["AB000001.1"])[0].iloc[0]
    assert (r["SRA"], r["SRA_level"], r["SRA_n_samples"]) == ("SRR6; SRR7", "project", "2")
    assert [b for b, _ in log["runs"]] == ["sample", "project"]

    _env(monkeypatch)
    monkeypatch.setattr(ddbj_meta, "biosample_runs", lambda smp: ["DRR1"])
    r = lookup_scan.scan(sqlite3.connect(":memory:"), ["AB000001.1"])[0].iloc[0]
    assert (r["SRA"], r["SRA_source"], r["SRA_level"]) == ("DRR1", "ddbj_dblink", "sample")

    _env(monkeypatch)
    r = lookup_scan.scan(sqlite3.connect(":memory:"), ["AB000001.1"])[0].iloc[0]
    assert r["SRA"] == "" and r["SRA_source"] == "none"

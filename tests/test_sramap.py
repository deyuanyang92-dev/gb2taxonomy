import io
import urllib.error

import pandas as pd
import pytest

from g2t import sramap
from g2t.litmethods import Cache


def _row(run, exp="", study="", smp="", sec="", taxid="", strat="WGS", sstudy=""):
    d = dict.fromkeys(sramap.FIELDS, "")
    d.update(
        run_accession=run,
        experiment_accession=exp,
        study_accession=study,
        secondary_study_accession=sstudy,
        sample_accession=smp,
        secondary_sample_accession=sec,
        tax_id=taxid,
        library_strategy=strat,
        instrument_platform="ILLUMINA",
    )
    return d


class FakeENA:
    """Stands in for sramap._search: answers run / experiment / BioSample / (study, taxon) queries from a table."""

    def __init__(self, rows, fail_on=()):
        self.rows, self.calls, self.fail_on, self.limits = rows, [], set(fail_on), []

    def __call__(self, query, fields, limit=0, timeout=120):
        self.calls.append(query)
        self.limits.append(limit)
        if len(self.calls) in self.fail_on:
            raise urllib.error.URLError("SSL: UNEXPECTED_EOF_WHILE_READING")
        out = []
        for term in query.split(" OR "):
            if term.startswith("("):
                term = term[1:-1]
            if " AND " in term:
                lhs, rhs = term.split(" AND ")
                k, v = lhs.split("=")
                tx = rhs[len("tax_eq(") : -1]
                out += [
                    d
                    for d in self.rows
                    if v in (d["study_accession"], d["secondary_study_accession"]) and d["tax_id"] == tx
                ]
            else:
                k, v = term.split("=")
                out += [d for d in self.rows if d[k] == v]
        out = list({d["run_accession"]: d for d in out}.values())
        return out[:limit] if limit else out


@pytest.fixture
def ena(monkeypatch):
    def install(rows, fail_on=()):
        f = FakeENA(rows, fail_on)
        monkeypatch.setattr(sramap, "_search", f)
        return f

    return install


def _t(*rows):
    base = {
        "accession": "",
        "organism": "Sp",
        "taxid": "10",
        "sra_runs": "",
        "sra_experiments": "",
        "sra_studies": "",
        "bioproject": "",
        "biosample": "",
    }
    return pd.DataFrame([{**base, **r} for r in rows])


def test_fallback_order_run_then_experiment_then_biosample(tmp_path, ena):
    f = ena(
        [
            _row("SRR1", exp="SRX1", smp="SAMN1"),
            _row("SRR2", exp="SRX2", smp="SAMN2"),
            _row("ERR3", exp="ERX3", smp="SAMEA3", sec="ERS3"),
        ]
    )
    t = _t(
        {"accession": "A1", "sra_runs": "SRR1; SRR9", "biosample": "SAMN1"},
        {"accession": "A2", "sra_experiments": "SRX2", "biosample": "SAMN2"},
        {"accession": "A3", "biosample": "ERS3"},
        {"accession": "A4"},
    )
    res = sramap.build(t, Cache(tmp_path / "c.json"))
    assert set(res.accession) == {"A1", "A2", "A3"}  # A4 has nothing to look up
    a1 = res[res.accession == "A1"].set_index("run")
    assert a1.loc["SRR1", "genomic"] == "yes" and a1.loc["SRR9", "ena_missing"] == "yes"
    assert a1.loc["SRR9", "note"] == "run not returned by ENA"
    assert res[res.accession == "A2"].iloc[0][["run", "run_link", "tier", "link"]].tolist() == [
        "SRR2",
        "experiment",
        "high",
        "record",
    ]
    assert res[res.accession == "A3"].iloc[0][["run", "run_link", "link"]].tolist() == [
        "ERR3",
        "biosample",
        "biosample",
    ]
    assert f.calls  # network was used


def test_ids_are_batched_by_200(tmp_path, ena):
    rows = [_row(f"SRR{i:07d}") for i in range(450)]
    f = ena(rows)
    t = _t(*[{"accession": f"R{i}", "sra_runs": f"SRR{i:07d}"} for i in range(450)])
    res = sramap.build(t, Cache(tmp_path / "c.json"))
    assert len(f.calls) == 3 and len(res) == 450  # 200 + 200 + 50 (was one request per 50)
    assert (res.tier == "high").all()


def test_network_failure_is_isolated_and_resumed(tmp_path, ena):
    rows = [_row(f"SRR{i:07d}") for i in range(250)]
    ena(rows, fail_on={2})
    t = _t(*[{"accession": f"R{i}", "sra_runs": f"SRR{i:07d}"} for i in range(250)])
    cache = Cache(tmp_path / "c.json")
    res = sramap.build(t, cache)
    bad = res[res.note.str.startswith("lookup failed")]
    assert len(res) == 250 and 0 < len(bad) <= 200  # nothing dropped, only the lost batch is marked
    assert (bad.ena_missing == "").all() and len(res.attrs["failed"]) == len(bad)
    f2 = ena(rows)
    res2 = sramap.build(t, Cache(tmp_path / "c.json"))
    assert len(f2.calls) == 1 and not res2.note.str.startswith("lookup failed").any()


def test_expand_projects_pairs_and_taxon_filter(tmp_path, ena):
    rows = [
        _row("SRR10", study="PRJNA5", taxid="10", sstudy="SRP5"),
        _row("SRR11", study="PRJNA5", taxid="99", sstudy="SRP5"),  # another species of the same project
    ]
    f = ena(rows)
    t = _t({"accession": "A1", "bioproject": "PRJNA5; PRJNA927338", "biosample": "SAMN404"})
    plain = sramap.build(t, Cache(tmp_path / "a.json"))
    assert plain.iloc[0].tier == "none" and plain.iloc[0].note == "no run found in ENA"
    res = sramap.build(t, Cache(tmp_path / "b.json"), expand=True)
    assert res.run.tolist() == ["SRR10"] and res.tier.tolist() == ["inferred"] and res.link.tolist() == ["project"]
    assert not any("PRJNA927338" in c for c in f.calls)  # RefSeq umbrella is never asked


def test_inferred_too_many_runs_flagged_and_batch_split(tmp_path, ena):
    rows = [_row(f"SRR{i:03d}", study="PRJNA1", taxid="10") for i in range(30)]
    rows += [_row("SRR900", study="PRJNA2", taxid="11")]
    f = ena(rows)
    t = _t(
        {"accession": "A1", "taxid": "10", "bioproject": "PRJNA1"},
        {"accession": "A2", "taxid": "11", "bioproject": "PRJNA2"},
    )
    res = sramap.build(t, Cache(tmp_path / "c.json"), expand=True, max_runs=5)
    a1, a2 = res[res.accession == "A1"], res[res.accession == "A2"]
    assert a1.tier.tolist() == ["none"] and a1.note.tolist() == ["record_too_many_runs"]
    assert a2.run.tolist() == ["SRR900"]  # the big pair did not cut its batch neighbour
    assert f.limits[0] == 2 * 5 + 1 and 6 in f.limits  # batch limit, then pair-by-pair limit = max_runs + 1


def test_high_tier_is_never_capped(tmp_path, ena):
    rows = [_row(f"SRR{i:03d}", smp="SAMN1") for i in range(40)]
    ena(rows)
    res = sramap.build(_t({"accession": "A1", "biosample": "SAMN1"}), Cache(tmp_path / "c.json"), max_runs=5)
    assert len(res) == 40 and (res.tier == "high").all()


def test_old_csv_without_experiment_columns_is_split(tmp_path, ena):
    ena([_row("SRR2", exp="SRX1000002")])
    t = pd.DataFrame(
        [{"accession": "A", "taxid": "10", "sra_runs": "", "sra_other": "SRX1000002; SRP100007", "biosample": ""}]
    )
    res = sramap.build(t, Cache(tmp_path / "c.json"))
    assert res.run.tolist() == ["SRR2"] and res.run_link.tolist() == ["experiment"]


def test_cache_entry_of_older_layout_is_a_miss(tmp_path, ena):
    c = Cache(tmp_path / "c.json")
    c.d["x:sra1:sr:SRR1"] = {"run_accession": "SRR1"}  # fields missing
    f = ena([_row("SRR1")])
    sramap.build(_t({"accession": "A", "sra_runs": "SRR1"}), c)
    assert len(f.calls) == 1


def test_post_search_html_reply_is_a_failure(monkeypatch):
    class R(io.BytesIO):
        def __enter__(self):
            return self

        def __exit__(self, *a):
            return False

    monkeypatch.setattr(sramap.urllib.request, "urlopen", lambda *a, **k: R(b"<html>Gateway Timeout</html>"))
    monkeypatch.setattr(sramap.time, "sleep", lambda s: None)
    with pytest.raises(sramap.BadReply):
        sramap.post_search("run_accession=X", sramap.FIELDS, retries=2)


def test_post_search_accepts_extra_primary_key_column(monkeypatch):
    class R(io.BytesIO):
        def __enter__(self):
            return self

        def __exit__(self, *a):
            return False

    body = b"run_accession\ttax_id\tscientific_name\nSRR1\t10\tSp a\n"
    monkeypatch.setattr(sramap.urllib.request, "urlopen", lambda *a, **k: R(body))
    rows = sramap.post_search("tax_tree(1)", ["tax_id", "scientific_name"])
    assert rows == [{"run_accession": "SRR1", "tax_id": "10", "scientific_name": "Sp a"}]


def test_partial_answer_is_asked_again(tmp_path, monkeypatch, ena):
    f = ena([_row("SRR1"), _row("SRR2"), _row("SRR3")])
    inner = f.__call__
    state = {"n": 0}

    def flaky(query, fields, limit=0, timeout=120):
        rows = inner(query, fields, limit, timeout)
        state["n"] += 1
        return rows[:1] if state["n"] == 1 else rows  # HTTP 200 with only part of the rows

    monkeypatch.setattr(sramap, "_search", flaky)
    cache = sramap.Cache(tmp_path / "c.json")
    meta = sramap.runs_meta(["SRR1", "SRR2", "SRR3"], cache)
    assert set(meta) == {"SRR1", "SRR2", "SRR3"}
    assert state["n"] == 2




def test_post_search_4xx_is_query_error(monkeypatch):
    def boom(*a, **k):
        raise urllib.error.HTTPError("u", 400, "bad", {}, None)

    monkeypatch.setattr(sramap.urllib.request, "urlopen", boom)
    with pytest.raises(sramap.QueryError):
        sramap.post_search("x", sramap.FIELDS)


def test_main_legacy_positional_and_exit_code(tmp_path, ena, capsys):
    ena([_row("SRR1")], fail_on={1})
    _t({"accession": "A", "sra_runs": "SRR1"}).to_csv(tmp_path / "m.csv", index=False)
    out = tmp_path / "sra.csv"
    assert sramap.main([str(tmp_path / "m.csv"), "-o", str(out)]) == 1
    assert out.exists() and "rerun the same command" in capsys.readouterr().out


def test_main_no_ena_summary_dedups_refseq(tmp_path, capsys):
    t = _t({"accession": "A1"}, {"accession": "NC_1", "refseq_source": "A1"}, {"accession": "A2"})
    t["raw_data_status"] = ["raw", "none", "none"]
    t.to_csv(tmp_path / "m.csv", index=False)
    assert sramap.main(["-i", str(tmp_path / "m.csv"), "--no-ena"]) == 0
    s = capsys.readouterr().out
    assert "3 mitogenome records (1 are RefSeq NC_ copies of another record; 2 distinct)" in s
    assert "raw 1" in s and "none 2" in s


def test_main_out_dir_writes_records_and_runs(tmp_path, ena):
    ena([_row("SRR1")])
    _t({"accession": "A", "sra_runs": "SRR1"}).to_csv(tmp_path / "m.csv", index=False)
    d = tmp_path / "res"
    assert sramap.main(["-i", str(tmp_path / "m.csv"), "-o", str(d)]) == 0
    assert {p.name for p in d.iterdir()} >= {"records.csv", "runs.csv", "ena_cache.json"}


def test_main_rejects_conflicting_inputs(tmp_path):
    with pytest.raises(SystemExit) as e:
        sramap.main([str(tmp_path / "m.csv"), "-t", "Annelida"])
    assert e.value.code == 2
    with pytest.raises(SystemExit) as e:
        sramap.main(["-i", str(tmp_path), "--unmined"])
    assert e.value.code == 2


def test_unmined_difference(monkeypatch):
    rows = [
        {"tax_id": "1", "scientific_name": "Has mito", "library_strategy": "WGS"},
        {"tax_id": "2", "scientific_name": "No mito", "library_strategy": "WGS"},
        {"tax_id": "2", "scientific_name": "No mito", "library_strategy": "WGA"},
    ]
    monkeypatch.setattr(sramap, "_search", lambda q, f, limit=0, timeout=120: rows)
    df, capped = sramap.unmined_species("6340", {"1"}, set(), 0)
    assert df.to_dict("records") == [{"taxid": "2", "species": "No mito", "wgs_wga_runs": 2}] and not capped


def test_table_with_nullable_int_columns(tmp_path, ena):
    ena([_row("SRR1")])
    t = _t({"accession": "A", "sra_runs": "SRR1"})
    t["length"] = pd.array([None], dtype="Int64")  # what g2t-mitostats' build_table produces
    assert sramap.build(t, Cache(tmp_path / "c.json")).run.tolist() == ["SRR1"]


def test_expand_skips_records_with_only_the_refseq_umbrella(tmp_path, ena):
    f = ena([_row("SRR10", study="PRJNA5", taxid="10", sstudy="SRP5")])
    t = _t(
        {"accession": "NC_1.1", "bioproject": "PRJNA927338", "refseq_source": "A1"},  # umbrella only: never looked up
        {"accession": "A2.1", "bioproject": "PRJNA5"},
    )
    res = sramap.build(t, Cache(tmp_path / "c.json"), expand=True)
    assert res.accession.tolist() == ["A2.1"] and res.tier.tolist() == ["inferred"]
    assert not any("PRJNA927338" in c for c in f.calls)


def test_nc_dedup_counts_only_sources_in_the_table():
    t = _t(
        {"accession": "A1.1"},
        {"accession": "NC_1.1", "refseq_source": "A1"},  # copy of A1 (version ignored)
        {"accession": "NC_2.1", "refseq_source": "Z9"},  # source not in this table: distinct
        {"accession": "NC_3.1", "refseq_source": "Z8;A1"},  # derived from several, one of them here
    )
    t["refseq_source"] = t["refseq_source"].fillna("")
    assert sramap._nc_dedup(t) == (4, 2)


def test_runs_summary_states_distinct_runs_and_rows():
    res = pd.DataFrame(
        [
            {"accession": "A", "run": "SRR1", "tier": "high", "genomic": "yes"},
            {"accession": "B", "run": "SRR1", "tier": "high", "genomic": "yes"},
            {"accession": "C", "run": "SRR2", "tier": "inferred", "genomic": "yes"},
            {"accession": "D", "run": "SRR2", "tier": "inferred", "genomic": "yes"},
        ]
    )
    s = sramap._runs_summary(res, True)
    assert s[0].startswith("high: 2 records, 1 distinct runs in 2 record x run rows")
    assert "1 distinct runs in 2 record x run rows" in s[1] and "shared" in s[1]

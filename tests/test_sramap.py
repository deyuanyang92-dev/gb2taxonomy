import urllib.error

import pandas as pd

from g2t import sramap
from g2t.litmethods import Cache


def test_build_record_runs_and_biosample_fallback(tmp_path, monkeypatch):
    calls = []

    def fake(q):
        calls.append(q)
        if "run_accession" in q:
            return [{"run": "SRR1", "strategy": "WGS", "platform": "ILLUMINA"}]
        return [{"run": "ERR9", "strategy": "Hi-C", "platform": "ILLUMINA", "sample": "SAMEA1"}]

    monkeypatch.setattr(sramap, "_query", fake)
    t = pd.DataFrame([
        {"accession": "A1", "sra_runs": "SRR1; SRR2", "biosample": ""},
        {"accession": "A2", "sra_runs": "", "biosample": "SAMEA1"},
        {"accession": "A3", "sra_runs": "", "biosample": ""},
    ])
    res = sramap.build(t, Cache(tmp_path / "c.json"))
    assert set(res.accession) == {"A1", "A2"}
    a1 = res[res.accession == "A1"].set_index("run")
    assert a1.loc["SRR1", "genomic"] == "yes" and a1.loc["SRR2", "note"] == "run not returned by ENA"
    a2 = res[res.accession == "A2"].iloc[0]
    assert a2.run_link == "biosample" and a2.genomic == "no"



def _table(n_run: int, n_smp: int) -> pd.DataFrame:
    rows = [{"accession": f"R{i}", "sra_runs": f"SRR{i:07d}", "biosample": f"SAMN{i}"} for i in range(n_run)]
    rows += [{"accession": f"B{i}", "sra_runs": "", "biosample": f"SAMEA{i}"} for i in range(n_smp)]
    return pd.DataFrame(rows)


def _fake_ena(calls, fail_on=()):
    def fake(q):
        calls.append(q)
        if len(calls) in fail_on:
            raise urllib.error.URLError("SSL: UNEXPECTED_EOF_WHILE_READING")
        if "run_accession" in q:
            return [{"run": r, "strategy": "WGS"} for r in q.replace("run_accession=", "").split(" OR ")]
        smps = [x.split("=")[1] for x in q.split(" OR ") if x.startswith("sample_accession=")]
        # odd-numbered BioSamples have reads in ENA (one under the secondary field), even ones have none
        return [{"run": f"ERR{s[5:]}", "strategy": "WGS", "biosample" if int(s[5:]) % 4 == 1 else "sample": s}
                for s in smps if int(s[5:]) % 2]
    return fake


def test_build_batches_requests(tmp_path, monkeypatch):
    calls: list[str] = []
    monkeypatch.setattr(sramap, "_query", _fake_ena(calls))
    res = sramap.build(_table(82, 46), sramap.Cache(tmp_path / "c.json"))
    # 82 runs in 2 batches of <= 50, 46 BioSamples in 3 batches of <= 20 (was one request per record: 128)
    assert len(calls) == 2 + 3
    b = res[res.accession.str.startswith("B")]
    assert set(b[b.run.fillna("") != ""].accession) == {f"B{i}" for i in range(46) if i % 2}
    assert set(b[b.note == "no run found in ENA"].accession) == {f"B{i}" for i in range(46) if i % 2 == 0}


def test_network_failure_is_isolated_and_resumed(tmp_path, monkeypatch):
    calls: list[str] = []
    monkeypatch.setattr(sramap, "_query", _fake_ena(calls, fail_on={2, 4}))  # 2nd run batch, 2nd sample batch
    cache = sramap.Cache(tmp_path / "c.json")
    res = sramap.build(_table(82, 46), cache)
    failed = set(res[res.note.fillna("").str.startswith("lookup failed")].accession)
    assert failed == {f"R{i}" for i in range(50, 82)} | {f"B{i}" for i in range(20, 40)}
    assert set(res.accession) == {f"R{i}" for i in range(82)} | {f"B{i}" for i in range(46)}  # nothing dropped
    assert (tmp_path / "c.json").exists()
    # empty results are cached: the rerun asks only for the failed run batch and the failed sample batch
    calls.clear()
    monkeypatch.setattr(sramap, "_query", _fake_ena(calls))
    res2 = sramap.build(_table(82, 46), sramap.Cache(tmp_path / "c.json"))
    assert len(calls) == 2
    assert not res2.note.fillna("").str.startswith("lookup failed").any()
    assert res2[res2.accession == "B0"].note.iloc[0] == "no run found in ENA"


def test_main_exit_code_on_failure(tmp_path, monkeypatch, capsys):
    calls: list[str] = []
    monkeypatch.setattr(sramap, "_query", _fake_ena(calls, fail_on={1}))
    _table(3, 0).to_csv(tmp_path / "m.csv", index=False)
    out = tmp_path / "sra.csv"
    assert sramap.main([str(tmp_path / "m.csv"), "-o", str(out)]) == 1
    assert out.exists() and "rerun the same command" in capsys.readouterr().out

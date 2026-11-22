"""litmethods.lookup (DataFrame in/out, failure set) and that run() output is unchanged (golden CSV)."""

from pathlib import Path

import pandas as pd
import pytest

from g2t import litmethods as lm

GOLD = Path(__file__).parent / "golden" / "litmethods_run.csv"

XML = ("<article><body><sec><title>Methods</title><p>Reads were assembled with MitoZ v3.6. "
       "The mitogenome (AB000001) was deposited.</p></sec></body></article>")
HIT = {"pmid": "11", "pmcid": "PMC11", "doi": "10.1/x", "title": "A mito paper", "authorString": "A",
       "journalTitle": "J", "pubYear": "2020"}


def _table():
    cols = ["accession", "organism", "seq_category", "seq_platforms", "sra_runs", "biosample", "pubmed_ids",
            "assembler_group"]
    rows = [
        ["AB000001.1", "Sp a", "Unknown", "", "", "", "", ""],      # paper with full text
        ["AB000002.1", "Sp b", "Unknown", "", "", "", "", ""],      # no article
        ["AB000003.1", "Sp c", "Unknown", "", "", "", "", ""],      # search fails
        ["AB000004.1", "Sp d", "Unknown", "", "", "", "", ""],      # full text fails
    ]
    return pd.DataFrame(rows, columns=cols)


@pytest.fixture
def net(monkeypatch):
    def search(acc):
        base = acc.split(".")[0]
        if base == "AB000001" or base == "AB000004":
            return [HIT]
        if base == "AB000003":
            raise OSError("epmc down")
        return []

    def xml(pmcid):
        if state["xml_fail"]:
            raise OSError("xml down")
        return XML

    state = {"xml_fail": False}
    monkeypatch.setattr(lm, "search_accession", search)
    monkeypatch.setattr(lm, "search_pmid", lambda pm: [])
    monkeypatch.setattr(lm, "fetch_xml", xml)
    monkeypatch.setattr(lm.time, "sleep", lambda s: None)
    return state


def test_run_output_unchanged(tmp_path, net):
    t = tmp_path / "t.csv"
    _table().to_csv(t, index=False)
    net["xml_fail"] = True
    res = lm.run(str(t), str(tmp_path / "o.csv"), str(tmp_path / "c.json"), delay=0)
    got = res.to_csv(index=False)
    if not GOLD.exists():  # first capture (done on the pre-refactor code)
        GOLD.write_text(got)
    assert got == GOLD.read_text()


def test_lookup_reports_failed_accessions(tmp_path, net):
    net["xml_fail"] = True
    cache = lm.Cache(tmp_path / "c.json")
    res, failed = lm.lookup(_table(), cache, delay=0)
    assert failed == {"AB000001.1", "AB000003.1", "AB000004.1"}  # xml_fail hits every paper
    assert set(res["accession"]) == {"AB000001.1", "AB000002.1", "AB000003.1", "AB000004.1"}


def test_lookup_all_ok(tmp_path, net):
    res, failed = lm.lookup(_table().head(2), lm.Cache(tmp_path / "c.json"), delay=0)
    assert failed == set()
    assert res.loc[res.accession == "AB000001.1", "lit_role"].iloc[0] == "reports"

"""g2t-lookup --family: list a taxon's mitochondrial records from NCBI summaries (network mocked)."""
from __future__ import annotations

from g2t import download, lookup, lookup_family

DOCS = [
    {"accessionversion": "B2.1", "organism": "Beta beta", "taxid": "2", "slen": "15400", "topology": "circular",
     "createdate": "2020/01/01", "updatedate": "2020/01/02", "title": "Beta beta mitochondrion, complete genome",
     "subtype": "specimen_voucher|country|collection_date", "subname": "V1|China|Dec-2020"},
    {"accessionversion": "A1.1", "organism": "Alpha alpha", "taxid": "1", "slen": "15000", "topology": "",
     "createdate": "", "updatedate": "", "title": "Alpha alpha mitochondrion, complete genome",
     "subtype": "", "subname": ""},
]


def _mock(monkeypatch, calls):
    monkeypatch.setattr(download, "setup_entrez", lambda email=None, api_key=None: 0.0)
    monkeypatch.setattr(download, "resolve_taxon", lambda t: ("9", "Testidae", "family", ""))
    monkeypatch.setattr(download, "count", lambda term: calls.append(term) or 2)
    monkeypatch.setattr(download, "_acc_list", lambda term, n, d, w: ["B2.1", "A1.1"])
    monkeypatch.setattr(lookup_family, "_esummary_json", lambda accs: calls.append("summary") or list(DOCS))


def test_default_is_complete_mitogenomes_sorted_with_qualifiers(monkeypatch, tmp_path):
    calls: list[str] = []
    _mock(monkeypatch, calls)
    tab, label = lookup_family.list_taxon("Testidae", tmp_path)
    assert "family" in label and "taxid 9" in label
    assert "txid9[Organism:exp]" in calls[0] and "10000:100000[SLEN]" in calls[0]
    assert list(tab["accession"]) == ["A1.1", "B2.1"]  # sorted by organism
    b = tab[tab.accession == "B2.1"].iloc[0]
    assert (b.voucher, b.country, b.collection_date, b.length) == ("V1", "China", "Dec-2020", 15400)


def test_all_mito_drops_the_complete_genome_filter(monkeypatch, tmp_path):
    calls: list[str] = []
    _mock(monkeypatch, calls)
    lookup_family.list_taxon("Testidae", tmp_path, all_mito=True)
    assert "SLEN" not in calls[0] and "mitochondrion[filter]" in calls[0]


def test_cache_is_permanent_and_refresh_refetches(monkeypatch, tmp_path):
    calls: list[str] = []
    _mock(monkeypatch, calls)
    lookup_family.list_taxon("Testidae", tmp_path)
    lookup_family.list_taxon("Testidae", tmp_path)
    assert calls.count("summary") == 1
    lookup_family.list_taxon("Testidae", tmp_path, refresh=True)
    assert calls.count("summary") == 2


def test_cli_prints_tsv_without_touching_library(monkeypatch, tmp_path, capsys):
    _mock(monkeypatch, [])
    rc = lookup.main(["--db", str(tmp_path / "l.sqlite"), "--family", "Testidae", "--quick"])
    out = capsys.readouterr()
    assert rc == 0
    assert out.out.splitlines()[0].startswith("accession\torganism")
    assert "A1.1" in out.out and "2 complete mitogenomes" in out.err

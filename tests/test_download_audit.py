"""Mitogenome selection and the completeness audit of g2t-download (no network)."""
from pathlib import Path

import g2t.download as dl
from g2t.download import DownloadOptions, DownloadResult, audit_checks, build_query, read_accession_file


def test_mitogenome_does_not_require_title_words():
    # KY753836 "Pisione sp. YZ-2018 mitochondrion, partial genome" (15,394 bp) and
    # MT877120 "UNVERIFIED: Pisione galapagoensis ... mitochondrion sequence" (15,139 bp) were missed
    q, tag = build_query("115847", DownloadOptions(mitogenome=True))
    assert tag == "mitogenome"
    assert "complete genome" not in q  # title words only widen the search (OR), never narrow it
    assert "AND mitogenome[Title]" not in q
    assert "mitochondrion[filter]" in q and "10000:999999999[SLEN]" in q
    assert "NOT biomol_mrna[PROP]" in q


def test_mito_gene_includes_mitogenomes():
    q, _ = build_query("1", DownloadOptions(gene="COI"))
    assert "mitochondrion[filter]" in q and "10000:999999999[SLEN]" in q
    q, _ = build_query("1", DownloadOptions(gene="18S"))
    assert "10000:999999999[SLEN]" not in q


def _keys(o):
    return [k for k, _, _ in audit_checks("1", "Q", o)]


def test_audit_checks_per_selection():
    assert _keys(DownloadOptions()) == ["excluded", "excluded_wgs", "excluded_mrna", "excluded_tsa", "excluded_large"]
    assert "excluded_refseq" in _keys(DownloadOptions(include_refseq=False))
    assert "suspect_mitogenome" in _keys(DownloadOptions(mitogenome=True))
    assert "excluded_large" not in _keys(DownloadOptions(mitogenome=True))
    k = _keys(DownloadOptions(mito=True))
    assert "suspect_mitogenome" in k and "suspect_mito_title" in k
    assert "suspect_gene_mitogenome" in _keys(DownloadOptions(gene="COI"))
    assert "suspect_gene_mitogenome" not in _keys(DownloadOptions(gene="18S"))
    assert _keys(DownloadOptions(all=True)) == ["excluded"]


def test_suspects_keep_default_exclusions():
    q = dict((k, q) for k, q, _ in audit_checks("1", "Q", DownloadOptions(mitogenome=True)))["suspect_mitogenome"]
    assert q.startswith("txid1[Organism:exp]") and q.endswith("NOT (Q)")
    assert "NOT wgs[filter]" in q and "NOT refseq[filter]" not in q
    q = dict((k, q) for k, q, _ in audit_checks(
        "1", "Q", DownloadOptions(mitogenome=True, include_refseq=False)))["suspect_mitogenome"]
    assert "NOT refseq[filter]" in q  # with --no-refseq NC_ copies are not missed records


def test_audit_selection_lists_suspects(monkeypatch):
    counts = {"suspect_mitogenome": 2}

    def fake_count(q):
        return 2 if "10000:999999999[SLEN]" in q and q.endswith("NOT (Q)") else 7

    monkeypatch.setattr(dl, "count", fake_count)
    monkeypatch.setattr(dl, "_acc_list", lambda q, n, d, w: ["KY753836.1", "MT877120.1"])
    monkeypatch.setattr(dl.time, "sleep", lambda s: None)
    a, sus = dl.audit_selection("115847", "Q", DownloadOptions(mitogenome=True), 0)
    assert a["suspect_mitogenome"] == counts["suspect_mitogenome"]
    assert sus == [("KY753836.1", "suspect_mitogenome"), ("MT877120.1", "suspect_mitogenome")]


def test_audit_failure_does_not_break(monkeypatch):
    def boom(q):
        raise OSError("ssl")

    monkeypatch.setattr(dl, "count", boom)
    monkeypatch.setattr(dl.time, "sleep", lambda s: None)
    counts, sus = dl.audit_selection("1", "Q", DownloadOptions(), 0)
    assert sus == [] and counts and set(counts.values()) == {-1}  # failed = not checked, never 0
    res = DownloadResult("1", "x", "family", "", "Q", 0, "o", audit=counts)
    lines = dl.describe_audit(res)
    assert "unknown number of" in lines[0] and "-1" not in lines[0]
    assert any("audit searches failed" in x for x in lines)


def test_mito_gene_fallback_covers_every_mito_gene():
    # ND3, ND4L, ND6, ATP8 were not in the report list MITO_GENES and so lost the mitogenome fallback
    for g in ("ND3", "ND4L", "ND6", "ATP8", "COI", "16S"):
        q, _ = dl.build_query("1", DownloadOptions(gene=g))
        assert "10000:999999999[SLEN]" in q, g
    q, _ = dl.build_query("1", DownloadOptions(gene="18S"))
    assert "10000:999999999[SLEN]" not in q


def test_audit_lists_every_suspect(monkeypatch):
    monkeypatch.setattr(dl, "count", lambda q: 3000 if "suspect" in q or "10000:" in q else 0)
    monkeypatch.setattr(dl, "_acc_list", lambda q, n, d, w: [f"A{i}.1" for i in range(n)])
    monkeypatch.setattr(dl.time, "sleep", lambda s: None)
    counts, sus = dl.audit_selection("1", "Q", DownloadOptions(mitogenome=True), 0)
    assert len(sus) == 3000  # was cut at 2000


def test_audit_tsv_readable_by_download_a(tmp_path: Path):
    res = DownloadResult("1", "x", "family", "mito", "Q", 0, str(tmp_path),
                         audit={"excluded": 5, "suspect_mitogenome": 1},
                         suspects=[("KY753836.1", "suspect_mitogenome")])
    dl._write_audit(tmp_path, res)
    assert read_accession_file(str(tmp_path / "audit.tsv")) == ["KY753836.1"]
    lines = dl.describe_audit(res)
    assert lines[0].startswith("audit: 5 records") and "WARNING" in lines[1] and "audit.tsv" in lines[1]
    res.suspects = []
    dl._write_audit(tmp_path, res)  # a clean rerun removes the old list
    assert not (tmp_path / "audit.tsv").exists()

def test_acc_list_short_page_raises(monkeypatch):
    import pytest
    from Bio import Entrez

    from g2t import download as dl

    def fake(fn, *a, **k):
        if fn is Entrez.esearch:
            return {"Count": "3", "WebEnv": "w", "QueryKey": "1"}
        return "<?xml version=\"1.0\"?><eFetchResult><ERROR>Unable to obtain query #1</ERROR></eFetchResult>"

    monkeypatch.setattr(dl, "_call", fake)
    monkeypatch.setattr(dl.time, "sleep", lambda s: None)
    with pytest.raises(RuntimeError, match="incomplete"):
        dl._acc_list("q", 3, 0, 1)


def test_acc_list_full_page_ok(monkeypatch):
    from Bio import Entrez

    from g2t import download as dl

    def fake(fn, *a, **k):
        if fn is Entrez.esearch:
            return {"Count": "2", "WebEnv": "w", "QueryKey": "1"}
        return "KY753836.1\nMT877120.1\n"

    monkeypatch.setattr(dl, "_call", fake)
    monkeypatch.setattr(dl.time, "sleep", lambda s: None)
    assert dl._acc_list("q", 2, 0, 1) == ["KY753836.1", "MT877120.1"]

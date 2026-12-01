"""Offline tests for g2t.download query building and g2t.ncbi_genes."""

import pytest

from g2t.download import DownloadOptions, build_query
from g2t.ncbi_genes import GENES, canon, clause


class TestGenes:
    @pytest.mark.parametrize(
        "name,expected",
        [
            ("coi", "COI"),
            ("COX1", "COI"),
            ("co1", "COI"),
            ("18s", "18S"),
            ("SSU", "18S"),
            ("ef1alpha", "EF1A"),
            ("5.8S", "5.8S"),
            ("cob", "CYTB"),
            ("ITS2", "ITS"),
        ],
    )
    def test_canon(self, name, expected):
        assert canon(name) == expected

    def test_unknown_gene(self):
        with pytest.raises(ValueError):
            canon("XYZ9")

    def test_clause_is_or_group(self):
        c = clause("COI")
        assert c.startswith("(") and c.endswith(")") and " OR " in c
        assert all(x in c for x in GENES["COI"])


class TestBuildQuery:
    def test_default_markers(self):
        q, tag = build_query("37891", DownloadOptions())
        assert tag == "markers"
        assert q.startswith("txid37891[Organism:exp]")
        for x in ("NOT wgs[filter]", "NOT biomol_mrna[PROP]", "NOT srcdb_refseq_model[PROP]"):
            assert x in q
        assert "NOT refseq[filter]" not in q  # RefSeq (NC_) copies are kept by default

    def test_no_refseq(self):
        q, tag = build_query("1", DownloadOptions(include_refseq=False))
        assert "NOT refseq[filter]" in q and "NOT srcdb_refseq_model[PROP]" in q
        assert tag == "markers-no-refseq" or "no-refseq" in tag
        q, tag = build_query("1", DownloadOptions(mitogenome=True, include_refseq=False))
        assert tag == "no-refseq_mitogenome" or ("no-refseq" in tag and "mitogenome" in tag)
        _, tag = build_query("1", DownloadOptions(mitogenome=True))
        assert tag == "mitogenome"  # default tags are unchanged

    def test_cli_flags(self):
        import argparse

        from g2t.download import add_selection_args

        p = argparse.ArgumentParser()
        add_selection_args(p)
        assert not p.parse_args([]).no_refseq
        assert p.parse_args(["--no-refseq"]).no_refseq
        assert p.parse_args(["--include-refseq"]).include_refseq  # accepted, no-op

    def test_all(self):
        q, tag = build_query("1", DownloadOptions(all=True))
        assert tag == "all" and q == "txid1[Organism:exp]"

    def test_mito_and_mitogenome(self):
        q, tag = build_query("1", DownloadOptions(mito=True))
        assert tag == "mito" and "mitochondrion[filter]" in q
        q, tag = build_query("1", DownloadOptions(mitogenome=True))
        assert tag == "mitogenome" and "10000:999999999[SLEN]" in q

    def test_gene_and_length(self):
        q, tag = build_query("1", DownloadOptions(gene="coi,18s", minlen=500))
        assert tag == "gene-COI_18S-len500-max"
        assert "COX1[Gene]" in q and "18S[Title]" in q and "500:999999999[SLEN]" in q

    def test_tsa_excluded_by_default(self):
        """Phyllodocida: 162,319 of 188,770 'marker' records were TSA contigs (reviewers 1 and 2)."""
        q, _ = build_query("1", DownloadOptions())
        assert 'NOT "tsa"[Keyword]' in q
        q, tag = build_query("1", DownloadOptions(include_tsa=True))
        assert "tsa" not in q.lower() and tag == "incl-tsa"

    def test_includes_and_custom(self):
        opts = DownloadOptions(include_wgs=True, query="Russia[Country]", tag="x")
        q, tag = build_query("1", opts)
        assert "wgs[filter]" not in q and "NOT refseq[filter]" not in q
        assert "AND (Russia[Country])" in q and tag == "x"


def test_call_waits_out_a_long_network_outage(monkeypatch):
    """A connection drop lasting minutes must not end the download (NCBI RemoteDisconnected, 2026-10-23)."""
    import http.client

    import g2t.download as dl

    waits = []
    monkeypatch.setattr(dl.time, "sleep", lambda s: waits.append(s))
    calls = {"n": 0}

    class H:
        def read(self):
            return "ok"

        def close(self):
            pass

    def flaky(**kw):
        calls["n"] += 1
        if calls["n"] < 9:
            raise http.client.RemoteDisconnected("Remote end closed connection without response")
        return H()

    assert dl._call(flaky, False) == "ok"
    assert sum(waits) >= 300  # several minutes of waiting in total
    assert max(waits) <= 120


def test_plant_gene_names_for_download():
    from g2t.ncbi_genes import canon, clause

    assert [canon(n) for n in ("rbcL", "matK", "trnL-F", "trnH-psbA", "COX1")] == [
        "RBCL",
        "MATK",
        "TRNL-TRNF",
        "PSBA-TRNH",
        "COI",
    ]
    assert "maturase K" in clause("MATK")

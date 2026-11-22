"""g2t-lookup --scan: header-only GenBank metadata, offline (network mocked)."""
import sqlite3

from g2t import lookup_family, lookup_scan

GB = """LOCUS       AB000001                   1 bp    DNA     linear   INV 01-JAN-2020
DEFINITION  Foo bar mitochondrion, complete genome.
ACCESSION   AB000001
VERSION     AB000001.1
DBLINK      BioProject: PRJNA1
            BioSample: SAMN1
KEYWORDS    .
SOURCE      mitochondrion Foo bar
  ORGANISM  Foo bar
            Eukaryota; Metazoa.
REFERENCE   1  (bases 1 to 15000)
  AUTHORS   Doe,J.
  TITLE     A paper
  JOURNAL   Zootaxa 1 (2), 3-4 (2020)
   PUBMED   12345
REFERENCE   2  (bases 1 to 15000)
  AUTHORS   Doe,J.
  TITLE     Direct Submission
  JOURNAL   Submitted (01-JAN-2020) Somewhere
COMMENT     ##Assembly-Data-START##
            Assembly Method       :: SPAdes v. 3.1
            Sequencing Technology :: Illumina HiSeq
            ##Assembly-Data-END##
FEATURES             Location/Qualifiers
     source          1..1
                     /organism="Foo bar"
                     /mol_type="genomic DNA"
                     /organelle="mitochondrion"
                     /specimen_voucher="V1"
                     /country="China"
ORIGIN
        1 a
//
"""


def _mock(monkeypatch, calls):
    def efetch(ids, header_only=False):
        calls.append(list(ids))
        return GB

    monkeypatch.setattr(lookup_scan.download, "_efetch_text", efetch)
    monkeypatch.setattr(lookup_scan.download, "setup_entrez", lambda email=None: 0)
    monkeypatch.setattr(lookup_family, "_esummary_json",
                        lambda accs: [{"accessionversion": "AB000001.1", "slen": 15409, "topology": "circular"}])


def test_scan_collects_header_metadata_and_caches(monkeypatch):
    calls: list = []
    _mock(monkeypatch, calls)
    con = sqlite3.connect(":memory:")
    tab, failed = lookup_scan.scan(con, ["AB000001.1"])
    r = tab.iloc[0]
    assert not failed
    assert r["Length"] == "15409 bp" and r["Topology"] == "Circular"
    assert r["Assembly Method"] == "SPAdes v. 3.1" and r["Sequencing Technology"] == "Illumina HiSeq"
    assert r["pmids"] == "12345" and r["published_journal"].startswith("Zootaxa")
    assert r["BioSample"] == "SAMN1" and r["specimen_voucher"] == "V1"
    lookup_scan.scan(con, ["AB000001.1"])  # second time: from the library
    assert len(calls) == 1
    lookup_scan.scan(con, ["AB000001.1"], refresh=True)
    assert len(calls) == 2


def test_scan_reports_unfetchable(monkeypatch):
    _mock(monkeypatch, [])
    monkeypatch.setattr(lookup_scan.time, "sleep", lambda s: None)
    con = sqlite3.connect(":memory:")
    tab, failed = lookup_scan.scan(con, ["AB000001.1", "ZZ999999.1"])
    assert failed == ["ZZ999999.1"] and len(tab) == 1


def test_add_header_columns_merges_platform_and_sra(monkeypatch):
    import pandas as pd

    from g2t import lookup_scan

    hdr = pd.DataFrame({"accession": ["A.1"], "Sequencing Technology": ["Illumina"], "Assembly Method": ["SPAdes"],
                        "SRA": ["SRR1"], "BioSample": ["SAMN1"]})
    monkeypatch.setattr(lookup_scan, "scan", lambda *a, **k: (hdr, ["B.1"]))
    tab = pd.DataFrame({"accession": ["A.1", "B.1"], "organism": ["x", "y"]})
    out, failed = lookup_scan.add_header_columns(None, tab)
    assert failed == ["B.1"]
    assert out.loc[0, "Sequencing Technology"] == "Illumina" and out.loc[0, "SRA"] == "SRR1"
    assert out.loc[1, "Assembly Method"] == "" and "Genome Coverage" in out.columns


def test_free_text_assembly_from_dtol_comment():
    from g2t.lookup_scan import free_text_assembly

    c = ("The assembly x is based on 43x PacBio data and Arima2 Hi-C data. Initial PacBio assembly generation with "
         "Hifiasm in Hi-C integrated mode. The mitochondrial genome was assembled using MitoHiFi.")
    r = free_text_assembly(c)
    assert r == {"Sequencing Technology": "PacBio; Hi-C", "Assembly Method": "Hifiasm; MitoHiFi",
                 "Genome Coverage": "43x"}
    assert free_text_assembly("Complete genome.") == {}

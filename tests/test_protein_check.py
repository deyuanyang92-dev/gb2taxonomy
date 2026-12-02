"""Protein check of untyped records (g2t.protein_check)."""

import importlib.util

import pytest

from g2t import protein_check as pc

# KJ736596 "Sigalionidae sp. NB-Po190 cytochrome oxidase subunit 1-like" (COI barcode, first 450 bp)
COI = ("ACCCTCTACTTTATCTTTGGTACCTGATCTGGACTACTAGGCACTTCTATAAGTCTTCTAATTCGTGCTGAATTGGGACAACCGGGATCACTTCTAGGCA"
       "GAGACCAACTCTATAATACAATTGTTACTGCCCACGCCTTCTTAATAATTTTCTTCCTGGTAATACCCATCCTAATCGGAGGGTTTGGAAACTGACTAAT"
       "CCCCCTCATACTCGGAGCCCCAGACATAGCATTCCCCCGCCTAAACAACATAAGATTTTGATTGCTTCCTCCATCCCTGATTCTTCTTTTATCCTCTGCA"
       "GCAGTTGAAAAGGGAGTGGGCACAGGATGAACTGTCTATCCCCCTCTTGCTGCAAACATTGCCCACGCCGGACCAAGAGTCGACCTGGCCATTTTTTCTT"
       "TACACCTAGCAGGAGTATCCTCTATTTTAGGCTCATTAAACTTTATTACA")


def test_six_frames_reverse_strand_and_stops():
    fr = dict(pc.six_frames(COI))
    assert set(fr) == {"+1", "+2", "+3", "-1", "-2", "-3"}
    assert "*" not in "".join(fr.values())
    rc = dict(pc.six_frames(str(__import__("Bio.Seq", fromlist=["Seq"]).Seq(COI).reverse_complement())))
    assert rc["-1"] == fr["+1"]


def test_call_specific_and_shared_models():
    hits = [{"pfam": "PF00361", "gene": "nd2/nd4/nd5"}, {"pfam": "PF06455", "gene": "nd5"}]
    assert pc.call(hits) == (["nd5"], ["nd2/nd4/nd5"])
    assert pc.call([{"pfam": "PF00125", "gene": "h3?"}]) == ([], ["h3?"])


def test_models_bundled_for_every_mapped_family():
    accs = {(m.accession.decode() if isinstance(m.accession, bytes) else m.accession).split(".")[0]
            for m in pc.load_models()}
    assert set(pc.SPECIFIC) | set(pc.SHARED) <= accs


@pytest.mark.skipif(importlib.util.find_spec("pyhmmer") is None, reason="pyhmmer not installed")
def test_untitled_coi_is_typed():
    recs = {"X1.1": ("Hesionidae sp.", COI), "X2.1": ("Hesionidae sp.", COI), "X3.1": ("Hesionidae sp.", "ACGT" * 60)}
    t = pc.check(recs, {"X1": "unmatched", "X2": "filtered", "X3": "unmatched"}, {}, pc.load_models(), cpus=1)
    r = t.set_index("accession")
    assert r.at["X1.1", "protein_type"] == "coi" and r.at["X1.1", "action"] == "assign"
    assert r.at["X2.1", "action"] == "candidate"  # filtered records are never typed automatically
    assert r.at["X3.1", "action"] == "none"


def test_mitogenome_hits_agree():
    hits = {"M1.1": [{"pfam": "PF00115", "name": "COX1", "frame": "+1", "from": 1, "to": 9, "bits": 99,
                      "gene": "coi"}, {"pfam": "PF00119", "name": "ATP-synt_A", "frame": "+2", "from": 1, "to": 9,
                                       "bits": 99, "gene": "atp6"}]}
    import unittest.mock as um

    with um.patch.object(pc, "search", return_value=hits):
        t = pc.check({"M1.1": ("x", "ACGT" * 30)}, {"M1": "assigned"}, {"M1": "mtgenome"}, [])
    assert t.at[0, "action"] == "agree"


def test_mitogenome_named_as_single_gene_is_suspect():
    import unittest.mock as um

    def h(p, g):
        return {"pfam": p, "name": g, "frame": "+1", "from": 1, "to": 9, "bits": 99, "gene": g}

    hits = {"M1.1": [h("PF00115", "coi"), h("PF00119", "atp6"), h("PF00510", "cox3"), h("PF00033", "cob")],
            "M2.1": [h("PF00115", "coi"), h("PF00510", "cox3")]}
    with um.patch.object(pc, "search", return_value=hits):
        t = pc.check({"M1.1": ("x", "ACGT" * 30), "M2.1": ("x", "ACGT" * 30)},
                     {"M1": "assigned", "M2": "assigned"}, {"M1": "coi", "M2": "coi"}, [])
    r = t.set_index("accession")["action"]
    assert r["M1.1"] == "mito_genome_suspect"
    assert r["M2.1"] == "conflict"  # two genes: annotation conflict only


def test_genetic_code_from_record():
    from g2t.protein_check import genetic_code

    org = "SOURCE\n  ORGANISM  {}\n            Eukaryota; Metazoa; {}.\nREFERENCE   1\n"
    assert genetic_code('FEATURES\n     CDS   1..9\n                     /transl_table=9\n') == 9
    assert genetic_code('     source    1..9\n                     /organelle="plastid:chloroplast"\n') == 11
    vert = org.format("Homo sapiens", "Chordata; Vertebrata; Mammalia")
    assert genetic_code(vert) == 1  # nuclear vertebrate gene (H3, EF1A): table 2 would make AGA/AGG stops
    assert genetic_code('     source    1..9\n                     /organelle="mitochondrion"\n' + vert) == 2
    titled = "TITLE     mitochondrial and nuclear genes\n" + vert  # reference title, not the organelle
    assert genetic_code(titled) == 1
    assert genetic_code(org.format("Zea mays", "Eukaryota; Viridiplantae; Streptophyta")) == 1
    assert genetic_code(org.format("Hesione sp.", "Annelida; Polychaeta")) == 5

"""g2t-attrib: output layout, BLAST top-N verdicts, p-distance."""

import pandas as pd
import pytest

from g2t import attrib

LIN = {
    "Ophelia": ["Metazoa", "Annelida", "Polychaeta", "Opheliidae", "Ophelia"],
    "Armandia": ["Metazoa", "Annelida", "Polychaeta", "Opheliidae", "Armandia"],
    "Capitella": ["Metazoa", "Annelida", "Polychaeta", "Capitellidae", "Capitella"],
    "Homo": ["Metazoa", "Chordata", "Mammalia", "Hominidae", "Homo"],
}


def hits(rows):
    return pd.DataFrame(
        [
            dict(sseqid=f"S{i}", stitle=f"gb|S{i}.1| {g} sp. x", pident=p, qcovs=100.0, bitscore=b)
            for i, (g, p, b) in enumerate(rows)
        ]
    )


def summ(rows, gene="coi"):
    s = attrib.blast_summary(hits(rows), "SELF", "Ophelia", "Opheliidae", 10, lambda g: LIN[g])
    return s, attrib.verdict_top(s, gene, "Opheliidae"), attrib.verdict_lca(s, gene, "Opheliidae")


def test_blast_ok_same_genus():
    s, m3, m4 = summ([("Ophelia", 99, 900), ("Ophelia", 98, 800), ("Armandia", 90, 500)])
    assert (m3, m4) == ("ok", "ok")
    assert s["share_own"] == pytest.approx(2 / 3)


def test_blast_other_family_and_phylum():
    assert summ([("Capitella", 95, 900), ("Capitella", 94, 800)])[1:] == ("family", "family")
    assert summ([("Homo", 95, 900), ("Homo", 94, 800)])[1:] == ("phylum", "phylum")


def test_blast_low_identity_is_no_ref_not_contamination():
    assert summ([("Homo", 70, 100)])[1:] == ("no_ref", "no_ref")
    assert summ([("Homo", 82, 100)], gene="16s")[1] == "phylum"  # above the 16S gate (80)


def test_blast_skips_own_record():
    h = hits([("Homo", 100, 999), ("Ophelia", 99, 800)])
    h.loc[0, "stitle"] = "gb|SELF.1| Homo sapiens"
    s = attrib.blast_summary(h, "SELF", "Ophelia", "Opheliidae", 10, lambda g: LIN[g])
    assert s["top1_genus"] == "Ophelia" and s["n"] == 1


def test_genus_of_title_skips_prefixes():
    assert attrib.genus_of_title("gb|X.1| UNVERIFIED: Ophelia sp.") == "Ophelia"
    assert attrib.genus_of_title("gb|X.1| Ophelia limacina COI") == "Ophelia"


def test_pdist_nearest_other_genus():
    aln = {"q": "ACGT" * 40, "a": "ACGT" * 40, "b": "ACGA" * 40, "c": "ACGT" * 39 + "ACGA"}
    genus = {"q": "G1", "a": "G2", "b": "G1", "c": "G1"}
    t = attrib.pdist_table(aln, genus, {"q"}).iloc[0]
    assert t.P_nn == 0.0 and t.P_nn_genus == "G2"
    assert t.P_same_min == pytest.approx(1 / 160)
    assert attrib.verdict_pdist({**t.to_dict(), "genus": "G1"}) == "genus"


def test_pdist_no_overlap_is_na():
    aln = {"q": "ACGT" * 10 + "-" * 200, "a": "-" * 40 + "ACGT" * 50}
    t = attrib.pdist_table(aln, {"q": "G1", "a": "G2"}, {"q"}).iloc[0]
    assert attrib.verdict_pdist({**t.to_dict(), "genus": "G1"}) == "na"


def _queries(out):
    d = out / "input"
    d.mkdir(parents=True)
    pd.DataFrame(
        [
            dict(
                qid="coi|A1.1",
                gene="coi",
                acc="A1.1",
                organism="Ophelia sp.",
                genus="Ophelia",
                len=100,
                source="marker",
            ),
            dict(
                qid="coi|A2.1",
                gene="coi",
                acc="A2.1",
                organism="Ophelia sp.",
                genus="Ophelia",
                len=100,
                source="marker",
            ),
        ]
    ).to_csv(d / "queries.csv", index=False)


def test_layout_check_catches_missing_and_incomplete(tmp_path):
    _queries(tmp_path)
    assert any("missing" in p for p in attrib.check_layout(tmp_path))  # no method run yet
    attrib.write_method(tmp_path, "blasttop", {"coi|A1.1": "ok", "coi|A2.1": "genus"}, pd.DataFrame({"x": [1]}))
    probs = attrib.check_layout(tmp_path)
    assert not any("M3_blast_topn" in p for p in probs)
    f = tmp_path / "M3_blast_topn" / "flags.csv"
    pd.read_csv(f).iloc[:1].to_csv(f, index=False)  # drop a query: the check must report it
    assert any("lacks 1 queries" in p for p in attrib.check_layout(tmp_path))


def test_write_method_covers_every_query_even_unflagged(tmp_path):
    _queries(tmp_path)
    attrib.write_method(tmp_path, "kmer", {"coi|A1.1": "near_other_genus"}, pd.DataFrame())
    f = pd.read_csv(tmp_path / "M1_kmer" / "flags.csv", keep_default_na=False)
    assert list(f.qid) == ["coi|A1.1", "coi|A2.1"] and list(f.verdict) == ["near_other_genus", ""]
    assert (tmp_path / "M1_kmer" / "README.md").exists()

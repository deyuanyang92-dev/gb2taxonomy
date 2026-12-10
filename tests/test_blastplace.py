"""g2t-screen --place: tree placement of BLAST-disputed records (g2t.blastplace) and its verdict effect."""
from pathlib import Path

import pandas as pd
import pytest

from g2t import blastplace as bp
from g2t.blastcheck import hit_lineage, table_lineages
from g2t.verdict import combine

OPH = {"phylum": "Annelida", "class": "Polychaeta", "family": "Opheliidae", "genus": "Polyophthalmus"}
PILOT = Path("/mnt/p/gb2taxonomy-data/recall/blastplace/trees")


def test_parse_and_format_lineage_round_trip():
    s = "phylum:Annelida;family:Opheliidae;genus:Polyophthalmus"
    assert bp.parse_lineage(s) == {"phylum": "Annelida", "family": "Opheliidae", "genus": "Polyophthalmus"}
    assert bp.parse_lineage(bp.format_lineage(bp.parse_lineage(s))) == bp.parse_lineage(s)
    assert bp.parse_lineage("") == {} and bp.parse_lineage("junk;family:") == {}


def test_lca_conflict_and_candidate():
    # the original case: a Polyophthalmus COI whose BLAST LCA is Mollusca
    assert bp.lca_conflict("phylum", "Mollusca", OPH)
    assert not bp.lca_conflict("phylum", "Annelida", OPH)
    assert not bp.lca_conflict("", "mixed", OPH) and not bp.lca_conflict("order", "X", OPH)  # no declared order
    # genus / species LCA: only when its own family is not the declared one (the tree tests family membership)
    fams = {"Notomastus": {"family": "Capitellidae"}, "Armandia": {"family": "Opheliidae"}}.get
    assert bp.lca_conflict("genus", "Notomastus", OPH, lambda n: fams(n) or {})
    assert not bp.lca_conflict("genus", "Armandia", OPH, lambda n: fams(n) or {})
    assert not bp.lca_conflict("genus", "Notomastus", OPH)  # family unknown: not tested
    lin = bp.format_lineage(OPH)
    assert bp.is_candidate({"conflict_rank": "family"})
    # regression (Opheliidae e2e, 2026-12-02): LC919452-5 Thoracophelia arctica, 100% to T. minuta, came back
    # 'declared' at family level and would have withdrawn a species-level misidentification
    assert not bp.is_candidate({"conflict_rank": "species"}) and not bp.is_candidate({"conflict_rank": "genus"})
    assert not bp.is_candidate({"blast_lca_rank": "species", "blast_lca_taxon": "Thoracophelia minuta",
                                "declared_lineage": "family:Opheliidae;genus:Thoracophelia"},
                               lambda n: {"family": "Opheliidae"})
    assert bp.is_candidate({"gate": "actionable", "blast_lca_taxon": "mixed"})
    assert bp.is_candidate({"blast_lca_rank": "phylum", "blast_lca_taxon": "Mollusca", "declared_lineage": lin})
    assert not bp.is_candidate({"blast_lca_rank": "family", "blast_lca_taxon": "Opheliidae", "declared_lineage": lin})
    assert not bp.is_candidate({"blast_lca_rank": "phylum", "blast_lca_taxon": "Mollusca"})  # no declared lineage
    # regression (Opheliidae e2e, 2026-12-02): 18S AB106266 had only 7-32% coverage hits (gate no_hit) whose LCA
    # was a seagrass; 93 such records were sent to placement and came back 'unresolved' -> CHECK noise
    assert not bp.is_candidate({"gate": "no_hit", "blast_lca_rank": "species", "blast_lca_taxon": "Zostera marina",
                                "declared_lineage": lin})


def test_record_without_a_tree_is_not_tested_rather_than_unresolved():
    c = bp.Case(accession="A.1", gene="18s", declared=OPH, h0="Opheliidae", note="no foreign BLAST hit")
    row = bp.place_case(c, Path("unused"), None, None, bp.DEFAULT_MODEL, 1)
    assert row["placement_hypothesis"] == "" and row["placement_note"] == "no foreign BLAST hit"


def test_group_label_phylum_when_foreign_family_otherwise():
    assert bp.group_label({"phylum": "Mollusca", "family": "Ficidae"}, OPH) == "Mollusca"
    assert bp.group_label({"phylum": "Annelida", "family": "Scalibregmatidae"}, OPH) == "Scalibregmatidae"
    assert bp.group_label({"phylum": "Annelida", "family": "Opheliidae"}, OPH) == ""
    assert bp.group_label({"phylum": "Annelida", "order": "Sabellida"}, OPH) == "Sabellida"
    assert bp.group_label({}, OPH) == ""


def test_stage1_only_confirms_a_foreign_group():
    assert bp.stage1_decide(["Mollusca"], 0.95, "Opheliidae") == "foreign:Mollusca"
    assert bp.stage1_decide(["Mollusca"], 0.80, "Opheliidae") == ""  # weak support: go to IQ-TREE
    assert bp.stage1_decide(["Opheliidae"], 1.0, "Opheliidae") == ""  # FastTree never overturns BLAST
    assert bp.stage1_decide(["Mollusca", "Opheliidae"], 1.0, "Opheliidae") == ""


def test_sister_reads_the_query_clade():
    nwk = "((Q:0.1,(A1:0.1,A2:0.1)1.0:0.1)0.97:0.1,(B1:0.1,B2:0.1)1.0:0.1,C1:0.2);"
    grp = {"A1": "Mollusca", "A2": "Mollusca", "B1": "Opheliidae", "B2": "Opheliidae", "C1": "Capitellidae"}
    cover = dict.fromkeys(grp, 1.0)
    sis, sup = bp.sister(nwk, "Q", grp, cover)
    assert sis == ["Mollusca"] and sup == pytest.approx(0.97)
    assert bp.sister(nwk, "missing", grp, cover) == ([], 0.0)


AU_REPORT = """USER TREES
----------

Tree      logL    deltaL  bp-RELL    p-KH     p-SH       c-ELW       p-AU
-------------------------------------------------------------------------
  1 -41205.28353  34.807   0.152 +  0.158 +   0.32 +     0.152 +    0.144 +
  2 -41473.37601   302.9       0 -      0 -      0 -  6.81e-72 - 2.26e-103 -
"""


def test_parse_au_reads_the_last_column():
    assert bp.parse_au(AU_REPORT) == pytest.approx([0.144, 2.26e-103])
    assert bp.parse_au("no table") == []


def test_au_decide():
    assert bp.au_decide({"Opheliidae": 0.144, "Mollusca": 2.26e-103}, "Opheliidae") == "declared"
    assert bp.au_decide({"Opheliidae": 0.001, "Capitellidae": 0.9}, "Opheliidae") == "foreign:Capitellidae"
    assert bp.au_decide({"Opheliidae": 0.3, "Capitellidae": 0.2}, "Opheliidae") == "unresolved"
    assert bp.au_decide({"Opheliidae": 0.01, "A": 0.2, "B": 0.3}, "Opheliidae") == "unresolved"
    assert bp.au_decide({"Mollusca": 0.5}, "Opheliidae") == "unresolved"


class _Tax:
    def __init__(self, known):
        self.known = known

    def lineage(self, tid):
        return dict(self.known.get(tid, {}))

    def by_name(self, name):
        return {"phylum": "Annelida", "class": "Polychaeta", "family": name} if name else {}


def test_old_taxonomy_falls_back_to_the_table_lineage():
    tax = _Tax({1: {"phylum": "Mollusca", "family": "Ficidae"}})
    a = pd.DataFrame({"ACCESSION": ["PX620130.1"], "Family": ["Scalibregmatidae"], "Genus": ["Hyboscolex"]})
    fb = table_lineages(a, tax)
    assert fb["PX620130"]["family"] == "Scalibregmatidae" and fb["PX620130"]["phylum"] == "Annelida"
    assert hit_lineage(tax, "1", "X.1", fb)["family"] == "Ficidae"  # a known taxid wins
    assert hit_lineage(tax, "999999", "gb|PX620130.1|", fb)["genus"] == "Hyboscolex"  # taxid newer than ete3
    assert hit_lineage(tax, "999999", "Z.1", fb) == {}


def _bl(**kw):
    base = dict(accession="A.1", gene="coi", organism="Polyophthalmus sp.", gate="actionable")
    return pd.DataFrame([{**base, **kw}])


def _hits(rows):
    return pd.DataFrame(rows, columns=["qseqid", "sseqid", "qcovs", "bitscore", "staxids", "sstart", "send"])


def test_assemble_adds_a_third_group_when_the_query_hits_only_one():
    """H0 + one foreign group cannot be told apart in an unrooted tree (18S vs Streptophyta, 2026-12-02)."""
    from types import SimpleNamespace

    study = {f"O{i}.1": ("ACGT" * 50, SimpleNamespace(genus=f"G{i}")) for i in range(3)}
    family_of = {f"O{i}": "Opheliidae" for i in range(3)}
    lin = {"1": {"phylum": "Streptophyta", "family": "Nyctaginaceae"}, "2": {"phylum": "Mollusca"},
           "3": {"phylum": "Annelida", "family": "Capitellidae"}}
    own = _hits([("Q.1", "P1.1", 90, 500, "1", 1, 200), ("Q.1", "P2.1", 30, 900, "2", 1, 200)])  # P2 too short
    ctx = _hits([("X.1", "C1.1", 95, 400, "3", 5, 205), ("X.1", "M1.1", 95, 300, "2", 5, 205)])
    fetch = lambda rg: {a: "ACGT" * 40 for a, _, _ in rg}  # noqa: E731
    args = ("Q.1", "18s", "ACGT" * 50, OPH, study, family_of)
    c = bp.assemble(*args, own, lambda t, s: lin.get(t, {}), fetch, set())
    assert sorted(set(c.group_of.values())) == ["Opheliidae", "Streptophyta", "query"]
    assert "only one foreign group" in c.note
    c = bp.assemble(*args, own, lambda t, s: lin.get(t, {}), fetch, set(), context=ctx)
    assert sorted(set(c.group_of.values())) == ["Capitellidae", "Opheliidae", "Streptophyta", "query"]
    assert c.note == ""


def test_verdict_placement_declared_withdraws_blast_conflict():
    v = combine(blast=_bl(conflict_rank="phylum", placement_hypothesis="declared"))
    assert v.verdict.tolist() != ["suspect"] and v.verdict.tolist() != ["likely_contaminant"]
    assert "overturned by placement" in v.reasons[0]
    assert v.iloc[0]["flag"] == "OK" and "AU" in v.iloc[0]["why"]


def test_verdict_placement_never_withdraws_a_genus_or_species_conflict():
    v = combine(blast=_bl(conflict_rank="species", placement_hypothesis="declared"))
    assert v.verdict.tolist() == ["suspect"] and "overturned" not in v.reasons[0]


def test_verdict_placement_foreign_confirms_and_unresolved_is_check():
    v = combine(blast=_bl(conflict_rank="family", placement_hypothesis="foreign:Scalibregmatidae"))
    assert v.verdict.tolist() == ["suspect"] and "placement:foreign:Scalibregmatidae" in v.reasons[0]
    v = combine(blast=_bl(conflict_rank="", agrees=False, placement_hypothesis="foreign:Mollusca"))
    assert v.verdict.tolist() == ["suspect"]
    v = combine(blast=_bl(conflict_rank="family", placement_hypothesis="unresolved"))
    assert v.iloc[0]["flag"] == "CHECK" and "unresolved" in v.iloc[0]["why"]
    v = combine(blast=_bl(conflict_rank="genus", weak=True, placement_hypothesis="foreign:Capitellidae"))
    assert "weak" not in v.reasons[0]  # the tree backs a one-reference BLAST conflict


@pytest.mark.skipif(not (PILOT / "LC661359.1" / "au.iqtree").exists(), reason="pilot IQ-TREE output not on this disk")
def test_regression_lc661359_blast_mollusca_but_au_keeps_opheliidae():
    """LC661359 (Armandia sp.): BLAST LCA genus Ficus (Mollusca, 71.6%); AU keeps Opheliidae (p=0.144) and
    rejects Mollusca (p=2.3e-103). cands.trees: H0 Opheliidae, H1 Mollusca, then the unconstrained ML tree."""
    p = bp.parse_au((PILOT / "LC661359.1" / "au.iqtree").read_text())
    assert len(p) == 3
    assert bp.au_decide({"Opheliidae": p[0], "Mollusca": p[1]}, "Opheliidae") == "declared"


def test_parse_only_accepts_list_or_file(tmp_path):
    assert bp.parse_only("PP652280.1, ON716040;MW284800") == {"PP652280", "ON716040", "MW284800"}
    f = tmp_path / "acc.txt"
    f.write_text("# poly\nPP652282\nPP652283.1\n\n")
    assert bp.parse_only(str(f)) == {"PP652282", "PP652283"}


def test_place_all_only_selects_requested_records_not_disputed_ones(monkeypatch, tmp_path):
    """--place-only: an undisputed record is placed, a disputed one outside the list is not."""
    from g2t import phylo

    blast = pd.DataFrame([
        {"accession": "AA000001.1", "gene": "coi", "gate": "ok", "conflict_rank": "", "blast_lca_taxon": "Ophelia",
         "blast_lca_rank": "genus", "declared_lineage": "family=Opheliidae"},
        {"accession": "BB000002.1", "gene": "coi", "gate": "ok", "conflict_rank": "phylum", "blast_lca_taxon": "",
         "blast_lca_rank": "", "declared_lineage": "family=Opheliidae"}])
    assert bp.is_candidate(blast.iloc[1].to_dict()) and not bp.is_candidate(blast.iloc[0].to_dict())
    seen = []
    monkeypatch.setattr(phylo, "_table", lambda d: pd.DataFrame({"ACCESSION": ["AA000001", "BB000002"],
                                                                 "Family": ["Opheliidae"] * 2}))
    monkeypatch.setattr(phylo, "marker_sets", lambda *a, **k: {})
    monkeypatch.setattr(phylo.Tools, "find", classmethod(lambda cls, **k: None))
    monkeypatch.setattr(phylo, "find_tool", lambda *n: None)
    monkeypatch.setattr(bp, "place_case", lambda c, *a, **k: seen.append(c.accession) or {"accession": c.accession})
    tax = type("T", (), {"by_name": staticmethod(lambda n: {}), "lineage": staticmethod(lambda t: {})})()
    out = bp.place_all(blast, [], tmp_path, "db", tmp_path, tax=tax, only={"AA000001"})
    assert seen == ["AA000001.1"] and len(out) == 1
    seen.clear()
    bp.place_all(blast, [], tmp_path, "db", tmp_path, tax=tax)
    assert seen == ["BB000002.1"]

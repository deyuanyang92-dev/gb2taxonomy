"""Title-independent mtgenome rule and the mito multi-match conflict message."""

from g2t._classify.match import MITOGENOME_MIN_LEN
from g2t.classify import MatchConfig, process_row

_GENES = (
    "cytochrome b (cob) gene, complete cds; tRNA-Ser (trnS2(tca)) gene, complete sequence; "
    "NADH dehydrogenase subunit 1 (nad1) gene, complete cds; cytochrome c oxidase subunit I (cox1) gene, complete cds"
)


def _mrow(length, definition, organism="Chaetopterus qiani", taxonomy="Eukaryota; Metazoa; Annelida", **kw):
    r = {
        "LocusID": "OR637230",
        "ACCESSION": "OR637230",
        "Version": "OR637230.1",
        "Length": length,
        "MoleculeType": "DNA",
        "mol_type": "genomic DNA",
        "organelle": "mitochondrion",
        "Topology": "linear",
        "Definition": f"{organism} {definition}",
        "Organism": organism,
        "organism": organism,
        "Taxonomy": taxonomy,
    }
    r.update(kw)
    return r


def test_irregular_title_mitogenome_is_mtgenome():
    res = process_row(_mrow(15903, _GENES), MatchConfig())
    assert res["gene_type"] == "mtgenome"
    assert "title-independent" in res["Assignment_reason"]


def test_threshold_constant():
    assert MITOGENOME_MIN_LEN == 10000


def test_plant_mito_fragment_unchanged():
    row = _mrow(15903, _GENES, "Ginkgo biloba", "Eukaryota; Viridiplantae; Streptophyta")
    assert process_row(row, MatchConfig())["gene_type"] != "mtgenome"


def test_animal_short_gene_list_not_mtgenome():
    assert process_row(_mrow(8000, _GENES), MatchConfig())["gene_type"] != "mtgenome"


def test_conflict_reason_names_title_when_length_ok():
    res = process_row(_mrow(9000, _GENES), MatchConfig())
    assert res["conflict"]
    assert "title lacks 'genome'" in res["Conflict_reason"]
    assert "9000<3000" not in res["Conflict_reason"]
    res = process_row(_mrow(2000, _GENES), MatchConfig())
    assert "length 2000<3000" in res["Conflict_reason"]

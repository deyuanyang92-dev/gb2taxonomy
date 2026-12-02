"""Gene searches (g2t-download --gene) must find every title the classify dictionary types as that gene."""

from g2t.download import MITO_ANY, ORGANELLE
from g2t.ncbi_genes import GENES, clause, dictionary_titles


def test_dictionary_synonyms_are_words_not_phrases():
    # Entrez finds nothing for a quoted phrase missing from its phrase index (QuotedPhraseNotFound):
    # "ATP synthase Fo subunit 6"[Title] gave 0 Hesionidae records, its words 82
    for g in GENES:
        for q in dictionary_titles(g):
            assert '"' not in q, (g, q)
    assert "(atp[Title] AND synthase[Title] AND fo[Title] AND subunit[Title] AND 6[Title])" in clause("ATP6")


def test_generic_synonym_does_not_pull_other_genes():
    # "cytochrome c oxidase" (a COI synonym) unquoted matched COX3 titles (LC787782)
    assert "(cytochrome[Title] AND c[Title] AND oxidase[Title])" not in clause("COI")
    # "ATP synthase subunit a" without the stopword "a" would match ATP8
    assert "(atp[Title] AND synthase[Title] AND subunit[Title])" not in clause("ATP6")


def test_rrna_names_shared_by_compartments_kept_with_filter():
    # "SSU rRNA"/"LSU rRNA" (Opheliidae LC919474-LC919484) were dropped as shared by 12S and 18S
    assert "((ssu[Title] AND rrna[Title]) NOT mitochondrion[filter])" in clause("18S")
    assert "((lsu[Title] AND rrna[Title]) NOT mitochondrion[filter])" in clause("28S")
    assert ("((ssu[Title] AND rrna[Title]) AND (mitochondrion[filter] OR mitochondrion[Title] "
            "OR mitochondrial[Title]))") in clause("12S")


def test_mito_terms_cover_dtol_assemblies():
    # OZ221966 "chromosome: mitochondrial_genome" has no mitochondrion filter
    assert "mitochondrial_genome[Title]" in MITO_ANY
    assert "mitochondrial_genome[Title]" in ORGANELLE


def test_rrna_synonyms_not_dropped_by_composite_18_28s():
    """A-003: "ribosomal rna small subunit" (12S) is a word subset of an 18S+28S composite title, but that is no
    other gene for 12S/16S/18S/28S: the clause stays, compartment-limited."""
    from g2t.ncbi_genes import dictionary_titles

    assert any("ribosomal[Title] AND rna[Title] AND small[Title] AND subunit[Title]" in c.replace("(", "")
               or ("small[Title]" in c and "subunit[Title]" in c and "mitochondrion[filter]" in c)
               for c in dictionary_titles("12S"))
    assert any("large[Title]" in c and "subunit[Title]" in c and "mitochondrion[filter]" in c
               for c in dictionary_titles("16S"))

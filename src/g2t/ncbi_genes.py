"""Gene name -> Entrez query clauses, used by g2t.download (--gene).

Each gene searches both the [Gene] field and common title spellings (many older records
lack a /gene qualifier and name the gene only in DEFINITION).
To add a gene, add an entry to GENES; keys are case-insensitive. Every gene type of the classify
dictionary (data/gene_dict.yaml) needs an entry here; tests/test_gene_dictionary.py checks both lists agree.
"""

import re

GENES = {
    # mitochondrial protein-coding
    "COI": [
        "COI[Gene]",
        "COX1[Gene]",
        "CO1[Gene]",
        '"cytochrome c oxidase subunit I"[Title]',
        '"cytochrome oxidase subunit I"[Title]',
        '"cytochrome c oxidase subunit 1"[Title]',
        '"cytochrome oxidase subunit 1"[Title]',
    ],
    "COII": [
        "COII[Gene]",
        "COX2[Gene]",
        '"cytochrome c oxidase subunit II"[Title]',
        '"cytochrome oxidase subunit 2"[Title]',
    ],
    "COIII": [
        "COIII[Gene]",
        "COX3[Gene]",
        '"cytochrome c oxidase subunit III"[Title]',
        '"cytochrome oxidase subunit 3"[Title]',
    ],
    "CYTB": ["CYTB[Gene]", "COB[Gene]", '"cytochrome b"[Title]'],
    "ND1": ["ND1[Gene]", "NAD1[Gene]", '"NADH dehydrogenase subunit 1"[Title]'],
    "ND2": ["ND2[Gene]", "NAD2[Gene]", '"NADH dehydrogenase subunit 2"[Title]'],
    "ND3": ["ND3[Gene]", "NAD3[Gene]", '"NADH dehydrogenase subunit 3"[Title]'],
    "ND4": ["ND4[Gene]", "NAD4[Gene]", '"NADH dehydrogenase subunit 4"[Title]'],
    "ND4L": ["ND4L[Gene]", "NAD4L[Gene]", '"NADH dehydrogenase subunit 4L"[Title]'],
    "ND5": ["ND5[Gene]", "NAD5[Gene]", '"NADH dehydrogenase subunit 5"[Title]'],
    "ND6": ["ND6[Gene]", "NAD6[Gene]", '"NADH dehydrogenase subunit 6"[Title]'],
    "ATP6": ["ATP6[Gene]", '"ATP synthase F0 subunit 6"[Title]', '"ATP synthase subunit 6"[Title]'],
    "ATP8": ["ATP8[Gene]", '"ATP synthase F0 subunit 8"[Title]', '"ATP synthase subunit 8"[Title]'],
    # mitochondrial rRNA
    "12S": ["12S[Title]", "rrnS[Gene]", '("small subunit ribosomal RNA"[Title] AND mitochondrion[filter])'],
    "16S": ["16S[Title]", "rrnL[Gene]", '("large subunit ribosomal RNA"[Title] AND mitochondrion[filter])'],
    # nuclear
    "18S": [
        "18S[Title]",
        '"18S ribosomal RNA"[Title]',
        '("small subunit ribosomal RNA"[Title] NOT mitochondrion[filter])',
    ],
    "28S": [
        "28S[Title]",
        '"28S ribosomal RNA"[Title]',
        '("large subunit ribosomal RNA"[Title] NOT mitochondrion[filter])',
    ],
    "5.8S": ["5.8S[Title]"],
    "ITS": ["ITS1[Title]", "ITS2[Title]", '"internal transcribed spacer"[Title]'],
    "H3": ["H3[Gene]", '"histone H3"[Title]', '"histone 3"[Title]'],
    "EF1A": [
        "EF1A[Gene]",
        "EF1alpha[Gene]",
        '"elongation factor 1-alpha"[Title]',
        '"elongation factor 1 alpha"[Title]',
    ],
    "RPB2": ["RPB2[Gene]", '"RNA polymerase II"[Title]'],
    # plastid (plant barcodes and phylogenetic markers)
    "RBCL": ["rbcL[Gene]", '"ribulose-1,5-bisphosphate carboxylase/oxygenase large subunit"[Title]', "rbcL[Title]"],
    "MATK": ["matK[Gene]", '"maturase K"[Title]', "matK[Title]"],
    "TRNL-TRNF": ['"trnL-trnF"[Title]', '"trnL-F"[Title]', '"trnL intron"[Title]'],
    "PSBA-TRNH": ['"psbA-trnH"[Title]', '"trnH-psbA"[Title]'],
    "RPL16": ["rpl16[Gene]", '"ribosomal protein L16"[Title]', "rpl16[Title]"],
    "RPS16": ["rps16[Gene]", '"ribosomal protein S16"[Title]', "rps16[Title]"],
    "NDHF": ["ndhF[Gene]", "ndhF[Title]"],
    "RPOC1": ["rpoC1[Gene]", "rpoC1[Title]"],
    "YCF1": ["ycf1[Gene]", "ycf1[Title]"],
    "RPL32-TRNL": ['"rpl32-trnL"[Title]', '"trnL-rpl32"[Title]'],
    "TRNS-TRNG": ['"trnS-trnG"[Title]'],
    "ATPF-ATPH": ['"atpF-atpH"[Title]'],
    "PETB-PETD": ['"petB-petD"[Title]'],
    "PSBE-PETL": ['"psbE-petL"[Title]'],
    "RBCL-ATPB": ['"rbcL-atpB"[Title]', '"atpB-rbcL"[Title]'],
    "TRNK": ['"trnK intron"[Title]', "trnK[Gene]"],
    "RPS4": ["rps4[Gene]", '"ribosomal protein S4"[Title]', "rps4[Title]"],
    "ATPB": ["atpB[Gene]", '"ATP synthase beta subunit"[Title]', "atpB[Title]"],
}
ALIASES = {
    "COX1": "COI",
    "CO1": "COI",
    "COX2": "COII",
    "COX3": "COIII",
    "COB": "CYTB",
    "NAD1": "ND1",
    "NAD2": "ND2",
    "NAD3": "ND3",
    "NAD4": "ND4",
    "NAD4L": "ND4L",
    "NAD5": "ND5",
    "NAD6": "ND6",
    "RRNL": "16S",
    "RRNS": "12S",
    "SSU": "18S",
    "LSU": "28S",
    "EF1": "EF1A",
    "EF1ALPHA": "EF1A",
    "ITS1": "ITS",
    "ITS2": "ITS",
    "HISTONE3": "H3",
    "TRNLF": "TRNL-TRNF",
    "TRNHPSBA": "PSBA-TRNH",
}

# The dry-run report (g2t-download --dry-run) counts these genes only: each gene is one more search,
# so these are the common markers, not all gene types (all of GENES can be downloaded with --gene).
MITO_GENES = ["COI", "COII", "COIII", "CYTB", "ND1", "ND2", "ND4", "ND5", "ATP6", "12S", "16S"]
# every mitochondrial gene of GENES: a mitogenome holds all of them (used by --gene, not only the report list)
MITO_ALL = [
    "COI",
    "COII",
    "COIII",
    "CYTB",
    "ND1",
    "ND2",
    "ND3",
    "ND4",
    "ND4L",
    "ND5",
    "ND6",
    "ATP6",
    "ATP8",
    "12S",
    "16S",
]
NUCLEAR_GENES = ["18S", "28S", "5.8S", "ITS", "H3", "EF1A", "RPB2"]
PLASTID_GENES = ["RBCL", "MATK", "TRNL-TRNF", "PSBA-TRNH"]


def canon(name):
    k = name.strip().upper().replace("-", "").replace(" ", "")
    k = ALIASES.get(k, k).replace("-", "")
    for g in GENES:
        if g.upper().replace("-", "").replace(".", "") == k.replace(".", ""):
            return g
    raise ValueError(f"Unknown gene '{name}'. Known: {', '.join(GENES)} (add it to g2t/ncbi_genes.py)")


# ncbi_genes key -> gene type of the classify dictionary (data/gene_dict.yaml), where the names differ
TYPE_OF = {"COII": "cox2", "COIII": "cox3", "CYTB": "cob", "EF1A": "ef-1", "ITS": "its1-its2"}
_RRNA_PAIR = {"12s": "18s", "18s": "12s", "16s": "28s", "28s": "16s"}
# Entrez ignores stopwords: "its"[Title] would not search for ITS
_STOPWORDS = {"its", "of", "for", "the", "and", "gene", "a", "an", "in", "on", "to", "with"}
_NOT_PHRASE = re.compile(r'[;,"()\[\]]')


def dictionary_titles(gene: str) -> list[str]:
    """[Title] clauses from the classify dictionary's synonyms for this gene.

    g2t types a record from its DEFINITION with these synonyms, so a download by --gene has to find
    every title they match (2026-12-01: KJ736596 "cytochrome oxidase subunit 1-like" is COI to g2t but
    was missed by the COI search). Synonyms shared by two gene types (e.g. "large subunit ribosomal
    RNA": 16S and 28S) and ones containing a shorter synonym are left out."""
    from g2t._classify.genedict import default_gene_dict

    g = canon(gene)
    d = default_gene_dict()
    t = TYPE_OF.get(g, g.lower())
    if t not in d:
        return []
    count: dict[str, int] = {}
    for syns in d.values():
        for s in {x.strip().lower() for x in syns}:
            count[s] = count.get(s, 0) + 1
    own = sorted({s.strip().lower() for s in d[t]} - {""}, key=len)
    kept: list[str] = []
    for s in own:
        # a synonym of two types is no evidence for either; rRNA names shared by the mitochondrial and the
        # nuclear subunit ("ssu rrna": 12S and 18S) are kept, with the compartment filter below
        shared = count[s] - (1 if t in _RRNA_PAIR and s in {x.strip().lower() for x in d.get(_RRNA_PAIR[t], [])} else 0)
        if shared > 1 or _NOT_PHRASE.search(s):
            continue
        if any(re.search(rf"(?<!\w){re.escape(k)}(?!\w)", s) for k in kept):
            continue  # the shorter phrase finds it already
        kept.append(s)
    # a synonym whose words all occur in another type's synonym finds that type too: unquoted, the COI
    # synonym "cytochrome c oxidase" matched "cytochrome c oxidase subunit III" (COX3, LC787782; 2026-12-01)
    pair = _RRNA_PAIR.get(t)
    # the 18S+28S composite types are no "other gene" for an rRNA type: its words are all rRNA words, so
    # it would drop "ribosomal rna small subunit" from 12S (A-003); the compartment filter keeps 12S/18S apart
    skip = (t, pair, "18-28s") if t in _RRNA_PAIR else (t, pair)
    other = [set(x.strip().lower().split()) for k, v in d.items() if k not in skip for x in v]
    kept = [s for s in kept if not any(set(s.split()) - _STOPWORDS <= o for o in other)]
    have = " ".join(GENES[g]).lower()
    out = []
    for s in kept:
        if f'"{s}"[title]' in have or f"{s}[title]" in have or s in _STOPWORDS:
            continue
        # words, not a quoted phrase: Entrez matches a quoted phrase only if it is in its phrase index and
        # otherwise finds nothing, with only a warning (QuotedPhraseNotFound). "ATP synthase Fo subunit 6"
        # [Title] found 0 Hesionidae records, its words 82 (2026-12-01)
        words = [w for w in s.split() if w not in _STOPWORDS]
        if not words:
            continue  # nothing left to search
        q = " AND ".join(f"{w}[Title]" for w in words)
        q = f"({q})" if len(words) > 1 else q
        if t in ("12s", "16s") and ("subunit" in s or "ssu" in s or "lsu" in s):  # 12S or 18S: by compartment
            # a "mitochondrial SSU rRNA" record without the organelle filter is 12S to g2t (title): the title
            # terms count too. 18S keeps only NOT filter, so such a record is downloaded for both; g2t decides
            q = f"({q} AND (mitochondrion[filter] OR mitochondrion[Title] OR mitochondrial[Title]))"
        elif t in ("18s", "28s") and ("subunit" in s or "ssu" in s or "lsu" in s):
            q = f"({q} NOT mitochondrion[filter])"
        out.append(q)
    return out


def clause(gene):
    return "(" + " OR ".join(GENES[canon(gene)] + dictionary_titles(gene)) + ")"

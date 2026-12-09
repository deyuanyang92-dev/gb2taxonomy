# Completeness of downloads and of gene typing (2026-12-01)

Question: can a g2t run miss sequences of the taxon, so that an analysis has to be rerun later?
Test data: every nucleotide record of Opheliidae, Hesionidae, Pisionidae, Sigalionidae and Glyceridae
(`g2t-download <family>` full markers download, 3,839 records), typed by `g2t`.

## 1. The full download plus local typing misses nothing

Every record of the five families was downloaded; local typing (title, then /gene, /product) types all of
them except 63 Hesionidae racemase records and 3 Glyceridae glycerotoxin records (not markers) and 8
records shorter than the length filter (listed in `labeled_genes/filtered_records.csv`).
No record had its gene only in a feature qualifier. **Recommended path:** download the whole taxon and
let g2t type the records.

## 2. `--gene` downloads depend on NCBI's search index

`g2t-download --gene X` asks NCBI for the records of one gene. Its recall was compared with the local
typing of the full download. Records missed, and the fix:

| Cause | Examples | Fix |
|---|---|---|
| ND3, ND4L, ND6, ATP8 searches did not include mitogenomes | Sigalionidae 7, Opheliidae 10, Hesionidae 14, Pisionidae 3, Glyceridae 12 | every mitochondrial gene includes mitogenomes (`MITO_ALL`) |
| quoted phrase not in NCBI's phrase index matches nothing (warning `QuotedPhraseNotFound`, no error) | Hesionidae ATP6 "ATP synthase Fo subunit 6": 0 records quoted, 82 as words | dictionary synonyms searched as words joined by AND |
| title spellings g2t knows but the search did not | COI "cytochrome oxidase subunit 1-like" (KJ736596); ND4/ND5 "NADH dehydrogenase subunits 4" (ON016632-7) | every synonym of the classify dictionary is searched (`ncbi_genes.dictionary_titles`) |
| "SSU rRNA"/"LSU rRNA" dropped as shared by 12S and 18S | Opheliidae LC919474-LC919484 (18S 3, 28S 8) | kept, with the mitochondrion filter deciding 12S vs 18S |
| DToL mitogenome without the mitochondrion filter | OZ221966 "chromosome: mitochondrial_genome" | `mitochondrial_genome[Title]` added to the mitochondrial terms |
| `--since` updates kept only records with a new modification date | late-indexed records | the accession list is always the full current list |

Live gains after the fix (old to new): Hesionidae ATP6 23 to 105; Opheliidae 18S 98 to 101, 28S 74 to 82,
COI 305 to 306; Sigalionidae ND4L 1 to 8; Opheliidae ND3 3 to 12.
A synonym whose words all occur in another gene's synonym is not searched: "cytochrome c oxidase" as words
also found COX3 records (LC787782).

What the search still cannot see is listed by the audit: `suspect_gene_unnamed` lists the taxon's records
that no gene search finds (e.g. KJ736596 before the fix); `audit.tsv` lists every suspect, `-a` downloads
them.

## 3. Protein check of untyped records

Records whose title names no gene stay unmatched. Step 2b (`g2t-verify`) now also translates the
unmatched and filtered records in six frames (genetic code: the CDS /transl_table, else 11 for plastids, 2 for vertebrates, 5 otherwise; stops as X) and searches
them with 24 Pfam models (`data/marker_pfam.hmm.gz`, from Pfam-A, CC0) at each model's gathering
threshold. Results: `verified_rrna/unlabeled_check.csv`.

Benchmark on all 3,839 records (typed by title, so the truth is known):

| g2t type | records | found by the protein check |
|---|---|---|
| coi | 1,667 | 1,667 |
| atp6 | 82 | 82 |
| cob | 58 | 58 |
| cox3 | 9 | 9 |
| nd4 | 68 | 0 gene-specific; all 68 candidates nd2/nd4/nd5 (Proton_antipo) |
| nd5 | 71 | 0 gene-specific; all 71 candidates nd2/nd4/nd5 |
| non-protein records (rRNA, ITS, ...) | 1,700+ | 0 false gene-specific hits |

Mitogenomes hit 6-10 gene-specific models each. The 63 Hesionidae racemase records have no hit (no model).
Rules: an unmatched record with a gene-specific hit is typed (verdict `new`); filtered records and
shared-model hits (Proton_antipo, Histone, GTP_EFTU) are only listed as candidates.

Limits (open): mid-gene ND4/ND5 fragments are not told apart; ND2 and ND6 are divergent and rarely hit;
H3 and EF1A are candidates only (the models cover every histone and translation factor).

## 4. Independent review (Cursor, 2026-12-01) and decisions

| Finding | Checked | Decision |
|---|---|---|
| 12S/16S "SSU/LSU rRNA" needed `mitochondrion[filter]`; a "mitochondrial SSU rRNA" title without the filter was missed | confirmed | fixed: title terms mitochondrion/mitochondrial count too |
| one genetic code (5) for every record; wrong for plastid rbcL/matK and vertebrates | confirmed | fixed: `protein_check.genetic_code` per record |
| "ATP synthase subunit a" is not searched (its words occur in ATP8 synonyms) | live search, Annelida: titles with ATP synthase subunit and no 6/8 are 134 nuclear alpha/beta/vacuolar or cDNA records, none ATP6 | kept; such a record is listed by the audit (`suspect_gene_unnamed`) |
| synonyms with punctuation (rbcL "ribulose 1,5-bisphosphate ...") are not searched | confirmed | kept (open): rbcL titles name rbcL; the audit lists the rest |
| a title naming ITS only as "ITS" cannot be searched (Entrez stopword) | confirmed | open: NCBI limit; the audit lists such records |
| words joined by AND, and the mitogenome fallback, also find records of other genes | confirmed | kept: extra records cost download time only; g2t types every record locally |
| a record hitting two gene-specific models gets both types | by design | kept: fragments spanning two genes (e.g. COI-tRNA-COX2) are common |

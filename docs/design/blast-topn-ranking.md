# BLAST top-N hit ranking for attribution checks (blast_top_hit)

Date: 2026-12-03. Status: evaluation record, no code changed.

## What was compared

The `blast_top_hit` check (`src/g2t/attrib.py`, `blast_summary` and `verdict_top`; output directory `M3_blast_topn/` of the Ophelia/Polyophthalmus evaluation) takes the top-10 online BLAST hits of a query, drops the query's own record, applies an identity gate to the best hit (COI 85, 16S 80; below the gate the verdict is `no_ref`, never contamination), and compares the best hit's lineage with the declared family and genus. Verdicts: ok, genus, family, phylum, no_ref.

The current implementation sorts hits by bitscore. Five ways of choosing the top-10 were recomputed offline from the cached BLAST tables (159 queries, COI and 16S, Opheliidae):

| Variant | ok | family | genus | phylum | no_ref | Differs from current |
|---|---|---|---|---|---|---|
| Current: sort by bitscore, gate on best hit | 149 | 2 | 1 | 1 | 6 | - |
| Sort by pident only | 143 | 1 | 1 | 9 | 5 | 9 |
| Sort by pident, hits with qcov >= 80 first | 149 | 2 | 1 | 1 | 6 | 0 |
| Filter every hit by the identity gate, then sort by bitscore | 149 | 3 | 1 | 1 | 5 | 1 |
| Filter by identity gate and qcov >= 80, then sort by bitscore | 149 | 2 | 1 | 1 | 6 | 0 |
| Sort by bitscore x pident / 100 | 149 | 2 | 1 | 1 | 6 | 0 |
| Sort by pident x qcov | 149 | 2 | 1 | 1 | 6 | 0 |

## Findings (measured on this data set)

1. Sorting by pident alone is wrong. Eight sequences that are ok under bitscore became false "phylum" calls, and one no_ref became ok. In every case the new best hit aligned only 7-31% of the query with high identity (for example a 100% identical hit covering 8% of the query, from an arthropod). pident is computed over the aligned region only, so a short perfect hit can reach 100%.
2. Adding qcov >= 80, or multiplying bitscore by pident, or using pident x qcov, gave the same verdicts as bitscore for all 159 queries. They add no information here.
3. Filtering every hit by the identity gate before ranking made one record worse. The full-length Ophelia hit of coi|OZ260669.1 (pident 84.886, qcov 100) fell just below the COI gate of 85 and was removed. A Cirratulidae hit with pident 85.44 but qcov 41 became the best hit, and the verdict changed from no_ref to family. Filtering first drops full-length hits that are marginally below the gate and keeps short hits that are marginally above it.
4. Decision: keep bitscore ranking with the identity gate on the best hit. No code change.

Records whose verdict changed under pident-only sorting: 16s|KF511817.1, 16s|HM746718.1, 16s|PZ234008.1, 16s|PZ234007.1, 16s|MZ330766.1, 16s|GU362672.1, 16s|KF511805.1, 16s|OZ260669.1, coi|OZ260669.1.

## Algorithm basis (checked against sources)

| Statement | Status | Source |
|---|---|---|
| Bitscore is the raw alignment score normalised by the scoring-system parameters lambda and K, S' = (lambda S - ln K) / ln 2, so it does not depend on database size | confirmed | NCBI BLAST tutorial, The Statistics of Sequence Similarity Scores (Altschul-1); NCBI BLAST glossary; Karlin and Altschul 1990, PNAS 87:2264, doi:10.1073/pnas.87.6.2264 |
| The raw score of an ungapped local alignment is the sum of pair scores over aligned columns, so a shorter alignment scores lower | confirmed (follows from the definition above) | same tutorial |
| pident is the percentage of identical positions within the alignment, not within the whole query | confirmed | NCBI BLAST+ manual, outfmt 6 field list (NBK279675) |
| Nearly identical short alignments have relatively high E-values because E-value accounts for query length | confirmed | NCBI BLAST FAQ |
| qcovs is the query coverage over all HSPs of one subject; the exact formula | not confirmed (manual gives no formula) | NCBI BLAST+ manual |
| A published recommendation against ranking by percent identity | not confirmed (not found) | - |

## Limits

- One data set: Opheliidae, COI and 16S, 159 queries. Other taxa were not tested.
- The qcov threshold of 80 was not varied.
- A theoretical weakness of bitscore remains: a long alignment with about 70% identity can outscore a short perfect one. It did not occur in these data. The identity gate on the best hit is the safeguard against it.
- Six queries are no_ref under every variant; ranking cannot help them.
- coi|OZ260669.1 sits 0.114 below the COI gate, so its verdict depends on the gate value. Gate sensitivity was not tested.

## Reproduction

The comparison was run with throw-away scripts outside the repository (scratchpad `sortcmp.py`, `sortcmp2.py`) on `shared/blast_online/` of the evaluation output. It is not yet a `g2t attrib` option; a `--sort` option with a test would make it reproducible from the software.

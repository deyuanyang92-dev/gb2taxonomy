Chinese version: [USAGE.md](USAGE.md).

# g2t User Guide

## About

g2t (GenBank to Taxonomy) is a bioinformatics tool that arranges the molecular data of each specimen into a matrix for phylogenetic analysis.

In taxonomy and phylogenetics, several gene markers (e.g. COI, 16S, 18S) are often sequenced from the same specimen. g2t extracts this information from GenBank files, identifies the gene type of each record, links the sequences of one specimen through its voucher number, and produces a species × gene matrix.

## Modules

g2t has six modules along two lines of work. Line 1 builds and checks the specimen × gene matrix; line 2 reports how mitogenomes were sequenced, assembled and published. `g2t --help` lists the commands in the same six groups.

```text
Line 1  download → extract (1) → classify (2) → [verify (2b)] → voucher (3) → reconcile (3b) → organize (4) → [screen (5)] → attrib* → curate (6)
Line 2  download --mitogenome --header-only → mitostats → cite / sra / litmethods / genome → methods
```

`g2t` (= `g2t run`) runs steps 1, 2, 2b, 3, 3b, 4 and 5 by default; `--no-verify` skips 2b, `--no-screen` skips 5. `attrib` (* experimental) and `curate` (step 6) are run by hand.

| Module | Command | What it does |
|---|---|---|
| A. Get the data | `g2t-download` | download GenBank records of a taxon name or taxid from NCBI, incrementally; `--header-only` keeps record headers only |
| B. Specimen × gene matrix | `g2t` / `g2t run` | steps 1–5 in one go |
| | `g2t-extract` | step 1: metadata table from GenBank files |
| | `g2t-classify` | step 2: gene type of each record (`gene_dict.yaml`) |
| | `g2t-voucher` | step 3: specimen voucher of each record |
| | `g2t-reconcile` | step 3b: merge spelling variants of one specimen's voucher |
| | `g2t-organize` | step 4: specimen × gene matrix and one FASTA per gene |
| C. Annotation check | `g2t-verify` | step 2b: which rRNA the sequence really is (12S, 16S, 18S, 5.8S, 28S, ITS1/ITS2), from profile HMMs; catches mislabelled records |
| D. Attribution and decontamination | `g2t-screen` | step 5: per marker, possible contamination or misidentification; optional `--tree`, `--blast-db`, `--place`, `--place-only`; flags, never deletes |
| | `g2t-attrib` (experimental) | six genus / family attribution checks (M1 k-mer, M2 gene tree, M3 BLAST top hit, M4 BLAST weighted LCA, M5 MAFFT p-distance, M6 tree placement + AU test), one sub-directory each, then one table over all methods; the interface may still change |
| E. Manual correction | `g2t-curate` | step 6: correct the matrix from your own table, with a change log |
| F. Mitogenome and literature reports | `g2t-mitostats` | sequencing technology, assembly programs and publications: tables, figures, interactive HTML report |
| | `g2t-cite` | find the papers of records still marked Unpublished (Crossref) |
| | `g2t-sra` | download-free survey of the raw SRA/ENA runs, BioProject and BioSample behind mitogenomes (`-t TAXON` or `mitostats.csv`) |
| | `g2t-litmethods` | platform and assembler from the paper's Methods (Europe PMC full text; suggested values, check by hand) |
| | `g2t-genome` | nuclear genome assembly of the same BioSample and its methods; background only, never used as the mitogenome assembler |
| | `g2t-methods` | merge record, SRA and paper methods into `methods_final.csv`, each value with its source (record > SRA > paper) |

Options of every command: [docs/CLI_REFERENCE.md](docs/CLI_REFERENCE.md).

## Requirements

**Core dependencies** (required):
- Python ≥ 3.10
- pandas ≥ 1.5
- biopython ≥ 1.80
- openpyxl ≥ 3.0: reading and writing Excel files in step 6 (`g2t-curate`)
- pyyaml ≥ 6.0: reads the bundled `gene_dict.yaml`, the only copy of the gene synonyms

**Optional dependencies**:
- ete3: NCBI taxonomy lookup (for Class/Order/Family/Genus). If ete3 is not available (e.g. on Python 3.13), these columns are fetched once from NCBI Taxonomy by TaxonID and cached in `gb_metadata/taxonomy_cache.json`. Without network access the columns stay empty and a warning is printed.
- pytest: development tests

## Installation

Python ≥ 3.10. One command in the gb2taxonomy folder; pip installs the dependencies:

```bash
cd gb2taxonomy
pip install -e ".[report]"      # [report] adds matplotlib + plotly for g2t mitostats; plain: pip install -e .
g2t                             # lists every command and a quick start
```

For a separate environment, first run `conda create -n g2t python=3.12 -y && conda activate g2t`.

Every function is reached through `g2t`: `g2t download …`, `g2t run …`, `g2t verify …`, `g2t mitostats …`; `g2t <command> --help` shows its options. The old names (`g2t-download`, `g2t-verify`, …) still work, and `g2t -i … -o …` is still `g2t run -i … -o …`. Options are written with hyphens (`--max-tasks`); the old underscore spelling (`--max_tasks`) is still accepted.

ete3 is not needed: Class/Order/Family/Genus are looked up in NCBI Taxonomy by TaxonID and cached in `gb_metadata/taxonomy_cache.json`.

`pip show g2t | grep Editable` shows which folder `g2t` runs from.

### Updating

`pip install -e` is an editable install: `g2t` runs the code in that folder, so updating means fetching the new code and reinstalling once:

```bash
cd gb2taxonomy                  # the folder shown by: pip show g2t | grep Editable
git pull                        # fetch the new version from GitHub; git refuses if you have uncommitted edits (git stash first)
pip install -e ".[report]"      # re-registers the commands and dependencies
g2t --version                   # check the version
```

After `git pull` alone, existing commands already run the new code; new commands (a new `g2t-xxx`), new dependencies and the version number need `pip install -e` again. When unsure, rerun it; rerunning is harmless.

If g2t is in a conda environment, run `conda activate g2t` first.

## Quick start

```bash
# 0. See which records NCBI has for the taxon, then download the marker-gene records
g2t-download -t Priapulidae -o gb --dry-run
g2t-download -t Priapulidae -o gb                      # -> gb/markers/batch_0001.gb ...

# 1–4. Run the full pipeline (--stream is recommended for large files)
g2t -i gb/markers -o out --stream
# final matrix: out/organized_genes/organized_species_voucher.csv

# Use --resume to skip steps that are already done
g2t -i /path/to/files -o /path/to/output --resume
```

A small dataset to try offline is in [`examples/haplotaxidae`](examples/haplotaxidae): 347 GenBank records of Haplotaxidae (Annelida: Clitellata), about 4 s:

```bash
g2t -i examples/haplotaxidae/haplotaxidae.gb -o example_out
```

---

## Workflow

Diagrams (in Chinese): the parts of a GenBank record, the pipeline flowchart and three decision diagrams — [docs/genbank-and-workflow.md](docs/genbank-and-workflow.md).

### Step 0: download

Downloads GenBank records of a taxon from NCBI. By default only "marker" records are downloaded: WGS contigs, mRNA, TSA (transcriptome shotgun assembly) contigs and RefSeq predicted models are excluded. In large taxa these classes often make up more than 95% of the records and are of no use for a multi-gene table. RefSeq NC_ and other copies that duplicate INSDC records are kept by default (`--no-refseq` leaves them out; `--include-refseq` is still accepted and does nothing); organize puts a copy in the same specimen row as its source record (see `--refseq`).

```bash
g2t-download -t Priapulidae -o gb_out --dry-run                # taxon composition (WGS, mRNA, TSA, …) + records per gene + query
g2t-download -t Priapulidae -o gb_out                          # gb_out/markers/
g2t-download -t Priapulidae -o gb_out --mito                   # mitochondrial records
g2t-download -t Priapulidae -o gb_out --mitogenome             # mitogenomes: every mitochondrial record ≥10 kb, complete or partial, whatever the title (no upper limit; includes "genome assembly, organelle: mitochondrion")
g2t-download -t Priapulidae -o gb_out --gene COI,18S,28S       # selected genes (g2t/ncbi_genes.py)
g2t-download -t Priapulidae -o gb_out --gene COI --minlen 500
g2t-download -t Priapulidae -o gb_out --query 'Russia[Country]'
g2t-download -t Priapulidae -o gb_out --include-tsa            # markers + TSA contigs (excluded by default with NOT "tsa"[Keyword])
g2t-download -t Priapulidae -o gb_out --all                    # everything = NCBI web Send to > File > GenBank (full) (can be very large)
```

**Progress and log file (no longer silent).** `g2t download` and `g2t run` print time-stamped steps on the terminal (stderr): taxon, record count, audit, records already stored and to fetch, batch progress and time left. The same lines go to a log file: `<out>/g2t-download.log` for downloads, `<output>/g2t-run.log` for the pipeline. The log starts with the g2t, Python and Biopython versions, the full command and the working directory, and ends with the elapsed time; a later run is appended after a `=====` line. `--quiet` silences only the terminal, the log is still written; `--dry-run` writes no log. After an interrupt (Ctrl-C) g2t says that re-running the same command resumes.

**The default selection is not every record, and g2t says so.** The default (markers) leaves out WGS/TSA contigs, mRNA, RefSeq models and nuclear records > 100 kb. When the taxon has such records, the run prints `NOTE: not every record. NCBI holds X … keeps Y and leaves out Z … add --all`. For the same records as the NCBI Nucleotide web page (Send to > File > GenBank (full)), add `--all` (e.g. `-t Annelida --all` = `txid6340[Organism:exp]`, about 1.52 million records in 2026-12). Above 100,000 records g2t estimates the run time and reminds you to check free disk space (`df -h`); the download can be resumed.

**Completeness audit (every download).** After a taxon download, g2t counts the records of the taxon that the selection leaves out (WGS, mRNA, TSA, RefSeq, nuclear > 100 kb) and searches for records it should have caught: mitochondrial records ≥ 10 kb missing from `--mito`/`--mitogenome`; records whose title says mitochondrial but which lack NCBI's mitochondrion filter (`--mito`); mitogenomes missing from a mitochondrial `--gene` query (`--gene COI` etc.). Suspected misses are printed as a WARNING and listed with their reason in `<tag>/audit.tsv`; check them and add them with `g2t-download -a <tag>/audit.tsv`. Counts go to `manifest.json` (`audit`). About 6–8 extra NCBI searches; `--no-audit` skips them. The audit cannot see records NCBI files under another taxon (NCBI and WoRMS may place a group differently): download such groups by their NCBI name or taxid.


- Records are downloaded in batches from a list of accessions (no WebEnv, which expires); failed requests are retried. Re-running the same command resumes the download: the accession list is fetched from NCBI again each time; a batch file is reused only if it holds exactly the accessions of that batch (new or withdrawn records are added or removed); batch files left over from a previous run are deleted.
- Each selection is stored in its own subdirectory, named after the options (markers / mito / mitogenome / gene-COI_18S / incl-wgs / all-mito / custom-<hash of the query> for `--query` …, or `--tag NAME`), together with `accessions.tsv` and `manifest.json` (query, date, checksum of the accession list, whether the download is complete). A directory made for another query is not reused (an error is raised; use another `--tag`). `--dry-run` writes no files.
- E-mail and API key: `-e/-k` or the environment variables `NCBI_EMAIL` / `NCBI_API_KEY` (optional; with a key, 10 requests per second).
- The old script `scripts/download_entrez.py` is now a wrapper around `g2t-download`. Its options are compatible, but the default selection (markers instead of all records), the output location (`<out>/<tag>/`) and the batch size (500) have changed; add `--all` for the old default selection.

### Step 1: extract metadata (extract)

Extracts record and specimen metadata from GenBank files (no sequences). Specimen fields are read from the `source` feature only; gene, rRNA and CDS features are not read.

```bash
g2t-extract -i /path/to/gb_files -o /path/to/out --stream
```

**Input**: GenBank flat files with the extension `.gb`, `.gbf`, `.gbk`, `.gbff` or `.genbank` (case-insensitive), or directories that contain them.

**Extracted fields**:
- Sequence: LocusID, ACCESSION, length, Definition
- Specimen: organism, specimen_voucher, isolate, strain, country, collected_by
- Taxonomy: TaxonID, Class, Order, Family, Genus
- Assembly: Assembly Method, Sequencing Technology

**Options**:
- `--stream`: streaming mode, for large files (recommended)
- `--batch`: process several files in parallel

**Output file**: `final.csv`

---

### Step 2: gene type (classify)

Assigns a gene type to each record from its Definition line.

```bash
g2t-classify -i final.csv -o /path/to/out
```

**Supported gene types**:

| Type | Gene markers |
|------|----------|
| Mitochondrial | coi, 16s, 12s, cob, mtgenome, cox3, cox2, nd1, nd2, nd3, nd4, nd4l, nd5, nd6, atp6, atp8 |
| Nuclear | 18-28s, its1-its2, ef-1, 28s, 18s, h3 |
| Plastid (plants) | plastome, rbcl, matk, trnl-trnf, psba-trnh, rpl16, rps16, ndhf, rpoc1, ycf1, rpl32-trnl, trns-trng, atpf-atph, petb-petd, psbe-petl, rbcl-atpb, trnk, rps4, atpb |

A multi-region rRNA record whose Definition names both an ITS and 18S or 28S (e.g. "small subunit ribosomal RNA gene and internal transcribed spacer 1", "internal transcribed spacer 2 and large subunit ribosomal RNA gene") gets every type it covers, e.g. `gene_type` `18s,its1-its2` or `28s,its1-its2`; `Assignment_reason` notes "multi-region rDNA". A complete 18S–28S record stays `18-28s`.

A mitochondrial record matching several genes becomes `mtgenome` only if its title names a genome ("mitochondrion, complete genome", "mitochondrial genome"; a bare "complete sequence" is not enough); a mitochondrial record of at least 10 kb (non-plant) is `mtgenome` whatever its title says (OR637230 listed 15 genes without the word "genome"); a shorter record keeps the genes and is flagged. A circular record becomes the genome of its compartment (plastid → `plastome`, otherwise `mtgenome`). In plants (Viridiplantae, or any plastid record), a second-round match to a gene of another compartment is dropped (plastid 16S is not mitochondrial `16s`, mitochondrial rrn26 is not `28s`); in animals the gene is kept and the record flagged.

**Output file**: `assigned_genes_types_all.csv`

---

### Step 2b: rRNA types from the sequence (default)

Since v0.05, `g2t` checks rRNA, unmatched and conflicted records against their sequence with profile HMMs (pyhmmer) after step 2, and uses the sequence's gene type where it differs from the title / annotation. Example: Hesionidae MG523356–60 are titled "small subunit … mitochondrial" but are 16S; they move from the 12S to the 16S column. The annotation-only result is kept in `labeled_genes/*.annotation.csv`, the per-record result is in `verified_rrna/verify.csv`. `--no-verify` keeps the annotation's types (as in v0.04).

### Step 3: specimen voucher (voucher)

Links the sequences of one specimen through its voucher number.

```bash
g2t-voucher -i assigned_genes_types_all.csv -o /path/to/out
```

**Voucher priority**:
1. specimen_voucher
2. isolate
3. culture_collection
4. clone
5. strain
6. ACCESSION (fallback)

Placeholder values without digits (`n/d`, `s.n.`, `no voucher`, `NA`, `unvouchered`, …) count as empty, so the next field is used.

**Output file**: `updated_species_voucher.csv`

---

### Step 3b: reconcile vouchers (reconcile)

Submitters often write the voucher of one specimen differently for different genes (`COI_ZMMU_MSU_WS399` / `28S_ZMMU_WS399` / `WS399`). Step 3 matches the strings literally and splits such a specimen into several rows. This step merges them based on evidence in the records:

| Evidence | Content |
|---|---|
| Candidates | A shared core identifier, taken from every identifier field (specimen_voucher, isolate, culture_collection, clone, strain), and either the same species or the same genus with an identical identifier (see below). Core: gene names, trailing notes such as "(holotype)" and punctuation are removed; year–number identifiers such as `2014-1234` are kept whole; in lists such as `WS399, WS400` each number counts separately; numbers with ≥5 digits also pair after their prefix is removed (`USNM 123456` ~ `123456`). Groups of the same genus whose identifiers are identical (ignoring case and punctuation, e.g. `SIO:BIC:A6302` = `SIO-BIC A6302`) are candidates even if the organism names differ (*Bathykurila* sp. / *Bathykurila* sp. AH-2023). Other pairs (different species, or a missing species name) are reported but not merged. An identical identifier in different genera is not merged and is flagged in `match_evidence` of both rows ("same voucher as … (different genus, not merged; check)"), with a warning |
| Strong | Identical identifier (ignoring case and punctuation; counts as moderate if both groups contain the same gene), the same publication (excluding Direct Submission), identical full collection date, coordinates ≤0.01° apart |
| Moderate | Same first author, same collector, same detailed locality, coordinates ≤0.5° apart, identical identifier when both groups contain the same gene |
| Conflict (blocks a merge) | Both groups have a `specimen_voucher` and the two share no core (an identical isolate, e.g. a collecting-event code, does not override this); the shared core is followed by different endings (lot or sub-sample numbers: `BIOUG06836-E01` / `-E02`, `SIO:BIC:A9392-1` / `-2`), or by a number on one side only (`CE438` / `CE438_2`; an added letter code such as `WS16799` / `WS16799_Pr21` is not a conflict); different institutions, collectors or sample codes around the shared core (`USNM 123456` / `MCZ 123456`, `Juslen s.n. 2003` / `Muola s.n. 2003`, `Polychaeta1D9_St95` / `Polychaeta1G8_St95`; one side without such words still merges: `WS399` / `COI_ZMMU_MSU_WS399`, `H & W 16149` / `C.B. Hellquist, J.H. Wiersema 16149`), dates differ, countries differ, coordinates >0.5° apart |

Decision: strong evidence → merged (high); ≥2 moderate items → merged (medium); otherwise not merged. If both groups already contain the same gene, only strong evidence that points to one specimen (same collection date or coordinates) can merge them; a shared publication is not enough, because one paper covers many specimens. Such pairs stay apart and are flagged in `match_evidence` ("similar voucher to … (both have the same gene, not merged; check)"). Before two specimens are merged, every pair of their records is checked. A chain A–B–C therefore does not join A and C if they conflict, differ in species (other than the genus rule above), or if they would put the same gene twice in one specimen without such evidence.

A voucher can be a lot or a herbarium sheet: if records under one voucher carry different isolates and the same gene (MCZ 70173: 7 COI), each isolate becomes its own row, and `match_evidence` notes "one voucher, several individuals". The reconciled key uses the most frequent organism name of the merged records.

```bash
g2t-reconcile -i updated_species_voucher.csv -o /path/to/out [--min-confidence high]
```

Output: `reconciled_species_voucher.csv` (new columns species_voucher_g2t / voucher_core / match_basis / match_confidence / match_evidence) and `reconcile_report.csv` (evidence and decision for every candidate pair). The step is on by default in the full pipeline; `g2t --skip-reconcile` turns it off, and `--reconcile-min-confidence high` merges on strong evidence only.

---

### Step 4: build the matrix (organize)

Builds the species × gene matrix: one row per specimen, one column per gene marker.

```bash
g2t-organize -i updated_species_voucher.csv -o output.csv
```

**Output format**:

| species_voucher_new | organism | organism_names | coi | 16s | 18s | ... |
|---------------------|----------|----------------|-----|-----|-----|-----|
| SpeciesA_voucher1 | Species A | | LC123456 | LC123457 | LC123458 | |
| SpeciesB_voucher2 | Species B | Species B; Species B sp. 1 | LC123459 | | LC123460 | |

`organism` is the most frequent name among the specimen's records; the column `organism_names` (after `organism`) lists all distinct names when they differ and is empty otherwise.

Each cell holds the LocusID of that specimen's sequence for that gene; several sequences are separated by semicolons. A record with several gene types (e.g. `18s,its1-its2`) appears in each of these columns.

**Output file**: `organized_species_voucher.csv`

**RefSeq copies (`--refseq {both,original,refseq}`, default `both`)**: the COMMENT of a RefSeq record (accession with `_`, e.g. NC_064058) names the record it copies ("identical to KT726960" or "derived from X"); `g2t-extract` writes the source accession to the column `refseq_source`. Organize puts a RefSeq row whose source is in the table into the specimen row of its source, so the specimen is not counted twice. `both` writes both LocusIDs (original first, then RefSeq); `original` drops the RefSeq copy; `refseq` drops the source record. The column `refseq_copies` lists the pairs (`NC_x=SOURCE`). The old `--mtgenome-prefer-nc yes` is deprecated and means `--refseq refseq`.

**Split by family (or order, genus)**: `g2t ... --split-by Family --drop-empty-gene-columns` also writes one matrix per family to
`organized_genes/by_Family/` (same columns as the full matrix) and `_summary.csv` (specimens, species, specimens with >= 2 genes,
specimens per gene); rows without a family go to `unassigned_Family.csv`.

---

### Step 5: contamination / misidentification screen (default)

After building the matrix, `g2t` runs a fast distance check (k-mers, no external programs) on every marker, genes of mitogenomes included. It flags these sequences:

| Flag | Meaning | Example |
|---|---|---|
| `near_other_genus` | almost identical (≤ 2%) to another genus, farther from its own; fast-evolving markers only | OQ417162 "*Polyophthalmus pictus*" 0.2% from *Armandia* |
| `same_species_far` | two records of one named species > 15% apart; the note gives each record's distance to its own genus (the one far from its genus is the suspect); may also be cryptic species | HM746718 "*Ophelia neglecta*" 16S 24.3% from the *O. neglecta* mitogenome OZ260669 |
| `ncbi_unverified` | NCBI's own doubt: title "UNVERIFIED:" or COMMENT "unable to verify source organism / sequence" | 28 Hesionidae records |
| `remote` | far from every other sequence of the marker | |

Output: `organized_genes/screen.csv` and the matrix column `screen_flags`. `--no-screen` skips this step. To run it on its own:

```bash
g2t-screen -i gb/markers --g2t OUT
```

**Gene trees (`--tree`, optional, more accurate).** The distance check only compares sequences inside the downloaded set. It cannot place a contaminant from a group that is not in the data, for example an "*Ophelia*" sequence that belongs to Scalibregmatidae. It also cannot judge distances above ~20%. `--tree` does the following:

1. Chooses related families from NCBI Taxonomy as background and downloads them (Opheliidae → six Scolecida families).
2. Puts the sequences of each marker on one strand, aligns them (FAMSA), trims gappy columns and builds a tree (FastTree), as OrthoFinder does.
3. Flags sequences that sit in another family or genus with support ≥ 0.9.
4. Checks every flag against distances, to drop placement artefacts, and against the specimen's other markers.

```bash
conda install -c bioconda famsa fasttree      # FAMSA or MAFFT, and FastTree or IQ-TREE
g2t-screen -i gb/markers --g2t OUT --tree
g2t-screen -i gb/markers --g2t OUT --tree --background "Capitellidae,Scalibregmatidae"
g2t-screen -i gb/markers --g2t OUT --tree --iqtree       # IQ-TREE with bootstrap, slower
```

Output is written to `OUT/organized_genes/phylo/`:

| File | Content |
|---|---|
| `phylo_flags.csv` | Records that sit in another family or genus. The `evidence` column gives the cross-marker check: the specimen's other markers sit correctly means this sequence is wrong (contamination or mix-up); they are misplaced too means the specimen may be misidentified. |
| `phylo_taxon_notes.csv` | Questions for the taxonomy: a whole genus placed elsewhere, intermixed genera (synonyms), or the only sequence of a genus. |
| `<gene>.tre` | One tree per marker; tip labels are `family|organism|accession`. |
| `<gene>.acc.tre` | The same tree with accession-only tips (for programs). |

Background records go to `OUT/background/`, and reruns fetch only new records. Opheliidae took about 3 minutes, download included. It flagged exactly PX620130 (in *Hyboscolex*), HM746718 (in *Notomastus*) and OQ417162 (in *Armandia*), the three records found by hand.

A flag is a prompt to check, not a verdict. Evaluation: `docs/evaluation/screen.md`, `docs/evaluation/phylo-screen.md`.

### Vouchers in the matrix

After `organism` and `organism_names` the matrix has three voucher columns:

- `voucher_as_submitted`: every specimen_voucher spelling of the specimen as it appears in GenBank, to show differences between submissions.
- `voucher_standardized`: one voucher per specimen, built from specimen_voucher only (empty for specimens that have only an isolate or other identifier). Gene-name prefixes are removed, the most complete spelling is used, and it is written in the INSDC `/specimen_voucher` format `[institution-code:[collection-code:]]specimen-id`. Examples: `COI_ZMMU_MSU_WS2585; 28S_ZMMU_WS2585; WS2585` → `ZMMU:MSU:WS2585`; `ZMMU:WS30980; ZMMU_WS30980` → `ZMMU:WS30980`.
- `voucher_note`: asks for a manual check when the spellings differ in more than prefix or separators.

### Step 6: curate metadata (curate, optional)

#### Purpose

Sequences are usually deposited in GenBank when a manuscript is submitted. Peer review often changes things afterwards: specimens are re-identified or given a new combination, species are described as new, the title changes, coordinates and dates are corrected. Only the submitter can update a GenBank record. INSDC welcomes "corrections of errors and update of the records by authors" ([INSDC policy](https://www.insdc.org/policy/)); NCBI asks submitters to send the publication data to GenBank once the paper is published ([GenBank overview](https://www.ncbi.nlm.nih.gov/genbank/)), and source information is updated by submitting a table ([Update GenBank records](https://www.ncbi.nlm.nih.gov/genbank/update/)). In practice many records are never updated, so the metadata in a downloaded dataset can be out of date or wrong. Misidentified and incompletely annotated public sequences are documented (Bridge et al. 2003, *New Phytologist* 160: 43–48, [doi:10.1046/j.1469-8137.2003.00861.x](https://doi.org/10.1046/j.1469-8137.2003.00861.x); Meiklejohn et al. 2019, *PLOS ONE* 14: e0217084, [doi:10.1371/journal.pone.0217084](https://doi.org/10.1371/journal.pone.0217084)).

Step 6 lets a taxonomist apply verified information to the specimen × gene matrix without changing GenBank and without losing the original values:

- **A**: the matrix built from GenBank, exactly as submitted (one row per specimen).
- **B**: your own table, in the format you already use. It holds the information you have verified: valid species names, published title and authors, corrected coordinates or dates, and extra fields such as water depth.
- **C**: the new matrix, A corrected with B, for downstream analysis.

Principles:

- **Per specimen**: each row of B corrects one specimen (one row of the matrix). The vouchers and accessions in B are used only to find that row.
- **Conservative**: if a row of B matches no specimen, matches several specimens, or its voucher and accession point to different specimens, it is not applied and the reason is listed.
- **Traceable**: C keeps the original values of A. Every change records the old value, the new value and the basis of the match; changed cells are highlighted in yellow. The change log is also the list of corrections to report to the submitter or to NCBI.
- **GenBank fields and formats**: values are written in GenBank format (`lat_lon` `66.55 N 33.10 E`, `collection_date` `12-Jun-2019`), so C can be compared directly with newly downloaded data. Darwin Core field names and export of an NCBI source-update table are planned.

g2t does not modify GenBank. C is your corrected copy; the records in INSDC remain the submitter's responsibility.

#### Usage

NCBI matrix (**A**) + your own table (**B**) → corrected matrix (**C**).

```bash
g2t-curate -m matrix_A.xlsx -u 我的表_B.xlsx -o 校正后_C.xlsx
g2t-curate -m matrix_A.xlsx -u B.xlsx -o C.xlsx --map "编号=voucher" --map "Lat=latitude"   # force a mapping when detection is wrong
```

(The file and column names in the first two commands are Chinese examples: "my table B", "corrected C", "number"; any language works.)

**B can be any table you already have** (Excel/csv, any column names, in Chinese or English; `--sheet` selects the worksheet). Columns are detected automatically:

| Column in B (examples) | Use |
|---|---|
| voucher, 凭证号, 标本号, catalog number | Find the specimen (any spelling) |
| Any accession column: `COI登录号`, `28S accession`, or a column whose values look like `ON792938.1` | Find the specimen; the accessions in one row must point to the same specimen |
| species, 拉丁名, 生物种拉丁名 (Latin name) | `organism` |
| Latitude + longitude (decimal) | Combined into GenBank `lat_lon` (`66.55 N 33.10 E`) |
| Collection date (`20190612`, `2019-06-12`) | `collection_date` in GenBank format (`12-Jun-2019`) |
| Locality, country, paper title, authors, journal, collector, identifier | `geo_loc_name`, `country`, `Ref1Title`, `Ref1Authors`, `Ref1Journal`, `collected_by`, `identified_by` |
| Any other column (e.g. `水深(m)`, water depth) | Added to C as a new column `user:<column name>` |

Worksheets of C: *Matrix* (changed cells in yellow), *Changes* (old value → new value, basis of the match), *Problems* (no match, several matching specimens, accession and voucher pointing to different specimens; none of these are applied), *Column mapping* (how each column of B is used), *Matrix (GenBank)* (A unchanged). A value equal to the one in A does not count as a change.

A pre-filled template can be used instead:

```bash
g2t-curate -m matrix.csv --template corrections.xlsx      # make a template: one row per specimen, current values filled in, plus a baseline worksheet
# edit the cells to be corrected in corrections.xlsx; empty cell = no change
g2t-curate -m matrix.csv -u corrections.xlsx -o curated.csv
```

- Locating a specimen: `accession` (an accession in any gene column; the version suffix can be omitted) and/or `voucher` (any spelling; e.g. `WS2585` finds `ZMMU_MSU_WS2585`). Add `organism_match` when the same voucher occurs in several species. All other columns are values to set (`organism`, `lat_lon`, `geo_loc_name`, `collection_date`, `Ref1Title`, `curation_source`, etc., or new columns).
- Output: `curated.csv` (with a `curated_fields` column), `curated_curation_log.csv` (every change: old value → new value, basis of the match), `curated_curation_problems.csv` (rows with no match, several matching specimens, or accession and voucher pointing to different specimens; none are applied). The original matrix is not changed.
- With a template, only cells you edited count as changes (compared with the `baseline (do not edit)` worksheet of the template). Cells you did not edit do not overwrite values that GenBank updated later. Cells that you edited and that GenBank has also changed are listed as conflicts and not applied.
- A cell cannot be emptied by curation (empty = no change).

---

## Mitogenome statistics (--header-only, g2t-mitostats, g2t-cite)

To see how the mitogenomes of a clade were sequenced, assembled and published, the sequences are not needed:

```bash
g2t-download -t Annelida -o gb --mitogenome --header-only   # record headers only, ~1/12 of the full size
g2t-cite -i gb/mitogenome-header -o mito/cite.xlsx          # optional: papers of "Unpublished" records (Crossref)
g2t-mitostats -i gb/mitogenome-header -o mito --citations mito/cite.xlsx
# open mito/mitostats_report.html
```

- Output: `mitostats.csv` (one row per record, raw text next to the normalised value), counts by year / assembler / journal, a cumulative area chart and an alluvial figure (PNG/PDF), and a single-file offline interactive report.
- Data-source columns of `mitostats.csv` (from DBLINK / COMMENT, `; `-separated): `biosample`, `bioproject`, `sra_runs` (run accessions SRR/ERR/DRR only) and `sra_other` (SRA experiment SRX/ERX/DRX and study SRP/ERP/DRP accessions; `sra_experiments` / `sra_studies` hold the two separately, `refseq_source` names the original record of an `NC_` copy). `g2t-sra` looks up `sra_runs` first, then `sra_experiments` (SRX), then the BioSample; `bioproject` and SRA study accessions are expanded only with `--expand-projects`, by the record's own taxid and marked `inferred`, because one project or study mixes specimens.
- `raw_data_status` grades the link to raw reads, strongest first: `raw` (run accessions) > `sra_other` (SRA experiment / study) > `biosample_only` (BioSample only; `g2t-sra` can look up that specimen's runs) > `project_only` (an author's BioProject only) > `none`. The RefSeq umbrella project `PRJNA927338`, attached to every `NC_` record, does not count as a project.
- Rules (`src/g2t/data/mito_methods.yaml`): a long-read platform → Long-read (hybrid assemblies included); else an NGS platform → NGS; else Sanger. **Records without an Assembly-Data comment are Unknown, not Sanger.** Year = publication year, else submission year, else record creation year (`year_source`).
- `g2t-cite` tiers: high / medium go to sheet *Curate* of `cite.xlsx` (input for `g2t-curate -u` and `g2t-mitostats --citations`); "check" rows are yellow in sheet *Candidates* and need a look.
- Reruns download only new records and query only new paper groups.
- Worked example with real output (Annelida, 745 records; tutorials are in Chinese): [docs/tutorials/mitogenome-stats.md](docs/tutorials/mitogenome-stats.md); all Metazoa and incremental updates: [docs/tutorials/metazoa.md](docs/tutorials/metazoa.md).

## Checking gene types against the sequence (g2t-verify)

g2t assigns gene types from record titles, so a wrong title gives a wrong column. For example, five Hesionidae 16S records titled "small subunit ribosomal RNA; mitochondrial" end up in 12S. `g2t-verify` scans the sequences themselves with 12S, 16S, 18S, 5.8S and 28S profile HMMs, locates each region and derives ITS1/ITS2 from the 5.8S:

```bash
pip install pyhmmer
g2t-verify -i gb/markers --g2t out -o verify
```

The protein check now covers all records: typed records are checked too (agree / conflict), and a record with hits to ≥4 distinct mitochondrial protein genes (or ≥3 and ≥10 kb) that g2t did not type as mtgenome is listed as `mito_genome_suspect` (a mitogenome titled like a single gene). Hesionidae, 2,249 records: ~6 s.

Protein check of untyped records (default; `--no-protein` switches it off): unmatched and filtered records are translated in six frames (genetic code from the record's CDS /transl_table, else 11 for plastids, 2 for vertebrates, 5 (invertebrate mitochondrial) otherwise; stops as X) and searched with 24 Pfam models (bundled `data/marker_pfam.hmm.gz`) at each model's gathering threshold. An unmatched record hitting a gene-specific model (COX1, COX2, COX3, Cytochrome_B, NADH_dehy, ATP-synt_A, ...) is typed (verdict `new`); filtered records and hits of shared models only (Proton_antipo: ND2/ND4/ND5; Histone; GTP_EFTU) are listed as candidates for a manual check. Output: `unlabeled_check.csv`. On 3,839 records of five families: COI 1,667/1,667, ATP6 82/82, CYTB 58/58, COX3 9/9 found, 0 false hits on non-protein records; ND4/ND5 fragments are candidates only. Details: [docs/evaluation/completeness.md](docs/evaluation/completeness.md).

Dictionary suggestions (`--suggest-dict`): the gene wordings of titles of records with verdict `new` (the sequence proves the gene, the dictionary did not recognise the title) are collected into `dict_suggestions.csv` (all rows: status, reason, n_records, in_dict, collides_with, accessions) and `dict_suggestions.txt` (status `add` only, `gene: phrase 1, phrase 2` per line). Suggestions only; check them, then `g2t-classify --path-dict dict_suggestions.txt`. Status `check` reasons: no gene name in the title, several genes, already in the dictionary, collides with assigned records of another gene, too generic. Verdict `different` is never suggested (the submitter wrote it wrongly; it is not a synonym). With `--no-protein` only rRNA evidence is used. Records g2t filtered (e.g. shorter than 150 bp) are marked `check` with the reason "filtered by g2t, not a dictionary gap": the dictionary did not miss them.

- **Verdicts**: agree; partly (e.g. the title names 28S, but the sequence holds only ITS); different (another rRNA); no_hit (rRNA by title, but no model matches); unverifiable (spacer only, nothing to place it by); new (unmatched by g2t, but an rRNA).
- **Output**: `verify.csv` and `regions/*.fa` (sequences cut by region).
- **Data and evaluation**: [docs/evaluation/rdna-regions.md](docs/evaluation/rdna-regions.md) (in Chinese).

## Sequencing methods behind mitogenomes (g2t-sra, g2t-litmethods, g2t-genome, g2t-methods)

All four read the `mitostats.csv` written by `g2t-mitostats`. Lookups are cached (default `<out>.cache.json`), so a re-run queries only new records; `--limit N` runs a pilot.

```bash
g2t-sra        mito/mitostats.csv -o mito/sra_runs.csv      # or download-free: g2t-sra -t Annelida --expand-projects -o sra_out/
g2t-litmethods mito/mitostats.csv -o mito/litmethods.csv
g2t-genome     mito/mitostats.csv -o mito/genome_assemblies.csv
g2t-methods    mito/mitostats.csv --sra mito/sra_runs.csv --lit mito/litmethods.csv \
               --genome mito/genome_assemblies.csv -o mito/methods_final.csv
```

- `g2t-sra` is a download-free survey of which mitogenomes have raw sequencing data (run, BioProject, BioSample accessions). Input, one of: `-t TAXON` (the mitogenome GenBank headers are read into memory, nothing is written), `-i DIR_OR_CSV`, or the older positional `mitostats.csv` (output still defaults to `sra_runs.csv`).
  - Per record, strongest evidence first: the run accessions on the record > the record's SRX experiment > the runs ENA holds for its BioSample (the specimen). These are `tier=high` and never capped. `link` says where they came from (`record` / `biosample`); `run_link` says which was used (`run` / `experiment` / `biosample`).
  - `--expand-projects`: a record that still has no run gets the runs of its BioProject / SRA study that ENA files under **the record's own taxid**, `tier=inferred` (a project mixes specimens, so check before use). A record with more than `--max-runs-per-record` (default 20) inferred runs gets none, with `note` = `record_too_many_runs`. The RefSeq umbrella project `PRJNA927338` is ignored.
  - `--unmined` (needs `-t`): species with WGS/WGA reads in ENA but no GenBank mitogenome, written to `unmined_species.csv`. If ENA returns more than `--unmined-max` rows (default 500000) the result is flagged incomplete.
  - `--count-only` (needs `-t`) only counts records, nothing is downloaded; `--no-ena` stops after the GenBank-side summary. The summary reports the number of RefSeq `NC_` copies and the distinct records.
  - `-o`: `FILE.csv` writes one table of runs; a directory (or a name not ending in `.csv`) gets `records.csv`, `runs.csv` (+ `unmined_species.csv` with `--unmined`) and the ENA cache. With `-t` / `-i` and no `-o` only the summary is printed.
  - Requests: one POST per 200 accessions, 3 in parallel (`--workers`). When a batch fails on the network (after retries) its records get `note` = `lookup failed: <error>`, the rest are written as usual and the exit code is 1; everything found is cached, so rerunning the same command asks only for what failed. An ENA error page (HTTP 200 that is not a table) counts as a failure, never as "no runs". A BioSample with no runs in ENA is cached as empty (asked again after 30 days); `--refresh` ignores the cache.
  - A run named on the record but unknown to ENA keeps its accession with `ena_missing=yes`. New columns are appended after the old ones: `tier`, `link`, `ena_missing`, `taxid`, `ena_taxid`.

## Genus / family attribution checks (g2t-attrib, experimental)

Each of the six methods writes its own sub-directory (`OUT/M1_kmer/` … `OUT/M6_placement_au/`), so a result is always in a known place. The interface may still change.

```bash
g2t-attrib prepare -o attrib -i gb/markers --g2t out   # input/queries.csv + query_<gene>.fasta
g2t-attrib <kmer|tree|blast|blasttop|blastlca|pdist|place> -o attrib ...   # options: g2t-attrib <subcommand> --help
g2t-attrib compare -o attrib                          # per_sequence_table.csv over all methods run so far
g2t-attrib check -o attrib                            # verify the output layout
```

## Output files

```
output/
├── gb_metadata/                          # Step 1, extract
│   ├── final.csv                         # main output: metadata + assembly data, one row per record
│   ├── metadata.csv                      # source qualifiers, references, taxonomy (part of final.csv)
│   ├── assembly.csv                      # assembly / sequencing comments (part of final.csv)
│   ├── extraction_report.json            # files and records read, failed, invalid; errors
│   ├── record_tracking.csv               # g2t-extract only: one row per parsed record (file, index, accession, status)
│   ├── record_errors.csv                 # g2t-extract only, if any: records that could not be parsed
│   ├── taxonomy_cache.json               # TaxID -> class / order / family / genus (reused by later runs)
│   └── failed_extract/                   # copies of input files that could not be read (only if any)
├── labeled_genes/                        # Step 2, gene types
│   ├── assigned_genes_types_all.csv      # main output: records with a gene type (rounds 1 + 2)
│   ├── assigned_genes_type.csv           # round 1 (title keywords, length windows)
│   ├── assigned_genes_types2.csv         # round 2 (unmatched records re-checked against all compartments)
│   ├── multiple_matched.csv              # records with several gene types (e.g. 18s,its1-its2)
│   ├── conflicted_genes.csv              # title contradicts the gene type (e.g. "18S ...; mitochondrial")
│   ├── unmatched_sequences.csv           # no gene type after round 1
│   ├── unmatched_sequences2.csv          # no gene type after round 2
│   ├── unmatched_report.txt              # unmatched records by category, with examples
│   ├── unmatched_categorized.csv         # unmatched records with their category
│   ├── filtered_records.csv              # removed records and the reason (length, missing length, duplicate LocusID ...)
│   └── record_status.csv                 # one row per input record: assigned / unmatched / filtered + reason
├── updated_species_vouchers/             # Step 3, specimens; Step 3b, reconciliation
│   ├── updated_species_voucher.csv       # Step 3 output: records with their specimen identifier
│   ├── reconciled_species_voucher.csv    # Step 3b output: after voucher reconciliation (match_* columns)
│   ├── reconcile_report.csv              # Step 3b: evidence and decision for every candidate pair
│   ├── shorten_species_voucher.csv       # the identifier columns only, for checking
│   ├── only_haplotype.csv                # records that carry a haplotype name
│   ├── species_voucher_groups.csv        # identifiers shared by 2-8 records, with frequency_group
│   ├── species_voucher_new_group_N.csv   # the same, one file per group size N
│   └── count_species_voucher.txt         # how many identifiers occur 1, 2, 3 ... times
├── organized_genes/                      # Step 4, matrix
│   └── organized_species_voucher.csv     # main output: one row per specimen, one column per gene
├── .g2t_params.json                      # reconcile settings of the last run (--resume re-runs 3b / 4 when they change)
├── .g2t_steps.json                       # step manifest: SHA-256 of each step's output and fingerprints of its inputs (--resume trusts only matching steps)
└── g2t_run.json                          # date, command, versions (g2t, Python, Biopython, pandas, ete3, pyyaml), parameters, input files (path, size, SHA-256), taxonomy source
```

---

## FAQ

### Q: How are sequences without a specimen_voucher handled?

The program tries isolate → culture_collection → clone → strain in turn, and finally uses the ACCESSION as a fallback.

### Q: How do I add a custom gene type?

Edit `src/g2t/data/gene_dict.yaml` (the only copy of the synonyms) and add the new gene type and its synonyms:

```yaml
gene_types:
  new_gene:
    synonyms:
      - synonym 1
      - synonym 2
```

Or use an external dictionary:

```bash
g2t-classify -i input.csv -o output --path-dict custom_dict.txt
```

`--path-dict` accepts `.txt` (one line per gene: `new_gene: synonym 1, synonym 2`), `.csv` (columns `gene,synonyms`, synonyms separated by commas) `.yaml` / `.json` (gene → list of synonyms or a comma-separated string, optionally under a top-level `gene_dict` key; data only, nothing is executed) or `.py` (a variable `gene_dict`; it is run as code, so a warning is shown: prefer yaml/json). The entries are added to the built-in dictionary.

A new gene type must also be listed in `g2t-classify --mtgenes-list` or `--ntgenes-list` (otherwise it is matched only in the second round, without a per-gene length range) and in `g2t-organize --gene-order` (otherwise it gets no column in the matrix). The `g2t` pipeline command does not pass these options, so run Steps 2 and 4 separately.

### Q: How do I run only some of the steps?

```bash
g2t -i input -o output --skip-extract    # skip Step 1
g2t -i input -o output --skip-classify   # skip Step 2
```

### Q: What if a dependency is reported missing?

The program detects missing dependencies and says how to install them. If you see:

```
ERROR: Missing required dependencies!
Missing: pandas, biopython
```

install them as suggested:

```bash
pip install pandas biopython openpyxl pyyaml
```

### Q: How do I record how a matrix was made?

The pipeline (`g2t`) writes `OUT/g2t_run.json` with the date, the command, the versions of g2t, Python, Biopython, pandas, ete3 and pyyaml, all parameters, the input GenBank files (path, size and SHA-256) and the taxonomy source (ete3 database or NCBI Taxonomy via Entrez). `g2t --version` prints the g2t version.

---

## Performance tips

- **Large files**: use `--stream` to avoid running out of memory.
- **Many files**: use `--batch` to process them in parallel.
- **Resuming**: use `--resume` to skip steps that are already done. A step counts as done only when `OUT/.g2t_steps.json` holds an entry whose output SHA-256 and input fingerprints still match; an edited output, a changed input, a crash in the middle of a step or an old directory without a manifest runs the step again (the log says why). `g2t_run.json` is written at the start of the run (`status`: running → success / failed / interrupted, with `error`), so a crash or Ctrl-C leaves a record. `-v/--verbose` prints and logs DEBUG lines for `g2t run` and `g2t download`. If the reconcile settings differ from the previous run (stored in `OUT/.g2t_params.json`), Steps 3b and 4 are re-run. Re-running `g2t-classify` into the same directory first removes that step's previous outputs.

---

## Limitations and known issues

1. **Gene type is assigned from the whole DEFINITION line.** A multi-region rRNA record such as "18S … ITS1" or "ITS2 … 28S" is placed in every column it covers (`18s,its1-its2`, `28s,its1-its2`): the same accession appears in both columns and stands for the whole record, not for the separate region. Records that match other combinations of genes get all matched types (e.g. `16s,coi`, `28s,h3`) and `Conflict=True` (`Conflict_reason` "Multiple candidates…"); a mitochondrial record matching more than two genes and ≥3,000 bp long becomes `mtgenome` only if its title names a genome. See [BUGS.md](docs/notes/BUGS.md).
2. **Sequences are not cut into genes.** The accession of a mitochondrial genome (`mtgenome`) is copied into all mitochondrial gene columns (coi, 16s, 12s, cob, cox2, cox3, nd1–nd6, nd4l, atp6, atp8), that of a plastome into all plastid gene columns, and that of an 18S–ITS–28S record (`18-28s`) into 18s, 28s and its1-its2, **whether or not the record actually annotates that gene** (e.g. FN689349 has no 12S annotation but appears in the 12s column). Restrict the columns with `g2t-organize --mtgenome-includes coi 16s`. No per-gene sequence is extracted; this has to be done separately before alignment.
3. **Length filter.** By default, records outside 150–50,000 bp (and records without a length or with a duplicate LocusID) are removed before classification. They are not lost silently: each is listed in `filtered_records.csv` with the reason, and `record_status.csv` gives every input record exactly one status. To classify them as well, widen all three ranges: `g2t-classify … --length-range2-all 1:1000000 --length2-mtgenes 1:1000000 --length2-ntgenes 1:1000000`.
4. **Only 41 gene types, matched by keywords.** Other loci (nuclear protein-coding genes, microsatellites, Hox genes, etc.) go to `unmatched_sequences.csv` unless added to the gene dictionary (see the FAQ on custom gene types). Specimen identifiers in the DEFINITION (`isolate CO2`, `voucher COI-12`) and the English word "its" are ignored, and several look-alikes are excluded (16S rRNA methyltransferase, histone H3 lysine/demethylase, elongation factor-1 beta/gamma). Keyword matching can still fail on unusual wording.
5. **Vouchers and metadata.** Step 3 merges records of one species whose voucher strings are identical, without further checks; two different specimens that happen to share a number are merged by mistake. Step 3b also merges identical identifiers (ignoring case and punctuation, in any identifier field) of one genus deposited under different names (*Bathykurila* sp. / *Bathykurila* sp. AH-2023); if both groups contain the same gene, only with the same date or coordinates; identical vouchers in different genera stay apart and are flagged in `match_evidence`. Step 3b depends on the metadata submitted to GenBank: without a shared publication, date, coordinates or collector, different spellings of one voucher are not merged (it errs on the side of not merging). When both groups already contain the same gene, a shared publication is not enough; the pair is flagged instead. Identifiers that differ only by a lot or sub-sample ending (`CE438` / `CE438_2`) or by the institution, collector or sample code around the number (`USNM 123456` / `MCZ 123456`) are treated as different specimens. In the matrix, locality, date and other metadata are taken column by column from the first record of the specimen that has a value, so they may come from different records; `Conflict` is True if any record was flagged as a conflict.
6. **Species names are used as submitted.** They are not checked against WoRMS, NCBI synonyms or other taxonomic authorities; misidentifications and outdated names stay as they are unless corrected in Step 5.
7. **Download.** Only NCBI nuccore is searched (no BOLD, ENA-only data, or SRA). `--gene` searches gene fields and title keywords, so records with unusual wording can be missed; a query for a mitochondrial gene also returns every mitogenome (≥10 kb), whether or not its annotation names the gene. Every download runs a completeness audit and lists suspected misses in `audit.tsv`.
8. **Malformed files.** If Biopython cannot parse a record in a GenBank file, the records after it in that file are not read; the file is marked as partial in `extraction_report.json`, and a warning gives the expected and the parsed number of records.
9. **Curation (Step 5).** B only corrects specimens that are already in A. Specimens without a GenBank record are listed as "no match" and are not added to C. An empty cell means "no change", so B cannot empty a value in A. Column detection is a heuristic based on column names and on values that look like accessions; check the *Column mapping* sheet and use `--map` when detection is wrong. Values in B are taken as correct: the program does not check B against the literature or WoRMS.
10. **Code status.** v0.04 is an early release. 610 unit tests pass on Python 3.12, 3.13 and 3.9 (tested locally; on 3.9, 3 Excel tests need openpyxl); `ruff` and `mypy` report no warnings.

---

## Citation

g2t has not been published in a paper yet. Please cite the software and the version you used:

> Yang, D. (2026). *g2t: GenBank to Taxonomy* (version v0.04) [Computer software]. GitHub. https://github.com/deyuanyang92-dev/gb2taxonomy

```bibtex
@software{yang_g2t_2026,
  author  = {Yang, Deyuan},
  title   = {g2t: GenBank to Taxonomy},
  version = {v0.04},
  year    = {2026},
  url     = {https://github.com/deyuanyang92-dev/gb2taxonomy}
}
```

"Cite this repository" on the right of the GitHub page reads [CITATION.cff](CITATION.cff). Please also cite:

- **Sequence data**: the original publications of the GenBank records you used (columns `Ref1Authors`, `Ref1Title`, `Ref1Journal` in the output) and NCBI GenBank.
- **Biopython** (used to download and parse the records): Cock, P. J. A., Antao, T., Chang, J. T., Chapman, B. A., Cox, C. J., Dalke, A., Friedberg, I., Hamelryck, T., Kauff, F., Wilczynski, B., & de Hoon, M. J. L. (2009). Biopython: freely available Python tools for computational molecular biology and bioinformatics. *Bioinformatics*, 25(11), 1422–1423. https://doi.org/10.1093/bioinformatics/btp163

---

## License

MIT License

### BLAST LCA and dataset-vs-itself BLAST (`--blast-db`)

`g2t-screen --blast-db <BLAST db>` (implies BLAST; needs `blastn`) writes, per marker under `organized_genes/blastcheck/`, `<gene>.hits.tsv` (raw BLAST), `<gene>.hits.lca.tsv` (the same rows with the LCA appended) and the summary `blastcheck.csv`. New columns:

| Column | Meaning |
|---|---|
| `blast_lca_rank` / `blast_lca_taxon` | Lowest rank shared by all hits within 2% of the best bitscore (self hit dropped); empty / `mixed` when they already differ at phylum |
| `blast_lca_n` / `blast_lca_best_pident` | Hits used / best identity among them |
| `ds_best_pident` / `ds_best_organism` | Most similar other record of the same marker in the downloaded set (self dropped) |
| `ds_family` / `ds_genus` / `ds_n` | Family / genus shared by the top dataset hits (`mixed` if they differ), number of hits |
| `ds_family_conflict` | Nearest dataset record is >=85% identical and belongs to one family other than the declared one |

When the external database has no close relative of a lineage (e.g. *Polyophthalmus* COI hitting a barnacle or squid at 77-80%), external BLAST can only say "no reference"; the dataset BLAST lets the records vouch for each other.

Two new CHECK reasons in `verdict.csv`: LCA at phylum or `mixed` with a best hit >=85%; the nearest dataset record sits in another family. An LCA from a best hit <85% is treated as noise and not flagged.

### Tree check of BLAST conflicts (`--place`)

At 70-80% identity a BLAST LCA is unreliable: the database has no close relative and the top hit can sit in another phylum (e.g. the COI of *Armandia* sp. LC661359 hits the gastropod *Ficus* at 71.6%). `g2t-screen --blast-db DB --place` tests only records BLAST puts outside the declared family (`conflict_rank` at family or above; or a `blast_lca` that contradicts the declared lineage at family or above, a genus / species LCA whose family is not the declared one, or one already `mixed` at phylum; gate `no_hit` is skipped). The tree tests family membership only: a genus / species dispute inside the family (e.g. *Thoracophelia arctica* 100% identical to *T. minuta*) is neither sent to it nor withdrawn by it.

1. The record's BLAST hits (>=50% coverage, at most 40) are grouped into hypotheses: by phylum when the hit phylum differs from the declared one, else by family; at most 3 foreign hypotheses, 4 hits each; with one foreign group only, one more group comes from the hits of the other records of this marker (with two groups an unrooted tree satisfies both 'query with A' and 'query with B', so AU cannot separate them), and without it the record is not tested. H0 = the declared family, from up to 3 dataset records per genus. Hit sequences are cut from the database by their alignment coordinates (`blastdbcmd -range`; the db needs `makeblastdb -parse_seqids`).
2. FastTree first: a single foreign group as the query's sister with SH support >=0.90 gives `foreign:<group>` (BLAST confirmed). FastTree can **only confirm** BLAST, never overturn it.
3. Otherwise IQ-TREE (default `GTR+F+I+G4`; `--place-model MFP` runs ModelFinder, 5-30 min more per tree): ML tree + 1,000 UFBoot; one constrained tree per hypothesis (query monophyletic with that group); AU test (Shimodaira 2002, 10,000 RELL replicates, the unconstrained ML tree in the candidate set). H0 not rejected (p >= 0.05) and every foreign hypothesis rejected gives `declared`; H0 rejected with one foreign hypothesis left gives `foreign:<group>`; anything else is `unresolved`.

Results go to `organized_genes/blastplace.csv` and are merged into `blastcheck.csv`:

| Column | Meaning |
|---|---|
| `placement_hypothesis` | `declared` (BLAST conflict rejected) / `foreign:<group>` (confirmed) / `unresolved` (tested, undecided) / empty (no tree built, see note) |
| `placement_stage` | `fasttree` or `iqtree` |
| `placement_sister` / `placement_support` | The query's sister group and its support (%) |
| `ufboot` | UFBoot of that sister relation on the IQ-TREE ML tree |
| `au_p` | AU p-value per hypothesis, e.g. `Opheliidae=0.144;Mollusca=2.26e-103` |
| `placement_n_tips` / `placement_note` | Sequences in the tree / notes (low coverage, missing tool, failure) |

In `verdict.csv`, `declared` withdraws the BLAST conflict (reason `overturned by placement`, the flag can be OK); `foreign` confirms it; `unresolved` is CHECK. The work folder `organized_genes/blastcheck/place/<gene>_<accession>/` keeps alignments, trees and the AU report. `--place-jobs` (default 4) records run in parallel and share `--threads`.

**Placing chosen records only (`--place-only`)**: `g2t-screen ... --blast-db DB --place-only PP652280,ON716040` (or `--place-only accs.txt`, one accession per line, `#` starts a comment). Implies `--place`; only the listed records are placed, whether or not BLAST disputes them, and no others. Use it when an incomplete BLAST database inflates the disputed set to hundreds of records.

Also: when the local ete3 taxonomy is older than the BLAST database and does not know a hit's taxid, the hit's lineage comes from the family / genus the g2t table gives that accession (25 false conflicts in the Opheliidae pilot came from this). `blastcheck.csv` gains a `declared_lineage` column.

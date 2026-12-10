"""
CLI entry points for g2t.

`g2t <command> ...` runs any command (`g2t download`, `g2t run`, `g2t verify`, ...);
each is also installed as its own console script (`g2t-download`, ...). `g2t -i ... -o ...`
without a command runs the pipeline, as before. See COMMANDS for the list.
"""

from __future__ import annotations

import argparse
import logging
import sys

from g2t._argparse import ArgumentParser


def _configure_logging():
    logging.basicConfig(
        level=logging.INFO,
        format="%(asctime)s - %(levelname)s - %(message)s",
        datefmt="%Y-%m-%d %H:%M:%S",
    )


def _version_flag(argv, prog: str) -> None:
    """``--version`` for every command (the step modules parse their own options)."""
    args = sys.argv[1:] if argv is None else argv
    if "--version" in args:
        from g2t import RELEASE

        print(f"{prog} {RELEASE}")
        raise SystemExit(0)


def check_dependencies():
    """Exit with one copy-and-paste install command if a required dependency is missing.

    ete3 is not checked: it is not needed (taxonomy falls back to NCBI by TaxonID) and cannot be
    imported on Python >= 3.13, so a warning about it on every command was noise.
    """
    missing = []
    for module, package in (("pandas", "pandas"), ("Bio", "biopython"), ("yaml", "pyyaml"), ("openpyxl", "openpyxl")):
        try:
            __import__(module)
        except ImportError:
            missing.append(package)
    if missing:
        print(f"g2t: missing required packages: {', '.join(missing)}", file=sys.stderr)
        print("Install g2t with its dependencies, from the gb2taxonomy folder:", file=sys.stderr)
        print("  pip install -e .", file=sys.stderr)
        print(f"or only the missing packages:\n  pip install {' '.join(missing)}", file=sys.stderr)
        sys.exit(1)


def _organize_extra(drop_empty: bool, split_by: str = "", refseq: str = "both") -> dict | None:
    if not drop_empty and not split_by and refseq == "both":
        return None
    from g2t.organize import OrganizeConfig

    return {"config": OrganizeConfig(drop_empty_gene_columns=drop_empty, split_by=split_by, refseq=refseq)}


# name, entry function, group, one-line summary. Order = order in `g2t --help`.
# The six groups are the modules of README.md / USAGE.md ("What it does" / 功能模块): keep them in step.
G_DATA = "Get the data"
G_MATRIX = "Specimen x gene matrix"
G_CHECK = "Annotation check"
G_ATTRIB = "Attribution and decontamination"
G_CURATE = "Manual correction"
G_MITO = "Mitogenome and literature reports"
COMMANDS: list[tuple[str, str, str, str]] = [
    ("download", "main_download", G_DATA, "download GenBank records of a taxon from NCBI"),
    ("run", "main_pipeline", G_MATRIX, "whole pipeline (steps 1, 2, 2b, 3, 3b, 4, 5): GenBank files -> matrix"),
    ("extract", "main_extract", G_MATRIX, "step 1: metadata table from GenBank files"),
    ("classify", "main_classify", G_MATRIX, "step 2: gene type of each record"),
    ("voucher", "main_voucher", G_MATRIX, "step 3: specimen voucher of each record"),
    ("reconcile", "main_reconcile", G_MATRIX, "step 3b: merge voucher variants"),
    ("organize", "main_organize", G_MATRIX, "step 4: build the matrix"),
    ("verify", "main_verify", G_CHECK, "step 2b: check rRNA gene types against the sequence"),
    ("screen", "main_screen", G_ATTRIB, "step 5: possible contamination / misidentification"),
    ("attrib", "main_attrib", G_ATTRIB, "[experimental] six genus/family attribution checks, one sub-directory each"),
    ("curate", "main_curate", G_CURATE, "step 6: correct the matrix from your own table"),
    ("mitostats", "main_mitostats", G_MITO, "sequencing, assembly and publication of mitogenomes"),
    ("cite", "main_cite", G_MITO, "find the papers of records marked Unpublished"),
    ("sra", "main_sra", G_MITO, "raw SRA/ENA runs behind each mitogenome"),
    ("litmethods", "main_litmethods", G_MITO, "sequencing/assembly methods from the papers"),
    ("methods", "main_methods", G_MITO, "merge record, SRA and paper methods into one table"),
    ("genome", "main_genome", G_MITO, "nuclear genome assembly of the same BioSample"),
]

QUICK_START = """\
quick start:
  g2t download -t Priapulidae -o gb --dry-run     # what does NCBI hold?
  g2t download -t Priapulidae -o gb               # -> gb/markers/*.gb
  g2t run -i gb/markers -o out                    # -> out/organized_genes/organized_species_voucher.csv
  g2t download -t Annelida -o gb --mitogenome --header-only
  g2t mitostats -i gb/mitogenome-header -o mito   # mitogenome tables, figures, HTML report"""


def overview() -> str:
    """The command list shown by `g2t` and `g2t --help`."""
    from g2t import RELEASE

    lines = [
        f"g2t {RELEASE} - GenBank to Taxonomy: from an NCBI taxon to a specimen x gene matrix",
        "",
        "usage: g2t <command> [options]      (each command is also installed as g2t-<command>)",
        "       g2t <command> --help         options of one command",
    ]
    group = ""
    for name, _fn, grp, summary in COMMANDS:
        if grp != group:
            group = grp
            lines += ["", f"{grp.lower()}:"]
        lines.append(f"  {name:<12}{summary}")
    lines += ["", QUICK_START, "", "manual: https://github.com/deyuanyang92-dev/gb2taxonomy (README, USAGE.md)"]
    return "\n".join(lines)


def main_pipeline(argv=None):
    """g2t — command dispatcher; without a command, run the full pipeline (`g2t run`)."""
    args_in = list(sys.argv[1:] if argv is None else argv)
    if not args_in:
        print(overview())
        return 0
    if args_in[0] in ("-h", "--help"):
        print(overview())
        print("\nwithout a command, g2t runs the pipeline: g2t -i ... -o ... is the same as g2t run -i ... -o ...")
        return 0
    if args_in[0] == "--version":
        _version_flag(args_in, "g2t")
    if args_in[0] == "help" and len(args_in) > 1:
        args_in = [args_in[1], "--help"]
    by_name = {name: fn for name, fn, _g, _s in COMMANDS}
    if args_in[0] == "run":
        return _run_pipeline(args_in[1:], prog="g2t run")
    if args_in[0] in by_name:
        return globals()[by_name[args_in[0]]](args_in[1:])
    if not args_in[0].startswith("-"):
        print(f"g2t: unknown command '{args_in[0]}'\n", file=sys.stderr)
        print(overview(), file=sys.stderr)
        raise SystemExit(2)
    return _run_pipeline(args_in, prog="g2t")


def _run_pipeline(argv, prog="g2t run"):
    """g2t run — the full GenBank-to-Taxonomy pipeline."""
    _version_flag(argv, "g2t")
    check_dependencies()

    ap = ArgumentParser(
        prog=prog,
        description="Whole pipeline: GenBank files -> specimen x gene matrix "
        "(extract, classify, verify, voucher, reconcile, organize, screen).",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="example:\n  g2t run -i gb/markers -o out\n  # -> out/organized_genes/organized_species_voucher.csv",
    )
    ap.add_argument("--version", action="store_true", help="Print the g2t version and exit")
    ap.add_argument("-i", "--input", nargs="+", required=True, help="GenBank files or directories")
    ap.add_argument("-o", "--output", required=True, help="Root output directory")
    ap.add_argument(
        "--stream",
        action=argparse.BooleanOptionalAction,
        default=True,
        help="Stream the extraction step (default; same results, less memory on large inputs)",
    )
    ap.add_argument("--batch", action="store_true", help="Use batch parallel processing")
    ap.add_argument("--max-tasks", type=int, default=1, help="Max parallel tasks for batch mode")
    ap.add_argument("--resume", action="store_true", help="Skip steps whose output already exists")
    ap.add_argument(
        "--quiet", action="store_true", help="No progress messages or final summary (errors are still printed)"
    )
    ap.add_argument(
        "-v",
        "--verbose",
        action="store_true",
        help="Also print and log DEBUG lines (per-step inputs, hashes, why a step was or was not reused)",
    )
    ap.add_argument("--skip-extract", action="store_true", help="Skip step 1 (use its output in -o)")
    ap.add_argument("--skip-classify", action="store_true", help="Skip step 2 (use its output in -o)")
    ap.add_argument(
        "--no-verify",
        dest="no_verify",
        action="store_true",
        help="Keep the annotation's rRNA gene types (default: check them against the sequence, step 2b)",
    )
    ap.add_argument("--skip-voucher", action="store_true", help="Skip step 3 (use its output in -o)")
    ap.add_argument("--skip-organize", action="store_true", help="Skip step 4, the matrix")
    ap.add_argument(
        "--no-screen",
        dest="no_screen",
        action="store_true",
        help="Skip step 5, the contamination / misidentification screen",
    )
    ap.add_argument(
        "--skip-reconcile",
        action="store_true",
        help="Do not merge voucher variants (organize exact-match vouchers only)",
    )
    ap.add_argument(
        "--reconcile-min-confidence",
        choices=["high", "medium"],
        default="medium",
        help="Evidence needed to merge voucher variants (default: medium)",
    )
    ap.add_argument("--normalize-columns", action="store_true", help="Normalize column names (spaces to underscores)")
    ap.add_argument(
        "--drop-empty-gene-columns",
        action="store_true",
        help="Leave out gene columns that are empty in every row of the matrix (default: fixed layout)",
    )
    ap.add_argument(
        "--split-by",
        default="",
        metavar="COLUMN",
        help="Also write one matrix per value of COLUMN (e.g. Family, Order) into by_<COLUMN>/ with _summary.csv",
    )
    ap.add_argument(
        "--refseq",
        choices=["both", "original", "refseq"],
        default="both",
        help="RefSeq (NC_) copy and its source record in one specimen row: both = keep both LocusIDs (default), "
        "original = drop the RefSeq copy, refseq = drop the source record",
    )
    args = ap.parse_args(argv)

    from pathlib import Path

    from g2t import runlog
    from g2t._pipeline import run

    # every g2t.* logger (the steps and the orchestrator) goes to the console and to OUTPUT/g2t-run.log
    rl = runlog.start(
        "g2t", "g2t run", Path(args.output).expanduser() / "g2t-run.log", quiet=args.quiet, verbose=args.verbose
    )
    rl.logger.info("input: %s", ", ".join(args.input))
    rl.logger.info("output: %s", args.output)
    try:
        result = _run_pipeline_steps(run, args)
    except KeyboardInterrupt:
        rl.logger.error("interrupted; with --resume, finished steps are not run again")
        rl.close("stopped")
        raise SystemExit(130) from None
    except Exception as e:
        rl.logger.exception("failed: %s: %s", type(e).__name__, e)
        rl.close("failed")
        raise

    if not result.success:
        for line in result.log:
            print(line, file=sys.stderr)
            rl.to_file("ERROR: " + line)
        rl.close("failed")
        raise SystemExit(1)

    done = [
        "",
        "All steps complete!",
        f"  Output: {result.output_dir}",
        f"  Steps:  {result.steps_completed}",
        f"  Time:   {result.elapsed:.1f}s",
    ]
    for line in done:
        if not args.quiet:
            print(line)
        rl.to_file(line)
    rl.close("finished")
    return 0


def _run_pipeline_steps(run, args):
    return run(
        input_files=args.input,
        output_dir=args.output,
        stream=args.stream,
        batch=args.batch,
        max_tasks=args.max_tasks,
        resume=args.resume,
        quiet=args.quiet,
        skip_extract=args.skip_extract,
        skip_classify=args.skip_classify,
        skip_voucher=args.skip_voucher,
        skip_organize=args.skip_organize,
        skip_reconcile=args.skip_reconcile,
        skip_verify=args.no_verify,
        skip_screen=args.no_screen,
        reconcile_min_confidence=args.reconcile_min_confidence,
        normalize_columns=args.normalize_columns,
        organize_extra=_organize_extra(args.drop_empty_gene_columns, args.split_by, args.refseq),
    )


def main_download(argv=None):
    """g2t-download — Download GenBank records of a taxon from NCBI."""
    _version_flag(argv, "g2t-download")
    check_dependencies()
    from g2t.download import main

    return main(argv)


def main_extract(argv=None):
    """g2t-extract — Extract metadata from GenBank files."""
    _version_flag(argv, "g2t-extract")
    check_dependencies()
    _configure_logging()
    from g2t.extract import main

    return main(argv)


def main_classify(argv=None):
    """g2t-classify — Classify gene types from metadata CSV."""
    _version_flag(argv, "g2t-classify")
    check_dependencies()
    _configure_logging()
    from g2t.classify import main

    return main(argv)


def main_voucher(argv=None):
    """g2t-voucher — Build species voucher identifiers."""
    _version_flag(argv, "g2t-voucher")
    check_dependencies()
    _configure_logging()
    from g2t.voucher import main

    return main(argv)


def main_reconcile(argv=None):
    """g2t-reconcile — Merge voucher variants using evidence from the records."""
    _version_flag(argv, "g2t-reconcile")
    check_dependencies()
    _configure_logging()
    from g2t.reconcile import main

    return main(argv)


def main_curate(argv=None):
    """g2t-curate — Correct matrix metadata from a table keyed by accession or voucher."""
    _version_flag(argv, "g2t-curate")
    check_dependencies()
    from g2t.curate import main

    return main(argv)


def main_mitostats(argv=None):
    """g2t-mitostats — Sequencing technology, assembly programs and publications of mitogenomes."""
    _version_flag(argv, "g2t-mitostats")
    check_dependencies()
    from g2t.mitostats import main

    return main(argv)


def main_litmethods(argv=None):
    """g2t-litmethods — Fill missing sequencing/assembly methods from the paper that cites the accession."""
    _version_flag(argv, "g2t-litmethods")
    from g2t.litmethods import main

    return main(argv)


def main_sra(argv=None):
    """g2t-sra — Raw SRA/ENA runs behind each mitogenome accession (platform, strategy, read volume)."""
    _version_flag(argv, "g2t-sra")
    from g2t.sramap import main

    return main(argv)


def main_methods(argv=None):
    """g2t-methods — Merge GenBank record, SRA runs and paper methods into one platform / assembler table."""
    _version_flag(argv, "g2t-methods")
    from g2t.methodmerge import main

    return main(argv)


def main_cite(argv=None):
    """g2t-cite — Find the published paper (Crossref) of records still marked Unpublished."""
    _version_flag(argv, "g2t-cite")
    check_dependencies()
    from g2t.cite import main

    return main(argv)


def main_verify(argv=None):
    """g2t-verify — Check gene assignments against the sequence (rRNA profile HMMs)."""
    _version_flag(argv, "g2t-verify")
    check_dependencies()
    from g2t.verify import main

    return main(argv)


def main_screen(argv=None):
    """g2t-screen — Flag possible contaminated or misidentified sequences, marker by marker."""
    _version_flag(argv, "g2t-screen")
    check_dependencies()
    from g2t.screen import main

    return main(argv)


def main_attrib(argv=None):
    """g2t-attrib — six genus/family attribution checks, one sub-directory per method."""
    _version_flag(argv, "g2t-attrib")
    from g2t.attrib import main

    return main(argv)


def main_organize(argv=None):
    """g2t-organize — Organize genes by species."""
    _version_flag(argv, "g2t-organize")
    check_dependencies()
    _configure_logging()
    from g2t.organize import main

    return main(argv)


def main_genome(argv=None):
    """g2t-genome — nuclear genome assembly method of the same BioSample (context only)."""
    _version_flag(argv, "g2t-genome")
    from g2t.genomeasm import main

    return main(argv)

"""
CLI entry points for g2t.

Installed as console scripts:
  g2t             → main_pipeline
  g2t-download    → main_download
  g2t-extract     → main_extract
  g2t-classify    → main_classify
  g2t-voucher     → main_voucher
  g2t-reconcile   → main_reconcile
  g2t-curate      → main_curate
  g2t-organize    → main_organize
"""

from __future__ import annotations

import argparse
import logging
import sys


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
    """Check required and optional dependencies, print helpful messages if missing."""
    missing_required = []
    missing_optional = []

    # Required dependencies
    try:
        import pandas  # noqa: F401
    except ImportError:
        missing_required.append("pandas")

    try:
        import Bio  # noqa: F401
    except ImportError:
        missing_required.append("biopython")

    try:
        import yaml  # noqa: F401
    except ImportError:
        missing_required.append("pyyaml (reads the gene dictionary data/gene_dict.yaml)")

    # Optional dependencies
    try:
        import ete3  # noqa: F401
    except ImportError:
        missing_optional.append("ete3 (optional, for NCBI taxonomy lookup)")

    if missing_required:
        print("\n" + "=" * 60, file=sys.stderr)
        print("ERROR: Missing required dependencies!", file=sys.stderr)
        print("=" * 60, file=sys.stderr)
        print(f"\nMissing: {', '.join(missing_required)}\n", file=sys.stderr)
        print("Please install with one of the following methods:\n", file=sys.stderr)
        print("  # Method 1: Install g2t (recommended)", file=sys.stderr)
        print("  pip install -e /path/to/gb2taxonomy\n", file=sys.stderr)
        print("  # Method 2: Install dependencies directly", file=sys.stderr)
        print("  pip install pandas biopython\n", file=sys.stderr)
        print("  # Method 3: Using conda/mamba", file=sys.stderr)
        print("  mamba create -n g2t python=3.10 pandas biopython -y", file=sys.stderr)
        print("  mamba activate g2t", file=sys.stderr)
        print("  pip install -e /path/to/gb2taxonomy\n", file=sys.stderr)
        print("=" * 60 + "\n", file=sys.stderr)
        sys.exit(1)

    if missing_optional:
        import logging

        logging.warning(f"Optional dependencies not installed: {', '.join(missing_optional)}")


def _organize_extra(drop_empty: bool, split_by: str = "") -> dict | None:
    if not drop_empty and not split_by:
        return None
    from g2t.organize import OrganizeConfig

    return {"config": OrganizeConfig(drop_empty_gene_columns=drop_empty, split_by=split_by)}


def main_pipeline(argv=None):
    """g2t — Run the full GenBank-to-Taxonomy pipeline."""
    _version_flag(argv, "g2t")
    # Check dependencies first
    check_dependencies()

    ap = argparse.ArgumentParser(
        prog="g2t",
        description="GenBank to Taxonomy pipeline: extract -> classify -> voucher -> reconcile -> organize",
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
    ap.add_argument("--max_tasks", type=int, default=1, help="Max parallel tasks for batch mode")
    ap.add_argument("--resume", action="store_true", help="Skip steps whose output already exists")
    ap.add_argument(
        "--quiet", action="store_true", help="No progress messages or final summary (errors are still printed)"
    )
    ap.add_argument("--skip_extract", action="store_true", help="Skip step 1 (use its output in -o)")
    ap.add_argument("--skip_classify", action="store_true", help="Skip step 2 (use its output in -o)")
    ap.add_argument(
        "--no-verify",
        dest="no_verify",
        action="store_true",
        help="Keep the annotation's rRNA gene types (default: check them against the sequence, step 2b)",
    )
    ap.add_argument(
        "--no-screen",
        dest="no_screen",
        action="store_true",
        help="Skip step 5, the contamination / misidentification screen",
    )
    ap.add_argument("--skip_voucher", action="store_true", help="Skip step 3 (use its output in -o)")
    ap.add_argument("--skip_organize", action="store_true", help="Skip step 4, the matrix")
    ap.add_argument(
        "--skip_reconcile",
        action="store_true",
        help="Do not merge voucher variants (organize exact-match vouchers only)",
    )
    ap.add_argument(
        "--reconcile_min_confidence",
        choices=["high", "medium"],
        default="medium",
        help="Evidence needed to merge voucher variants (default: medium)",
    )
    ap.add_argument("--normalize_columns", action="store_true", help="Normalize column names (spaces to underscores)")
    ap.add_argument(
        "--drop_empty_gene_columns",
        action="store_true",
        help="Leave out gene columns that are empty in every row of the matrix (default: fixed layout)",
    )
    ap.add_argument(
        "--split_by",
        default="",
        metavar="COLUMN",
        help="Also write one matrix per value of COLUMN (e.g. Family, Order) into by_<COLUMN>/ with _summary.csv",
    )
    args = ap.parse_args(argv)

    from g2t._pipeline import run

    result = run(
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
        organize_extra=_organize_extra(args.drop_empty_gene_columns, args.split_by),
    )

    if not result.success:
        for line in result.log:
            print(line, file=sys.stderr)
        raise SystemExit(1)

    if not args.quiet:
        print("\nAll steps complete!")
        print(f"  Output: {result.output_dir}")
        print(f"  Steps:  {result.steps_completed}")
        print(f"  Time:   {result.elapsed:.1f}s")

    return 0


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


def main_lookup(argv=None):
    """g2t-lookup — Look up everything stored for a GenBank accession (local SQLite library)."""
    _version_flag(argv, "g2t-lookup")
    from g2t.lookup import main

    return main(argv)

#!/usr/bin/env python3
"""
Species Voucher Builder (refactored)
====================================
Builds unified species_voucher identifiers from gene assignment results.
"""

from __future__ import annotations

import os
import sys
import time
import warnings

import pandas as pd

from g2t._argparse import ArgumentParser, hyphenate
from g2t.utils import (
    StepResult,
    build_col_lookup,
    col_key,
    is_blank_value,
    read_table,
    resolve_col,
    safe_concat,
    sanitize_string,
    str2bool,
    write_csv,
)

# Priority order of columns used to build the primary voucher (pse). Single source of truth for the
# API, the g2t pipeline and the g2t-voucher CLI (other modules import this constant).
DEFAULT_VOUCHER_COLUMNS: list[str] = ["specimen_voucher", "isolate", "culture_collection", "clone", "strain"]

# Whether an empty pse falls back to the haplotype column. Same default for API and CLI.
DEFAULT_FILL_HAPLOTYPE: bool = False


def now_ts() -> str:
    return time.strftime("%Y-%m-%d %H:%M:%S", time.localtime())


def log(msg: str, quiet: bool, log_file_path: str | None = None) -> None:
    line = f"[{now_ts()}] {msg}"
    if not quiet:
        print(line)
    if log_file_path:
        try:
            with open(log_file_path, "a", encoding="utf-8") as f:
                f.write(line + "\n")
        except Exception:
            pass


def normalize_columns_inplace(df: pd.DataFrame, lowercase: bool = True) -> None:
    """Normalize column names in-place: strip whitespace, replace spaces with underscores, deduplicate.

    ``lowercase`` defaults to True only for backward compatibility of direct callers. The pipeline
    (``build_species_vouchers(normalize_column_names=True)``) passes ``lowercase=False``: case is
    preserved so required columns such as ``LocusID`` / ``ACCESSION`` survive for later steps.
    """
    new_cols = [col_key(c) if lowercase else str(c).strip().replace(" ", "_") for c in df.columns]
    seen: dict[str, int] = {}
    fixed: list[str] = []
    for c in new_cols:
        if c not in seen:
            seen[c] = 0
            fixed.append(c)
        else:
            seen[c] += 1
            fixed.append(f"{c}__dup{seen[c]}")
    df.columns = fixed


# kept under its old name for callers of the private helper
_is_blank_value = is_blank_value


def _blank_to_na(series: pd.Series, specimen_voucher: bool = False) -> pd.Series:
    """Return *series* as string dtype with blank / punctuation-only values replaced by NA."""
    s = series.astype("string")
    blank = pd.Series([is_blank_value(v, specimen_voucher) for v in s], index=s.index, dtype=bool)
    return s.mask(blank)


def build_species_vouchers(
    file_path: str,
    output_dir: str,
    if_generate_simple_csv: bool = True,
    if_generate_sorted_group: bool = True,
    combine_order: str = "species_name+pse",
    if_write_haplotype: bool = DEFAULT_FILL_HAPLOTYPE,
    columns_order: list[str] | None = None,
    col_for_empty_fill: str = "ACCESSION",
    primary_voucher_column_name: str = "species_voucher_pse",
    name_updated: str = "species_voucher_new",
    species_name_column: str = "organism",
    simple_csv_columns: str = "organism,gene_type,species_voucher_new,LocusID",
    normalize_column_names: bool = False,
    quiet: bool = False,
    log_file: str = "",
) -> StepResult:
    if columns_order is None:
        columns_order = list(DEFAULT_VOUCHER_COLUMNS)
    os.makedirs(output_dir, exist_ok=True)
    log_file_path = log_file

    start_time = time.monotonic()
    log(f"START: input={file_path}", quiet, log_file_path)
    log(f"OUTDIR: {output_dir}", quiet, log_file_path)

    df = read_table(file_path)
    log(f"Loaded table: rows={len(df)} cols={len(df.columns)}", quiet, log_file_path)

    if normalize_column_names:
        normalize_columns_inplace(df, lowercase=False)
        log(
            "normalize_column_names=ON: column-name spaces -> underscores, case preserved (and deduped)",
            quiet,
            log_file_path,
        )
    else:
        log("normalize_column_names=OFF: keeping original column names", quiet, log_file_path)

    lookup = build_col_lookup(df)

    hap_col = resolve_col(df, "haplotype", lookup)
    species_col = resolve_col(df, species_name_column, lookup)
    fallback_col = resolve_col(df, col_for_empty_fill, lookup)

    resolved_order_cols: list[str] = []
    missing_order_cols: list[str] = []
    for c in columns_order:
        rc = resolve_col(df, c, lookup)
        if rc and rc not in resolved_order_cols:
            resolved_order_cols.append(rc)
        else:
            missing_order_cols.append(c)

    log(f"pse priority columns (requested): {columns_order}", quiet, log_file_path)
    log(
        f"pse priority columns (found): {resolved_order_cols if resolved_order_cols else '(none)'}",
        quiet,
        log_file_path,
    )
    if missing_order_cols:
        log(f"pse priority columns (missing/unresolved): {missing_order_cols}", quiet, log_file_path)

    log(f"species_name_column requested: {species_name_column} -> resolved: {species_col}", quiet, log_file_path)
    log(f"fallback column requested: {col_for_empty_fill} -> resolved: {fallback_col}", quiet, log_file_path)
    log(f"combine_order: {combine_order}", quiet, log_file_path)
    log(f"write haplotype into pse if still empty: {if_write_haplotype}", quiet, log_file_path)

    # 1) only_haplotype.csv
    if hap_col and hap_col in df.columns:
        hap_df = df[df[hap_col].notna()].copy()
        hap_path = os.path.join(output_dir, "only_haplotype.csv")
        write_csv(hap_df, hap_path)
        log(f"only_haplotype.csv written: rows={len(hap_df)} -> {hap_path}", quiet, log_file_path)
    else:
        log("No haplotype column found/resolved; skip only_haplotype.csv", quiet, log_file_path)

    # 2) pse series (vectorized bfill)
    primary_voucher_series = pd.Series(pd.NA, index=df.index)
    fill_from_priority = 0
    fill_from_hap = 0
    fill_from_fallback = 0

    if resolved_order_cols:
        # Whitespace-only / punctuation-only values (" ", "..", "()") count as empty,
        # so the fallback to the next column works; non-blank values are kept verbatim.
        tmp = pd.concat(
            [_blank_to_na(df[c], specimen_voucher=c == "specimen_voucher").rename(c) for c in resolved_order_cols],
            axis=1,
        )
        primary_voucher_series = tmp.bfill(axis=1).iloc[:, 0]
        primary_voucher_series = primary_voucher_series.infer_objects()
        fill_from_priority = int(primary_voucher_series.notna().sum())
    else:
        log("WARNING: no priority columns found; pse starts as all-NA", quiet, log_file_path)

    if if_write_haplotype and hap_col and hap_col in df.columns:
        before = primary_voucher_series.notna().sum()
        primary_voucher_series = primary_voucher_series.fillna(_blank_to_na(df[hap_col])).infer_objects()
        after = primary_voucher_series.notna().sum()
        fill_from_hap = int(after - before)

    if fallback_col and fallback_col in df.columns:
        before = primary_voucher_series.notna().sum()
        primary_voucher_series = primary_voucher_series.fillna(_blank_to_na(df[fallback_col])).infer_objects()
        after = primary_voucher_series.notna().sum()
        fill_from_fallback = int(after - before)

    still_empty = int(primary_voucher_series.isna().sum())
    log(
        f"pse filled: from_priority={fill_from_priority}, +haplotype={fill_from_hap}, "
        f"+fallback={fill_from_fallback}, still_empty={still_empty}",
        quiet,
        log_file_path,
    )

    df[primary_voucher_column_name] = primary_voucher_series

    # 3) updated voucher
    if combine_order == "pse_only":
        df[name_updated] = df[primary_voucher_column_name].apply(sanitize_string)
        log(f"updated voucher = pse_only -> column '{name_updated}' created", quiet, log_file_path)
    else:
        if not species_col or species_col not in df.columns:
            log("WARNING: species column unresolved/missing; updated voucher will use pse only", quiet, log_file_path)
            df[name_updated] = df[primary_voucher_column_name].apply(sanitize_string)
        else:
            if combine_order == "species_name+pse":
                df[name_updated] = [
                    safe_concat(species_name, voucher_value)
                    for species_name, voucher_value in zip(
                        df[species_col].tolist(), df[primary_voucher_column_name].tolist()
                    )
                ]
            elif combine_order == "pse+species_name":
                df[name_updated] = [
                    safe_concat(voucher_value, species_name)
                    for species_name, voucher_value in zip(
                        df[species_col].tolist(), df[primary_voucher_column_name].tolist()
                    )
                ]
            else:
                raise ValueError("combine_order must be: species_name+pse / pse+species_name / pse_only")
            log(f"updated voucher combined -> column '{name_updated}' created", quiet, log_file_path)

    updated_empty = int(df[name_updated].replace("", pd.NA).isna().sum())
    log(f"updated voucher empty rows: {updated_empty}", quiet, log_file_path)

    # 4) full output
    full_output_path = os.path.join(output_dir, "updated_species_voucher.csv")
    write_csv(df, full_output_path)
    log(f"Full output written: {full_output_path}", quiet, log_file_path)

    # 5) simple CSV
    if if_generate_simple_csv:
        want = [c.strip() for c in simple_csv_columns.split(",") if c.strip()]
        resolved_simple: list[str] = []
        missing_simple: list[str] = []
        for c in want:
            rc = resolve_col(df, c, lookup)
            if rc is None and c in df.columns:
                rc = c
            if rc and rc not in resolved_simple:
                resolved_simple.append(rc)
            else:
                if rc is None:
                    missing_simple.append(c)

        if not resolved_simple:
            log("Simple CSV: no requested columns resolved, skipping", quiet, log_file_path)
        else:
            simple_df = df[resolved_simple].copy()
            simple_path = os.path.join(output_dir, "shorten_species_voucher.csv")
            write_csv(simple_df, simple_path)
            log(
                f"Simple CSV written: cols={len(resolved_simple)} rows={len(simple_df)} -> {simple_path}",
                quiet,
                log_file_path,
            )
            if missing_simple:
                log(f"Simple CSV missing columns (unresolved): {missing_simple}", quiet, log_file_path)
    else:
        log("Simple CSV generation OFF", quiet, log_file_path)

    # 6) frequency groups — consolidated into single file with frequency_group column
    if if_generate_sorted_group:
        vc = df[name_updated].replace("", pd.NA).dropna().value_counts()
        group_rows = []
        for freq in range(2, 9):
            keys = vc[vc == freq].index
            if len(keys) == 0:
                continue
            group_df = df[df[name_updated].isin(keys)].copy()
            group_df["frequency_group"] = freq
            group_rows.append(group_df)
            # Still generate individual files for backward compatibility
            outp = os.path.join(output_dir, f"species_voucher_new_group_{freq}.csv")
            write_csv(df[df[name_updated].isin(keys)].copy(), outp)
            log(f"group_{freq}: vouchers={len(keys)} rows={len(group_df)} -> {outp}", quiet, log_file_path)

        if group_rows:
            combined = pd.concat(group_rows, ignore_index=True)
            combined_path = os.path.join(output_dir, "species_voucher_groups.csv")
            write_csv(combined, combined_path)
            log(f"Consolidated groups: {combined_path} ({len(combined)} rows)", quiet, log_file_path)
        else:
            log("No groups (2..8) generated: no vouchers with freq 2..8", quiet, log_file_path)
    else:
        log("Group generation OFF", quiet, log_file_path)

    # 7) count file
    count_series = df[name_updated].replace("", pd.NA).dropna().value_counts()
    freq_distribution = count_series.value_counts().sort_index(ascending=False)
    count_file_path = os.path.join(output_dir, "count_species_voucher.txt")
    with open(count_file_path, "w", encoding="utf-8") as f:
        for freq, count in freq_distribution.items():
            f.write(f"{freq} occurrences: {count}\n")
    log(f"Count file written: {count_file_path}", quiet, log_file_path)

    elapsed = time.monotonic() - start_time
    log(f"DONE. elapsed={elapsed:.2f}s", quiet, log_file_path)

    return StepResult(
        success=True,
        output_file=full_output_path,
        rows=len(df),
        elapsed=elapsed,
    )


def main(argv=None):
    parser = ArgumentParser(
        description="Species Voucher Builder: generate primary_voucher and updated voucher identifiers."
    )
    parser.add_argument("-i", "--input", "--file", required=True, help="Input file (xlsx/xls/csv/tsv/txt)")
    parser.add_argument("-o", "--out", required=True, help="Output directory")
    parser.add_argument("--quiet", action="store_true", help="Quiet mode (suppress console output)")
    parser.add_argument("--log-file", default="", help="Log file path")

    parser.add_argument(
        "--normalize-column-names",
        type=str2bool,
        default=False,
        help="Replace column name spaces with underscores; case is preserved (default False)",
    )
    parser.add_argument(
        "--fill-haplotype",
        "--if-write-haplotype-into-new-species-voucher",
        type=str2bool,
        default=DEFAULT_FILL_HAPLOTYPE,
        help=f"Fill empty primary_voucher with haplotype (default {DEFAULT_FILL_HAPLOTYPE})",
    )
    parser.add_argument(
        "--columns-to-combine",
        "--which-columes-want-combine",
        default=",".join(DEFAULT_VOUCHER_COLUMNS),
        help="Columns used to generate primary_voucher, in priority order",
    )
    parser.add_argument(
        "--fallback-column",
        "--which-volumn-write2-still-empty-species-voucher",
        default="ACCESSION",
        help="Fallback column to fill empty primary_voucher",
    )
    parser.add_argument(
        "--combine-species-name",
        "--if-species-voucher-combine-species-name",
        type=str2bool,
        default=True,
        help="Combine species name with primary_voucher",
    )
    parser.add_argument(
        "--primary-voucher-column-name",
        "--name-of-pse-species-voucher",
        default="species_voucher_pse",
        help="Column name for the primary voucher identifier",
    )
    parser.add_argument(
        "--updated-voucher-column-name",
        "--name-of-upated-speces-voucher",
        default="species_voucher_new",
        help="Column name for the updated voucher identifier",
    )
    parser.add_argument(
        "--species-name-column",
        "--which-colum-is-species-name",
        default="organism",
        help="Column containing species names",
    )
    parser.add_argument(
        "--simple-csv-columns",
        "--which-volumns-you-want-for-simple-csv",
        default="LocusID,Length,Definition,organism,TaxonID,specimen_voucher,species_voucher_new,species_voucher_pse,isolate,strain",
        help="Columns to include in the simple output CSV",
    )
    parser.add_argument(
        "--generate-simple-csv",
        "--if-generate-simple-csv",
        type=str2bool,
        default=True,
        help="Generate simple CSV output",
    )
    parser.add_argument(
        "--generate-frequency-groups",
        "--if-generate-sorted-group",
        type=str2bool,
        default=True,
        help="Generate frequency group files (occurrences 2-8)",
    )
    parser.add_argument(
        "--combine-order",
        "--set-combine-order-for-species-voucher-new",
        default="species_name+pse",
        choices=["species_name+pse", "pse+species_name"],
        help="How to combine species name with voucher",
    )

    args = parser.parse_args(argv)

    _DEPRECATED_FLAGS = {
        "--which-columes-want-combine": "--columns-to-combine",
        "--which-volumn-write2-still-empty-species-voucher": "--fallback-column",
        "--if-species-voucher-combine-species-name": "--combine-species-name",
        "--name-of-pse-species-voucher": "--primary-voucher-column-name",
        "--name-of-upated-speces-voucher": "--updated-voucher-column-name",
        "--which-colum-is-species-name": "--species-name-column",
        "--which-volumns-you-want-for-simple-csv": "--simple-csv-columns",
        "--if-generate-sorted-group": "--generate-frequency-groups",
        "--set-combine-order-for-species-voucher-new": "--combine-order",
    }
    check_argv = {hyphenate(a.split("=", 1)[0]) for a in (argv if argv else sys.argv)}
    for old, new in _DEPRECATED_FLAGS.items():
        if old in check_argv:
            warnings.warn(f"{old} is deprecated, use {new} instead", DeprecationWarning, stacklevel=2)

    columns_order = [c.strip() for c in args.columns_to_combine.split(",") if c.strip()]

    combine_order = "pse_only" if not args.combine_species_name else args.combine_order

    log_file_path = args.log_file.strip()
    if not log_file_path:
        os.makedirs(args.out, exist_ok=True)
        log_file_path = os.path.join(args.out, "update_species_voucher.log")

    build_species_vouchers(
        file_path=args.input,
        output_dir=args.out,
        if_generate_simple_csv=args.generate_simple_csv,
        if_generate_sorted_group=args.generate_frequency_groups,
        combine_order=combine_order,
        if_write_haplotype=args.fill_haplotype,
        columns_order=columns_order,
        col_for_empty_fill=args.fallback_column,
        primary_voucher_column_name=args.primary_voucher_column_name,
        name_updated=args.updated_voucher_column_name,
        species_name_column=args.species_name_column,
        simple_csv_columns=args.simple_csv_columns,
        normalize_column_names=args.normalize_column_names,
        quiet=args.quiet,
        log_file=log_file_path,
    )


if __name__ == "__main__":
    main()

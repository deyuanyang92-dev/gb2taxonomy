#!/usr/bin/env python3
"""
Species-Gene Organizer (refactored)
===================================
Groups gene assignment results by species_voucher, one row per specimen,
with gene-type LocusID columns and metadata summaries.
"""

from __future__ import annotations

import argparse
import logging
import os
import re
import sys
import time
import warnings
from collections import Counter
from dataclasses import dataclass, field
from typing import Any

import pandas as pd

from g2t._argparse import ArgumentParser, hyphenate
from g2t.genes import GENE_ORDER, GENOME_TYPES, MITO_TYPES, PLASTID_TYPES
from g2t.utils import StepResult, read_table

logger = logging.getLogger(__name__)

# Default parent -> children propagation map (single source of truth for API and CLI).
_DEFAULT_GENE_INCLUDES: dict[str, list[str]] = {
    "18-28s": ["18s", "28s", "its1-its2"],
    # a genome record fills every gene column of its compartment (columns missing from gene_order are skipped)
    "mtgenome": [g for g in MITO_TYPES if g not in GENOME_TYPES],
    "plastome": [g for g in PLASTID_TYPES if g not in GENOME_TYPES],
}


def _default_gene_includes() -> dict[str, list[str]]:
    return {k: list(v) for k, v in _DEFAULT_GENE_INCLUDES.items()}


@dataclass
class OrganizeConfig:
    group_column: str = "species_voucher_new"
    first_col_name: str = "species_voucher_new"
    second_col_name: str = "organism"

    gene_order: list[str] = field(default_factory=lambda: list(GENE_ORDER))

    metadata_mode: str = "first_nonempty"

    meta_columns: list[str] = field(
        default_factory=lambda: [
            "Conflict",
            "match_source",
            "Original_match",
            "Conflict_reason",
            "Assignment_reason",
            "Class",
            "Order",
            "Family",
            "Genus",
            "PCR_primers",
            "geo_loc_name",
            "lat_lon",
            "collected_by",
            "identified_by",
            "altitude",
            "country",
            "collection_date",
            "isolate",
            "specimen_voucher",
            "type_material",
            "host",
            "habitat",
            "isolation_source",
            "culture_collection",
            "clone",
            "strain",
            "note",
        ]
    )

    extra_columns: list[str] = field(default_factory=list)

    # voucher_standardized / voucher_as_submitted / voucher_note after the organism column
    voucher_columns: bool = True

    mtgenome_prefer_nc: bool = False  # deprecated: same as refseq="refseq"
    # RefSeq copy (NC_) of a record that is in the table: "both" keeps both LocusIDs (original first),
    # "original" drops the RefSeq copy, "refseq" drops the source record
    refseq: str = "both"
    organize_18_28s: bool = True
    organize_mtgenome: bool = True
    organize_plastome: bool = True
    # drop gene columns that are empty in every row (an animal matrix has no plastid data); default keeps the
    # full, fixed column layout so that matrices of different taxa can be stacked
    drop_empty_gene_columns: bool = False
    # also write one matrix per value of this column (e.g. "Family") into <output dir>/by_<column>/,
    # plus _summary.csv; rows with an empty value go to unassigned_<column>.csv
    split_by: str = ""

    gene_includes: dict[str, list[str]] = field(default_factory=_default_gene_includes)

    tail_columns: list[str] = field(
        default_factory=lambda: [
            "TaxonID",
            "geo_loc_name",
            "lat_lon",
            "Ref1Authors",
            "Ref1Title",
            "Ref1Journal",
            "match_basis",
            "match_confidence",
            "match_evidence",
        ]
    )

    def get_mito_genes(self) -> list[str]:
        known_mito = set(MITO_TYPES) - {"mtgenome"}
        return [g for g in self.gene_order if g in known_mito]


def check_columns(df: pd.DataFrame, mandatory: list[str], optional: list[str] | None = None) -> bool:
    missing = [c for c in mandatory if c not in df.columns]
    if missing:
        logger.error(f"Missing required columns: {', '.join(missing)}")
        return False
    if optional:
        for c in optional:
            if c not in df.columns:
                df[c] = ""
    return True


def get_first_nonempty(series: pd.Series) -> str:
    for v in series:
        if pd.notna(v) and str(v).strip():
            return str(v).strip()
    return ""


def normalize_gene_name(gene: str) -> str:
    return gene.rstrip("#?")


def _is_refseq(locusid: str) -> bool:
    return "_" in str(locusid).split(".")[0]


def _base(acc: object) -> str:
    return str(acc).strip().split(".")[0].upper()


def apply_refseq(df: pd.DataFrame, config: OrganizeConfig) -> pd.DataFrame:
    """Pair RefSeq records with their source record (column refseq_source, read from the COMMENT by extract).

    A RefSeq row whose source is in the table takes the source's group value, so both land in one specimen
    row (otherwise the specimen is counted twice). Then config.refseq decides: "both" keeps both,
    "original" drops the RefSeq rows that have their source present, "refseq" drops the source rows.
    Adds column refseq_copies ("NC_x=SOURCE") on the rows of the pair. Returns the table (new object)."""
    mode = "refseq" if config.mtgenome_prefer_nc and config.refseq == "both" else config.refseq
    df = df.copy()
    df["refseq_copies"] = ""
    if "refseq_source" not in df.columns:
        return df
    row_of: dict[str, int] = {}  # base accession -> row position of the first non-RefSeq record
    for i, lid in enumerate(df["LocusID"].tolist()):
        if not pd.isna(lid) and not _is_refseq(str(lid)):
            row_of.setdefault(_base(lid), i)
    keys = df[config.group_column].tolist()
    lids = df["LocusID"].tolist()
    pairs: dict[int, list[str]] = {}
    drop: set[int] = set()
    for i, (lid, srcs) in enumerate(zip(lids, df["refseq_source"].tolist())):
        if pd.isna(lid) or not _is_refseq(str(lid)) or pd.isna(srcs) or not str(srcs).strip():
            continue
        found = [s for s in (x.strip().upper() for x in str(srcs).split(";")) if s in row_of]
        if not found:
            continue
        keys[i] = keys[row_of[found[0]]]
        for s in found:
            pairs.setdefault(i, []).append(f"{str(lid).strip()}={s}")
            pairs.setdefault(row_of[s], []).append(f"{str(lid).strip()}={s}")
            drop.add(row_of[s] if mode == "refseq" else i)
    if mode == "both":
        drop = set()
    df[config.group_column] = keys
    for i, p in pairs.items():
        df.iloc[i, df.columns.get_loc("refseq_copies")] = ";".join(dict.fromkeys(p))
    if drop:
        logger.info(f"--refseq {mode}: dropped {len(drop)} record(s) that have a RefSeq/source counterpart")
        df = df.drop(df.index[sorted(drop)])
    return df


def collect_locusids_per_gene(group: pd.DataFrame, config: OrganizeConfig) -> dict[str, str]:
    gene_order = config.gene_order
    gene_ids: dict[str, list[str]] = {g: [] for g in gene_order}

    # zip over the two columns: itertuples() builds a tuple of every column per row (slow with ~50 columns)
    for gene_type, locusid in zip(group["gene_type"], group["LocusID"]):
        if pd.isna(gene_type) or pd.isna(locusid):
            continue
        locusid = str(locusid).strip()
        if not locusid:
            continue
        raw_genes = [g.strip() for g in str(gene_type).split(",")]
        genes = [normalize_gene_name(g) for g in raw_genes]
        for gene in genes:
            if gene in gene_ids:
                gene_ids[gene].append(locusid)

    for gene in gene_order:
        gene_ids[gene] = list(dict.fromkeys(gene_ids[gene]))

    # RefSeq (NC_) first-in-order is not wanted: the original record comes first, its RefSeq copy after it
    for gene in gene_order:
        ids = gene_ids[gene]
        if any(i.upper().startswith(("NC_", "NG_", "NR_")) for i in ids):
            gene_ids[gene] = [i for i in ids if not _is_refseq(i)] + [i for i in ids if _is_refseq(i)]

    if config.organize_18_28s:
        _propagate_locusids(gene_ids, "18-28s", config.gene_includes.get("18-28s", []))
    if config.organize_mtgenome:
        _propagate_locusids(gene_ids, "mtgenome", _mtgenome_children(config))
    if config.organize_plastome:
        _propagate_locusids(gene_ids, "plastome", config.gene_includes.get("plastome", []))

    return {gene: ";".join(ids) for gene, ids in gene_ids.items()}


def _mtgenome_children(config: OrganizeConfig) -> list[str]:
    """Columns that receive mtgenome LocusIDs: ``gene_includes["mtgenome"]`` (``--mtgenome-includes``),
    by default every mitochondrial gene type."""
    given = config.gene_includes.get("mtgenome")
    return config.get_mito_genes() if given is None else list(given)


def _propagate_locusids(gene_ids: dict[str, list[str]], parent: str, children: list[str]) -> None:
    parent_ids = gene_ids.get(parent, [])
    if not parent_ids:
        return
    parent_set = set(parent_ids)
    for child in children:
        if child in gene_ids:
            child_set = set(gene_ids[child])
            combined = child_set | parent_set
            combined.discard("")
            # Preserve insertion order: child's original order first, then parent extras
            original = list(dict.fromkeys(gene_ids[child]))
            extras = [x for x in parent_ids if x not in child_set]
            gene_ids[child] = list(dict.fromkeys(original + extras))


def _format_gene_values(gene_vals: dict[str, set[str]]) -> str:
    active = {g: vs for g, vs in gene_vals.items() if vs}
    if not active:
        return ""

    all_vals = set()
    for vs in active.values():
        all_vals.update(vs)
    if not all_vals:
        return ""

    if len(all_vals) == 1:
        return next(iter(all_vals))

    val_sets = list(active.values())
    if all(vs == val_sets[0] for vs in val_sets):
        return ";".join(sorted(val_sets[0]))

    all_active_genes = set(active.keys())
    parts = []
    for val in sorted(all_vals):
        genes_with = sorted(g for g, vs in active.items() if val in vs)
        if set(genes_with) == all_active_genes:
            parts.append(val)
        else:
            parts.append(f"{','.join(genes_with)}:{val}")

    return ";".join(parts)


# Columns whose per-record value must not be reduced to "first non-empty record".
_ANY_TRUE_COLUMNS = ("Conflict",)
_LABELED_JOIN_COLUMNS = ("Conflict_reason", "Original_match", "Assignment_reason")
_TRUE_TOKENS = {"true", "t", "1", "yes", "y"}


def _any_true(series: pd.Series) -> str:
    """'True' if any record is truthy, 'False' if records exist but none is, '' if all empty."""
    seen = False
    for v in series:
        if pd.isna(v):
            continue
        text = str(v).strip()
        if not text:
            continue
        seen = True
        if text.lower() in _TRUE_TOKENS:
            return "True"
    return "False" if seen else ""


def _join_with_locusid(group: pd.DataFrame, col: str, sep: str = " | ") -> str:
    """Join the distinct non-empty values of *col*, each prefixed by the LocusID(s) carrying it.

    Example: ``"A1.1: coi | A2.1;A3.1: 16s,cox2"``. Without a LocusID column the bare values are joined.
    """
    lids = group["LocusID"] if "LocusID" in group.columns else None
    by_value: dict[str, list[str]] = {}
    for pos, v in enumerate(group[col]):
        if pd.isna(v):
            continue
        val = str(v).strip()
        if not val:
            continue
        ids = by_value.setdefault(val, [])
        if lids is not None:
            lid = lids.iloc[pos]
            lid = str(lid).strip() if pd.notna(lid) else ""
            if lid and lid not in ids:
                ids.append(lid)
    return sep.join(f"{';'.join(ids)}: {val}" if ids else val for val, ids in by_value.items())


def metadata_first_nonempty(group: pd.DataFrame, columns: list[str]) -> dict[str, str]:
    result: dict[str, str] = {}
    for col in columns:
        if col not in group.columns:
            result[col] = ""
        elif col in _ANY_TRUE_COLUMNS:
            result[col] = _any_true(group[col])
        elif col in _LABELED_JOIN_COLUMNS:
            result[col] = _join_with_locusid(group, col)
        else:
            result[col] = get_first_nonempty(group[col])
    return result


def metadata_all(group: pd.DataFrame, columns: list[str]) -> dict[str, str]:
    result = {}
    for col in columns:
        if col not in group.columns:
            result[col] = ""
            continue
        vals = set()
        for v in group[col]:
            if pd.notna(v) and str(v).strip():
                for part in str(v).split(";"):
                    part = part.strip()
                    if part:
                        vals.add(part)
        result[col] = ";".join(sorted(vals))
    return result


def metadata_per_gene(group: pd.DataFrame, gene_order: list[str], columns: list[str]) -> dict[str, str]:
    result = {}
    for col in columns:
        if col not in group.columns:
            result[col] = ""
            continue
        gene_vals: dict[str, set[str]] = {g: set() for g in gene_order}
        # column access by name: itertuples() renames columns that are not identifiers ("Depth (m)", "class")
        for gene_type, val in zip(group["gene_type"], group[col]):
            if pd.isna(gene_type):
                continue
            if pd.isna(val) or not str(val).strip():
                continue
            val_str = str(val).strip()
            genes = [normalize_gene_name(g.strip()) for g in str(gene_type).split(",")]
            for gene in genes:
                if gene in gene_vals:
                    gene_vals[gene].add(val_str)
        result[col] = _format_gene_values(gene_vals)
    return result


def metadata_advanced(group: pd.DataFrame, gene_locusids: dict[str, str], columns: list[str]) -> dict[str, str]:
    result = {}
    col_locusid_val: dict[str, dict[str, str]] = {col: {} for col in columns}
    for _, row in group.iterrows():
        locusid = str(row["LocusID"]).strip() if pd.notna(row["LocusID"]) else ""
        if not locusid:
            continue
        for col in columns:
            val = row[col] if col in group.columns else None
            if pd.isna(val) or not str(val).strip():
                continue
            val_str = str(val).strip()
            if locusid not in col_locusid_val[col]:
                col_locusid_val[col][locusid] = val_str
            elif val_str not in col_locusid_val[col][locusid]:
                col_locusid_val[col][locusid] += f";{val_str}"

    for col in columns:
        this_col_data = col_locusid_val.get(col, {})
        if not this_col_data:
            result[col] = ""
            continue

        gene_value_map: dict[str, set[str]] = {}
        for gene, locusids_str in gene_locusids.items():
            if not locusids_str:
                continue
            vals_for_gene: set[str] = set()
            for lid in locusids_str.split(";"):
                lid = lid.strip()
                if lid in this_col_data:
                    vals_for_gene.update(v.strip() for v in this_col_data[lid].split(";") if v.strip())
            if vals_for_gene:
                gene_value_map[gene] = vals_for_gene

        mapped_lids: set[str] = set()
        for locusids_str in gene_locusids.values():
            if locusids_str:
                mapped_lids.update(lid.strip() for lid in locusids_str.split(";"))
        orphan_vals: set[str] = set()
        for lid, val_str in this_col_data.items():
            if lid not in mapped_lids:
                orphan_vals.update(v.strip() for v in val_str.split(";") if v.strip())
        if orphan_vals:
            gene_value_map["_unlinked"] = orphan_vals

        formatted = _format_gene_values(gene_value_map)
        result[col] = formatted.replace("_unlinked:", "")

    return result


VOUCHER_COLUMNS = ["voucher_standardized", "voucher_as_submitted", "voucher_note"]


def voucher_summary(group: pd.DataFrame) -> dict[str, str]:
    """voucher_as_submitted: every distinct specimen_voucher of the specimen as found in GenBank;
    voucher_standardized: one normalised voucher (see g2t.curate.standardize_vouchers)."""
    from g2t.curate import standardize_vouchers

    submitted: list[str] = []
    if "specimen_voucher" in group.columns:
        for v in group["specimen_voucher"]:
            v = "" if pd.isna(v) else str(v).strip()
            if v and v.lower() != "nan" and v not in submitted:
                submitted.append(v)
    canon, consistent = standardize_vouchers(submitted)
    note = "" if consistent else "voucher forms differ beyond gene prefixes/separators; check"
    return {"voucher_standardized": canon, "voucher_as_submitted": "; ".join(submitted), "voucher_note": note}


def _joined_refseq_copies(group: pd.DataFrame) -> str:
    if "refseq_copies" not in group.columns:
        return ""
    vals = [p for v in group["refseq_copies"].dropna().astype(str) for p in v.split(";") if p.strip()]
    return ";".join(dict.fromkeys(vals))


def process_group(group: pd.DataFrame, config: OrganizeConfig) -> dict[str, Any]:
    out: dict[str, Any] = {}

    out[config.first_col_name] = group[config.group_column].iloc[0]

    if config.second_col_name in group.columns:
        # most frequent name of the specimen's records; all distinct names in organism_names when they differ
        names = group[config.second_col_name].dropna().astype(str).str.strip()
        names = names[names != ""]
        counts = names.value_counts(sort=True)
        out[config.second_col_name] = counts.index[0] if len(counts) else ""
        out["organism_names"] = "; ".join(counts.index) if len(counts) > 1 else ""
    else:
        out[config.second_col_name] = ""
        out["organism_names"] = ""

    if config.voucher_columns:
        out.update(voucher_summary(group))

    gene_locusids = collect_locusids_per_gene(group, config)
    for gene in config.gene_order:
        out[gene] = gene_locusids.get(gene, "")
    out["refseq_copies"] = _joined_refseq_copies(group)

    columns_to_process = list(config.meta_columns)
    if config.metadata_mode == "all":
        exclude = {config.group_column, config.second_col_name, "gene_type", "LocusID"} | set(config.gene_order)
        all_cols = [c for c in group.columns if c not in exclude]
        columns_to_process = all_cols

    existing_cols = [c for c in columns_to_process if c in group.columns]

    if config.metadata_mode == "all":
        meta_out = metadata_all(group, existing_cols)
    elif config.metadata_mode == "advanced":
        meta_out = metadata_advanced(group, gene_locusids, existing_cols)
    elif config.metadata_mode == "per_gene":
        meta_out = metadata_per_gene(group, config.gene_order, existing_cols)
    else:
        meta_out = metadata_first_nonempty(group, existing_cols)

    for col in columns_to_process:
        out[col] = meta_out.get(col, "")

    for col in config.tail_columns:
        if col not in out:
            if col in group.columns:
                out[col] = get_first_nonempty(group[col])
            else:
                out[col] = ""

    for col in config.extra_columns:
        if col not in out:
            if col in group.columns:
                out[col] = get_first_nonempty(group[col])
            else:
                out[col] = ""

    return out


def build_header(config: OrganizeConfig, sample_row: dict[str, Any]) -> list[str]:
    header = [config.first_col_name, config.second_col_name, "organism_names"]
    if config.voucher_columns:
        header.extend(VOUCHER_COLUMNS)
    header.extend(config.gene_order)
    header.append("refseq_copies")

    if config.metadata_mode == "all":
        exclude = set(header)
        meta_cols = [
            k for k in sample_row if k not in exclude and k not in config.tail_columns and k not in config.extra_columns
        ]
        header.extend(meta_cols)
    else:
        header.extend(config.meta_columns)

    header.extend(config.tail_columns)
    header.extend(config.extra_columns)
    return list(dict.fromkeys(header))


def _count_unlisted_genes(df: pd.DataFrame, gene_order: list[str]) -> dict[str, int]:
    """Count records (rows) per gene type that is not a column of *gene_order* (and so would be dropped)."""
    known = set(gene_order)
    counts: Counter = Counter()
    for gene_type, locusid in zip(df["gene_type"].tolist(), df["LocusID"].tolist()):
        if pd.isna(gene_type) or pd.isna(locusid) or not str(locusid).strip():
            continue
        genes = {normalize_gene_name(g.strip()) for g in str(gene_type).split(",")}
        genes.discard("")
        counts.update(g for g in genes if g not in known)
    return dict(counts)


def organize(input_file: str, output_file: str, config: OrganizeConfig | None = None) -> StepResult:
    """Run Step 4: organize genes by species."""
    if config is None:
        config = OrganizeConfig()

    start_time = time.monotonic()

    logger.info(f"Input: {input_file}")
    logger.info(f"Group column: {config.group_column}")
    logger.info(f"Metadata mode: {config.metadata_mode}")

    df = read_table(input_file)
    logger.info(f"Loaded {len(df)} records, {len(df.columns)} columns")

    mandatory = [config.group_column, config.second_col_name, "gene_type", "LocusID"]
    optional = config.meta_columns + config.tail_columns + config.extra_columns
    if not check_columns(df, mandatory, optional):
        missing = ", ".join(c for c in mandatory if c not in df.columns)
        return StepResult(
            success=False,
            output_file=output_file,
            elapsed=time.monotonic() - start_time,
            error=f"missing required columns in {input_file}: {missing}",
        )

    unlisted = _count_unlisted_genes(df, config.gene_order)
    if unlisted:
        detail = ", ".join(f"{g}={n}" for g, n in sorted(unlisted.items()))
        logger.warning(
            f"Gene types not in gene_order were dropped from the gene columns (records per gene type): {detail}. "
            f"Add them to gene_order (--gene-order) to keep them."
        )

    keys = df[config.group_column].tolist()
    lids = df["LocusID"].tolist()
    empty_positions = [i for i, k in enumerate(keys) if pd.isna(k) or not str(k).strip()]
    if empty_positions:
        logger.warning(
            f"Group column '{config.group_column}' has {len(empty_positions)} empty rows -> "
            f"each gets its own 'UNKNOWN_<LocusID>' row"
        )
        for i in empty_positions:
            lid = "" if pd.isna(lids[i]) else str(lids[i]).strip()
            keys[i] = f"UNKNOWN_{lid}" if lid else f"UNKNOWN_row{i + 1}"
        df[config.group_column] = keys

    df = apply_refseq(df, config)
    groups = df.groupby(config.group_column, sort=True)
    logger.info(f"Total groups: {groups.ngroups}")

    rows = []
    for _, group_df in groups:
        rows.append(process_group(group_df, config))

    if not rows:
        logger.error("No output rows generated")
        return StepResult(
            success=False,
            output_file=output_file,
            elapsed=time.monotonic() - start_time,
            error=f"no output rows (no records in {input_file})",
        )

    header = build_header(config, rows[0])
    out_df = pd.DataFrame(rows, columns=header)
    if config.drop_empty_gene_columns:
        empty = [g for g in config.gene_order if g in out_df and not out_df[g].astype(str).str.strip().any()]
        out_df = out_df.drop(columns=empty)
        header = list(out_df.columns)

    out_dir = os.path.dirname(output_file)
    if out_dir:
        os.makedirs(out_dir, exist_ok=True)
    out_df.to_csv(output_file, index=False)
    logger.info(f"Output: {output_file} ({len(out_df)} rows, {len(header)} columns)")

    if config.split_by:
        write_split(out_df, os.path.join(out_dir, f"by_{config.split_by}"), config.split_by, config.gene_order)

    gene_stats = []
    for gene in config.gene_order:
        if gene in out_df.columns:
            non_empty = out_df[gene].astype(str).apply(lambda x: x.strip() != "").sum()
            gene_stats.append(f"{gene}={non_empty}")
    logger.info(f"Gene coverage: {', '.join(gene_stats)}")

    elapsed = time.monotonic() - start_time
    return StepResult(success=True, output_file=output_file, rows=len(out_df), elapsed=elapsed)


def write_split(out_df: pd.DataFrame, split_dir: str, column: str, gene_order: list[str]) -> None:
    """One CSV per value of ``column`` plus ``_summary.csv`` (specimens, species, specimens per gene)."""
    if column not in out_df.columns:
        logger.warning(f"--split-by: no column '{column}' in the matrix; not split")
        return
    os.makedirs(split_dir, exist_ok=True)
    genes = [g for g in gene_order if g in out_df.columns]
    keys = out_df[column].fillna("").astype(str).str.strip().replace("", f"unassigned_{column}")
    rows = []
    for value, sub in out_df.groupby(keys, sort=True):
        sub.to_csv(os.path.join(split_dir, re.sub(r"[^\w.-]+", "_", value) + ".csv"), index=False)
        has = sub[genes].fillna("").astype(str).apply(lambda c: c.str.strip() != "")
        row = {column: value, "specimens": len(sub), "species": sub.iloc[:, 1].nunique()}
        row["specimens_2plus_genes"] = int((has.sum(axis=1) >= 2).sum())
        row.update({g: int(has[g].sum()) for g in genes})
        rows.append(row)
    summary = pd.DataFrame(rows).sort_values("specimens", ascending=False, kind="stable")
    summary.to_csv(os.path.join(split_dir, "_summary.csv"), index=False)
    logger.info(f"Split by {column}: {len(rows)} files -> {split_dir}")


def main(argv: list[str] | None = None) -> None:
    parser = ArgumentParser(
        description="Species-Gene Organizer: group gene assignments by species",
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )

    parser.add_argument("-i", "--input", required=True, help="Input file (CSV/TSV/Excel)")
    parser.add_argument("-o", "--output", default="organized_species_voucher.csv", help="Output filename")

    parser.add_argument(
        "--group-column",
        "--which-column-as-species-voucher",
        default="species_voucher_new",
        help="Column to group rows by",
    )
    parser.add_argument(
        "--first-column-name",
        "--first-row-name",
        default="species_voucher_new",
        help="Name for the first column in output",
    )
    parser.add_argument(
        "--second-column-name", "--second-row-name", default="organism", help="Name for the second column in output"
    )

    parser.add_argument(
        "--gene-order",
        "--rank-genes-order-in-rows",
        nargs="+",
        default=OrganizeConfig().gene_order,
        help="Gene types to include as columns, in order",
    )

    parser.add_argument(
        "--metadata-mode",
        "--write-metadata-mode",
        choices=["first_nonempty", "casual", "advanced", "per_gene", "all"],
        default="first_nonempty",
        help="How to aggregate metadata across rows",
    )

    # Hidden backward-compatible aliases (legacy yes/no flags)
    parser.add_argument("--write-metadata-first-nonempty", choices=["yes", "no"], default=None, help=argparse.SUPPRESS)
    parser.add_argument("--write-metadata-advanced", choices=["yes", "no"], default=None, help=argparse.SUPPRESS)
    parser.add_argument("--if-organize-all", choices=["yes", "no"], default=None, help=argparse.SUPPRESS)

    parser.add_argument(
        "--metadata-columns",
        "--mustbe-meta-data-list",
        nargs="+",
        default=OrganizeConfig().meta_columns,
        help="Metadata columns to include in output (default: OrganizeConfig.meta_columns)",
    )
    parser.add_argument(
        "--extra-columns",
        "--extra-information-write-in",
        nargs="*",
        default=[],
        help="Additional columns to append to output",
    )

    parser.add_argument(
        "--refseq",
        choices=["both", "original", "refseq"],
        default="both",
        help="RefSeq (NC_) copy and its source record: both = keep both LocusIDs in the specimen row (default), "
        "original = drop the RefSeq copy, refseq = drop the source record",
    )
    parser.add_argument(
        "--mtgenome-prefer-nc",
        "--mtgenome-dupli-write-nc",
        choices=["yes", "no"],
        default="no",
        help="deprecated: use --refseq refseq",
    )
    parser.add_argument(
        "--drop-empty-gene-columns",
        action="store_true",
        help="leave out gene columns that are empty in every row (default: all gene columns, fixed layout)",
    )
    parser.add_argument(
        "--split-by",
        default="",
        metavar="COLUMN",
        help="Also write one matrix per value of COLUMN (e.g. Family, Order) into by_<COLUMN>/ with _summary.csv",
    )
    parser.add_argument(
        "--organize-18-28s-separately",
        "--if-organize-18-28s-into-seprate",
        choices=["yes", "no"],
        default="yes",
        help="Propagate 18-28s LocusIDs to sub-gene columns",
    )
    parser.add_argument(
        "--organize-mtgenome-separately",
        "--if-organize-mtgenomes-into-sep",
        choices=["yes", "no"],
        default="yes",
        help="Propagate mtgenome LocusIDs to sub-gene columns",
    )
    parser.add_argument(
        "--mtgenome-includes",
        nargs="*",
        default=None,
        help="Gene columns that receive the accession of a mitogenome (default: every mitochondrial gene column)",
    )

    args = parser.parse_args(argv)

    _DEPRECATED_FLAGS = {
        "--which-column-as-species-voucher": "--group-column",
        "--first-row-name": "--first-column-name",
        "--second-row-name": "--second-column-name",
        "--rank-genes-order-in-rows": "--gene-order",
        "--write-metadata-mode": "--metadata-mode",
        "--mustbe-meta-data-list": "--metadata-columns",
        "--extra-information-write-in": "--extra-columns",
        "--mtgenome-dupli-write-nc": "--mtgenome-prefer-nc",
        "--if-organize-18-28s-into-seprate": "--organize-18-28s-separately",
        "--if-organize-mtgenomes-into-sep": "--organize-mtgenome-separately",
    }
    if args.mtgenome_prefer_nc.lower() == "yes":
        logger.warning("--mtgenome-prefer-nc yes is deprecated; use --refseq refseq")
    check_argv = {hyphenate(a.split("=", 1)[0]) for a in (argv if argv else sys.argv)}
    for old, new in _DEPRECATED_FLAGS.items():
        if old in check_argv:
            warnings.warn(f"{old} is deprecated, use {new} instead", DeprecationWarning, stacklevel=2)

    # Backward-compatible mode mapping
    if args.if_organize_all == "yes":
        metadata_mode = "all"
    elif args.write_metadata_advanced == "yes":
        metadata_mode = "advanced"
    elif args.write_metadata_first_nonempty == "no":
        metadata_mode = "per_gene"
    elif args.metadata_mode:
        metadata_mode = "first_nonempty" if args.metadata_mode == "casual" else args.metadata_mode
    else:
        metadata_mode = "first_nonempty"

    gene_includes = _default_gene_includes()
    if args.mtgenome_includes:
        gene_includes["mtgenome"] = [g.strip().lower() for g in args.mtgenome_includes]

    config = OrganizeConfig(
        group_column=args.group_column,
        first_col_name=args.first_column_name,
        second_col_name=args.second_column_name,
        gene_order=args.gene_order,
        metadata_mode=metadata_mode,
        meta_columns=args.metadata_columns,
        extra_columns=args.extra_columns or [],
        mtgenome_prefer_nc=(args.mtgenome_prefer_nc.lower() == "yes"),
        refseq=args.refseq,
        organize_18_28s=(args.organize_18_28s_separately.lower() == "yes"),
        organize_mtgenome=(args.organize_mtgenome_separately.lower() == "yes"),
        gene_includes=gene_includes,
        drop_empty_gene_columns=args.drop_empty_gene_columns,
        split_by=args.split_by,
    )

    result = organize(args.input, args.output, config)

    if not result.success:
        sys.exit(1)


if __name__ == "__main__":
    main()

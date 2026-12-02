"""Shared utilities for the g2t pipeline."""

from __future__ import annotations

import argparse
import os
import re
import unicodedata
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import pandas as pd


@dataclass
class StepResult:
    """Standardized result object returned by each pipeline step."""

    success: bool
    output_file: str
    rows: int = 0
    elapsed: float = 0.0
    error: str = ""  # why the step failed (shown by the pipeline); empty on success


class G2TError(Exception):
    """Base exception for g2t pipeline."""

    pass


class UnsupportedFormatError(G2TError):
    """Raised when input file format is not supported."""

    pass


class PipelineStepError(G2TError):
    """Raised when a pipeline step encounters an unrecoverable error."""

    pass


def str2bool(x: Any) -> bool:
    if isinstance(x, bool):
        return x
    s = str(x).strip().lower()
    if s in ("yes", "true", "t", "1", "y", "on"):
        return True
    if s in ("no", "false", "f", "0", "n", "off"):
        return False
    raise argparse.ArgumentTypeError(f"Boolean value expected, got: {x!r}")


def sanitize_string(s: Any) -> str:
    if s is None:
        return ""
    try:
        if pd.isna(s):
            return ""
    except (ValueError, TypeError):
        pass
    s = str(s).strip()
    if not s:
        return ""
    s = unicodedata.normalize("NFKC", s)
    s = s.replace("'", "").replace('"', "")
    s = s.replace("(", "").replace(")", "")
    s = s.replace("　", " ")
    s = s.replace(" ", "_")
    s = re.sub(r"[<>:./\\|?*]+", "_", s)
    s = re.sub(r"_+", "_", s).strip("_")
    return str(s)


def safe_concat(a: Any, b: Any) -> str:
    sa = sanitize_string(a)
    sb = sanitize_string(b)
    if sa and sb:
        return f"{sa}_{sb}"
    return sa or sb


def read_table(file_path: str) -> pd.DataFrame:
    ext = os.path.splitext(file_path)[1].lower()
    if ext in (".xlsx", ".xls"):
        return pd.read_excel(file_path, dtype=str, keep_default_na=False, na_values=[""])
    # only an empty cell is missing: "NA"/"None"/"null" are real text (e.g. a voucher or gene name)
    elif ext in (".tsv", ".txt"):
        return pd.read_csv(file_path, sep="\t", dtype=str, keep_default_na=False, na_values=[""])
    else:
        return pd.read_csv(file_path, dtype=str, keep_default_na=False, na_values=[""])


def write_csv(df: pd.DataFrame, path: str) -> None:
    os.makedirs(os.path.dirname(path) or ".", exist_ok=True)
    df.to_csv(path, index=False, encoding="utf-8")


def parse_interval(interval_str: str) -> tuple[int | None, int | None]:
    """'150:50000' -> (150, 50000); '150:' / ':500' open-ended; '', 'none', 'all' -> (None, None).
    Raises ValueError for non-numeric bounds or lo > hi."""
    if interval_str is None or str(interval_str).strip().lower() in ("", "none", "all"):
        return None, None
    interval_str = str(interval_str)
    sep = ":" if ":" in interval_str else ","
    parts = interval_str.split(sep, 1)
    try:
        lo = int(parts[0]) if parts[0].strip() else None
        hi = int(parts[1]) if len(parts) > 1 and parts[1].strip() else None
    except ValueError:
        raise ValueError(f"invalid length range '{interval_str}' (expected e.g. 150:50000)") from None
    if lo is not None and hi is not None and lo > hi:
        raise ValueError(f"invalid length range '{interval_str}': lower bound > upper bound")
    return lo, hi


def length_in_range(length_val: Any, range_str: str) -> bool:
    if not range_str or range_str.lower() in ("none", "all"):
        return True
    lo, hi = parse_interval(range_str)
    try:
        val = int(length_val)
    except (ValueError, TypeError):
        return True
    if lo is not None and val < lo:
        return False
    return not (hi is not None and val > hi)


def is_valid_output(path: str | Path) -> bool:
    p = Path(path)
    return p.exists() and p.is_file() and p.stat().st_size > 0


def col_key(s: str) -> str:
    return s.lower().replace(" ", "_")


def resolve_col(df: pd.DataFrame, name: str, lookup: dict[str, str] | None = None) -> str | None:
    if name in df.columns:
        return name
    if lookup is None:
        lookup = {col_key(c): c for c in df.columns}
    k = col_key(name)
    if k in lookup:
        return lookup[k]
    alt = name.replace("_", " ")
    if alt in df.columns:
        return alt
    k2 = col_key(alt)
    return lookup.get(k2)


def build_col_lookup(df: pd.DataFrame) -> dict[str, str]:
    return {col_key(c): c for c in df.columns}


# placeholders submitted instead of a voucher ('n/d', 's.n.', 'no voucher', 'FCO:n./d.'); a value with digits is kept
_PLACEHOLDER = re.compile(
    r"^(?:.*:)?\s*(?:n\.?\s*/?\s*d\.?|s\.?\s*n\.?|n/?a|none|nil|unknown|unvouchered|not available|"
    r"no voucher|without voucher|not vouchered|voucher not available)\s*$",
    re.IGNORECASE,
)


def is_blank_value(v, specimen_voucher: bool = False) -> bool:
    """True for NA, empty and punctuation-only strings and placeholders without a digit (n/d, s.n., no voucher).
    For specimen_voucher=True also any value without a digit: an institution code alone (BRLU) names no
    specimen. Isolate, strain and haplotype labels without digits ('AA', 'C') are kept."""
    if pd.isna(v):
        return True
    text = str(v).strip()
    if not any(ch.isalnum() for ch in text):
        return True
    if any(ch.isdigit() for ch in text):
        return False
    return specimen_voucher or bool(_PLACEHOLDER.match(text))

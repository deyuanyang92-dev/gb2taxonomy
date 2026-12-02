"""Review 2026-12-02: classify rerun vs stale verify snapshots; cite output columns vs curate fields."""
from __future__ import annotations

import pandas as pd

from g2t._classify import tables
from g2t.cite import CURATE_COLUMNS
from g2t.curate import detect_columns
from g2t.verify import restore_annotation

SNAPSHOTS = ("assigned_genes_types_all", "unmatched_sequences", "record_status")


def test_classify_rerun_drops_stale_annotation_snapshots(tmp_path):
    for k in SNAPSHOTS:
        (tmp_path / f"{k}.csv").write_text("a\nnew\n")
        (tmp_path / f"{k}.annotation.csv").write_text("a\nOLD\n")
    tables._clean_outputs(str(tmp_path))
    assert not list(tmp_path.glob("*.annotation.csv"))
    # verify's restore must now have nothing stale to copy back
    assert restore_annotation(tmp_path) == []


def test_every_annotation_snapshot_is_cleaned():
    """restore_annotation's table list must stay inside CLASSIFY_OUTPUTS."""
    for k in SNAPSHOTS:
        assert f"{k}.annotation.csv" in tables.CLASSIFY_OUTPUTS


def test_cite_output_columns_map_to_curate_fields():
    m = detect_columns(pd.DataFrame(columns=CURATE_COLUMNS))
    for c in ("accession", "Ref1Title", "Ref1Authors", "Ref1Journal"):
        assert m[c] == c, m

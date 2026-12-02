"""Regressions for the confirmed findings of the agy review (2026-12-02): A-001, A-004, A-008, A-011."""

import numpy as np
import pandas as pd

from g2t import download as dl
from g2t import runlog, verdict
from g2t.verify import read_status


def test_a001_verdict_combine_blast_row_without_lca_does_not_crash():
    blast = pd.DataFrame([
        {"accession": "A1.1", "gene": "COI", "gate": "actionable", "blast_lca_best_pident": 99.0,
         "blast_lca_taxon": "Annelida", "blast_lca_rank": "phylum"},
        {"accession": "B1.1", "gene": "COI", "gate": "no_hit", "blast_lca_best_pident": np.nan},
    ])
    verdict.combine(blast=blast)  # was: ValueError: could not convert string to float: ''


def test_a004_read_accession_file_bom_and_nz_prefix(tmp_path):
    f = tmp_path / "a.txt"
    f.write_bytes(b"\xef\xbb\xbfOQ729920.1\nNZ_CP012345.1\nNZ_JAAB010000001.1\nNC_012345.1\nMT877120\n")
    assert dl.read_accession_file(str(f)) == ["OQ729920.1", "NZ_CP012345.1", "NZ_JAAB010000001.1",
                                              "NC_012345.1", "MT877120"]


def test_a011_redact_underscore_api_key():
    r = runlog.redact_argv(["g2t-download", "--api_key", "S1", "--api_key=S2", "--api-key", "S3", "-k", "S4"])
    assert not {"S1", "S2", "S3", "S4"} & set(r)
    assert "--api_key=***" in r
    r = runlog.redact_argv(["x", "--api", "S5", "--api-k=S6", "--all"])
    assert r == ["x", "--api", "***", "--api-k=***", "--all"]


def test_a008_read_status_keeps_empty_gene_type_as_empty(tmp_path):
    (tmp_path / "record_status.csv").write_text("ACCESSION,status,gene_type\nA1.1,filtered,\nB1.1,assigned,NA\n")
    t = read_status(tmp_path)
    assert list(t["gene_type"]) == ["", "NA"]  # not NaN -> "nan"

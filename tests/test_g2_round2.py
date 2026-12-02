"""Second Gemini review (2026-12-02): fixes checked against facts. G2-id in each docstring."""
from __future__ import annotations

from g2t.runlog import redact_argv


def test_redact_api_key():
    """G2-010: the API key must not reach the run log or provenance."""
    assert redact_argv(["-t", "X", "-k", "SECRET", "-o", "d"]) == ["-t", "X", "-k", "***", "-o", "d"]
    assert redact_argv(["--api-key=SECRET"]) == ["--api-key=***"]
    assert redact_argv(["--api-key", "SECRET", "--gene", "coi"]) == ["--api-key", "***", "--gene", "coi"]
    assert redact_argv(["-kSECRET"]) == ["-k***"]


def test_six_frames_ignores_invalid_characters():
    """G2-005: a gap or stray letter must not raise TranslationError."""
    from g2t.protein_check import six_frames

    out = six_frames("ATG" * 40 + "-?O" + "GCT" * 40)
    assert len(out) == 6


def test_genetic_code_flatworm_echinoderm_9():
    """G2-001: NCBI Taxonomy gives code 9 to Platyhelminthes and Echinodermata."""
    from g2t.protein_check import genetic_code

    rec = ("LOCUS x\n  ORGANISM  Schistosoma mansoni\n            Eukaryota; Metazoa; Platyhelminthes; Trematoda.\n"
           "REFERENCE 1\n")
    assert genetic_code(rec) == 9
    assert genetic_code(rec.replace("Platyhelminthes; Trematoda", "Annelida")) == 5
    assert genetic_code('  /transl_table=5\n' + rec) == 5


def test_restore_annotation(tmp_path):
    """G2-002: --no-verify restores the pre-verify tables."""
    from g2t.verify import restore_annotation

    (tmp_path / "record_status.annotation.csv").write_text("a\n1\n")
    (tmp_path / "record_status.csv").write_text("a\n2\n")
    assert restore_annotation(tmp_path) == ["record_status"]
    assert (tmp_path / "record_status.csv").read_text() == "a\n1\n"
    assert restore_annotation(tmp_path / "none") == []

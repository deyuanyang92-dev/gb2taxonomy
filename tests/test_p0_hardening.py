"""P0 hardening (agy review 2026-12-02): early run record, step manifest for --resume, --verbose,
data-only gene dictionaries, numpy declared."""

from __future__ import annotations

import json
import logging
import sys
from pathlib import Path

import pytest
from Bio import Entrez

from g2t import extract as ex
from g2t import runlog
from g2t._classify.genedict import read_gene_dict_file
from g2t._extract import taxonomy as _tax
from g2t._pipeline import run
from g2t.manifest import StepManifest

EXAMPLE = Path(__file__).resolve().parents[1] / "examples" / "haplotaxidae" / "haplotaxidae.gb"


@pytest.fixture
def offline(monkeypatch):
    def blocked(*a, **k):
        raise OSError("network access is blocked in tests")

    monkeypatch.setattr(_tax, "_taxonomy", ex.TaxonomyService())
    monkeypatch.setitem(sys.modules, "ete3", None)
    monkeypatch.setattr(Entrez, "efetch", blocked)
    monkeypatch.setattr(Entrez, "sleep_between_tries", 0)


def test_run_record_status_success_and_manifest(tmp_path, offline):
    res = run(input_files=[str(EXAMPLE)], output_dir=str(tmp_path), quiet=True)
    assert res.success
    prov = json.loads((tmp_path / "g2t_run.json").read_text())
    assert prov["status"] == "success" and prov["finished"]
    steps = json.loads((tmp_path / ".g2t_steps.json").read_text())["steps"]
    assert {"1", "2", "3", "3b", "4"} <= set(steps)


def test_run_record_exists_when_a_step_raises(tmp_path, offline, monkeypatch):
    def boom(**kw):
        raise RuntimeError("step blew up")

    monkeypatch.setattr("g2t.classify.classify", boom)
    with pytest.raises(RuntimeError):
        run(input_files=[str(EXAMPLE)], output_dir=str(tmp_path), quiet=True)
    prov = json.loads((tmp_path / "g2t_run.json").read_text())
    assert prov["status"] == "failed" and "step blew up" in prov["error"]
    assert prov["inputs"][0]["sha256"]  # inputs are recorded from the start


def test_run_record_marks_ctrl_c(tmp_path, offline, monkeypatch):
    def stop(**kw):
        raise KeyboardInterrupt

    monkeypatch.setattr("g2t.classify.classify", stop)
    with pytest.raises(KeyboardInterrupt):
        run(input_files=[str(EXAMPLE)], output_dir=str(tmp_path), quiet=True)
    assert json.loads((tmp_path / "g2t_run.json").read_text())["status"] == "interrupted"


def test_resume_reruns_a_step_whose_output_was_edited(tmp_path, offline):
    run(input_files=[str(EXAMPLE)], output_dir=str(tmp_path), quiet=True)
    final = tmp_path / "gb_metadata" / "final.csv"
    final.write_text(final.read_text() + "\n")  # any change, same non-empty file
    again = run(input_files=[str(EXAMPLE)], output_dir=str(tmp_path), quiet=True, resume=True)
    log = "\n".join(again.log)
    assert "Step 1: --resume cannot reuse" in log
    assert final.read_text() != "" and "Step 1 done" in log


def test_resume_without_manifest_runs_again(tmp_path, offline):
    run(input_files=[str(EXAMPLE)], output_dir=str(tmp_path), quiet=True)
    (tmp_path / ".g2t_steps.json").unlink()
    again = run(input_files=[str(EXAMPLE)], output_dir=str(tmp_path), quiet=True, resume=True)
    assert "no manifest entry" in "\n".join(again.log)


def test_resume_unchanged_still_skips(tmp_path, offline):
    run(input_files=[str(EXAMPLE)], output_dir=str(tmp_path), quiet=True)
    again = run(input_files=[str(EXAMPLE)], output_dir=str(tmp_path), quiet=True, resume=True)
    assert "Step 1 skipped (resume)" in "\n".join(again.log)
    assert "Step 4 skipped (resume)" in "\n".join(again.log)


def test_manifest_detects_input_change(tmp_path):
    a, b = tmp_path / "a.csv", tmp_path / "b.csv"
    a.write_text("x\n1\n")
    b.write_text("y\n")
    m = StepManifest(tmp_path / "m.json")
    m.record(7, b, [(a, False)])
    assert StepManifest(tmp_path / "m.json").why_not(7, b, [(a, False)]) is None
    a.write_text("x\n2\n")
    assert "input" in StepManifest(tmp_path / "m.json").why_not(7, b, [(a, False)])


def test_verbose_logs_debug(tmp_path):
    lg = logging.getLogger("g2t.testverbose")
    rl = runlog.start("g2t.testverbose", "g2t-x", tmp_path / "v.log", console=False, verbose=True)
    lg.debug("detail line")
    rl.close()
    assert "detail line" in (tmp_path / "v.log").read_text(encoding="utf-8")
    rl = runlog.start("g2t.testverbose", "g2t-x", tmp_path / "q.log", console=False)
    lg.debug("hidden detail")
    rl.close()
    assert "hidden detail" not in (tmp_path / "q.log").read_text(encoding="utf-8")


def test_pipeline_cli_accepts_verbose():
    import shutil
    import subprocess

    exe = shutil.which("g2t")
    if exe is None:
        pytest.skip("g2t console script not installed")
    for cmd in ("run", "download"):
        out = subprocess.run([exe, cmd, "--help"], capture_output=True, text=True).stdout
        assert "--verbose" in out, cmd


@pytest.mark.parametrize("name,text", [
    ("d.yaml", "coi:\n  - cox1\n  - co1\nmygene: 'a, b'\n"),
    ("d.json", '{"gene_dict": {"coi": ["cox1", "co1"], "mygene": "a, b"}}'),
])
def test_gene_dict_yaml_json(tmp_path, name, text):
    f = tmp_path / name
    f.write_text(text)
    d = read_gene_dict_file(str(f))
    assert d["coi"] == ["cox1", "co1"] and d["mygene"] == ["a", "b"]


def test_gene_dict_py_is_warned(tmp_path):
    f = tmp_path / "d.py"
    f.write_text("gene_dict = {'x': ['y']}\n")
    with pytest.warns(UserWarning, match="executed as code"):
        assert read_gene_dict_file(str(f)) == {"x": ["y"]}


def test_numpy_declared():
    text = (Path(__file__).resolve().parents[1] / "pyproject.toml").read_text(encoding="utf-8")
    deps = text.split("dependencies = [", 1)[1].split("]", 1)[0]
    assert '"numpy' in deps

"""`g2t` lists every command, dispatches `g2t <command>`, and keeps the old option spellings."""

from __future__ import annotations

from pathlib import Path

import pytest

from g2t import _cli

tomllib = pytest.importorskip("tomllib")  # Python >= 3.11

ROOT = Path(__file__).resolve().parents[1]


def _scripts() -> dict[str, str]:
    data = tomllib.loads((ROOT / "pyproject.toml").read_text(encoding="utf-8"))
    return data["project"]["scripts"]


def test_every_console_script_is_a_listed_command():
    listed = {f"g2t-{name}": f"g2t._cli:{fn}" for name, fn, _g, _s in _cli.COMMANDS if name != "run"}
    scripts = {k: v for k, v in _scripts().items() if k != "g2t"}
    assert scripts == listed


@pytest.mark.parametrize("argv", [[], ["--help"], ["-h"]])
def test_overview_lists_all_commands(argv, capsys):
    assert _cli.main_pipeline(argv) == 0
    out = capsys.readouterr()
    for name, *_ in _cli.COMMANDS:
        assert f"\n  {name} " in out.out
    assert "g2t download -t" in out.out
    assert "ete3" not in out.out + out.err


@pytest.mark.parametrize("doc", ["README.md", "USAGE.md", "USAGE.en.md"])
def test_docs_list_every_command(doc):
    """Every command appears in the module tables of the manuals (5 were missing until 2026-12-10)."""
    text = (ROOT / doc).read_text(encoding="utf-8")
    missing = [f"g2t-{name}" for name, *_ in _cli.COMMANDS if name != "run" and f"`g2t-{name}`" not in text]
    assert not missing, f"{doc} does not mention {missing}"


def test_attrib_is_marked_experimental():
    summary = {name: s for name, _fn, _g, s in _cli.COMMANDS}["attrib"]
    assert "experimental" in summary


def test_subcommand_dispatches_to_its_entry(monkeypatch):
    seen = {}
    monkeypatch.setattr(_cli, "main_download", lambda argv: seen.setdefault("argv", argv) and 0)
    _cli.main_pipeline(["download", "-t", "Priapulidae", "-n"])
    assert seen["argv"] == ["-t", "Priapulidae", "-n"]


def test_help_command(monkeypatch):
    seen = {}
    monkeypatch.setattr(_cli, "main_verify", lambda argv: seen.setdefault("argv", argv) and 0)
    _cli.main_pipeline(["help", "verify"])
    assert seen["argv"] == ["--help"]


def test_unknown_command_exits_2(capsys):
    with pytest.raises(SystemExit) as e:
        _cli.main_pipeline(["donwload"])
    assert e.value.code == 2
    assert "unknown command 'donwload'" in capsys.readouterr().err


def _run_kwargs(monkeypatch, argv):
    import g2t._pipeline as pl
    from g2t.utils import StepResult

    seen = {}

    def fake_run(**kw):
        seen.update(kw)
        r = StepResult(success=True, output_file="x", rows=0)
        r.output_dir, r.steps_completed, r.elapsed, r.log = "out", [], 0.0, []
        return r

    monkeypatch.setattr(pl, "run", fake_run)
    _cli.main_pipeline(argv)
    return seen


@pytest.mark.parametrize("prefix", [[], ["run"]])
def test_new_and_old_option_spellings_agree(monkeypatch, tmp_path, prefix):
    monkeypatch.chdir(tmp_path)  # "-o out" is relative; the CLI writes out/g2t-run.log into cwd
    base = [*prefix, "-i", "a.gb", "-o", "out", "--quiet"]
    new = _run_kwargs(
        monkeypatch,
        base + ["--skip-extract", "--max-tasks", "3", "--reconcile-min-confidence", "high", "--split-by", "Family"],
    )
    old = _run_kwargs(
        monkeypatch,
        base + ["--skip_extract", "--max_tasks", "3", "--reconcile_min_confidence", "high", "--split_by", "Family"],
    )
    assert new == old
    assert new["skip_extract"] and new["max_tasks"] == 3 and new["reconcile_min_confidence"] == "high"
    plain = _run_kwargs(monkeypatch, base)
    assert not plain["skip_extract"] and plain["max_tasks"] == 1 and plain["reconcile_min_confidence"] == "medium"


def test_no_ete3_warning(monkeypatch, caplog, capsys):
    import sys

    monkeypatch.setitem(sys.modules, "ete3", None)
    _cli.check_dependencies()
    assert "ete3" not in caplog.text + capsys.readouterr().err

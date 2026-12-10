"""Regression test for the repo-pollution gate in conftest.py."""

import subprocess

import pytest

from tests.conftest import _is_cache, repo_untracked_snapshot


def test_is_cache_skips_tool_caches():
    assert _is_cache("src/g2t/__pycache__/x.pyc")
    assert _is_cache(".coverage")
    assert _is_cache(".claude/tasks.md")
    assert not _is_cache("Hesionidae_gb/_records.sqlite")
    assert not _is_cache("out/g2t-run.log")


def test_snapshot_sees_new_untracked_and_ignored_files(tmp_path):
    try:
        subprocess.run(["git", "init", "-q", str(tmp_path)], check=True, capture_output=True)
    except (OSError, subprocess.CalledProcessError):
        pytest.skip("git not available")
    (tmp_path / ".gitignore").write_text("*.log\n")
    before = repo_untracked_snapshot(tmp_path)
    assert before == {".gitignore"}
    (tmp_path / "Taxon.dl.log").write_text("x")
    (tmp_path / "Taxon_gb").mkdir()
    (tmp_path / "Taxon_gb" / "a.gb").write_text("x")
    after = repo_untracked_snapshot(tmp_path)
    assert after - before == {"Taxon.dl.log", "Taxon_gb/a.gb"}

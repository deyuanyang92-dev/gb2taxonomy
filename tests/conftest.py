import pandas as pd
import pytest


@pytest.fixture
def sample_csv(tmp_path):
    """Create a minimal 3-row CSV with standard g2t columns."""
    csv_path = tmp_path / "sample.csv"
    df = pd.DataFrame(
        {
            "LocusID": ["LOC1", "LOC2", "LOC3"],
            "ACCESSION": ["ACC1", "ACC2", "ACC3"],
            "Definition": [
                "cytochrome oxidase subunit I",
                "16S ribosomal RNA",
                "18S ribosomal RNA",
            ],
            "Length": ["650", "550", "1800"],
            "MoleculeType": ["genomic DNA", "genomic DNA", "genomic DNA"],
            "organism": ["Species alpha", "Species beta", "Species gamma"],
            "gene_type": ["coi", "16s", "18s"],
        }
    )
    df.to_csv(csv_path, index=False)
    return str(csv_path)


@pytest.fixture
def sample_df(sample_csv):
    """Return the sample CSV as a DataFrame."""
    return pd.read_csv(sample_csv, dtype=str)


# --------------------------------------------------------------------------
# Repo-pollution gate: the test suite must not leave files in the repository.
# Snapshot untracked + ignored paths before and after the session; any new
# path (outside caches) fails the run. Pre-existing drafts are not flagged.
# Tests must write only under tmp_path / tmp_path_factory.
# --------------------------------------------------------------------------
import subprocess  # noqa: E402
from pathlib import Path  # noqa: E402

_REPO = Path(__file__).resolve().parent.parent
_CACHE_PARTS = ("__pycache__", ".pytest_cache", ".mypy_cache", ".ruff_cache", ".egg-info", ".claude/")
_CACHE_NAMES = (".coverage", "coverage.xml")
_SNAPSHOT_KEY = "_g2t_repo_snapshot"


def _is_cache(path: str) -> bool:
    name = path.rstrip("/").rsplit("/", 1)[-1]
    return any(p in path for p in _CACHE_PARTS) or name.startswith(_CACHE_NAMES)


def repo_untracked_snapshot(repo: Path = _REPO) -> "set[str] | None":
    """Untracked and ignored paths in *repo* (caches excluded); None if git is unavailable."""
    try:
        out = subprocess.run(
            ["git", "-C", str(repo), "status", "--porcelain", "--ignored", "-uall", "-z"],
            capture_output=True, text=True, check=True, timeout=60,
        ).stdout
    except (OSError, subprocess.SubprocessError):
        return None
    paths = set()
    for entry in out.split("\0"):
        if entry[:2] in ("??", "!!") and not _is_cache(entry[3:]):
            paths.add(entry[3:])
    return paths


def pytest_sessionstart(session):
    setattr(session.config, _SNAPSHOT_KEY, repo_untracked_snapshot())


def pytest_sessionfinish(session, exitstatus):
    before = getattr(session.config, _SNAPSHOT_KEY, None)
    if before is None:
        return
    after = repo_untracked_snapshot()
    new = sorted((after or set()) - before)
    if new:
        tr = session.config.pluginmanager.get_plugin("terminalreporter")
        msg = (
            "Repo pollution: tests created files inside the repository (write to tmp_path instead):\n  "
            + "\n  ".join(new)
        )
        if tr is not None:
            tr.write_line(msg, red=True, bold=True)
        else:
            print(msg)
        session.exitstatus = 1

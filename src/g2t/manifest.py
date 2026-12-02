"""Step manifest of a pipeline run: which step finished, what it wrote and from which inputs.

``g2t --resume`` used to trust any non-empty output file. A step now counts as done only when the
manifest (``OUT/.g2t_steps.json``) holds an entry whose output still has the recorded SHA-256 and whose
inputs still have the recorded fingerprints. A crash in the middle of a step leaves no entry, so the
step runs again; an edited or replaced input invalidates the steps that were built from it.
"""

from __future__ import annotations

import hashlib
import json
import time
from collections.abc import Sequence
from pathlib import Path

VERSION = 1


def sha256_file(path: str | Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def fingerprint(path: str | Path, *, quick: bool = False) -> str | None:
    """SHA-256 of a file; ``quick`` (large raw inputs) uses size and mtime. None when it is missing."""
    p = Path(path)
    if not p.is_file():
        return None
    if quick:
        st = p.stat()
        return f"{st.st_size}:{st.st_mtime_ns}"
    return sha256_file(p)


class StepManifest:
    def __init__(self, path: str | Path):
        self.path = Path(path)
        self.steps: dict[str, dict] = {}
        try:
            data = json.loads(self.path.read_text(encoding="utf-8"))
            if data.get("version") == VERSION and isinstance(data.get("steps"), dict):
                self.steps = data["steps"]
        except (OSError, ValueError, AttributeError):
            pass

    def _inputs(self, inputs: Sequence[tuple[str | Path, bool]]) -> dict[str, str | None]:
        return {str(Path(p)): fingerprint(p, quick=q) for p, q in inputs}

    def why_not(self, step: str | int, output: str | Path, inputs: Sequence[tuple[str | Path, bool]]) -> str | None:
        """None when the recorded step is still valid, else the reason it has to run again."""
        e = self.steps.get(str(step))
        if not e:
            return "no manifest entry (step not finished by this version)"
        if e.get("output") != str(Path(output)) or fingerprint(output) != e.get("output_sha256"):
            return "output changed or missing since it was written"
        if e.get("inputs") != self._inputs(inputs):
            return "an input changed since the step ran"
        return None

    def record(self, step: str | int, output: str | Path, inputs: Sequence[tuple[str | Path, bool]]) -> None:
        self.steps[str(step)] = {
            "output": str(Path(output)),
            "output_sha256": fingerprint(output),
            "inputs": self._inputs(inputs),
            "finished": time.strftime("%Y-%m-%dT%H:%M:%S%z"),
        }
        self.save()

    def save(self) -> None:
        tmp = self.path.with_name(self.path.name + ".tmp")
        tmp.write_text(json.dumps({"version": VERSION, "steps": self.steps}, indent=1), encoding="utf-8")
        tmp.replace(self.path)

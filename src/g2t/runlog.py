"""Run logs for g2t commands: a log file in the output directory plus time-stamped console lines.

Modelled on GetOrganelle's get_org.log.txt: every run starts with a header (program version, Python and
Biopython versions, the exact command, working directory, start time), then one time-stamped line per
step, and ends with the elapsed time and the exit status. Runs are appended to the same file, so the
file is the history of the output directory.
"""

from __future__ import annotations

import logging
import os
import platform
import shlex
import sys
import time
from pathlib import Path

FORMAT = "%(asctime)s - %(levelname)s: %(message)s"
DATEFMT = "%Y-%m-%d %H:%M:%S"


class RunLog:
    """Handlers of one run on ``logger``; ``close()`` writes the footer and detaches them."""

    def __init__(
        self, logger: logging.Logger, handlers: list[logging.Handler], path: Path | None, old: tuple[int, bool]
    ):
        self.logger = logger
        self.handlers = handlers
        self.path = path
        self._old = old
        self.t0 = time.monotonic()

    def elapsed(self) -> str:
        s = int(time.monotonic() - self.t0)
        return f"{s // 3600}h {s % 3600 // 60}m {s % 60}s" if s >= 3600 else f"{s // 60}m {s % 60}s"

    def to_file(self, line: str) -> None:
        """Write a line to the log file only (for results the caller prints to stdout itself)."""
        rec = self.logger.makeRecord(self.logger.name, logging.INFO, __file__, 0, "%s", (line,), None)
        for h in self.handlers:
            if isinstance(h, logging.FileHandler):
                h.handle(rec)

    def close(self, status: str = "finished") -> None:
        self.logger.info("%s, elapsed %s%s", status, self.elapsed(), f" (log: {self.path})" if self.path else "")
        for h in self.handlers:
            self.logger.removeHandler(h)
            h.close()
        self.logger.setLevel(self._old[0])
        self.logger.propagate = self._old[1]


_SECRET_FLAGS = ("-k", "--api-key", "--api_key")  # the parser also accepts the underscore spelling


def _is_key_abbrev(a: str) -> bool:
    """argparse accepts a unique prefix of an option: --api, --api-k, --api_ke all mean --api-key."""
    n = a.replace("_", "-")
    return n.startswith("--ap") and "=" not in n and "--api-key".startswith(n)


def redact_argv(argv: list[str]) -> list[str]:
    """argv with the value of -k / --api-key replaced by ***, so a log or provenance file can be shared."""
    out: list[str] = []
    hide = False
    for a in argv:
        if hide:
            out.append("***")
            hide = False
        elif a in _SECRET_FLAGS or _is_key_abbrev(a):
            out.append(a)
            hide = True
        elif a.startswith("--ap") and "=" in a and _is_key_abbrev(a.split("=", 1)[0]):
            out.append(a.split("=", 1)[0] + "=***")
        elif a.startswith("-k") and len(a) > 2 and not a.startswith("--"):
            out.append("-k***")
        else:
            out.append(a)
    return out


def command_line() -> str:
    """The command as typed (program name and arguments), shell-quoted; the API key is hidden."""
    return shlex.join([os.path.basename(sys.argv[0] or "g2t")] + redact_argv(sys.argv[1:]))


def header_lines(prog: str) -> list[str]:
    from g2t import RELEASE

    try:
        import Bio

        bio = f"Biopython {Bio.__version__}"
    except Exception:  # noqa: BLE001 - the header must never break a run
        bio = "Biopython not found"
    return [
        f"{prog} {RELEASE} (gb2taxonomy, https://github.com/deyuanyang92-dev/gb2taxonomy)",
        f"Python {platform.python_version()}  {bio}  {platform.system()} {platform.release()}",
        f"command: {command_line()}",
        f"working directory: {os.getcwd()}",
    ]


def start(
    logger_name: str,
    prog: str,
    log_file: str | Path | None,
    quiet: bool = False,
    console: bool = True,
    verbose: bool = False,
) -> RunLog:
    """Attach a console handler (stderr; warnings only with ``quiet``) and, with ``log_file``, a file
    handler (appended) to ``logger_name``, and write the run header. The logger does not propagate while
    the run lasts, so a root handler set up elsewhere does not print every line twice."""
    lg = logging.getLogger(logger_name)
    old = (lg.level, lg.propagate)
    level = logging.DEBUG if verbose else logging.INFO  # --verbose: DEBUG lines on the console and in the file
    lg.setLevel(level)
    lg.propagate = False
    fmt = logging.Formatter(FORMAT, DATEFMT)
    handlers: list[logging.Handler] = []
    if console:
        ch = logging.StreamHandler(sys.stderr)
        ch.setLevel(logging.WARNING if quiet else level)
        ch.setFormatter(fmt)
        handlers.append(ch)
    path = None
    if log_file:
        path = Path(log_file)
        path.parent.mkdir(parents=True, exist_ok=True)
        new = not path.exists() or path.stat().st_size == 0
        fh = logging.FileHandler(path, mode="a", encoding="utf-8")
        fh.setLevel(level)
        fh.setFormatter(fmt)
        if not new and fh.stream is not None:
            fh.stream.write("\n" + "=" * 100 + "\n")
        handlers.append(fh)
    for h in handlers:
        lg.addHandler(h)
    for line in header_lines(prog):
        lg.info(line)
    if path:
        lg.info("log file: %s", path)
    return RunLog(lg, handlers, path, old)

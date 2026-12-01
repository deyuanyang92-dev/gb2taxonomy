"""One option spelling for every g2t command.

Long options are registered and shown in --help with hyphens (`--max-tasks`).
The older underscore spelling (`--max_tasks`, `--max_tasks=4`) is still
accepted on the command line: it is rewritten to the hyphen form before
argparse sees it, so old scripts keep working. The attribute name on the
parsed namespace is unchanged (`args.max_tasks`).
"""

from __future__ import annotations

import argparse
import sys
from collections.abc import Sequence
from typing import Any


def hyphenate(option: str) -> str:
    """`--a_b` -> `--a-b`; short options and non-options are returned as they are."""
    if option.startswith("--") and len(option) > 2:
        return "--" + option[2:].replace("_", "-")
    return option


class ArgumentParser(argparse.ArgumentParser):
    """argparse.ArgumentParser with hyphenated long options; accepts underscores too."""

    def add_argument(self, *name_or_flags: str, **kwargs: Any) -> argparse.Action:  # type: ignore[override]
        if name_or_flags and name_or_flags[0].startswith("-"):
            seen: list[str] = []
            for flag in (hyphenate(f) for f in name_or_flags):
                if flag not in seen:
                    seen.append(flag)
            name_or_flags = tuple(seen)
        return super().add_argument(*name_or_flags, **kwargs)

    def _hyphenate_argv(self, args: Sequence[str]) -> list[str]:
        known = [s for s in self._option_string_actions if s.startswith("--")]
        out: list[str] = []
        rest = False
        for tok in args:
            if rest or not tok.startswith("--") or "_" not in tok.split("=", 1)[0]:
                rest = rest or tok == "--"
                out.append(tok)
                continue
            name, eq, value = tok.partition("=")
            new = hyphenate(name)
            # rewrite only when it names (or abbreviates) a real option
            out.append(new + eq + value if any(k.startswith(new) for k in known) else tok)
        return out

    def parse_known_args(self, args=None, namespace=None):  # type: ignore[no-untyped-def, override]
        argv = sys.argv[1:] if args is None else list(args)
        return super().parse_known_args(self._hyphenate_argv(argv), namespace)

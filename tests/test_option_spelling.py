"""Every g2t command shows hyphenated long options and still accepts the underscore spelling."""

import re

import pytest

from g2t import _cli
from g2t._argparse import ArgumentParser, hyphenate

UNDERSCORE_OPT = re.compile(r"--[a-z][a-z0-9]*(?:_[a-z0-9]+)+")


def test_hyphenate():
    assert hyphenate("--max_tasks") == "--max-tasks"
    assert hyphenate("--max-tasks") == "--max-tasks"
    assert hyphenate("-o") == "-o"
    assert hyphenate("a_b") == "a_b"


def _parser():
    p = ArgumentParser(prog="x")
    p.add_argument("--max_tasks", type=int, default=1)
    p.add_argument("--second_column_name", "--second_row_name", default="o")
    p.add_argument("-o", "--output_dir")
    p.add_argument("--flag-x", action="store_true")
    return p


@pytest.mark.parametrize(
    "argv",
    [
        ["--max-tasks", "3", "--second-row-name", "z", "--flag-x"],
        ["--max_tasks", "3", "--second_row_name", "z", "--flag_x"],
        ["--max_tasks=3", "--second_column_name=z", "--flag_x"],
        ["--max_t", "3", "--second_row_name", "z", "--flag-x"],
    ],
)
def test_both_spellings_parse_alike(argv):
    a = _parser().parse_args(argv)
    assert (a.max_tasks, a.second_column_name, a.flag_x) == (3, "z", True)


def test_values_and_positionals_untouched():
    a = _parser().parse_args(["-o", "my_out_dir"])
    assert a.output_dir == "my_out_dir"


def test_unknown_underscore_option_still_errors():
    with pytest.raises(SystemExit):
        _parser().parse_args(["--no_such_option"])


@pytest.mark.parametrize("name", [c[0] for c in _cli.COMMANDS])
def test_help_shows_only_hyphen_options(name, capsys):
    with pytest.raises(SystemExit) as e:
        _cli.main_pipeline([name, "--help"])
    assert e.value.code == 0
    out = capsys.readouterr().out
    assert "usage:" in out
    assert not UNDERSCORE_OPT.findall(out), UNDERSCORE_OPT.findall(out)


def test_subcommand_accepts_old_underscore_option(capsys):
    from g2t.extract import main

    with pytest.raises(SystemExit) as e:
        main(["-i", "x.gb", "--max_tasks", "2", "--no_such_thing"])
    assert e.value.code == 2
    err = capsys.readouterr().err
    assert "unrecognized arguments: --no_such_thing" in err  # --max_tasks itself was accepted

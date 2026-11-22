"""Tests for g2t.lookup (central SQLite library queried by accession)."""

from __future__ import annotations

import csv
import json
import multiprocessing as mp
import os
import sqlite3
from pathlib import Path

import pytest

from g2t import lookup as lk


def _write(path: Path, header: list[str], rows: list[list[str]]) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(header)
        w.writerows(rows)
    return path


def make_dir(root: Path, runs=None, genomes=None, lit=None, mito=None, methods=None) -> Path:
    root.mkdir(parents=True, exist_ok=True)
    mito = (
        mito
        if mito is not None
        else [
            ["OZ1.1", "Sp a", "10", "x", "HiFi", "BS1"],
            ["OZ2.1", "Sp b", "11", "y", "HiFi", "BS1"],
            ["OZ9.2", "Sp c", "12", "z", "ONT", "BS9"],
        ]
    )
    _write(
        root / "ms" / "mitostats.csv",
        ["accession", "organism", "taxid", "seq_basis", "seq_platforms", "biosample"],
        mito,
    )
    methods = (
        methods
        if methods is not None
        else [
            ["OZ1.1", "Sp a", "PacBio", "long", "record", "hifiasm", "record"],
            ["OZ2.1", "Sp b", "PacBio", "long", "sra", "", ""],
            ["OZ9.2", "Sp c", "ONT", "long", "sra", "flye", "paper"],
        ]
    )
    _write(
        root / "methods_final.csv",
        ["accession", "organism", "platform", "seq_category", "platform_source", "assembler", "assembler_source"],
        methods,
    )
    runs = (
        runs
        if runs is not None
        else [
            ["OZ1.1", "ERR1", "BS1"],
            ["OZ1.1", "ERR2", "BS1"],
            ["OZ2.1", "ERR1", "BS1"],
            ["OZ9.2", "", "BS9"],
        ]
    )
    _write(root / "sra_runs.csv", ["accession", "run", "biosample"], runs)
    genomes = (
        genomes
        if genomes is not None
        else [
            ["OZ1.1", "GCA_1", "BS1"],
            ["OZ1.1", "GCA_1", "BS1"],
            ["OZ1.1", "GCA_2", "BS1"],
            ["OZ9.2", "", "BS9"],
        ]
    )
    _write(root / "genome_assemblies.csv", ["accession", "genome_assembly", "biosample"], genomes)
    lit = lit if lit is not None else [["OZ1.1", "111", "10.1/x", "flye", "note1"], ["OZ9.2", "", "", "", "none"]]
    _write(root / "litmethods.csv", ["accession", "lit_pmid", "lit_doi", "sra_assemblers", "lit_note"], lit)
    return root


@pytest.fixture
def con(tmp_path):
    c = lk.connect(tmp_path / "l.sqlite")
    yield c
    c.close()


# ---- Task 1
def test_db_path_precedence(monkeypatch, tmp_path):
    monkeypatch.delenv("G2T_LOOKUP_DB", raising=False)
    assert lk.db_path().name == "lookup.sqlite" and ".cache" in str(lk.db_path())
    monkeypatch.setenv("G2T_LOOKUP_DB", str(tmp_path / "env.sqlite"))
    assert lk.db_path() == tmp_path / "env.sqlite"
    assert lk.db_path(str(tmp_path / "arg.sqlite")) == tmp_path / "arg.sqlite"


def test_connect_creates_schema_and_is_idempotent(tmp_path):
    p = tmp_path / "sub" / "l.sqlite"
    lk.connect(p).close()
    c = lk.connect(p)
    names = {r[0] for r in c.execute("select name from sqlite_master where type='table'")}
    assert {"records", "runs", "genomes", "papers", "lit_checks", "sources"} <= names
    assert c.execute("pragma user_version").fetchone()[0] == lk.SCHEMA_VERSION
    c.close()


def test_newer_schema_refused(tmp_path):
    p = tmp_path / "l.sqlite"
    lk.connect(p).close()
    raw = sqlite3.connect(p)
    raw.execute("pragma user_version = 99")
    raw.commit()
    raw.close()
    with pytest.raises(LookupError):
        lk.connect(p)
    assert p.exists()


# ---- Task 2
def test_split_acc():
    assert lk.split_acc("OZ1.2") == ("OZ1", "2")
    assert lk.split_acc("OZ1") == ("OZ1", "")
    assert lk.split_acc(" OZ1.1 ") == ("OZ1", "1")


def test_ingest_records_merges_both_files(con, tmp_path):
    d = make_dir(tmp_path / "d")
    lk.ingest(con, d)
    row = json.loads(con.execute("select data from records where accession='OZ1' and version='1'").fetchone()[0])
    assert row["assembler"] == "hifiasm" and row["seq_basis"] == "x" and row["organism"] == "Sp a"


def test_missing_methods_final_is_a_note_not_an_error(con, tmp_path):
    d = make_dir(tmp_path / "d")
    (d / "methods_final.csv").unlink()
    rep = lk.ingest(con, d)
    assert any("methods_final" in n for n in rep.notes)
    assert con.execute("select count(*) from records").fetchone()[0] == 3


def test_header_less_csv_skipped(con, tmp_path):
    d = make_dir(tmp_path / "d")
    (d / "sra_runs.csv").write_text("")
    rep = lk.ingest(con, d)
    assert any("sra_runs" in s for s in rep.skipped)
    assert con.execute("select count(*) from runs").fetchone()[0] == 0


# ---- Task 3
def test_shared_run_belongs_to_both_accessions(con, tmp_path):
    lk.ingest(con, make_dir(tmp_path / "d"))
    got = {r[0] for r in con.execute("select accession from runs where run='ERR1'")}
    assert got == {"OZ1", "OZ2"}


def test_multiple_genomes_and_duplicate_rows_collapse(con, tmp_path):
    lk.ingest(con, make_dir(tmp_path / "d"))
    n = con.execute("select count(*) from genomes where accession='OZ1' and placeholder=0").fetchone()[0]
    assert n == 2


def test_placeholder_rows_kept_but_flagged(con, tmp_path):
    lk.ingest(con, make_dir(tmp_path / "d"))
    assert con.execute("select placeholder from runs where accession='OZ9'").fetchone()[0] == 1
    assert con.execute("select placeholder from genomes where accession='OZ9'").fetchone()[0] == 1


def test_reingest_replaces_whole_child_set(con, tmp_path):
    lk.ingest(con, make_dir(tmp_path / "d1"))
    d2 = make_dir(tmp_path / "d2", runs=[["OZ1.1", "ERR1", "BS1"]])
    future = os.stat(d2 / "sra_runs.csv").st_mtime + 100
    os.utime(d2 / "sra_runs.csv", (future, future))
    lk.ingest(con, d2)
    assert [r[0] for r in con.execute("select run from runs where accession='OZ1'")] == ["ERR1"]


def test_older_directory_does_not_overwrite_unless_forced(con, tmp_path):
    d1 = make_dir(tmp_path / "d1")
    lk.ingest(con, d1)
    d2 = make_dir(tmp_path / "d2", runs=[["OZ1.1", "ERRX", "BS1"]])
    old = os.stat(d1 / "sra_runs.csv").st_mtime - 1000
    os.utime(d2 / "sra_runs.csv", (old, old))
    rep = lk.ingest(con, d2)
    assert {r[0] for r in con.execute("select run from runs where accession='OZ1'")} == {"ERR1", "ERR2"}
    assert any("OZ1" in n for n in rep.notes)
    lk.ingest(con, d2, force=True)
    assert [r[0] for r in con.execute("select run from runs where accession='OZ1'")] == ["ERRX"]


def test_missing_table_keeps_stored_rows(con, tmp_path):
    lk.ingest(con, make_dir(tmp_path / "d1"))
    d2 = make_dir(tmp_path / "d2")
    (d2 / "litmethods.csv").unlink()
    rep = lk.ingest(con, d2)
    assert con.execute("select count(*) from papers where accession='OZ1'").fetchone()[0] == 1
    assert any("litmethods" in n for n in rep.notes)


def _ingest_worker(db, d):
    c = lk.connect(Path(db))
    lk.ingest(c, Path(d))
    c.close()


def test_concurrent_ingest(tmp_path):
    d = make_dir(tmp_path / "d")
    db = tmp_path / "l.sqlite"
    lk.connect(db).close()
    ps = [mp.Process(target=_ingest_worker, args=(str(db), str(d))) for _ in range(2)]
    for p in ps:
        p.start()
    for p in ps:
        p.join(60)
    assert all(p.exitcode == 0 for p in ps)
    c = lk.connect(db)
    assert c.execute("select count(*) from runs").fetchone()[0] == 4
    c.close()


# ---- Task 4
def test_bare_accession_returns_highest_version(con, tmp_path):
    d = make_dir(
        tmp_path / "d", mito=[["OZ1.1", "a", "1", "x", "p", "B"], ["OZ1.2", "a2", "1", "x", "p", "B"]], methods=[]
    )
    lk.ingest(con, d)
    r = lk.get(con, ["OZ1"])[0]
    assert r.found and r.record["version"] == "2"


def test_exact_version_missing_is_not_found(con, tmp_path):
    lk.ingest(con, make_dir(tmp_path / "d"))
    r = lk.get(con, ["OZ9.1"])[0]
    assert not r.found and "version not in library" in r.reason and "2" in r.reason
    assert not lk.get(con, ["NOPE.1"])[0].found


def test_reverse_lookup_by_run_returns_both_accessions(con, tmp_path):
    lk.ingest(con, make_dir(tmp_path / "d"))
    rs = lk.get(con, ["ERR1"], by="run")
    assert sorted(r.record["accession"] for r in rs) == ["OZ1", "OZ2"]
    assert [r.record["accession"] for r in lk.get(con, ["GCA_2"], by="gca")] == ["OZ1"]
    assert [r.record["accession"] for r in lk.get(con, ["111"], by="pmid")] == ["OZ1"]
    assert sorted(r.record["accession"] for r in lk.get(con, ["BS1"], by="biosample")) == ["OZ1", "OZ2"]


def test_tsv_226_runs_is_one_row(con, tmp_path):
    runs = [["OZ1.1", f"ERR{i}", "BS1"] for i in range(226)]
    lk.ingest(con, make_dir(tmp_path / "d", runs=runs))
    out = lk.format_tsv(lk.get(con, ["OZ1.1"])).splitlines()
    assert len(out) == 2
    hdr, row = out[0].split("\t"), out[1].split("\t")
    cell = dict(zip(hdr, row))
    assert cell["run_count"] == "226" and len(cell["runs_first3"].split("; ")) == 3
    assert len(lk.format_tsv(lk.get(con, ["OZ1.1"]), long=True).splitlines()) > 226


def test_never_looked_up_vs_none_found(con, tmp_path):
    lk.ingest(con, make_dir(tmp_path / "d"))
    assert "paper search: not done" in lk.format_text(lk.get(con, ["OZ2.1"])[0])
    assert "paper search: done, none found" in lk.format_text(lk.get(con, ["OZ9.2"])[0])
    assert "paper search: done, 1 paper" in lk.format_text(lk.get(con, ["OZ1.1"])[0])


def test_json_roundtrips(con, tmp_path):
    lk.ingest(con, make_dir(tmp_path / "d"))
    data = json.loads(lk.format_json(lk.get(con, ["OZ1.1", "ZZ.1"])))
    assert data[0]["found"] and not data[1]["found"]
    assert len(data[0]["runs"]) == 2


# ---- Task 5
def test_cli_ingest_then_get_text(tmp_path, capsys):
    d = make_dir(tmp_path / "d")
    db = str(tmp_path / "l.sqlite")
    assert lk.main(["ingest", str(d), "--db", db]) == 0
    assert lk.main(["OZ1.1", "--db", db]) == 0
    out = capsys.readouterr().out
    assert "OZ1.1" in out and "hifiasm" in out


def test_cli_batch_defaults_to_tsv(tmp_path, capsys):
    d = make_dir(tmp_path / "d")
    db = str(tmp_path / "l.sqlite")
    lk.main(["ingest", str(d), "--db", db])
    capsys.readouterr()
    lk.main(["OZ1.1", "OZ2.1", "--db", db])
    assert capsys.readouterr().out.startswith("query\t")


def test_cli_not_found_stderr_and_strict_exit(tmp_path, capsys):
    d = make_dir(tmp_path / "d")
    db = str(tmp_path / "l.sqlite")
    lk.main(["ingest", str(d), "--db", db])
    capsys.readouterr()
    assert lk.main(["NOPE.1", "--db", db]) == 0
    assert "NOPE.1" in capsys.readouterr().err
    assert lk.main(["NOPE.1", "--db", db, "--strict"]) == 1


def test_cli_stats_reports_counts_and_sources(tmp_path, capsys):
    d = make_dir(tmp_path / "d")
    db = str(tmp_path / "l.sqlite")
    lk.main(["ingest", str(d), "--db", db])
    capsys.readouterr()
    assert lk.main(["stats", "--db", db]) == 0
    out = capsys.readouterr().out
    assert "records" in out and "sra_runs.csv" in out


# ---- final-review fixes
def test_partial_newer_dir_keeps_stored_record_fields(con, tmp_path):
    a = make_dir(tmp_path / "a")
    lk.ingest(con, a)
    c = tmp_path / "c"
    make_dir(c)
    (c / "methods_final.csv").unlink()
    import os

    os.utime(c / "ms" / "mitostats.csv", (9e9, 9e9))
    lk.ingest(con, c)
    r = lk.get(con, ["OZ1.1"])[0]
    assert r.record["assembler"] == "hifiasm"


def test_runs_only_accession_is_found_by_accession(con, tmp_path):
    d = tmp_path / "d"
    d.mkdir()
    _write(d / "sra_runs.csv", ["accession", "run", "biosample"], [["MN1.1", "SRR9", "B"]])
    lk.ingest(con, d)
    r = lk.get(con, ["MN1.1"])[0]
    assert r.found and len(r.runs) == 1

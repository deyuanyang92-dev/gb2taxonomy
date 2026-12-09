"""g2t-lookup: one local SQLite library answering "what do we know about this accession?".

Ingests the g2t result CSVs (mitostats, methods_final, sra_runs, genome_assemblies, litmethods) into
``~/.cache/g2t/lookup.sqlite`` and answers queries by accession (or by run / biosample / GCA / PMID).
Step 1 only: no network access, result CSVs are never modified.
"""

from __future__ import annotations

import argparse
import csv
import json
import os
import sqlite3
import sys
import time
from dataclasses import dataclass, field
from pathlib import Path

from g2t._argparse import ArgumentParser

SCHEMA_VERSION = 1

_SCHEMA = """
CREATE TABLE IF NOT EXISTS sources(
  id INTEGER PRIMARY KEY, kind TEXT, path TEXT, mtime REAL, ingested_at TEXT, rows INTEGER);
CREATE TABLE IF NOT EXISTS records(
  accession TEXT, version TEXT, data TEXT, source_id INTEGER, PRIMARY KEY(accession, version));
CREATE TABLE IF NOT EXISTS runs(
  accession TEXT, version TEXT, run TEXT, placeholder INTEGER, data TEXT, source_id INTEGER,
  PRIMARY KEY(accession, version, run));
CREATE TABLE IF NOT EXISTS genomes(
  accession TEXT, version TEXT, gca TEXT, placeholder INTEGER, data TEXT, source_id INTEGER,
  PRIMARY KEY(accession, version, gca));
CREATE TABLE IF NOT EXISTS papers(
  accession TEXT, version TEXT, paper_id TEXT, placeholder INTEGER, data TEXT, source_id INTEGER,
  PRIMARY KEY(accession, version, paper_id));
CREATE TABLE IF NOT EXISTS lit_checks(
  accession TEXT, version TEXT, data TEXT, source_id INTEGER, PRIMARY KEY(accession, version));
CREATE INDEX IF NOT EXISTS runs_run ON runs(run);
CREATE INDEX IF NOT EXISTS genomes_gca ON genomes(gca);
CREATE INDEX IF NOT EXISTS papers_pid ON papers(paper_id);
"""

_CHILD = {  # table -> (csv file, entity-id column(s) in the CSV, entity column in the table)
    "runs": ("sra_runs.csv", ("run",), "run"),
    "genomes": ("genome_assemblies.csv", ("genome_assembly",), "gca"),
    "papers": ("litmethods.csv", ("lit_pmid", "lit_doi"), "paper_id"),
}


def db_path(arg: str | None = None) -> Path:
    if arg:
        return Path(arg).expanduser()
    env = os.environ.get("G2T_LOOKUP_DB")
    if env:
        return Path(env).expanduser()
    return Path.home() / ".cache" / "g2t" / "lookup.sqlite"


def connect(path: Path) -> sqlite3.Connection:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    con = sqlite3.connect(str(path), timeout=30, isolation_level=None)
    try:
        ver = con.execute("PRAGMA user_version").fetchone()[0]
        if ver > SCHEMA_VERSION:
            raise LookupError(f"{path} has schema v{ver}, newer than this g2t (v{SCHEMA_VERSION}); not touching it")
        con.execute("PRAGMA busy_timeout = 30000")
        con.execute("PRAGMA journal_mode = WAL")
        con.executescript(_SCHEMA)
        if ver < SCHEMA_VERSION:
            con.execute(f"PRAGMA user_version = {SCHEMA_VERSION}")
    except sqlite3.DatabaseError as exc:
        con.close()
        raise LookupError(f"{path} is not a usable lookup database ({exc}); not deleting it") from exc
    except LookupError:
        con.close()
        raise
    return con


def split_acc(acc: str) -> tuple[str, str]:
    acc = acc.strip()
    base, dot, ver = acc.rpartition(".")
    if dot and ver.isdigit():
        return base, ver
    return acc, ""


def _vkey(v: str) -> int:
    return int(v) if v.isdigit() else 0


@dataclass
class IngestReport:
    files: dict[str, int] = field(default_factory=dict)
    skipped: list[str] = field(default_factory=list)
    notes: list[str] = field(default_factory=list)


def _read_csv(path: Path) -> list[dict[str, str]] | None:
    """Rows of a CSV, or None when the file is empty / has no header."""
    with open(path, newline="", encoding="utf-8-sig") as fh:
        rd = csv.DictReader(fh)
        if not rd.fieldnames:
            return None
        return [{k: (v or "") for k, v in row.items() if k} for row in rd]


def _find(root: Path, *names: str) -> Path | None:
    for n in names:
        if (root / n).is_file():
            return root / n
    return None


def _add_source(con, kind: str, path: Path, rows: int) -> int:
    cur = con.execute(
        "INSERT INTO sources(kind,path,mtime,ingested_at,rows) VALUES(?,?,?,?,?)",
        (kind, str(path), path.stat().st_mtime, time.strftime("%Y-%m-%dT%H:%M:%S"), rows),
    )
    return int(cur.lastrowid or 0)


def _stored_mtime(con, table: str, acc: str, ver: str) -> float | None:
    r = con.execute(
        f"SELECT max(s.mtime) FROM {table} t JOIN sources s ON s.id=t.source_id WHERE t.accession=? AND t.version=?",
        (acc, ver),
    ).fetchone()
    return None if r is None or r[0] is None else float(r[0])


def _blocked(con, table, acc, ver, mtime, force, report) -> bool:
    if force:
        return False
    stored = _stored_mtime(con, table, acc, ver)
    if stored is not None and stored > mtime:
        report.notes.append(f"{acc}.{ver} {table}: stored data is newer than the file, kept (use --force)")
        return True
    return False


def _load(root: Path, kind: str, names: tuple[str, ...], report: IngestReport):
    p = _find(root, *names)
    if p is None:
        report.notes.append(f"{kind}: file not found in {root} (stored data untouched)")
        return None, None
    rows = _read_csv(p)
    if rows is None:
        report.skipped.append(f"{p.name}: empty or no header")
        return None, None
    return p, rows


def _ingest_records(con, root, force, report) -> None:
    mp, mrows = _load(root, "mitostats", ("ms/mitostats.csv", "mitostats.csv"), report)
    fp, frows = _load(root, "methods_final", ("methods_final.csv",), report)
    merged: dict[tuple[str, str], dict] = {}
    for rows in (mrows, frows):  # methods_final second: wins on shared columns
        for row in rows or []:
            if not row.get("accession"):
                continue
            key = split_acc(row["accession"])
            merged.setdefault(key, {}).update(row)
    if not merged:
        return
    sids = []
    for p, rows, kind in ((mp, mrows, "mitostats"), (fp, frows, "methods_final")):
        if p is not None:
            sids.append((_add_source(con, kind, p, len(rows)), p.stat().st_mtime))
            report.files[p.name] = len(rows)
    sid, mtime = max(sids, key=lambda t: t[1])
    for (acc, ver), data in merged.items():
        if _blocked(con, "records", acc, ver, mtime, force, report):
            continue
        if mp is None or fp is None:  # one layer missing: keep the stored fields of the other
            old = con.execute("SELECT data FROM records WHERE accession=? AND version=?", (acc, ver)).fetchone()
            if old:
                data = {**json.loads(old[0]), **data}
        con.execute(
            "INSERT OR REPLACE INTO records(accession,version,data,source_id) VALUES(?,?,?,?)",
            (acc, ver, json.dumps(data, ensure_ascii=False), sid),
        )


def _ingest_child(con, root, table, force, report) -> None:
    fname, idcols, idname = _CHILD[table]
    p, rows = _load(root, fname, (fname,), report)
    if p is None:
        return
    sid = _add_source(con, table, p, len(rows))
    report.files[p.name] = len(rows)
    mtime = p.stat().st_mtime
    groups: dict[tuple[str, str], dict[str, dict]] = {}
    checks: dict[tuple[str, str], dict] = {}
    for row in rows:
        if not row.get("accession"):
            continue
        key = split_acc(row["accession"])
        eid = next((row[c].strip() for c in idcols if row.get(c, "").strip()), "")
        groups.setdefault(key, {}).setdefault(eid, row)  # exact-id duplicates collapse, first wins
        if table == "papers":
            checks.setdefault(
                key, {k: v for k, v in row.items() if k.startswith("sra_") or k in ("method_source", "lit_note")}
            )
    for (acc, ver), ents in groups.items():
        if _blocked(con, table, acc, ver, mtime, force, report):
            continue
        con.execute(f"DELETE FROM {table} WHERE accession=? AND version=?", (acc, ver))
        for eid, row in ents.items():
            con.execute(
                f"INSERT INTO {table}(accession,version,{idname},placeholder,data,source_id) VALUES(?,?,?,?,?,?)",
                (acc, ver, eid, 0 if eid else 1, json.dumps(row, ensure_ascii=False), sid),
            )
        if table == "papers":
            con.execute(
                "INSERT OR REPLACE INTO lit_checks(accession,version,data,source_id) VALUES(?,?,?,?)",
                (acc, ver, json.dumps(checks[(acc, ver)], ensure_ascii=False), sid),
            )


def ingest(con: sqlite3.Connection, directory: Path, force: bool = False) -> IngestReport:
    root = Path(directory)
    report = IngestReport()
    for attempt in range(5):
        try:
            con.execute("BEGIN IMMEDIATE")
            break
        except sqlite3.OperationalError as exc:
            if "locked" not in str(exc) or attempt == 4:
                raise
            time.sleep(1 + attempt)
    try:
        _ingest_records(con, root, force, report)
        for table in _CHILD:
            _ingest_child(con, root, table, force, report)
        con.execute("COMMIT")
    except BaseException:
        con.execute("ROLLBACK")
        raise
    return report


# ---------------------------------------------------------------- query
@dataclass
class Result:
    query: str
    found: bool
    reason: str = ""
    record: dict = field(default_factory=dict)
    runs: list[dict] = field(default_factory=list)
    genomes: list[dict] = field(default_factory=list)
    papers: list[dict] = field(default_factory=list)
    lit_check: dict = field(default_factory=dict)

    def real(self, name: str, idkey: str) -> list[dict]:
        return [x for x in getattr(self, name) if not x.get("placeholder")]


def _children(con, table: str, acc: str, ver: str) -> list[dict]:
    out = []
    for eid, ph, data in con.execute(
        f"SELECT {_CHILD[table][2]},placeholder,data FROM {table} WHERE accession=? AND version=? ORDER BY rowid",
        (acc, ver),
    ):
        d = json.loads(data)
        d["id"], d["placeholder"] = eid, ph
        out.append(d)
    return out


def _build(con, query: str, acc: str, ver: str) -> Result:
    rec = {}
    row = con.execute("SELECT data FROM records WHERE accession=? AND version=?", (acc, ver)).fetchone()
    if row:
        rec = json.loads(row[0])
    rec["accession"], rec["version"] = acc, ver
    chk = con.execute("SELECT data FROM lit_checks WHERE accession=? AND version=?", (acc, ver)).fetchone()
    return Result(
        query,
        True,
        record=rec,
        runs=_children(con, "runs", acc, ver),
        genomes=_children(con, "genomes", acc, ver),
        papers=_children(con, "papers", acc, ver),
        lit_check=json.loads(chk[0]) if chk else {},
    )


def _versions(con, acc: str) -> list[str]:
    vs: set[str] = set()
    for t in ("records", "runs", "genomes", "papers"):
        vs.update(r[0] for r in con.execute(f"SELECT DISTINCT version FROM {t} WHERE accession=?", (acc,)))
    return sorted(vs, key=_vkey)


def _reverse(con, key: str, by: str) -> list[tuple[str, str]]:
    if by == "run":
        q, a = "SELECT DISTINCT accession,version FROM runs WHERE run=?", (key,)
    elif by == "gca":
        q, a = "SELECT DISTINCT accession,version FROM genomes WHERE gca=?", (key,)
    elif by == "pmid":
        q, a = "SELECT DISTINCT accession,version FROM papers WHERE paper_id=?", (key,)
    elif by == "biosample":
        hits = set()
        for acc, ver, data in con.execute("SELECT accession,version,data FROM records"):
            if key in [s.strip() for s in json.loads(data).get("biosample", "").replace(",", ";").split(";")]:
                hits.add((acc, ver))
        for t in ("runs", "genomes"):
            for acc, ver, data in con.execute(f"SELECT accession,version,data FROM {t}"):
                if json.loads(data).get("biosample") == key:
                    hits.add((acc, ver))
        return sorted(hits)
    else:
        raise ValueError(f"unknown --by {by!r}")
    return sorted(con.execute(q, a).fetchall())


def get(con: sqlite3.Connection, accessions: list[str], by: str = "accession") -> list[Result]:
    out: list[Result] = []
    for q in accessions:
        q = q.strip()
        if not q:
            continue
        if by != "accession":
            hits = _reverse(con, q, by)
            out.extend(_build(con, q, a, v) for a, v in hits) if hits else out.append(
                Result(q, False, "not in library")
            )
            continue
        acc, ver = split_acc(q)
        have = _versions(con, acc)
        if not have:
            out.append(Result(q, False, "not in library"))
        elif ver and ver not in have:
            out.append(Result(q, False, f"version not in library (stored: {', '.join(v or '-' for v in have)})"))
        else:
            out.append(_build(con, q, acc, ver if ver else have[-1]))
    return out


# ---------------------------------------------------------------- output
def _real(items: list[dict]) -> list[dict]:
    return [x for x in items if not x["placeholder"]]


def _paper_status(r: Result) -> str:
    if not r.lit_check and not r.papers:
        return "paper search: not done"
    n = len(_real(r.papers))
    return "paper search: done, none found" if n == 0 else f"paper search: done, {n} paper{'s' if n > 1 else ''}"


def _full_acc(r: Result) -> str:
    return str(r.record["accession"] + (f".{r.record['version']}" if r.record["version"] else ""))


def format_text(r: Result) -> str:
    if not r.found:
        return f"{r.query}: {r.reason}"
    rec = r.record
    runs, gen, pap = _real(r.runs), _real(r.genomes), _real(r.papers)
    lines = [f"{_full_acc(r)}  {rec.get('organism', '')}  (answered by version {rec['version'] or 'unversioned'})"]
    lines.append(
        f"  platform:  {rec.get('platform', '') or rec.get('seq_platforms', '')}"
        f" [{rec.get('platform_source', '')}] category={rec.get('seq_category', '')} basis={rec.get('seq_basis', '')}"
    )
    lines.append(
        f"  assembler: {rec.get('assembler', '')} [{rec.get('assembler_source', '')}]"
        f" basis={rec.get('assembler_basis', '')}"
    )
    lines.append(f"  genomes ({len(gen)}): " + "; ".join(g["id"] for g in gen))
    lines.append(f"  runs ({len(runs)}): " + "; ".join(x["id"] for x in runs[:5]) + (" ..." if len(runs) > 5 else ""))
    lines.append(f"  papers ({len(pap)}): " + "; ".join(p["id"] for p in pap))
    lines.append(f"  {_paper_status(r)}")
    if rec.get("fetched_at"):
        lines.append(f"  retrieved: GenBank record {rec['fetched_at']} (other layers: from cache, time not recorded)")
    return "\n".join(lines)


_TSV_COLS = [
    "query",
    "accession",
    "version",
    "organism",
    "platform",
    "seq_category",
    "assembler",
    "assembler_source",
    "run_count",
    "runs_first3",
    "genomes",
    "papers",
    "found",
    "note",
]


def _clean(s) -> str:
    return str(s).replace("\t", " ").replace("\n", " ")


def format_tsv(results: list[Result], long: bool = False) -> str:
    if long:
        rows = [["query", "accession", "version", "kind", "id", "data"]]
        for r in results:
            if not r.found:
                rows.append([r.query, "", "", "note", r.reason, ""])
                continue
            for kind, items in (("run", r.runs), ("genome", r.genomes), ("paper", r.papers)):
                for x in _real(items):
                    rows.append(
                        [
                            r.query,
                            r.record["accession"],
                            r.record["version"],
                            kind,
                            x["id"],
                            json.dumps(x, ensure_ascii=False),
                        ]
                    )
        return "\n".join("\t".join(_clean(c) for c in row) for row in rows)
    rows = [_TSV_COLS]
    for r in results:
        if not r.found:
            rows.append([r.query, "", "", "", "", "", "", "", "", "", "", "", "no", r.reason])
            continue
        rec = r.record
        runs = _real(r.runs)
        rows.append(
            [
                r.query,
                rec["accession"],
                rec["version"],
                rec.get("organism", ""),
                rec.get("platform", "") or rec.get("seq_platforms", ""),
                rec.get("seq_category", ""),
                rec.get("assembler", ""),
                rec.get("assembler_source", ""),
                str(len(runs)),
                "; ".join(x["id"] for x in runs[:3]),
                "; ".join(g["id"] for g in _real(r.genomes)),
                "; ".join(p["id"] for p in _real(r.papers)),
                "yes",
                _paper_status(r),
            ]
        )
    return "\n".join("\t".join(_clean(c) for c in row) for row in rows)


def format_json(results: list[Result]) -> str:
    return json.dumps([r.__dict__ for r in results], ensure_ascii=False, indent=1)


# ---------------------------------------------------------------- CLI
def _stats(con) -> str:
    lines = []
    for t in ("records", "runs", "genomes", "papers", "lit_checks"):
        n = con.execute(f"SELECT count(*) FROM {t}").fetchone()[0]
        extra = ""
        if t in ("runs", "genomes", "papers"):
            extra = f" (placeholders: {con.execute(f'SELECT count(*) FROM {t} WHERE placeholder=1').fetchone()[0]})"
        lines.append(f"{t}\t{n}{extra}")
    lines.append("sources (latest per file):")
    for path, mtime, at, rows in con.execute("SELECT path,mtime,ingested_at,rows FROM sources ORDER BY id"):
        lines.append(
            f"  {path}\trows={rows}\tfile_mtime={time.strftime('%Y-%m-%d', time.localtime(mtime))}\tingested={at}"
        )
    return "\n".join(lines)


def _report_fetch(rep) -> None:
    print(f"fetched: stored {len(rep.stored)}, not found at NCBI {len(rep.not_found)}, "
          f"incomplete {len(rep.failed)}" + (f" (files: {rep.out_dir})" if rep.out_dir else ""), file=sys.stderr)
    for acc, why in rep.failed.items():
        print(f"  incomplete {acc}: " + "; ".join(why) + " (stored data kept)", file=sys.stderr)
    for acc, layers in rep.kept_old.items():
        print(f"  kept stored {', '.join(layers)} of {acc}", file=sys.stderr)


def main(argv: list[str] | None = None) -> int:
    argv = list(sys.argv[1:] if argv is None else argv)
    ap = ArgumentParser(
        prog="g2t-lookup",
        description="Look up everything stored for a GenBank accession.\n"
        "  g2t-lookup ingest DIR [--force]   load a g2t result directory\n"
        "  g2t-lookup stats                  show library contents\n"
        "  g2t-lookup ACC [ACC ...]          query (-f FILE or - for a list)",
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    ap.add_argument("items", nargs="*", help="accessions, or: ingest DIR / stats")
    ap.add_argument("-f", "--file", help="file with one accession per line ('-' = stdin)")
    ap.add_argument("--db", help="library path (default $G2T_LOOKUP_DB or ~/.cache/g2t/lookup.sqlite)")
    ap.add_argument("--format", choices=["text", "tsv", "json"])
    ap.add_argument("--long", action="store_true", help="TSV: one row per run / genome / paper")
    ap.add_argument("--by", default="accession", choices=["accession", "run", "biosample", "gca", "pmid"])
    ap.add_argument("--strict", action="store_true", help="exit 1 if any query is not found")
    ap.add_argument("--force", action="store_true", help="ingest: overwrite newer stored data")
    ap.add_argument("--fetch", action="store_true",
                    help="download from NCBI / ENA / Europe PMC what the library does not have yet, then answer")
    ap.add_argument("--refresh", action="store_true",
                    help="fetch every queried accession again (a failed layer never replaces stored data); "
                    "implies --fetch")
    ap.add_argument("--max-age", type=float, metavar="DAYS",
                    help="fetch: cache entries older than DAYS are refetched (default: cache never expires)")
    ap.add_argument("--family", metavar="TAXON",
                    help="list the complete mitochondrial genomes of a taxon (family, genus, ...; name or taxid) from "
                         "NCBI summaries, no GenBank download; with --fetch also fetch the full layers for them")
    ap.add_argument("--all-mito", action="store_true",
                    help="--family: include partial / single-gene mitochondrial records")
    ap.add_argument("--quick", action="store_true",
                    help="--family: summary columns only; skip the header scan (sequencing platform, assembly "
                         "method, coverage, BioProject / BioSample / SRA, journal)")
    ap.add_argument("--scan", action="store_true",
                    help="header-only scan: all metadata of the records GenBank carries (source qualifiers, assembly "
                         "method, sequencing technology, BioProject/BioSample, every reference, comment) without "
                         "downloading sequences; accessions, or with --family; stored in the library")
    ap.add_argument("--source", default="ena,ncbi,ddbj", metavar="LIST",
                    help="--scan / --family: metadata sources in order of preference (default ena,ncbi,ddbj; core "
                         "fields from ENA in bulk, COMMENT / references / DBLINK from the NCBI header, DDBJ only for "
                         "records NCBI cannot deliver). 'ncbi' = the earlier NCBI-only scan. Proxy per source: "
                         "ENA and DDBJ direct, NCBI through the proxy (env G2T_PROXY_<ENA|NCBI|DDBJ>=direct|proxy)")
    ap.add_argument("--lock-timeout", type=float, default=600.0, metavar="SEC",
                    help="fetch: seconds to wait for another running --fetch (default 600)")
    a = ap.parse_args(argv)
    sources = tuple(x.strip().lower() for x in a.source.split(",") if x.strip())
    if not sources or any(x not in ("ena", "ncbi", "ddbj") for x in sources):
        ap.error("--source takes a comma list of ena, ncbi, ddbj")
    try:
        con = connect(db_path(a.db))
    except LookupError as exc:
        print(f"g2t-lookup: {exc}", file=sys.stderr)
        return 2
    try:
        if a.items[:1] == ["ingest"]:
            if len(a.items) != 2 or not Path(a.items[1]).is_dir():
                print("usage: g2t-lookup ingest DIR", file=sys.stderr)
                return 2
            rep = ingest(con, Path(a.items[1]), force=a.force)
            print("ingested: " + ", ".join(f"{k}={v}" for k, v in rep.files.items()))
            for s in rep.skipped:
                print(f"skipped: {s}", file=sys.stderr)
            for n in rep.notes:
                print(f"note: {n}", file=sys.stderr)
            return 0
        if a.items[:1] == ["stats"]:
            print(_stats(con))
            return 0
        queries = list(a.items)
        if a.family:
            from g2t import lookup_family

            try:
                tab, label = lookup_family.list_taxon(a.family, db_path(a.db).parent, all_mito=a.all_mito,
                                                      refresh=a.refresh,
                                                      max_age=None if a.max_age is None else a.max_age * 86400)
            except (ValueError, RuntimeError, OSError) as exc:
                print(f"g2t-lookup: {exc}", file=sys.stderr)
                return 2
            print(f"{label}: {len(tab)} {'mitochondrial records' if a.all_mito else 'complete mitogenomes'}",
                  file=sys.stderr)
            if not (a.fetch or a.refresh or a.scan):
                if not a.quick:
                    from g2t import lookup_scan

                    try:
                        tab, failed = lookup_scan.add_header_columns(
                            con, tab, max_age=None if a.max_age is None else a.max_age * 86400, refresh=False,
                            sources=sources)
                    except (RuntimeError, OSError) as exc:
                        print(f"g2t-lookup: header scan failed ({exc}); use --quick for the summary table only",
                              file=sys.stderr)
                        return 2
                    if failed:
                        print(f"no header for ({len(failed)}): " + ", ".join(failed), file=sys.stderr)
                print(tab.to_csv(sep="\t", index=False), end="")
                return 0
            queries = list(tab["accession"])
        if a.file:
            text = sys.stdin.read() if a.file == "-" else Path(a.file).read_text()
            queries += [ln.strip() for ln in text.splitlines() if ln.strip() and not ln.startswith("#")]
        if queries == ["-"]:
            queries = [ln.strip() for ln in sys.stdin if ln.strip()]
        if not queries:
            ap.print_help()
            return 2
        if a.scan:
            from g2t import lookup_scan

            if a.by != "accession":
                print("g2t-lookup: --scan works with accessions (or --family) only", file=sys.stderr)
                return 2
            try:
                tab, failed = lookup_scan.scan(con, queries, refresh=a.refresh, sources=sources,
                                               max_age=None if a.max_age is None else a.max_age * 86400)
            except (RuntimeError, OSError) as exc:
                print(f"g2t-lookup: scan failed: {exc}", file=sys.stderr)
                return 2
            print(tab.to_csv(sep="\t", index=False), end="")
            print(f"scanned {len(tab)} of {len(queries)} records", file=sys.stderr)
            if failed:
                print(f"not scanned ({len(failed)}): " + ", ".join(failed), file=sys.stderr)
            return 1 if (failed and a.strict) else 0
        res = get(con, queries, by=a.by)
        if (a.fetch or a.refresh) and a.by == "accession":
            todo = queries if a.refresh else [r.query for r in res if not r.found]
            if todo:
                from g2t import lookup_fetch  # lazy: the query path stays network-free

                try:
                    frep = lookup_fetch.fetch(con, db_path(a.db), todo, refresh=a.refresh,
                                              max_age=None if a.max_age is None else a.max_age * 86400,
                                              lock_timeout=a.lock_timeout)
                except (TimeoutError, OSError) as exc:
                    print(f"g2t-lookup: fetch failed: {exc}", file=sys.stderr)
                    return 2
                _report_fetch(frep)
                res = get(con, queries, by=a.by)
        elif a.fetch or a.refresh:
            print("g2t-lookup: --fetch / --refresh work with --by accession only", file=sys.stderr)
            return 2
        fmt = a.format or ("text" if len(queries) == 1 and a.by == "accession" else "tsv")
        if fmt == "text":
            print("\n\n".join(format_text(r) for r in res))
        elif fmt == "json":
            print(format_json(res))
        else:
            print(format_tsv(res, long=a.long))
        missing = [r.query for r in res if not r.found]
        if missing:
            print(f"not found ({len(missing)}): " + ", ".join(missing), file=sys.stderr)
        return 1 if (missing and a.strict) else 0
    finally:
        con.close()


if __name__ == "__main__":
    sys.exit(main())

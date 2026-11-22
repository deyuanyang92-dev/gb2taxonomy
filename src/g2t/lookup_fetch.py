"""Network side of g2t-lookup: fetch what is missing for accessions and put it in the library.

``fetch`` (a) resolves the accessions at NCBI, (b) downloads the GenBank records, (c) runs the same stages as the
g2t pipeline per accession (SRA runs, genome assemblies of the BioSample, literature), (d) writes the result as a
replayable CSV set under ``<db dir>/fetched/<UTC time>-<pid>/`` and (e) ingests it with ``lookup.ingest``.

Stored evidence is never made worse by a fetch: when a stage failed, or came back empty while the library holds
real rows, the layer is left out of the CSV set (``ingest`` then keeps the stored rows) and the accession is
reported. Caches live in ``<db dir>/fetch/`` and never expire unless ``max_age`` is given.
"""
from __future__ import annotations

import contextlib
import fcntl
import json
import os
import sqlite3
import sys
import time
from dataclasses import dataclass, field
from pathlib import Path

import pandas as pd

from g2t import download, genomeasm, litmethods, lookup, methodmerge, mitostats, sramap


@dataclass
class FetchReport:
    stored: list[str] = field(default_factory=list)  # accession.versions written to the library
    not_found: list[str] = field(default_factory=list)  # NCBI does not know them
    failed: dict[str, list[str]] = field(default_factory=dict)  # accession.version -> failed stages
    kept_old: dict[str, list[str]] = field(default_factory=dict)  # accession.version -> layers kept (empty / failed)
    out_dir: Path | None = None


def db_dir(db: Path) -> Path:
    return Path(db).expanduser().resolve().parent


@contextlib.contextmanager
def locked(db: Path, timeout: float = 600.0):
    """Exclusive fetch lock (flock on <db dir>/fetch.lock): two fetches would race on the cache and the ingest."""
    d = db_dir(db)
    d.mkdir(parents=True, exist_ok=True)
    with open(d / "fetch.lock", "w") as fh:
        t0 = time.time()
        while True:
            try:
                fcntl.flock(fh, fcntl.LOCK_EX | fcntl.LOCK_NB)
                break
            except OSError:
                if time.time() - t0 > timeout:
                    raise TimeoutError(
                        f"another g2t-lookup --fetch holds {d / 'fetch.lock'} (waited {timeout:.0f} s)"
                    ) from None
                time.sleep(0.5)
        try:
            yield
        finally:
            fcntl.flock(fh, fcntl.LOCK_UN)


def work_dir(db: Path) -> Path:
    d = db_dir(db) / "fetched" / f"{time.strftime('%Y%m%dT%H%M%SZ', time.gmtime())}-{os.getpid()}"
    n = 0
    while True:
        try:
            p = d if n == 0 else d.with_name(f"{d.name}-{n}")
            p.mkdir(parents=True)
            return p
        except FileExistsError:
            n += 1


def _split(acc: str) -> tuple[str, str]:
    return lookup.split_acc(acc)


def _old_real(con: sqlite3.Connection, table: str, acc: str) -> bool:
    a, v = _split(acc)
    return any(not c["placeholder"] for c in lookup._children(con, table, a, v))


def _genbank_tables(accs: list[str], cache_path: Path, report: FetchReport) -> pd.DataFrame | None:
    """The mitostats table of the accessions; one that cannot be fetched is reported failed, the others go on."""
    parts = []
    try:
        parts.append(mitostats.build_table_from_text(download.fetch_genbank_text(accs), cache_path=cache_path))
    except Exception:  # noqa: BLE001 - isolate the bad one(s)
        for a in accs:
            try:
                parts.append(mitostats.build_table_from_text(download.fetch_genbank_text([a]), cache_path=cache_path))
            except Exception as exc:  # noqa: BLE001
                report.failed.setdefault(a, []).append(f"GenBank record: {exc}")
    if not parts:
        return None
    t = pd.concat(parts, ignore_index=True).drop_duplicates("accession")
    t["fetched_at"] = time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())
    return t


def _sra_stage(row: pd.DataFrame, cache, acc: str, report: FetchReport) -> pd.DataFrame | None:
    try:
        return sramap.build(row, cache)
    except Exception as exc:  # noqa: BLE001
        report.failed.setdefault(acc, []).append(f"SRA (ENA): {exc}")
        return None


def _genome_stage(row: pd.DataFrame, cache, acc: str, report: FetchReport) -> pd.DataFrame | None:
    """genomeasm swallows network failures (the batch is just not cached), so completeness is checked in the cache."""
    cv = litmethods.CACHE_VERSION
    try:
        res = genomeasm.build(row, cache, workers=1)
    except Exception as exc:  # noqa: BLE001
        report.failed.setdefault(acc, []).append(f"genome (ENA/NCBI): {exc}")
        return None
    smps = [s for b in row["biosample"] for s in str(b).split("; ") if s]
    gl = [g.split(".")[0] for s in smps for g in cache.d.get(f"{cv}:ga:{s}", [])]
    if any(f"{cv}:ga:{s}" not in cache.d for s in smps) or any(not cache.d.get(f"{cv}:gi:{g}") for g in gl):
        report.failed.setdefault(acc, []).append("genome: ENA or NCBI answer missing or incomplete")
        return None
    return res


def _placeholder_only(df: pd.DataFrame, col: str) -> bool:
    return col not in df or not (df[col].fillna("") != "").any()


def fetch(con: sqlite3.Connection, db: Path, accessions: list[str], max_age: float | None = None,
          lock_timeout: float = 600.0, delay: float = 0.3, refresh: bool = False) -> FetchReport:
    """Fetch `accessions` (bare or versioned) and ingest them. `refresh` refetches everything asked for (cache
    entries older than max_age, or all of them when max_age is None)."""
    report = FetchReport()
    age = (0.0 if max_age is None else max_age) if refresh else max_age
    with locked(db, lock_timeout):
        fdir = db_dir(db) / "fetch"
        fdir.mkdir(parents=True, exist_ok=True)
        with contextlib.redirect_stdout(sys.stderr):  # pipeline stages print progress; stdout is for the answer
            resolved, report.not_found = download.resolve_accessions(accessions, batch=100, delay=delay, workers=1)
            if not resolved:
                return report
            tbl = _genbank_tables(resolved, fdir / "taxonomy.json", report)
            if tbl is None:
                return report
            cache = litmethods.Cache(fdir / "cache.json", max_age=age, permanent=True)
            sra_parts: list[pd.DataFrame] = []
            gen_parts: list[pd.DataFrame] = []
            lit_parts: list[pd.DataFrame] = []
            for _, r in tbl.iterrows():
                acc = str(r["accession"])
                row = pd.DataFrame([r])
                s = _sra_stage(row, cache, acc, report)
                g = _genome_stage(row, cache, acc, report)
                todo = row[row.apply(litmethods.needs_lookup, axis=1)]
                lit = pd.DataFrame()
                if len(todo):
                    lit, failed = litmethods.lookup(todo, cache, delay)
                    if failed:
                        report.failed.setdefault(acc, []).append("literature (Europe PMC / ENA)")
                kept = report.kept_old.setdefault(acc, [])
                for name, df, table, col, bad in (("runs", s, "runs", "run", s is None),
                                                  ("genomes", g, "genomes", "genome_assembly", g is None),
                                                  ("papers", lit, "papers", "lit_pmid",
                                                   "literature (Europe PMC / ENA)" in report.failed.get(acc, []))):
                    if df is None or not len(df):
                        continue
                    empty = _placeholder_only(df, col) and (col != "lit_pmid" or _placeholder_only(df, "lit_doi"))
                    if bad or (empty and _old_real(con, table, acc)):
                        if _old_real(con, table, acc):
                            kept.append(name)
                        continue  # a failed layer is never stored (placeholders would claim "nothing exists")
                    {"runs": sra_parts, "genomes": gen_parts, "papers": lit_parts}[name].append(df)
                if not kept:
                    del report.kept_old[acc]
            out = work_dir(db)
            report.out_dir = out
            sra = pd.concat(sra_parts, ignore_index=True) if sra_parts else None
            gen = pd.concat(gen_parts, ignore_index=True) if gen_parts else None
            lit = pd.concat(lit_parts, ignore_index=True) if lit_parts else None
            final = methodmerge.merge(tbl, sra, lit, gen)
            # an accession with a failed or kept layer must not lose derived fields (assembler, platform, genome_*)
            base_cols = set(tbl.columns)
            for i, acc in zip(final.index, final["accession"]):
                if acc in report.failed or acc in report.kept_old:
                    a, v = _split(acc)
                    old = con.execute("SELECT data FROM records WHERE accession=? AND version=?", (a, v)).fetchone()
                    if old:
                        for k, val in json.loads(old[0]).items():
                            if k in final.columns and k not in base_cols:
                                final.at[i, k] = val
            (out / "ms").mkdir()
            tbl.to_csv(out / "ms" / "mitostats.csv", index=False)
            final.to_csv(out / "methods_final.csv", index=False)
            for name, df in (("sra_runs.csv", sra), ("genome_assemblies.csv", gen), ("litmethods.csv", lit)):
                if df is not None and len(df):
                    df.to_csv(out / name, index=False)
            lookup.ingest(con, out, force=True)
        report.stored = list(tbl["accession"])
    return report

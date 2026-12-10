"""Mitogenome accession -> the raw SRA/ENA runs behind it (g2t-sra).

A quick survey of which mitogenomes have raw sequencing reads behind them, without downloading any sequence.
The table comes from -t TAXON (mitogenome headers straight from NCBI into memory), -i (a header-only download
directory or a g2t-mitostats CSV) or the old positional mitostats.csv. For every record the runs are taken,
strongest evidence first, from the record itself (DBLINK / COMMENT run accessions), else from its SRA experiment
(SRX), else from the reads ENA holds for its BioSample (the specimen). These runs are tier high.
With --expand-projects a record that still has no run gets the runs of its BioProject / SRA study that ENA files
under the record's own taxon: tier inferred (a project mixes specimens, so check before use). One row per
accession x run with ENA's read_run metadata; --unmined (with -t) lists species with WGS/WGA reads in ENA but no
GenBank mitogenome. Results are lookups, never written over GenBank-derived columns.
"""

from __future__ import annotations

import gzip
import http.client
import time
import urllib.error
import urllib.parse
import urllib.request
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
from typing import Any

import pandas as pd

from g2t.litmethods import ENA, Cache

# ENA read_run fields: the 13 of the first g2t-sra release (order kept) + 3 for study pairing and taxon checks
FIELDS = [
    "run_accession",
    "experiment_accession",
    "study_accession",
    "sample_accession",
    "secondary_sample_accession",
    "instrument_platform",
    "instrument_model",
    "library_strategy",
    "library_source",
    "library_layout",
    "read_count",
    "base_count",
    "first_public",
    "secondary_study_accession",
    "tax_id",
    "scientific_name",
]
# output column of each of the first 13 fields (legacy schema; unchanged)
_LEGACY = {
    "run_accession": "run",
    "experiment_accession": "experiment",
    "study_accession": "study",
    "sample_accession": "sample",
    "secondary_sample_accession": "biosample",
    "instrument_platform": "platform",
    "instrument_model": "model",
    "library_strategy": "strategy",
    "library_source": "source",
    "library_layout": "layout",
    "read_count": "reads",
    "base_count": "bases",
    "first_public": "first_public",
}
COLUMNS = (
    ["accession", "organism", "biosample_in_record", "run_link"]
    + list(_LEGACY.values())
    + ["note", "genomic", "taxid", "tier", "link", "ena_missing", "ena_taxid"]
)
GENOMIC = {"wgs", "wga", "wxs"}

NET_ERRORS = (OSError, http.client.HTTPException)  # URLError, SSL, timeouts, IncompleteRead (after the retries)
ID_BATCH = 200  # accessions per ENA request (run / experiment / BioSample)
PAIR_BATCH = 25  # (study, taxon) pairs per request of --expand-projects
SAMPLE_TTL = 30 * 86400
SRA_CACHE_VERSION = "sra1"  # own prefix (x: keys are not touched by litmethods.CACHE_VERSION); bump on layout change
requests_sent = 0  # ENA requests in this process (counted in the main thread; reported by main)


class QueryError(Exception):
    """ENA refused the query itself (HTTP 4xx other than 429): rerunning cannot help."""


class BadReply(OSError):
    """HTTP 200 with a body that is not the requested table (HTML error page, empty body)."""


# ------------------------------------------------------------------ ENA access


def post_search(
    query: str, fields: list[str], limit: int = 0, result: str = "read_run", timeout: int = 120, retries: int = 4
) -> list[dict[str, str]]:
    """POST /search (urlencoded, gzip). Retries network errors and HTTP 429/5xx; another 4xx raises QueryError.
    The reply must start with the requested header line, else it counts as a failure (ENA sometimes sends an HTML
    error page with status 200): such a reply is never read as "0 rows". limit=0 means unlimited at ENA."""
    data = urllib.parse.urlencode(
        {"result": result, "query": query, "fields": ",".join(fields), "format": "tsv", "limit": str(limit)}
    ).encode()
    last: Exception | None = None
    for i in range(retries):
        try:
            req = urllib.request.Request(f"{ENA}/search", data=data, headers={"Accept-Encoding": "gzip"})
            with urllib.request.urlopen(req, timeout=timeout) as r:  # noqa: S310 (fixed https host)
                raw: bytes = r.read()
            if raw[:2] == b"\x1f\x8b":
                raw = gzip.decompress(raw)
            lines = raw.decode("utf-8", errors="replace").splitlines()
            head = lines[0].split("\t") if lines else []
            if not set(fields) <= set(head):  # ENA may add the primary key (run_accession) to the asked fields
                raise BadReply(f"unexpected ENA reply: {(lines[0] if lines else 'empty body')[:80]!r}")
            return [dict(zip(head, ln.split("\t") + [""] * len(head))) for ln in lines[1:] if ln.strip()]
        except urllib.error.HTTPError as e:
            if e.code not in (429, 500, 502, 503, 504):
                raise QueryError(f"HTTP {e.code} for the ENA query") from e
            last = e
            wait = e.headers.get("Retry-After", "") if e.headers else ""
            time.sleep(min(int(wait), 120) if wait.isdigit() else 2 * (i + 1))
        except NET_ERRORS as e:
            last = e
            time.sleep(2 * (i + 1))
    assert last is not None
    raise last


def _search(query: str, fields: list[str], limit: int = 0, timeout: int = 120) -> list[dict[str, str]]:
    """Seam for tests (they replace this one)."""
    return post_search(query, fields, limit, timeout=timeout)


def _run_jobs(jobs: dict[Any, tuple[str, int]], workers: int, fields: list[str] | None = None) -> dict[Any, Any]:
    """Run ENA searches {key: (query, limit)}. Worker threads only do the HTTP call; results (rows or the raised
    exception) are collected, and requests are counted, here in the calling thread, so the cache is never touched
    concurrently."""
    global requests_sent
    out: dict[Any, Any] = {}
    if not jobs:
        return out
    with ThreadPoolExecutor(max_workers=max(1, workers)) as ex:
        futs = {ex.submit(_search, q, fields or FIELDS, lim): k for k, (q, lim) in jobs.items()}
        for fu in as_completed(futs):
            requests_sent += 1
            try:
                out[futs[fu]] = fu.result()
            except (QueryError, *NET_ERRORS) as e:
                out[futs[fu]] = e
    return out


def _err(e: Exception) -> str:
    return f"query error: {e}" if isinstance(e, QueryError) else f"lookup failed: {e}"


# ------------------------------------------------------------------ cache (own keys; main thread only)


def _ck(kind: str, key: str) -> str:
    return f"x:{SRA_CACHE_VERSION}:{kind}:{key}"


def _ok_row(d: Any) -> bool:
    return isinstance(d, dict) and all(f in d for f in FIELDS)


def _valid(kind: str, v: Any) -> bool:
    """A cached entry from an older layout (fields missing) counts as a miss."""
    if kind == "sr":
        return _ok_row(v)
    if kind in ("sx", "sb"):
        return isinstance(v, list) and all(_ok_row(d) for d in v)
    return isinstance(v, dict) and "too_many" in v and isinstance(v.get("runs"), list) and all(map(_ok_row, v["runs"]))


def _cached(cache: Cache, kind: str, key: str, ttl: float | None = None) -> bool:
    k = _ck(kind, key)
    if k not in cache.d or not _valid(kind, cache.d[k]):
        return False
    return ttl is None or time.time() - cache.d.get("_ts", {}).get(k, 0) <= ttl


def _put(cache: Cache, kind: str, key: str, val: Any) -> None:
    k = _ck(kind, key)
    cache.d[k] = val
    cache.d.setdefault("_ts", {})[k] = time.time()


def _val(cache: Cache, kind: str, key: str) -> Any:
    return cache.d.get(_ck(kind, key))


def _batches(items: list[str], n: int = ID_BATCH) -> list[list[str]]:
    return [items[i : i + n] for i in range(0, len(items), n)]


# ------------------------------------------------------------------ lookups (Plan B: batched IDs)


def runs_meta(
    runs: list[str], cache: Cache, failed: dict[str, str] | None = None, workers: int = 3
) -> dict[str, dict[str, str]]:
    """ENA metadata of run accessions, ID_BATCH per request. A batch that fails is recorded in failed (run ->
    error) and not cached, so a rerun asks again; without failed the error is raised."""
    todo = list(dict.fromkeys(r for r in runs if not _cached(cache, "sr", r)))
    # ENA sometimes answers a big batch with HTTP 200 but only part of the rows (seen 2026-12-10: 60 of 372 runs
    # silently absent); runs missing from an answer are asked once more in a second pass before they count as unknown.
    for _pass in range(2):
        parts = _batches(todo)
        res = _run_jobs({i: (" OR ".join(f"run_accession={r}" for r in p), 0) for i, p in enumerate(parts)}, workers)
        todo = []
        for i, part in enumerate(parts):
            got = res[i]
            if isinstance(got, Exception):
                if failed is None:
                    raise got
                failed.update(dict.fromkeys(part, _err(got)))
                continue
            by = {d["run_accession"]: d for d in got}
            for r in part:
                if r in by:  # unknown runs are not cached: ENA may get them later
                    _put(cache, "sr", r, by[r])
                else:
                    todo.append(r)
        if not todo:
            break
    cache.save()
    return {r: _val(cache, "sr", r) for r in runs if _cached(cache, "sr", r)}


def _list_lookup(
    kind: str,
    ids: list[str],
    term: str,
    keys: tuple[str, ...],
    cache: Cache,
    failed: dict[str, str] | None,
    workers: int,
) -> None:
    """Cache kind:id = the runs ENA files under id (matched on keys), an empty list when there are none."""
    todo = list(dict.fromkeys(i for i in ids if not _cached(cache, kind, i, SAMPLE_TTL)))
    parts = _batches(todo)
    res = _run_jobs({k: (" OR ".join(term.format(x) for x in p), 0) for k, p in enumerate(parts)}, workers)
    for k, part in enumerate(parts):
        got = res[k]
        if isinstance(got, Exception):
            if failed is None:
                raise got
            failed.update(dict.fromkeys(part, _err(got)))
            continue
        for x in part:
            _put(cache, kind, x, [d for d in got if x in tuple(d.get(f, "") for f in keys)])
    cache.save()


def samples_runs(samples: list[str], cache: Cache, failed: dict[str, str] | None = None, workers: int = 3) -> None:
    """Runs ENA holds for each BioSample (sample_accession or secondary_sample_accession), cached per BioSample."""
    _list_lookup(
        "sb",
        samples,
        "sample_accession={0} OR secondary_sample_accession={0}",
        ("sample_accession", "secondary_sample_accession"),
        cache,
        failed,
        workers,
    )


def experiments_runs(exps: list[str], cache: Cache, failed: dict[str, str] | None = None, workers: int = 3) -> None:
    """Runs of each SRA experiment (SRX/ERX/DRX), cached per experiment."""
    _list_lookup("sx", exps, "experiment_accession={0}", ("experiment_accession",), cache, failed, workers)


def _pair_term(study: str, taxid: str) -> str:
    field = "study_accession" if study.startswith("PRJ") else "secondary_study_accession"
    return f"({field}={study} AND tax_eq({taxid}))"


def _in_pair(d: dict[str, str], study: str, taxid: str) -> bool:
    return study in (d.get("study_accession"), d.get("secondary_study_accession")) and d.get("tax_id") == taxid


def pairs_runs(
    pairs: list[tuple[str, str]],
    cache: Cache,
    max_runs: int,
    failed: dict[str, str] | None = None,
    workers: int = 3,
) -> None:
    """Runs of each (study, taxon) pair: the project's runs ENA files under that very taxon. A batch of PAIR_BATCH
    pairs is asked with limit = pairs * max_runs + 1: fewer rows than the limit is the complete answer; reaching it
    means some pair may be cut, so that batch is asked again pair by pair with limit = max_runs + 1. A pair with
    more than max_runs runs is cached as too_many (no runs), never silently truncated."""
    todo = [p for p in dict.fromkeys(pairs) if not _cached(cache, "pj", "|".join(p), SAMPLE_TTL)]
    parts = [todo[i : i + PAIR_BATCH] for i in range(0, len(todo), PAIR_BATCH)]

    def store(pair: tuple[str, str], rows: list[dict[str, str]]) -> None:
        mine = [d for d in rows if _in_pair(d, *pair)]
        many = len(mine) > max_runs
        _put(cache, "pj", "|".join(pair), {"too_many": many, "runs": [] if many else mine})

    res = _run_jobs(
        {k: (" OR ".join(_pair_term(*p) for p in part), len(part) * max_runs + 1) for k, part in enumerate(parts)},
        workers,
    )
    redo: dict[tuple[str, str], tuple[str, int]] = {}
    for k, part in enumerate(parts):
        got = res[k]
        if isinstance(got, Exception):
            if failed is None:
                raise got
            failed.update({"|".join(p): _err(got) for p in part})
        elif len(got) >= len(part) * max_runs + 1:  # limit reached: the batch answer may be cut
            redo.update({p: (_pair_term(*p), max_runs + 1) for p in part})
        else:
            for p in part:
                store(p, got)
    for p, got in _run_jobs(redo, workers).items():
        if isinstance(got, Exception):
            if failed is None:
                raise got
            failed["|".join(p)] = _err(got)
        else:
            store(p, got)
    cache.save()


# ------------------------------------------------------------------ the table


def _split(x: Any) -> list[str]:
    return [s for s in str(x or "").split("; ") if s]


def _studies(r: Any) -> list[str]:
    """Studies / projects whose runs may belong to the record: its SRA studies and BioProjects without the RefSeq
    umbrella project (on every NC_ record, no reads behind it)."""
    from g2t.mitostats import REFSEQ_UMBRELLA as UMB

    return [s for s in dict.fromkeys(_split(r.get("sra_studies", "")) + _split(r.get("bioproject", ""))) if s != UMB]


def prepare_table(t: pd.DataFrame) -> pd.DataFrame:
    """A mitostats table in the form build() needs. A CSV from an older g2t-mitostats lacks sra_experiments /
    sra_studies: they are split out of sra_other (lossless)."""
    from g2t.mitostats import split_sra_other

    t = t.astype(object).where(t.notna(), "")  # build_table has Int64 columns (length): fillna("") would raise
    if "sra_experiments" not in t or "sra_studies" not in t:
        sp = [split_sra_other(x) for x in t.get("sra_other", pd.Series([""] * len(t), index=t.index))]
        t["sra_experiments"] = [a for a, _ in sp]
        t["sra_studies"] = [b for _, b in sp]
    return t


def _row(
    base: dict[str, str], link: str, d: dict[str, str] | None, tier: str, kind: str, note: str = ""
) -> dict[str, str]:
    row = {c: "" for c in COLUMNS}
    row.update(base)
    row["run_link"] = kind
    if d is not None:
        row.update({new: d.get(old, "") for old, new in _LEGACY.items()})
        row["ena_taxid"] = d.get("tax_id", "")
    miss = d is not None and "instrument_platform" not in d and not note
    row["note"] = note or ("run not returned by ENA" if miss else "")
    row["genomic"] = "yes" if d is not None and d.get("library_strategy", "").lower() in GENOMIC else "no"
    row["tier"], row["link"] = tier, link
    row["ena_missing"] = "yes" if miss else ""
    return row


def build(
    table: str | pd.DataFrame,
    cache: Cache,
    limit: int = 0,
    *,
    expand: bool = False,
    max_runs: int = 20,
    workers: int = 3,
) -> pd.DataFrame:
    """One row per accession x run (tier high: the record's own runs, else its SRX, else its BioSample's; tier
    inferred, only with expand: runs of its BioProject / SRA study under the record's taxon). Batches lost to the
    network give their records a "lookup failed: ..." note instead of stopping the run (the cache keeps everything
    found, so rerunning the same command asks only for what failed). The high tier is never capped; only inferred
    runs are, per record (record_too_many_runs). Failures: .attrs["failed"]."""
    t = pd.read_csv(table, dtype=str) if not isinstance(table, pd.DataFrame) else table
    t = prepare_table(t)
    cols = [c for c in ("sra_runs", "sra_experiments", "biosample") if c in t]
    # with expand a record also counts when it has a study / BioProject other than the RefSeq umbrella (which every
    # NC_ record carries and which is never asked): umbrella-only records would only add empty tier-none rows
    keep = [any(r[c] for c in cols) or (expand and bool(_studies(r))) for _, r in t.iterrows()]
    t = t.loc[keep]
    if limit:
        t = t.head(limit)
    failed: dict[str, str] = {}
    recs = [r for _, r in t.iterrows()]
    meta = runs_meta([x for r in recs for x in _split(r.get("sra_runs"))], cache, failed, workers)
    no_run = [r for r in recs if not _split(r.get("sra_runs"))]
    experiments_runs([x for r in no_run for x in _split(r.get("sra_experiments"))], cache, failed, workers)

    def exp_hits(r: Any) -> list[dict[str, str]]:
        return [d for x in _split(r.get("sra_experiments")) for d in (_val(cache, "sx", x) or [])]

    need_smp = [r for r in no_run if not exp_hits(r)]
    samples_runs([s for r in need_smp for s in _split(r.get("biosample"))], cache, failed, workers)
    if expand:
        lacking = [r for r in need_smp if not any(_val(cache, "sb", s) for s in _split(r.get("biosample")))]
        pairs = [(s, str(r.get("taxid", ""))) for r in lacking for s in _studies(r) if r.get("taxid")]
        pairs_runs(pairs, cache, max_runs, failed, workers)
    rows: list[dict[str, str]] = []
    for r in recs:
        base = {
            "accession": str(r["accession"]),
            "organism": str(r.get("organism", "")),
            "biosample_in_record": str(r.get("biosample", "")),
            "taxid": str(r.get("taxid", "")),
        }
        runs, smps, exps = _split(r.get("sra_runs")), _split(r.get("biosample")), _split(r.get("sra_experiments"))
        found: list[tuple[str, dict[str, str], str]] = []  # (link, ENA row, kind)
        errs: list[str] = []
        if runs:
            found = [("record", meta.get(x, {"run_accession": x}), "run") for x in runs]
            errs = [failed[x] for x in runs if x in failed]
        else:
            hits = exp_hits(r)
            errs = [failed[x] for x in exps if x in failed]
            if hits:
                found = [("record", d, "experiment") for d in hits]
            else:
                found = [("biosample", d, "biosample") for s in smps for d in (_val(cache, "sb", s) or [])]
                errs += [failed[s] for s in smps if s in failed]
        seen: set[str] = set()
        out: list[dict[str, str]] = []
        for link, d, kind in found:
            if d["run_accession"] in seen:
                continue
            seen.add(d["run_accession"])
            out.append(_row(base, link, d, "high", kind, failed.get(d["run_accession"], "")))
        flag = ""
        if expand and not found and not errs:
            for s in _studies(r):
                key = f"{s}|{r.get('taxid', '')}"
                if key in failed:
                    errs.append(failed[key])
                    continue
                e = _val(cache, "pj", key) if _cached(cache, "pj", key) else None
                if e is None:
                    continue
                if e["too_many"]:
                    flag = "record_too_many_runs"
                for d in e["runs"]:
                    if d["run_accession"] not in seen:
                        seen.add(d["run_accession"])
                        out.append(_row(base, "project", d, "inferred", "project"))
        if not out:
            out.append(
                _row(
                    base,
                    "record" if runs else "biosample",
                    None,
                    "none",
                    "",
                    errs[0] if errs else flag or "no run found in ENA",
                )
            )
        elif flag:
            out[0]["note"] = out[0]["note"] or flag
        rows += out
    df = pd.DataFrame(rows, columns=COLUMNS)
    df.attrs["failed"] = failed
    return df


# ------------------------------------------------------------------ CLI


def _nc_dedup(t: pd.DataFrame) -> tuple[int, int]:
    """(records, RefSeq copies among them): a record whose refseq_source names a record of this very table is an NC_
    copy of it. A source outside the table (another taxon, or not downloaded) leaves the NC_ record distinct."""
    if "refseq_source" not in t or "accession" not in t:
        return len(t), 0
    have = {str(a).split(".")[0] for a in t["accession"].fillna("")}
    src = t["refseq_source"].fillna("").astype(str)
    return len(t), sum(any(s.split(".")[0] in have for s in x.replace(";", " ").split()) for x in src)


def _table_from_args(a: Any) -> tuple[pd.DataFrame, list[str]]:
    """(mitostats-style table, accession.versions that could not be fetched) for -t / -i / positional input."""
    from g2t import mitostats

    if a.taxon:
        from g2t import download

        hs = download.fetch_mitogenome_headers(a.taxon, a.workers)
        recs = (r for txt in hs.texts for r in mitostats.records_from_text(txt))
        return mitostats.build_table_from_records(recs, hs.summaries, {}), hs.failed
    src = Path(a.input or a.table)
    if src.is_dir():
        return mitostats.build_table([src], {}), []
    return pd.read_csv(src, dtype=str).fillna(""), []


def unmined_species(taxid: str, have_taxids: set[str], have_names: set[str], cap: int) -> tuple[pd.DataFrame, bool]:
    """Plan A: species with WGS/WGA reads in ENA (tax_tree) that are not among the mitogenome species. Returns the
    table and whether the ENA answer hit the cap (then it is incomplete)."""
    global requests_sent
    fields = ["tax_id", "scientific_name", "library_strategy"]
    q = f"tax_tree({taxid}) AND (library_strategy=WGS OR library_strategy=WGA)"
    rows = _search_fields(q, fields, cap)
    requests_sent += 1
    agg: dict[tuple[str, str], int] = {}
    for d in rows:
        k = (d["tax_id"], d["scientific_name"])
        agg[k] = agg.get(k, 0) + 1
    out = [
        {"taxid": t, "species": n, "wgs_wga_runs": c}
        for (t, n), c in sorted(agg.items(), key=lambda kv: kv[0][1])
        if t not in have_taxids and n not in have_names
    ]
    return pd.DataFrame(out, columns=["taxid", "species", "wgs_wga_runs"]), bool(cap) and len(rows) >= cap


def _search_fields(query: str, fields: list[str], limit: int) -> list[dict[str, str]]:
    return _search(query, fields, limit, timeout=300)


def _summary(t: pd.DataFrame) -> list[str]:
    n, nc = _nc_dedup(t)
    lines = [f"{n} mitogenome records ({nc} are RefSeq NC_ copies of another record; {n - nc} distinct)"]
    if "raw_data_status" in t:
        vc = t["raw_data_status"].fillna("").replace("", "none").value_counts()
        lines.append("raw data (GenBank record only): " + ", ".join(f"{k} {v}" for k, v in vc.items()))
    return lines


def _runs_summary(res: pd.DataFrame, expand: bool) -> list[str]:
    if not len(res):
        return ["0 records looked up"]
    hi = res[res["tier"] == "high"]
    inf = res[res["tier"] == "inferred"]
    lines = [
        f"high: {hi['accession'].nunique()} records, {hi['run'].nunique()} distinct runs in {len(hi)} record x run "
        f"rows ({hi[hi['genomic'] == 'yes']['run'].nunique()} WGS/WGA/WXS)"
    ]
    if expand:
        lines.append(
            f"inferred (project-level, shared by the records of a project; check before use): "
            f"{inf['accession'].nunique()} records, {inf['run'].nunique()} distinct runs "
            f"in {len(inf)} record x run rows"
        )
    lines.append(f"no run found: {res[res['tier'] == 'none']['accession'].nunique()} records")
    return lines


def main(argv: list[str] | None = None) -> int:
    from g2t._argparse import ArgumentParser

    ap = ArgumentParser(prog="g2t-sra", description=(__doc__ or "").split("\n\n")[0])
    ap.add_argument("table", nargs="?", help="mitostats.csv from g2t-mitostats (the older way; same as -i)")
    ap.add_argument("-t", "--taxon", help="NCBI taxon (name or taxid): mitogenome headers are fetched into memory")
    ap.add_argument(
        "-i", "--input", help="header-only download directory (g2t-download --header-only) or mitostats.csv"
    )
    ap.add_argument(
        "-o",
        "--out",
        help="FILE.csv: one table of runs; a directory (or a name without .csv): records.csv, runs.csv "
        "(+ unmined_species.csv). Without -o with -t / -i only the summary is printed; the positional form "
        "writes sra_runs.csv",
    )
    ap.add_argument("--count-only", action="store_true", help="with -t: only count the mitogenomes (no download)")
    ap.add_argument("--no-ena", action="store_true", help="GenBank side only (records and raw_data_status), no ENA")
    ap.add_argument(
        "--expand-projects",
        action="store_true",
        help="records without runs also get the runs of their BioProject / SRA study under the record's taxon "
        "(tier inferred)",
    )
    ap.add_argument(
        "--unmined", action="store_true", help="with -t: species with WGS/WGA reads in ENA but no mitogenome"
    )
    ap.add_argument("--unmined-max", type=int, default=500000, help="cap on ENA rows read by --unmined (0 = no cap)")
    ap.add_argument("--limit", type=int, default=0, help="only the first N records (pilot)")
    ap.add_argument(
        "--max-runs-per-record", type=int, default=20, help="inferred runs: more than this = skipped, flagged"
    )
    ap.add_argument("--workers", type=int, default=3, help="parallel requests")
    ap.add_argument("--cache", help="JSON cache of ENA answers (default: next to -o, else ~/.cache/g2t/sra_ena.json)")
    ap.add_argument("--refresh", action="store_true", help="ignore cached ENA answers")
    a = ap.parse_args(argv)
    if sum(bool(x) for x in (a.table, a.taxon, a.input)) != 1:
        ap.error("give exactly one of: TABLE, -t TAXON, -i PATH")
    if (a.count_only or a.unmined) and not a.taxon:
        ap.error("--count-only and --unmined need -t")
    if a.count_only and a.unmined:
        ap.error("--count-only cannot be combined with --unmined")
    if a.count_only:
        from g2t import download

        tid, name, n, nc = download.count_mitogenomes(a.taxon)
        print(f"{name} (taxid {tid}): {n} mitogenome records, {nc} of them RefSeq NC_ copies ({n - nc} distinct)")
        return 0
    out = a.out or (None if (a.taxon or a.input) else "sra_runs.csv")
    as_dir = bool(out) and not str(out).lower().endswith(".csv")
    cache_path = Path(
        a.cache
        or (
            (Path(out) / "ena_cache.json" if as_dir else Path(out).with_suffix(".cache.json"))
            if out
            else Path.home() / ".cache" / "g2t" / "sra_ena.json"
        )
    )
    if out and as_dir:
        Path(out).mkdir(parents=True, exist_ok=True)
    cache_path.parent.mkdir(parents=True, exist_ok=True)
    try:
        table, fetch_failed = _table_from_args(a)
    except (OSError, ValueError, RuntimeError) as e:
        print(f"error: {e}")
        return 1
    rc = 0
    if fetch_failed:
        print(
            f"warning: {len(fetch_failed)} records could not be fetched from NCBI (rerun to retry): "
            f"{fetch_failed[:3]}..."
        )
        rc = 1
    for ln in _summary(table):
        print(ln)
    res = pd.DataFrame(columns=COLUMNS)
    if not a.no_ena:
        cache = Cache(cache_path)
        if a.refresh:
            cache.d = {k: v for k, v in cache.d.items() if not str(k).startswith(f"x:{SRA_CACHE_VERSION}:")}
        res = build(table, cache, a.limit, expand=a.expand_projects, max_runs=a.max_runs_per_record, workers=a.workers)
        for ln in _runs_summary(res, a.expand_projects):
            print(ln)
        nfail = res["note"].fillna("").str.startswith(("lookup failed", "query error")).sum() if len(res) else 0
        if nfail:
            bad = res[res["note"].fillna("").str.startswith(("lookup failed", "query error"))]["accession"].nunique()
            print(f"{bad} records failed on the network; rerun the same command to look up only those")
            rc = 1
        print(f"{requests_sent} ENA requests")
    um = None
    if a.unmined:
        from g2t import download

        tid, _name, _rank, _lin = download.resolve_taxon(a.taxon)
        have_t = set(table.get("taxid", pd.Series(dtype=str)).fillna("").astype(str))
        have_n = set(table.get("organism", pd.Series(dtype=str)).fillna("").astype(str))
        try:
            um, capped = unmined_species(tid, have_t, have_n, a.unmined_max)
            print(
                f"unmined: {len(um)} taxa with WGS/WGA reads in ENA and no mitogenome"
                + (" (ENA rows capped: incomplete)" if capped else "")
            )
            if capped:
                rc = 1
        except (QueryError, *NET_ERRORS) as e:
            print(f"unmined failed: {e}")
            rc = 1
    if out:
        if as_dir:
            table.to_csv(Path(out) / "records.csv", index=False)
            res.to_csv(Path(out) / "runs.csv", index=False)
            if um is not None:
                um.to_csv(Path(out) / "unmined_species.csv", index=False)
        else:
            res.to_csv(out, index=False)
        print(f"-> {out}")
    return rc


if __name__ == "__main__":
    raise SystemExit(main())

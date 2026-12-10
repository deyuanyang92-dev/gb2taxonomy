"""Mitogenome accession -> the raw SRA/ENA runs behind it (g2t-sra).

For every record of a ``g2t-mitostats`` table the runs are taken from the record itself (DBLINK / COMMENT ``sra_runs``);
a record without runs falls back to the reads ENA holds for its BioSample (the specimen; a BioProject would mix
specimens and is not used). One row per accession x run with ENA's read_run metadata, so the platform, library
strategy and read volume of the data an assembly was made from can be checked. ``run_link`` says where the run came
from (``record`` or ``biosample``). Results are lookups, never written over GenBank-derived columns.
"""

from __future__ import annotations

import http.client
import time
import urllib.parse
from pathlib import Path

import pandas as pd

from g2t._argparse import ArgumentParser
from g2t.litmethods import CACHE_VERSION, ENA, Cache, _get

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
]
_NEW = [
    "run",
    "experiment",
    "study",
    "sample",
    "biosample",
    "platform",
    "model",
    "strategy",
    "source",
    "layout",
    "reads",
    "bases",
    "first_public",
]
GENOMIC = {"wgs", "wga", "wxs"}


NET_ERRORS = (OSError, http.client.HTTPException)  # URLError, SSL, timeouts, IncompleteRead (after _get's retries)
RUN_BATCH = 50  # run accessions per ENA request
SAMPLE_BATCH = 20  # BioSamples per request: each costs two OR terms; keeps the GET URL near 2 KB
SAMPLE_TTL = 30 * 86400
requests_sent = 0  # ENA requests in this process (reported by main)


def _query(q: str) -> list[dict[str, str]]:
    global requests_sent
    requests_sent += 1
    url = f"{ENA}/search?result=read_run&query={urllib.parse.quote(q)}&fields={','.join(FIELDS)}&format=tsv&limit=0"
    lines = _get(url).decode().splitlines()
    return [dict(zip(_NEW, ln.split("\t") + [""] * len(_NEW))) for ln in lines[1:] if ln.strip()]


def _fresh(cache: Cache, key: str, ttl: float | None = None) -> bool:
    k = f"{CACHE_VERSION}:{key}"
    return k in cache.d and (ttl is None or time.time() - cache.d.get("_ts", {}).get(k, 0) <= ttl)


def runs_meta(runs: list[str], cache: Cache, failed: dict[str, str] | None = None) -> dict[str, dict[str, str]]:
    """ENA metadata of run accessions, RUN_BATCH per request. A batch that fails on the network is recorded in
    ``failed`` (run -> error) and not cached, so a rerun asks again; without ``failed`` the error is raised."""
    todo = list(dict.fromkeys(r for r in runs if not _fresh(cache, f"sr:{r}")))
    for i in range(0, len(todo), RUN_BATCH):
        part = todo[i : i + RUN_BATCH]
        try:
            got = {d["run"]: d for d in _query(" OR ".join(f"run_accession={r}" for r in part))}
        except NET_ERRORS as e:
            if failed is None:
                raise
            failed.update(dict.fromkeys(part, f"lookup failed: {e}"))
            continue
        for r in part:
            if r in got:  # unknown runs are not cached: ENA may get them later
                cache.get(f"sr:{r}", lambda d=got[r]: d)
        cache.save()
    return {r: cache.d[f"{CACHE_VERSION}:sr:{r}"] for r in runs if f"{CACHE_VERSION}:sr:{r}" in cache.d}


def samples_runs(samples: list[str], cache: Cache, failed: dict[str, str] | None = None) -> None:
    """Runs ENA holds for each BioSample, SAMPLE_BATCH per request, cached per BioSample (an empty list when ENA has
    none: a rerun skips it). Returned runs are mapped back by sample_accession / secondary_sample_accession. A batch
    that fails on the network is recorded in ``failed`` and not cached."""
    todo = list(dict.fromkeys(s for s in samples if not _fresh(cache, f"sb:{s}", SAMPLE_TTL)))
    for i in range(0, len(todo), SAMPLE_BATCH):
        part = todo[i : i + SAMPLE_BATCH]
        q = " OR ".join(f"sample_accession={s} OR secondary_sample_accession={s}" for s in part)
        try:
            got = _query(q)
        except NET_ERRORS as e:
            if failed is None:
                raise
            failed.update(dict.fromkeys(part, f"lookup failed: {e}"))
            continue
        for s in part:
            hits = [d for d in got if s in (d.get("sample"), d.get("biosample"))]
            cache.get(f"sb:{s}", lambda h=hits: h, ttl=0)  # ttl=0: overwrite a stale entry
        cache.save()


def biosample_runs(smp: str, cache: Cache) -> list[dict[str, str]]:
    samples_runs([smp], cache)
    runs: list[dict[str, str]] = cache.d.get(f"{CACHE_VERSION}:sb:{smp}", [])
    return runs


def build(table: str | pd.DataFrame, cache: Cache, limit: int = 0) -> pd.DataFrame:
    """One row per accession x run. All run accessions, then all BioSamples, are looked up in batches; a batch lost
    to the network gives its records a ``lookup failed: ...`` note instead of stopping the run (the cache keeps
    everything found, so rerunning the same command asks only for what failed)."""
    t = pd.read_csv(table, dtype=str).fillna("") if not isinstance(table, pd.DataFrame) else table.fillna("")
    cols = [c for c in ("sra_runs", "biosample") if c in t]
    t = t[t[cols].apply(lambda r: any(r[c] for c in cols), axis=1)] if cols else t.iloc[0:0]
    if limit:
        t = t.head(limit)
    recs = []
    for _, r in t.iterrows():
        runs = [x for x in r.get("sra_runs", "").split("; ") if x]
        smps = [] if runs else [x for x in r.get("biosample", "").split("; ") if x]
        recs.append((r, runs, smps))
    failed: dict[str, str] = {}
    cache.defer = True
    try:
        meta = runs_meta([x for _, runs, _ in recs for x in runs], cache, failed)
        samples_runs([s for _, _, smps in recs for s in smps], cache, failed)
    finally:
        cache.save()
        cache.defer = False
    rows: list[dict[str, str]] = []
    for r, runs, smps in recs:
        base = {
            "accession": r["accession"],
            "organism": r.get("organism", ""),
            "biosample_in_record": r.get("biosample", ""),
        }
        link = "record" if runs else "biosample"
        found: list[dict[str, str]] = [meta.get(x, {"run": x}) for x in runs]
        errs = [failed[x] for x in runs + smps if x in failed]
        for s in smps:
            found += cache.d.get(f"{CACHE_VERSION}:sb:{s}", [])
        if not found or (smps and errs):
            rows.append({**base, "run_link": link, "note": errs[0] if errs else "no run found in ENA"})
        for d in found:
            note = failed.get(d.get("run", ""), "") or ("" if d.get("strategy") else "run not returned by ENA")
            rows.append(
                {
                    **base,
                    "run_link": link,
                    **d,
                    "note": note,
                    "genomic": "yes" if d.get("strategy", "").lower() in GENOMIC else "no",
                }
            )
    return pd.DataFrame(rows)


def main(argv: list[str] | None = None) -> int:
    ap = ArgumentParser(prog="g2t-sra", description=(__doc__ or "").split("\n\n")[0])
    ap.add_argument("table", help="mitostats.csv from g2t-mitostats")
    ap.add_argument("-o", "--out", default="sra_runs.csv")
    ap.add_argument("--limit", type=int, default=0, help="only the first N records with runs / BioSample (pilot)")
    ap.add_argument("--cache", help="JSON cache (default: <out>.cache.json)")
    a = ap.parse_args(argv)
    res = build(a.table, Cache(Path(a.cache or Path(a.out).with_suffix(".cache.json"))), a.limit)
    res.to_csv(a.out, index=False)
    n = res["accession"].nunique() if len(res) else 0
    ok = res[res.get("run", pd.Series(dtype=str)).fillna("") != ""] if len(res) else res
    print(
        f"{n} records, {len(ok)} runs ({ok['accession'].nunique() if len(ok) else 0} records with runs), "
        f"{requests_sent} ENA requests -> {a.out}"
    )
    bad = res[res["note"].fillna("").str.startswith("lookup failed")]["accession"].nunique() if len(res) else 0
    if bad:
        print(f"{bad} records failed on the network; rerun the same command to look up only those")
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

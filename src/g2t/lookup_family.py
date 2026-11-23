"""List the mitochondrial accessions of a taxon (family, genus, ...) from NCBI without downloading GenBank files.

One esearch (accession list) and esummary requests (no sequences) give accession.version, organism, taxid, length,
topology, dates and the source qualifiers NCBI summarises (isolate / country / collection_date / voucher ...).
Default: complete mitochondrial genomes only (title says complete genome / sequence, or "genome assembly ...
organelle" as in Earth BioGenome / DToL submissions; 10-100 kb); ``all_mito`` lists every record of the
mitochondrion filter (single genes included). Results are cached per taxid and mode in
``<cache dir>/family/`` and never expire unless ``max_age`` (seconds) is given.
"""
from __future__ import annotations

import json
import time
import urllib.parse
import urllib.request
from pathlib import Path

import pandas as pd

from g2t import download

COLUMNS = ["accession", "organism", "taxid", "length", "topology", "created", "updated",
           "isolate", "voucher", "country", "collection_date", "title"]
QUALIFIERS = {"isolate": "isolate", "specimen_voucher": "voucher", "country": "country",
              "collection_date": "collection_date"}


def build_term(taxid: str, all_mito: bool = False) -> str:
    term = f"txid{taxid}[Organism:exp] AND mitochondrion[filter]"
    if not all_mito:
        term += ' AND ("complete genome"[Title] OR "complete sequence"[Title]'
        term += ' OR ("genome assembly"[Title] AND organelle[Title]))'
        term += " AND 10000:100000[SLEN]"
    return term


ESUMMARY_URL = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi"


def _esummary_json(accs: list[str], batch: int = 200, retries: int = 5) -> list[dict]:
    """nuccore esummary documents as JSON (this version carries organism, topology and the source qualifiers)."""
    from Bio import Entrez

    out: list[dict] = []
    for i in range(0, len(accs), batch):
        part = accs[i : i + batch]
        params = {"db": "nuccore", "retmode": "json", "id": ",".join(part), "tool": "g2t"}
        if Entrez.email:
            params["email"] = Entrez.email
        if Entrez.api_key:
            params["api_key"] = Entrez.api_key
        for attempt in range(retries):
            try:
                req = urllib.request.Request(ESUMMARY_URL, data=urllib.parse.urlencode(params).encode())
                with urllib.request.urlopen(req, timeout=download.TIMEOUT) as r:  # noqa: S310 - fixed NCBI URL
                    res = json.loads(r.read())["result"]
                break
            except (OSError, ValueError, KeyError) as exc:
                if attempt == retries - 1:
                    raise RuntimeError(f"esummary of {len(part)} records failed: {type(exc).__name__}") from exc
                time.sleep(2 ** (attempt + 1))
        out += [res[u] for u in res.get("uids", [])]
        time.sleep(0.11 if Entrez.api_key else 0.34)
    return out


def _row(doc: dict) -> dict:
    q = dict(zip(str(doc.get("subtype", "")).split("|"), str(doc.get("subname", "")).split("|")))
    row = {
        "accession": str(doc.get("accessionversion", "")),
        "organism": str(doc.get("organism", "")),
        "taxid": str(doc.get("taxid", "")),
        "length": int(doc.get("slen", 0) or 0),
        "topology": str(doc.get("topology", "")),
        "created": str(doc.get("createdate", "")),
        "updated": str(doc.get("updatedate", "")),
        "title": str(doc.get("title", "")),
    }
    for src, dst in QUALIFIERS.items():
        row[dst] = q.get(src, "")
    return row


def list_taxon(taxon: str, cache_dir: Path, all_mito: bool = False, max_age: float | None = None,
               refresh: bool = False, workers: int = 3, email: str | None = None) -> tuple[pd.DataFrame, str]:
    """-> (table, '<name> (<rank>, taxid N)'). Needs the network unless a fresh cache entry exists."""
    delay = download.setup_entrez(email)
    tid, name, rank, _ = download.resolve_taxon(taxon)
    label = f"{name} ({rank}, taxid {tid})"
    cache = cache_dir / "family" / f"{tid}-{'all' if all_mito else 'complete'}.json"
    if cache.exists() and not refresh and (max_age is None or time.time() - cache.stat().st_mtime <= max_age):
        return pd.DataFrame(json.loads(cache.read_text()), columns=COLUMNS), label
    term = build_term(tid, all_mito)
    n = download.count(term)
    accs = download._acc_list(term, n, delay, workers)
    docs = _esummary_json(accs)
    rows = sorted((_row(d) for d in docs), key=lambda r: (r["organism"], r["accession"]))
    cache.parent.mkdir(parents=True, exist_ok=True)
    cache.write_text(json.dumps(rows))
    return pd.DataFrame(rows, columns=COLUMNS), label

#!/usr/bin/env python3
"""Download the GenBank records of a taxon from NCBI nuccore (g2t step 0).

Default selection ("markers"): no WGS contigs, mRNA, TSA, RefSeq models, or nuclear records > 100 kb.
RefSeq records (NC_ copies of INSDC records) are kept; --no-refseq leaves them out (tag part "no-refseq").
Records are kept by accession.version in a SQLite store (or only in the batch files with
--no-store); a run fetches only records it does not have, --since limits the NCBI query to
records modified since the last run. Output: <out>/<tag>/batch_NNNN.gb, accessions.tsv,
manifest.json, changes.tsv.
"""

from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import logging
import os
import re
import socket
import sys
import time
import urllib.parse
import urllib.request
import warnings
from collections.abc import Callable, Iterator
from concurrent.futures import ThreadPoolExecutor, as_completed
from dataclasses import asdict, dataclass, field, replace
from datetime import date, timedelta
from pathlib import Path
from typing import Any

from g2t._argparse import ArgumentParser
from g2t.ncbi_genes import GENES, MITO_ALL, MITO_GENES, NUCLEAR_GENES, PLASTID_GENES, canon, clause
from g2t.recstore import DirStore, RecordStore, iter_records

# Nuclear records above LARGE_BP (chromosomes, scaffolds, TSA masters) are skipped unless --include-large.
# Organelle records are never length-capped. plastid[filter] matches nothing and mitochondri* is truncated by Entrez.
log = logging.getLogger("g2t.download")
LARGE_BP = 100_000
EFETCH_URL = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
TIMEOUT = 60  # s without data before a request is retried
ORGANELLE = (
    "(mitochondrion[filter] OR chloroplast[filter] OR mitochondrion[Title] OR mitochondrial[Title] "
    "OR mitochondrial_genome[Title] OR mitogenome[Title] OR chloroplast[Title] OR plastid[Title])"
)
# DToL assemblies lack the mitochondrion filter and are titled "chromosome: mitochondrial_genome"
# (OZ221966, Ophelia borealis, 17,498 bp; 2026-12-01); mitochondrial_genome is one word to Entrez
MITO_ANY = (
    "(mitochondrion[filter] OR mitochondrion[Title] OR mitochondrial[Title] "
    "OR mitochondrial_genome[Title] OR mitogenome[Title])"
)
# Mitogenome = mitochondrial record of >= 10 kb, whatever its title says. Titles are not required to say
# "complete genome": KY753836 ("mitochondrion, partial genome", 15,394 bp) and MT877120 ("mitochondrion
# sequence", 15,139 bp) are mitogenomes too. A title rule missed 317 of 1,068 annelid mitogenomes (2026-12-01).
# Also matches "<species> genome assembly, organelle: mitochondrion" (Darwin Tree of Life); no upper length.
MITOGENOME = f"AND {MITO_ANY} NOT biomol_mrna[PROP] AND 10000:999999999[SLEN]"

warnings.filterwarnings("ignore", category=UserWarning, module="Bio.Entrez")


@dataclass
class DownloadOptions:
    all: bool = False
    mito: bool = False
    mitogenome: bool = False
    gene: str = ""
    minlen: int | None = None
    maxlen: int | None = None
    query: str = ""
    include_wgs: bool = False
    include_mrna: bool = False
    include_tsa: bool = False  # transcriptome shotgun assembly contigs (Phyllodocida: 86% of all records)
    include_refseq: bool = True  # NC_ copies are kept by default; organize pairs them with their source record
    include_large: bool = False
    since: str = ""  # "" = full list; "auto" = last download date; or YYYY-MM-DD ([MDAT] incremental)
    no_store: bool = False  # keep records only in the selection's batch files (no SQLite store)
    # record headers only (efetch seq_start=1&seq_stop=1: COMMENT, REFERENCE, source; LOCUS says 1 bp);
    # true lengths and dates go to summary.tsv (esummary). ~1/12 of the full size for mitogenomes
    # (50 Annelida records: 0.10 vs 1.24 MB).
    header_only: bool = False
    # esummary table only (accession, length, dates, taxid, title): no records at all, fastest
    summary_only: bool = False
    batch: int = 500
    workers: int = 3
    tag: str = ""


@dataclass
class DownloadResult:
    taxid: str
    name: str
    rank: str
    tag: str
    query: str
    count: int
    out_dir: str
    composition: dict[str, int] = field(default_factory=dict)
    per_gene: dict[str, int] = field(default_factory=dict)
    batches: int = 0  # batches fetched from NCBI in this run
    fetched: int = 0  # records fetched from NCBI in this run
    reused: int = 0  # records taken from the local store
    to_fetch: int = 0  # records not in the store (dry run: would be fetched)
    failed: int = 0  # records that failed after all retries and batch splitting
    new: int = 0  # changes against the previous accession list of this selection
    updated: int = 0
    removed: int = 0
    query_changed: bool = False  # the selection's query differs from the previous run (g2t default changed)
    since: str = ""  # Entrez date of an incremental run (records modified since then)
    candidates: int = 0  # records modified since that date
    # completeness audit: taxon records left out by the selection, by reason (see audit_checks)
    audit: dict[str, int] = field(default_factory=dict)
    suspects: list[tuple[str, str]] = field(default_factory=list)  # (accession, reason)


def saved_api_key() -> str | None:
    """NCBI API key from $NCBI_API_KEY or the ``api_key=`` line of ~/.config/g2t/credentials."""
    if os.environ.get("NCBI_API_KEY"):
        return os.environ["NCBI_API_KEY"]
    f = Path(os.environ.get("XDG_CONFIG_HOME") or Path.home() / ".config") / "g2t" / "credentials"
    try:
        for line in f.read_text(encoding="utf-8").splitlines():
            k, _, v = line.partition("=")
            if k.strip() == "api_key" and v.strip():
                return v.strip()
    except OSError:
        pass
    return None


def setup_entrez(email: str | None = None, api_key: str | None = None) -> float:
    """Configure Bio.Entrez; returns the delay between requests (s)."""
    from Bio import Entrez

    Entrez.email = email or os.environ.get("NCBI_EMAIL") or None  # type: ignore[assignment]
    Entrez.api_key = api_key or saved_api_key()  # type: ignore[assignment]
    Entrez.tool = "g2t"
    return 0.11 if Entrez.api_key else 0.34


def _call(fn: Callable, parse: bool, retries: int = 10, **kw):
    """Entrez call with retries: waits 2, 4, 8 … s, at most 120 s each (about 8 min in total), so a dropped
    connection or a short NCBI outage does not end a long download."""
    from Bio import Entrez

    socket.setdefaulttimeout(TIMEOUT)  # Bio.Entrez opens URLs without a timeout; a stalled request would hang
    for i in range(retries):
        try:
            h = fn(**kw)
            out = Entrez.read(h) if parse else h.read()
            h.close()
            return out
        except Exception as e:  # noqa: BLE001 - urllib/http/parse errors
            if i == retries - 1:
                raise
            wait = min(2**i * 2, 120)
            log.warning(
                "NCBI request failed (%s: %s), retry %d/%d in %ds",
                type(e).__name__,
                str(e)[:80],
                i + 1,
                retries - 1,
                wait,
            )
            time.sleep(wait)


def resolve_taxon(taxon: str) -> tuple[str, str, str, str]:
    """Name or taxid -> (taxid, scientific name, rank, lineage)."""
    from Bio import Entrez

    if str(taxon).isdigit():
        tid = str(taxon)
    else:
        r = _call(Entrez.esearch, True, db="taxonomy", term=f'"{taxon}"[Scientific Name]')
        if not r["IdList"]:
            r = _call(Entrez.esearch, True, db="taxonomy", term=taxon)
        if not r["IdList"]:
            raise ValueError(f"Taxon '{taxon}' not found in NCBI Taxonomy")
        tid = r["IdList"][0]
    info = _call(Entrez.efetch, True, db="taxonomy", id=tid, retmode="xml")[0]
    return tid, info["ScientificName"], info.get("Rank", ""), info.get("Lineage", "")


def build_query(taxid: str, o: DownloadOptions) -> tuple[str, str]:
    """-> (Entrez query, tag for the output sub-directory)."""
    q = [f"txid{taxid}[Organism:exp]"]
    tag = []
    if not o.all:
        if not o.include_wgs:
            q.append("NOT wgs[filter]")
        if not o.include_mrna:
            q.append("NOT biomol_mrna[PROP]")
        if not o.include_tsa:
            q.append('NOT "tsa"[Keyword]')
        q.append("NOT srcdb_refseq_model[PROP]")
        if not o.include_refseq:
            q.append("NOT refseq[filter]")
        tag += [
            f"incl-{x}"
            for x, on in (
                ("wgs", o.include_wgs),
                ("mrna", o.include_mrna),
                ("tsa", o.include_tsa),
            )
            if on
        ]
        if not o.include_refseq:
            tag.append("no-refseq")
    if o.mitogenome:
        q.append(MITOGENOME)
        tag.append("mitogenome")
    elif o.mito:
        q.append("AND mitochondrion[filter]")
        tag.append("mito")
    if o.gene:
        genes = [canon(g) for g in o.gene.split(",") if g.strip()]
        alts = [clause(g) for g in genes]
        if any(g in MITO_ALL for g in genes):
            # a mitogenome holds every mitochondrial gene even when its annotation is not searchable
            # (Pisionidae COI missed OQ729920, MT877120, MT877121; 2026-12-01)
            alts.append(f"({MITOGENOME.removeprefix('AND ')})")
        q.append("AND (" + " OR ".join(alts) + ")")
        tag.append("gene-" + "_".join(genes).replace(".", ""))
    if o.minlen or o.maxlen:
        q.append(f"AND {o.minlen or 1}:{o.maxlen or 999999999}[SLEN]")
        tag.append(f"len{o.minlen or 1}-{o.maxlen or 'max'}")
    elif not o.all and not o.mitogenome and not o.include_large:
        q.append(f"AND (1:{LARGE_BP}[SLEN] OR {ORGANELLE})")
    if o.include_large and not o.all:
        tag.append("incl-large")
    if o.query:
        q.append(f"AND ({o.query})")
        tag.append("custom-" + hashlib.sha1(o.query.encode("utf-8")).hexdigest()[:6])
    if o.header_only:
        tag.append("header")
    if o.summary_only:
        tag.append("summary")
    if o.all:
        tag.insert(0, "all")
    t = o.tag or "-".join(tag) or "markers"
    return " ".join(q), t


def count(term: str) -> int:
    from Bio import Entrez

    return int(_call(Entrez.esearch, True, db="nuccore", term=term, retmax=0)["Count"])


def _n_records(text: str) -> int:
    return text.count("\nLOCUS ") + text.startswith("LOCUS")


_VERSION = re.compile(r"^VERSION\s+(\S+)", re.M)


def _batch_complete(text: str, ids: list[str]) -> bool:
    """A batch file is complete only if it holds exactly the requested accession.versions, each record closed by //."""
    found = _VERSION.findall(text)
    ends = len(re.findall(r"^//\s*$", text, re.M))
    want = {i.strip() for i in ids}
    if all("." in i for i in want):
        return sorted(found) == sorted(want) and ends == len(ids)
    return {f.split(".")[0] for f in found} == {i.split(".")[0] for i in want} and ends == len(ids)


def _efetch_text(ids: list[str], header_only: bool = False) -> str:
    """One efetch POST with gzip transfer and a timeout (Bio.Entrez does neither).

    header_only: the record without its sequence (first base only), for metadata-only analyses.
    """
    from Bio import Entrez

    params = {"db": "nuccore", "id": ",".join(ids), "rettype": "gbwithparts", "retmode": "text", "tool": "g2t"}
    if header_only:
        params.update(rettype="gb", seq_start="1", seq_stop="1")
    if Entrez.email:
        params["email"] = Entrez.email
    if Entrez.api_key:
        params["api_key"] = Entrez.api_key
    req = urllib.request.Request(
        EFETCH_URL, data=urllib.parse.urlencode(params).encode(), headers={"Accept-Encoding": "gzip"}
    )
    with urllib.request.urlopen(req, timeout=TIMEOUT) as r:  # noqa: S310 - fixed NCBI https URL
        raw: bytes = r.read()
    if raw[:2] == b"\x1f\x8b":
        raw = gzip.decompress(raw)
    return raw.decode("utf-8", errors="replace")


def _fetch_batch(ids: list[str], header_only: bool = False) -> tuple[list[str], str | None]:
    """Fetch one batch; returns (ids, text or None after all attempts failed)."""
    for attempt in range(4):
        try:
            txt = _efetch_text(ids, header_only=True) if header_only else _efetch_text(ids)
            if _batch_complete(txt, ids):
                return ids, txt
            log.warning("batch of %d: got %d records, retrying", len(ids), _n_records(txt))
        except Exception as e:  # noqa: BLE001
            log.warning("batch of %d: %s, retrying", len(ids), type(e).__name__)
        time.sleep(2**attempt)
    return ids, None


SUMMARY_COLUMNS = ["accession", "length", "create_date", "update_date", "taxid", "title"]


def _esummary(ids: list[str], batch: int, delay: float, workers: int = 1) -> tuple[list[Any], int]:
    """esummary documents of nuccore ids (accessions with or without version), ``workers`` requests in
    parallel. Returns (documents, number of ids in parts that failed after the retries)."""
    from Bio import Entrez

    parts = [ids[i : i + batch] for i in range(0, len(ids), batch)]

    def fetch(part: list[str]) -> list[Any]:
        return list(_call(Entrez.esummary, True, db="nuccore", id=",".join(part)))

    docs: list[Any] = []
    missing = 0
    with ThreadPoolExecutor(max_workers=max(1, min(workers, len(parts) or 1))) as ex:
        futs = {}
        for part in parts:
            futs[ex.submit(fetch, part)] = part
            time.sleep(delay)
        for fu in as_completed(futs):
            try:
                docs += fu.result()
            except Exception as e:  # noqa: BLE001  (reported; the caller decides)
                missing += len(futs[fu])
                log.warning("esummary of %d ids: %s", len(futs[fu]), type(e).__name__)
    return docs, missing


def resolve_accessions(ids: list[str], batch: int, delay: float, workers: int = 1) -> tuple[list[str], list[str]]:
    """User accessions -> current accession.versions (given versions are kept as they are).

    Returns (accession.versions in input order, accessions NCBI did not return)."""
    ids = list(dict.fromkeys(i.strip() for i in ids if i.strip()))
    bare = [i for i in ids if "." not in i]
    docs, _ = _esummary(bare, batch, delay, workers)
    cur = {str(d.get("AccessionVersion", "")).split(".")[0]: str(d.get("AccessionVersion", "")) for d in docs}
    out, unknown = [], []
    for i in ids:
        v = i if "." in i else cur.get(i)
        if v:
            out.append(v)
        else:
            unknown.append(i)
    return list(dict.fromkeys(out)), unknown


_ACC_LINE = re.compile(r"(?:[A-Za-z]{2}_[A-Za-z]{0,6}|[A-Za-z]{1,6})\d{5,}(\.\d+)?")


def read_accession_file(path: str) -> list[str]:
    """One accession per line (first column of a .csv/.tsv; a header line and # comments are skipped)."""
    out = []
    for line in Path(path).read_text(encoding="utf-8-sig").splitlines():  # -sig: Excel's BOM
        x = re.split(r"[,\t ]", line.strip(), maxsplit=1)[0].strip().strip('"')
        # NZ_CP012345.1 / NC_012345.1 (RefSeq: two letters, "_", then letters+digits or digits)
        if x and not x.startswith("#") and _ACC_LINE.fullmatch(x):
            out.append(x)
    return out


def _write_summary(path: Path, accs: list[str], batch: int, delay: float, workers: int = 1) -> None:
    """summary.tsv of a --header-only download: true length and dates from esummary (LOCUS says 1 bp).

    Rows already in an earlier summary.tsv are kept; only new accession.versions are queried, by
    ``workers`` parallel requests. A part that still fails after the retries is left out with a
    warning; the next run queries it again."""

    def day(v: object) -> str:
        return str(v or "").replace("/", "-")

    rows: dict[str, list[str]] = {}
    if path.exists():  # rerun: keep the rows of accession.versions already summarised
        with open(path, encoding="utf-8") as fh:
            next(fh, None)
            for line in fh:
                f = line.rstrip("\n").split("\t")
                if len(f) == len(SUMMARY_COLUMNS):
                    rows[f[0]] = f
    todo = [a for a in accs if a not in rows]
    docs, missing = _esummary(todo, batch, delay, workers)
    for d in docs:
        a = str(d.get("AccessionVersion", ""))
        rows[a] = [
            a,
            str(int(d.get("Length", 0))),
            day(d.get("CreateDate")),
            day(d.get("UpdateDate")),
            str(int(d.get("TaxId", 0))),
            str(d.get("Title", "")).replace("\t", " "),
        ]
    if missing:
        log.warning("summary.tsv: %d records without length/dates; run the download again to add them", missing)
    tmp = path.with_suffix(".tmp")
    with open(tmp, "w", encoding="utf-8") as fh:
        fh.write("\t".join(SUMMARY_COLUMNS) + "\n")
        for a in accs:
            if a in rows:
                fh.write("\t".join(rows[a]) + "\n")
    tmp.replace(path)


def _previous_list(out: Path) -> list[str]:
    f = out / "accessions.tsv"
    if not f.exists():
        return []
    return [x.strip() for x in f.read_text(encoding="utf-8").splitlines()[1:] if x.strip()]


def _changes(old: list[str], new: list[str]) -> list[tuple[str, str, str]]:
    """(status, accession.version, previous version) for new / updated / removed records."""
    if not old:
        return []
    ob = {a.split(".")[0]: a for a in old}
    nb = {a.split(".")[0]: a for a in new}
    rows = []
    for b, a in nb.items():
        if b not in ob:
            rows.append(("new", a, ""))
        elif ob[b] != a:
            rows.append(("updated", a, ob[b]))
    rows += [("removed", a, "") for b, a in ob.items() if b not in nb]
    return rows


def _acc_list(term: str, total: int, delay: float, workers: int, what: str = "") -> list[str]:
    """accession.version list of a query; pages are fetched in parallel. With ``what``, progress is logged."""
    from Bio import Entrez

    if total == 0:
        return []
    r = _call(Entrez.esearch, True, db="nuccore", term=term, usehistory="y", retmax=0)
    total = int(r.get("Count", total))  # page the set we actually hold, not an earlier count
    pages: dict[int, list[str]] = {}

    def _page(start: int) -> tuple[int, list[str]]:
        txt = _call(
            Entrez.efetch,
            False,
            db="nuccore",
            rettype="acc",
            retmode="text",
            retstart=start,
            retmax=5000,
            webenv=r["WebEnv"],
            query_key=r["QueryKey"],
        )
        # an XML/HTML error reply is not a list of accessions: keep only accession-shaped tokens (A-002)
        page = [x for x in (y.strip() for y in txt.split()) if _ACC_LINE.fullmatch(x)]
        return start, page

    def _page_checked(start: int) -> tuple[int, list[str]]:
        """A page must hold min(5000, total - start) accessions; a short page (expired WebEnv, truncated
        reply) is fetched again; still short -> RuntimeError, never a silent partial list (G2-009, A-002)."""
        want = min(5000, total - start)
        got: list[str] = []
        for attempt in range(3):
            _, got = _page(start)
            if len(got) >= want:
                return start, got
            log.warning("accession page at %d holds %d of %d accessions (try %d/3)", start, len(got), want, attempt + 1)
            time.sleep(2 * (attempt + 1))
        raise RuntimeError(
            f"accession list incomplete: page at {start} holds {len(got)} of {want} accessions after 3 tries; "
            "NCBI reply cut or WebEnv expired. Run again."
        )

    with ThreadPoolExecutor(max_workers=max(1, workers)) as ex:
        pfuts = []
        for start in range(0, total, 5000):
            pfuts.append(ex.submit(_page_checked, start))
            time.sleep(delay)
        step = max(1, len(pfuts) // 10)
        if what:
            log.info("%s: %s accessions in %d pages of 5,000", what, f"{total:,}", len(pfuts))
        for k, pf in enumerate(as_completed(pfuts), 1):
            pstart, page = pf.result()
            pages[pstart] = page
            if what and len(pfuts) > 1 and (k % step == 0 or k == len(pfuts)):
                log.info("%s: page %d/%d", what, k, len(pfuts))
    return list(dict.fromkeys(a for p in sorted(pages) for a in pages[p]))


# ------------------------------------------------------------------ in-memory header stream (g2t-sra -t)

HEADER_BATCH = 200  # records per efetch of the header stream


class HeaderFetchError(RuntimeError):
    """Some header batches failed after the retries; ``.failed`` lists their accession.versions."""

    def __init__(self, failed: list[str]):
        super().__init__(f"{len(failed)} records could not be fetched from NCBI")
        self.failed = failed


@dataclass
class HeaderSet:
    """Mitogenome headers of a taxon held in memory (nothing is written to disk)."""

    taxid: str
    name: str
    accessions: list[str]
    texts: list[str]  # GenBank text per batch, in accession order
    failed: list[str]  # accession.versions of batches that failed
    summaries: dict[str, dict[str, str]]  # accession.version -> length / create_date / taxid (esummary)
    summary_missing: int = 0  # records esummary did not return


def mitogenome_term(taxid: str) -> str:
    """Same Entrez query as ``g2t-download --mitogenome --header-only`` (RefSeq NC_ records included)."""
    return build_query(taxid, DownloadOptions(mitogenome=True, header_only=True))[0]


def count_mitogenomes(taxon: str) -> tuple[str, str, int, int]:
    """(taxid, name, mitogenomes, RefSeq copies among them): two esearch counts, nothing downloaded."""
    setup_entrez()
    tid, name, _rank, _lin = resolve_taxon(taxon)
    term = mitogenome_term(tid)
    return tid, name, count(term), count(term + " AND refseq[filter]")


def iter_header_batches(
    accs: list[str], workers: int = 3, delay: float = 0.34, batch: int = HEADER_BATCH
) -> Iterator[tuple[int, list[str], str | None]]:
    """Header-only GenBank text of ``accs``, ``batch`` records per request, as (index, ids, text or None) in
    completion order. None = the batch failed after the retries (the caller records it, never drops it silently)."""
    parts = [accs[i : i + batch] for i in range(0, len(accs), batch)]
    with ThreadPoolExecutor(max_workers=max(1, workers)) as ex:
        futs = {}
        for k, part in enumerate(parts):
            futs[ex.submit(_fetch_batch, part, True)] = k
            time.sleep(delay)
        for fu in as_completed(futs):
            ids, txt = fu.result()
            yield futs[fu], ids, txt


def fetch_mitogenome_headers(taxon: str, workers: int = 3) -> HeaderSet:
    """Mitogenome headers of a taxon straight into memory, plus esummary length / create_date so the table has the
    same fields as one read from a ``g2t-download --header-only`` directory. Failed batches are listed, not dropped."""
    delay = setup_entrez()
    tid, name, _rank, _lin = resolve_taxon(taxon)
    accs = _acc_list(mitogenome_term(tid), count(mitogenome_term(tid)), delay, workers)
    by_idx: dict[int, str] = {}
    failed: list[str] = []
    for k, ids, txt in iter_header_batches(accs, workers, delay):
        if txt is None:
            failed += ids
        else:
            by_idx[k] = txt
    docs, missing = _esummary(accs, 200, delay, workers)
    summ: dict[str, dict[str, str]] = {}
    for d in docs:
        a = str(d.get("AccessionVersion", ""))
        summ[a] = {
            "accession": a,
            "length": str(int(d.get("Length", 0))),
            "create_date": str(d.get("CreateDate") or "").replace("/", "-"),
            "taxid": str(int(d.get("TaxId", 0))),
        }
    return HeaderSet(tid, name, accs, [by_idx[k] for k in sorted(by_idx)], failed, summ, missing)


SINCE_MARGIN_DAYS = 3  # NCBI may index records a few days after their modification date


def _is_header_dir(d: Path) -> bool:
    """A selection directory written by --header-only (its records have no sequence)."""
    m = d / "manifest.json"
    if m.exists():
        try:
            return bool(json.loads(m.read_text(encoding="utf-8")).get("options", {}).get("header_only"))
        except (ValueError, OSError):
            pass
    return d.name.endswith("header")


def _since_date(since: str, prev: dict, prev_list: list[str], query_changed: bool) -> str:
    """'' (full list) or an Entrez date YYYY/MM/DD for an incremental --since run."""
    if not since:
        return ""
    if not prev_list or query_changed or not prev.get("complete"):
        log.info("--since: no complete earlier download of this selection, downloading the full list")
        return ""
    if since == "auto":
        d = date.fromisoformat(prev["date"]) - timedelta(days=SINCE_MARGIN_DAYS)
        return d.strftime("%Y/%m/%d")
    return date.fromisoformat(since.replace("/", "-")).strftime("%Y/%m/%d")


AUDIT_REASONS = {
    "suspect_mitogenome": "mitochondrial record >= 10 kb not in the selection",
    "suspect_mito_title": "title says mitochondrial, but NCBI's mitochondrion filter is not set",
    "suspect_gene_mitogenome": "mitogenome (>= 10 kb) not matched by the gene search",
    "suspect_gene_unnamed": "record naming no known marker gene (another gene, or a marker under an unusual name)",
}


def audit_checks(taxid: str, term: str, o: DownloadOptions) -> list[tuple[str, str, bool]]:
    """Searches that show what a selection leaves out of its taxon: (key, Entrez query, list accessions?).

    excluded* keys count records left out on purpose (the default exclusions); suspect_* keys find
    records a user of this selection would expect but that its query misses. Suspects are listed by
    accession in audit.tsv, to be checked and added with 'g2t-download -a audit.tsv'.
    """
    base = f"txid{taxid}[Organism:exp]"
    sel = f"({term})"
    checks = [("excluded", f"{base} NOT {sel}", False)]
    # suspects keep the active exclusions (with --no-refseq a RefSeq copy (NC_) of a mitogenome is not a missed record)
    keep = (
        ""
        if o.all
        else "".join(
            f" NOT {prop}"
            for on, prop in (
                (o.include_wgs, "wgs[filter]"),
                (o.include_mrna, "biomol_mrna[PROP]"),
                (o.include_tsa, '"tsa"[Keyword]'),
                (False, "srcdb_refseq_model[PROP]"),
                (o.include_refseq, "refseq[filter]"),
            )
            if not on
        )
    )
    if not o.all:
        for key, on, prop in (
            ("wgs", o.include_wgs, "wgs[filter]"),
            ("mrna", o.include_mrna, "biomol_mrna[PROP]"),
            ("tsa", o.include_tsa, '"tsa"[Keyword]'),
            ("refseq", o.include_refseq, "refseq[filter]"),
        ):
            if not on:
                checks.append((f"excluded_{key}", f"{base} AND {prop}", False))
        if not (o.include_large or o.mitogenome or o.minlen or o.maxlen):
            checks.append(("excluded_large", f"{base} AND {LARGE_BP + 1}:999999999[SLEN] NOT {ORGANELLE}", False))
    if o.mitogenome or o.mito:
        checks.append(("suspect_mitogenome", f"{base} AND {MITO_ANY} AND 10000:999999999[SLEN]{keep} NOT {sel}", True))
    if o.mito and not o.mitogenome:
        title = "(mitochondrion[Title] OR mitochondrial[Title])"
        checks.append(("suspect_mito_title", f"{base} AND {title} NOT biomol_mrna[PROP]{keep} NOT {sel}", True))
    mito_gene = any(canon(g) in MITO_ALL for g in o.gene.split(",") if g.strip())
    if mito_gene and not (o.mito or o.mitogenome or o.minlen or o.maxlen or o.query):
        # mitogenomes whose annotation the gene search does not match
        checks.append(
            (
                "suspect_gene_mitogenome",
                f"{base} AND mitochondrion[filter] AND 10000:999999999[SLEN]{keep} NOT {sel}",
                True,
            )
        )
    if o.gene and not o.query:
        # records whose title and gene field name no known marker: another gene, or a marker under an
        # unusual name the gene search cannot know (KJ736596 "cytochrome oxidase subunit 1-like", 2026-12-01)
        known = " OR ".join(clause(g) for g in GENES)
        checks.append(("suspect_gene_unnamed", f"{base} AND 1:{LARGE_BP}[SLEN]{keep} NOT ({known}) NOT {sel}", True))
    return checks


def audit_selection(
    taxid: str, term: str, o: DownloadOptions, delay: float
) -> tuple[dict[str, int], list[tuple[str, str]]]:
    """Run audit_checks -> ({key: count}, [(accession, reason)]); a failed search is skipped, not fatal."""
    counts: dict[str, int] = {}
    suspects: list[tuple[str, str]] = []
    seen: set[str] = set()
    for key, q, listed in audit_checks(taxid, term, o):
        try:
            n = count(q)
            counts[key] = n
            if listed and n:
                for a in _acc_list(q, n, delay, o.workers):  # all of them: a cut list loses records
                    if a not in seen:
                        seen.add(a)
                        suspects.append((a, key))
        except Exception as e:  # noqa: BLE001 - the audit must never break a download
            counts[key] = -1  # failed: reported as not checked, never as zero
            log.warning("audit %s: %s, not checked", key, type(e).__name__)
        time.sleep(delay)
    return counts, suspects


def _write_audit(out: Path, res: DownloadResult) -> None:
    f = out / "audit.tsv"
    if res.suspects:
        rows = "".join(f"{a}\t{k}\t{AUDIT_REASONS.get(k, '')}\n" for a, k in res.suspects)
        f.write_text("accession\treason\tnote\n" + rows, encoding="utf-8")
    elif f.exists():
        f.unlink()


def download(
    taxon: str,
    out_root: str,
    options: DownloadOptions | None = None,
    dry_run: bool = False,
    email: str | None = None,
    api_key: str | None = None,
    progress: bool = True,
    store: str | None = None,
    report: bool = False,
    accessions: list[str] | None = None,
    audit: bool = True,
) -> DownloadResult:
    """Resolve taxon, report composition, and download the selection into <out_root>/<tag>/.

    With ``accessions`` (instead of a taxon query) exactly these records are downloaded; accessions
    without a version get the current one. Store, --header-only, --summary-only and reruns work the same.

    Records are kept in an accession-level store (``store``, default ``<out_root>/_records.sqlite``);
    only accession.versions missing from it are fetched. ``<out_root>/<tag>/batch_NNNN.gb`` is then
    written from the store, so downstream steps see the usual batch files.
    """
    o = options or DownloadOptions()
    delay = setup_entrez(email, api_key)
    if accessions is not None:
        ids = list(dict.fromkeys(a.strip() for a in accessions if a.strip()))
        digest = hashlib.sha1("\n".join(ids).encode()).hexdigest()
        tid, name, rank, lineage = "", f"accession list ({len(ids)})", "", ""
        term = f"accession list of {len(ids)} (sha1 {digest[:12]})"
        tag = o.tag or "-".join(
            ["list", digest[:6]] + (["header"] if o.header_only else []) + (["summary"] if o.summary_only else [])
        )
        total = len(ids)
        o = replace(o, since="")  # the list is the selection: nothing to search for
    else:
        log.info("resolving taxon %r in NCBI Taxonomy", taxon)
        tid, name, rank, lineage = resolve_taxon(taxon)
        log.info("taxon: %s (txid%s, %s)", name, tid, rank)
        term, tag = build_query(tid, o)
        total = count(term)
    base = f"txid{tid}[Organism:exp]"
    log.info("selection '%s': %s records", tag, f"{total:,}")
    log.info("query: %s", term)
    comp_q = [
        ("all", ""),
        ("wgs", " AND wgs[filter]"),
        ("mrna", " AND biomol_mrna[PROP]"),
        ("tsa", ' AND "tsa"[Keyword]'),
        ("refseq_model", " AND srcdb_refseq_model[PROP]"),
        ("mito", " AND mitochondrion[filter]"),
        ("large", f" AND {LARGE_BP + 1}:999999999[SLEN] NOT {ORGANELLE}"),
    ]
    gene_q = [(g, f"({term}) AND {clause(g)}") for g in MITO_GENES + NUCLEAR_GENES + PLASTID_GENES]
    # composition and per-gene counts are ~23 slow searches: only for dry runs or report=True
    jobs = ([(k, base + q) for k, q in comp_q] + gene_q) if (dry_run or report) and accessions is None else []
    counts: dict[str, int] = {}
    if jobs:
        log.info("counting the taxon's records by type and gene: %d NCBI searches", len(jobs))
    with ThreadPoolExecutor(max_workers=max(1, o.workers)) as ex:
        cfuts = {}
        for k, q in jobs:
            cfuts[ex.submit(count, q)] = k
            time.sleep(delay)
        for cf in as_completed(cfuts):
            counts[cfuts[cf]] = cf.result()
    comp = {k: counts[k] for k, _ in comp_q if k in counts}
    per_gene = {g: counts[g] for g, _ in gene_q if counts.get(g)}
    out = Path(out_root) / tag
    res = DownloadResult(
        taxid=tid,
        name=name,
        rank=rank,
        tag=tag,
        query=term,
        count=total,
        out_dir=str(out),
        composition=comp,
        per_gene=per_gene,
    )
    if audit and accessions is None and tid:
        log.info("completeness audit: %d NCBI searches (--no-audit skips it)", len(audit_checks(tid, term, o)))
        res.audit, res.suspects = audit_selection(tid, term, o, delay)
        for line in describe_audit(res):
            log.info(line)
    if accessions is None and tid:
        # the reminder of what is left out; the audit's "excluded" search already holds the number
        n_out = res.audit.get("excluded", -1)
        taxon_total = total if o.all else (total + n_out if n_out >= 0 else count(base))
        for line in selection_notice(o, name, total, taxon_total):
            log.warning(line)
    mfile = out / "manifest.json"
    if total == 0 and not mfile.exists():
        return res
    old_q = json.loads(mfile.read_text(encoding="utf-8")).get("query") if mfile.exists() else None
    res.query_changed = bool(old_q and old_q != term)
    if o.tag and res.query_changed:  # a user-named directory is never silently re-purposed
        raise ValueError(
            f"{out} holds records of a different query:\n  {old_q}\n"
            f"current query:\n  {term}\nUse another --tag or output directory."
        )
    prev = json.loads(mfile.read_text(encoding="utf-8")) if mfile.exists() else {}
    prev_list = _previous_list(out)
    since = _since_date(o.since, prev, prev_list, res.query_changed) if total else ""
    if since:
        # only records created or modified since the last download (NCBI modification date, [MDAT])
        sterm = f"({term}) AND {since}:3000[MDAT]"
        cand = _acc_list(sterm, count(sterm), delay, o.workers, what="modified records")
        # the accession list itself is always the full current list: records indexed late, moved into the
        # taxon without a new MDAT, or removed from NCBI are found only by it; MDAT only marks stale records
        accs = _acc_list(term, total, delay, o.workers, what="accession list")
        res.since = since
        res.candidates = len(cand)
    elif accessions is not None:
        accs, unknown = resolve_accessions(ids, o.batch, delay, o.workers)
        if unknown:
            log.warning(
                "%d accessions not found in NCBI nuccore: %s%s",
                len(unknown),
                ", ".join(unknown[:10]),
                " ..." if len(unknown) > 10 else "",
            )
    else:
        # the accession list is always refreshed: NCBI adds and removes records between runs
        accs = _acc_list(term, total, delay, o.workers, what="accession list")
    res.count = len(accs)
    if o.summary_only:  # like kingfisher annotate: the esummary table, no records
        if not dry_run:
            out.mkdir(parents=True, exist_ok=True)
            _write_summary(out / "summary.tsv", accs, o.batch, delay, o.workers)
            (out / "accessions.tsv").write_text("accession\n" + "\n".join(accs) + "\n", encoding="utf-8")
            mfile.write_text(
                json.dumps(
                    dict(
                        taxon=taxon,
                        ncbi_taxid=tid,
                        ncbi_name=name,
                        ncbi_rank=rank,
                        ncbi_lineage=lineage,
                        query=term,
                        tag=tag,
                        date=date.today().isoformat(),
                        count=len(accs),
                        accessions_sha1=hashlib.sha1("\n".join(accs).encode()).hexdigest(),
                        complete=True,
                        audit=res.audit,
                        suspects=len(res.suspects),
                        options=asdict(o),
                    ),
                    ensure_ascii=False,
                    indent=2,
                ),
                encoding="utf-8",
            )
            _write_audit(out, res)
        res.to_fetch = len(accs)
        return res
    # headers never share a store with full records: a full download must not reuse them
    default_store = "_records_header.sqlite" if o.header_only else "_records.sqlite"
    spath = Path(store) if store else Path(out_root) / default_store
    if o.no_store:
        st: RecordStore | DirStore = DirStore(out)
    elif dry_run and not spath.exists():
        res.to_fetch = len(accs)
        return res
    else:
        st = RecordStore(spath)
    missing = st.missing(accs)
    if missing and not dry_run and isinstance(st, RecordStore) and not o.header_only:
        # records fetched by older g2t versions (plain batch files, any selection) are imported, not re-fetched
        legacy = sorted(f for f in Path(out_root).glob("*/batch_*.gb") if not _is_header_dir(f.parent))
        if legacy:
            st.import_files(legacy, set(missing))
            missing = st.missing(accs)
    if since:
        # a record modified since the last run may keep its accession.version (annotation-only update):
        # it is stored already, but stale, so it is fetched again
        accs_set, missing_set = set(accs), set(missing)
        stale = [a for a in cand if a in accs_set and a not in missing_set]
        if stale and not dry_run and isinstance(st, DirStore):
            st.prune(set(st.where) - set(stale))  # drop the old copies, or prune would keep both
        missing += stale
    res.reused = len(accs) - len(missing)
    res.to_fetch = len(missing)
    log.info(
        "record store %s: %s of %s records already stored, %s to fetch",
        "(none, --no-store)" if o.no_store else spath,
        f"{res.reused:,}",
        f"{len(accs):,}",
        f"{res.to_fetch:,}",
    )
    if dry_run:
        st.close()
        return res
    out.mkdir(parents=True, exist_ok=True)
    batches = [missing[i : i + o.batch] for i in range(0, len(missing), o.batch)]
    res.batches = len(batches)
    if batches:
        log.info(
            "fetching %d batches of up to %d records, %d parallel requests%s",
            len(batches),
            o.batch,
            max(1, min(o.workers, len(batches))),
            "" if progress else " (progress lines off: --quiet)",
        )
    t0 = time.monotonic()
    failed_ids: list[str] = []
    workers = max(1, min(o.workers, len(batches) or 1))
    with ThreadPoolExecutor(max_workers=workers) as ex:
        futs = []
        for ids in batches:
            futs.append(ex.submit(_fetch_batch, ids, o.header_only))
            time.sleep(delay)
        retry: list[list[str]] = []
        for i, fu in enumerate(as_completed(futs), 1):
            ids, txt = fu.result()
            if txt is None:
                retry.append(ids)
            else:
                res.fetched += st.put_many(iter_records(txt.splitlines(keepends=True)))
            if progress:
                log.info(
                    "%s%s",
                    _progress(i, len(batches), len(ids), res.fetched, time.monotonic() - t0),
                    "" if txt else "  (batch FAILED, will split)",
                )
    # split failing batches until the failing records are isolated
    while retry:
        ids = retry.pop()
        if len(ids) == 1:
            ids, txt = _fetch_batch(ids, o.header_only)
            if txt is None:
                failed_ids += ids
                res.failed += 1
                log.warning("record %s: FAILED", ids[0])
            else:
                res.fetched += st.put_many(iter_records(txt.splitlines(keepends=True)))
            continue
        for half in (ids[: len(ids) // 2], ids[len(ids) // 2 :]):
            half, txt = _fetch_batch(half, o.header_only)
            if txt is None:
                retry.append(half)
            else:
                res.fetched += st.put_many(iter_records(txt.splitlines(keepends=True)))
    failed_set = set(failed_ids)
    have = [a for a in accs if a not in failed_set]
    if isinstance(st, DirStore):
        # store-free: new records were written as new batch files; drop superseded / withdrawn ones
        st.prune(set(have))
    else:
        # write the selection view from the store, in NCBI list order
        nb = (len(have) + o.batch - 1) // o.batch
        unchanged = (
            not failed_ids
            and not res.fetched  # a stale record keeps its accession list but its text changed: rewrite
            and prev.get("complete")
            and prev.get("query") == term
            and prev.get("options", {}).get("batch") == o.batch
            and prev.get("accessions_sha1") == hashlib.sha1("\n".join(accs).encode()).hexdigest()
            and sorted(f.name for f in out.glob("batch_*.gb")) == [f"batch_{b + 1:04d}.gb" for b in range(nb)]
        )
        if not unchanged:
            log.info("writing %d batch files to %s", nb, out)
        wstep = max(1, nb // 10)
        for b in range(0 if unchanged else nb):  # nothing new: keep the existing batch files
            if nb >= 20 and (b + 1) % wstep == 0:
                log.info("batch files: %d/%d written", b + 1, nb)
            f = out / f"batch_{b + 1:04d}.gb"
            tmp = f.with_suffix(".tmp")
            with open(tmp, "w", encoding="utf-8") as fh:
                for a in have[b * o.batch : (b + 1) * o.batch]:
                    fh.write(st.get(a) or "")
            tmp.replace(f)
        for f in sorted(out.glob("batch_*.gb")):
            m = re.fullmatch(r"batch_(\d+)\.gb", f.name)
            if m and int(m.group(1)) > nb:
                f.unlink()
    st.close()
    ch = _changes(prev_list, accs)
    res.new = sum(c[0] == "new" for c in ch)
    res.updated = sum(c[0] == "updated" for c in ch)
    res.removed = sum(c[0] == "removed" for c in ch)
    if ch:
        if res.query_changed:
            ch = [(f"{st_}(query changed)", a, p) for st_, a, p in ch]
        (out / "changes.tsv").write_text(
            "status\taccession\tprevious\n" + "".join(f"{s}\t{a}\t{p}\n" for s, a, p in ch), encoding="utf-8"
        )
        hist = out / "changes_history.tsv"
        new_h = not hist.exists()
        with open(hist, "a", encoding="utf-8") as fh:
            if new_h:
                fh.write("date\tstatus\taccession\tprevious\n")
            fh.writelines(f"{date.today().isoformat()}\t{s}\t{a}\t{p}\n" for s, a, p in ch)
    elif (out / "changes.tsv").exists():
        (out / "changes.tsv").unlink()
    if o.header_only:
        _write_summary(out / "summary.tsv", [a for a in accs if a not in failed_set], o.batch, delay, o.workers)
    (out / "accessions.tsv").write_text("accession\n" + "\n".join(accs) + "\n", encoding="utf-8")
    # date of the last check against the full NCBI list (a --since run cannot see withdrawn records)
    full_check = prev.get("last_full_check") if since else date.today().isoformat()
    manifest = dict(
        taxon=taxon,
        ncbi_taxid=tid,
        ncbi_name=name,
        ncbi_rank=rank,
        ncbi_lineage=lineage,
        query=term,
        tag=tag,
        date=date.today().isoformat(),
        count=len(accs),
        accessions_sha1=hashlib.sha1("\n".join(accs).encode()).hexdigest(),
        complete=res.failed == 0,
        failed_batches=res.failed,
        failed_records=len(failed_ids),
        fetched=res.fetched,
        reused=res.reused,
        new=res.new,
        updated=res.updated,
        removed=res.removed,
        query_changed=res.query_changed,
        store=None if o.no_store else str(spath),
        since=since or None,
        since_candidates=res.candidates if since else None,
        last_full_check=full_check,
        taxon_composition=comp,
        per_gene=per_gene,
        audit=res.audit,
        suspects=len(res.suspects),
        options=asdict(o),
    )
    mfile.write_text(json.dumps(manifest, ensure_ascii=False, indent=2), encoding="utf-8")
    _write_audit(out, res)
    return res


def selection_notice(o: DownloadOptions, name: str, total: int, taxon_total: int) -> list[str]:
    """Reminder of what the selection holds compared with every NCBI record of the taxon.

    The default ("markers") is not every record: users who expect the NCBI web download (Send to > File >
    GenBank (full), all records of the search) must be told, every run, and told how to get it (--all).
    """
    if o.all:
        out = [
            f"--all: every NCBI nucleotide record of {name}, {total:,} records "
            "(the same set as the NCBI web search 'txid[Organism:exp]', Send to > File > GenBank (full))"
        ]
        if total > 100_000:
            # measured 2026-11-13 (Annelida): 3 workers 152-173 records/s, 10 workers (API key) 331 records/s
            out.append(
                f"large download: {total:,} records; at 150-330 records/s about "
                f"{total / 330 / 3600:.1f}-{total / 150 / 3600:.1f} h. Check free space (df -h); "
                "an interrupted run resumes when the same command is run again"
            )
        return out
    if taxon_total > total:
        return [
            f"NOTE: not every record. NCBI holds {taxon_total:,} nucleotide records of {name}; this selection "
            f"keeps {total:,} and leaves out {taxon_total - total:,}"
            + (
                ""
                if (o.mito or o.mitogenome or o.gene or o.query or o.minlen or o.maxlen)
                else " (WGS and TSA contigs, mRNA, RefSeq models, nuclear records > 100 kb)"
            )
            + ". For every record, as the NCBI web download (Send to > File > GenBank (full)), add --all"
        ]
    return []


def _progress(done: int, total: int, batch_n: int, records: int, elapsed: float) -> str:
    """'[12/301] 6,000 records  1,950/min  ETA 15 min' (rate over the run so far)."""
    rate = records / elapsed * 60 if elapsed > 0 else 0.0
    left = (total - done) * batch_n / rate if rate else 0.0  # minutes, at the current rate
    eta = f"ETA {left:.0f} min" if left >= 1 else ("ETA <1 min" if done < total else "done")
    return f"[{done}/{total}] {records:,} records  {rate:,.0f}/min  {eta}  ({elapsed:.0f}s)"


def describe(res: DownloadResult, dry_run: bool = False) -> list[str]:
    who = f"{res.name} (txid{res.taxid}, {res.rank})" if res.taxid else res.name
    head = f"{who} selection '{res.tag}': {res.count} records"
    if dry_run:
        head += f" (dry run: stored {res.reused}, to fetch {res.to_fetch})"
    else:
        head += f" (reused {res.reused}, fetched {res.fetched}, failed {res.failed})"
        head += f"; since last run: new {res.new}, updated {res.updated}, removed {res.removed}"
        if res.query_changed:
            head += " (query changed)"
        if res.since:
            head += f"; modified in NCBI since {res.since}: {res.candidates}"
    lines = [head]
    c = res.composition
    if c:
        lines.append(
            f"taxon total {c.get('all')}: WGS {c.get('wgs')}, mRNA {c.get('mrna')}, TSA {c.get('tsa')}, "
            f"RefSeq models {c.get('refseq_model')}, mitochondrial {c.get('mito')}, "
            f"nuclear > {LARGE_BP // 1000} kb {c.get('large')}"
        )
    lines += describe_audit(res)
    if res.per_gene:
        lines.append("per gene: " + ", ".join(f"{g} {n}" for g, n in res.per_gene.items()))
    return lines + [f"query: {res.query}", f"output: {res.out_dir}"]


def describe_audit(res: DownloadResult) -> list[str]:
    """Completeness lines: what the selection leaves out of the taxon, and records it may be missing."""
    a = res.audit
    if not a:
        return []
    parts = [
        f"{lab} {a[k]}"
        for k, lab in (
            ("excluded_wgs", "WGS"),
            ("excluded_mrna", "mRNA"),
            ("excluded_tsa", "TSA"),
            ("excluded_refseq", "RefSeq"),
            ("excluded_large", f"nuclear > {LARGE_BP // 1000} kb"),
        )
        if a.get(k, 0) > 0
    ]
    ex = a.get("excluded", -1)
    out = [
        f"audit: {ex if ex >= 0 else 'unknown number of'} records of the taxon are not in this selection"
        + (f" (incl. {', '.join(parts)})" if parts else "")
    ]
    failed = [k for k, v in a.items() if v == -1]
    if failed:
        out.append("WARNING audit searches failed (not checked, rerun the download): " + ", ".join(failed))
    sus = {k: v for k, v in a.items() if k.startswith("suspect_") and v > 0}
    if sus:
        out.append(
            "WARNING possibly missed: "
            + "; ".join(f"{n} {AUDIT_REASONS[k]}" for k, n in sus.items())
            + f" -> {Path(res.out_dir) / 'audit.tsv'} (add them: g2t-download -a audit.tsv)"
        )
    return out


def _since_arg(v: str) -> str:
    if v in ("", "auto"):
        return v
    try:
        return date.fromisoformat(v.replace("/", "-")).isoformat()
    except ValueError:
        raise argparse.ArgumentTypeError("expected 'auto' or a date YYYY-MM-DD") from None


def _positive(v: str) -> int:
    n = int(v)
    if n < 1:
        raise argparse.ArgumentTypeError("must be >= 1")
    return n


def add_selection_args(p: argparse.ArgumentParser) -> None:
    """Selection, update and run options (shared with wrappers that supply taxon/output/credentials)."""
    g = p.add_argument_group("selection (default: marker records, see README)")
    g.add_argument(
        "--all",
        action="store_true",
        help="all records, incl. WGS, mRNA and RefSeq: the same records as the NCBI web "
        "download (Send to > File > GenBank (full))",
    )
    g.add_argument("--mito", action="store_true", help="mitochondrial records only")
    g.add_argument(
        "--mitogenome",
        action="store_true",
        help="mitogenomes: mitochondrial records >= 10 kb, complete or partial, whatever the title says",
    )
    g.add_argument("--gene", default="", metavar="LIST", help="genes, e.g. COI,18S,28S")
    g.add_argument("--minlen", type=_positive, metavar="BP", help="minimum sequence length (also lifts the 100 kb cap)")
    g.add_argument("--maxlen", type=_positive, metavar="BP", help="maximum sequence length")
    g.add_argument("--query", default="", metavar="CLAUSE", help="extra Entrez clause, e.g. 'Russia[Country]'")
    g.add_argument("--include-wgs", action="store_true", help="keep WGS contigs")
    g.add_argument("--include-mrna", action="store_true", help="keep mRNA records")
    g.add_argument("--include-tsa", action="store_true", help="keep transcriptome shotgun assembly (TSA) contigs")
    g.add_argument(
        "--no-refseq",
        action="store_true",
        help="leave out RefSeq records (NC_ copies); default: kept, organize pairs them with their source",
    )
    g.add_argument("--include-refseq", action="store_true", help="no-op, kept for compatibility (default: kept)")
    g.add_argument(
        "--include-large",
        action="store_true",
        help=f"keep nuclear records > {LARGE_BP // 1000} kb (organelle records are always kept)",
    )
    g.add_argument(
        "--header-only",
        action="store_true",
        help="record headers only, no sequence (assembly/sequencing notes, references, source); "
        "lengths and dates in summary.tsv. For metadata analyses such as g2t-mitostats",
    )
    g.add_argument(
        "--summary-only",
        action="store_true",
        help="no records: only summary.tsv (accession, length, dates, taxid, title) from esummary; fastest",
    )
    g.add_argument("--tag", default="", metavar="NAME", help="output sub-directory (default: from the selection)")

    u = p.add_argument_group("update")
    u.add_argument(
        "--since",
        type=_since_arg,
        default="",
        metavar="auto|DATE",
        help="fetch only records modified since the last run or DATE (YYYY-MM-DD)",
    )
    x = u.add_mutually_exclusive_group()
    x.add_argument("--store", default=None, metavar="FILE", help="record store (default: OUTPUT/_records.sqlite)")
    x.add_argument("--no-store", action="store_true", help="keep records only in the batch files")

    r = p.add_argument_group("run")
    r.add_argument("-n", "--dry-run", action="store_true", help="report counts and records to fetch; write nothing")
    r.add_argument("--report", action="store_true", help="also count records per gene (extra NCBI searches)")
    r.add_argument(
        "--no-audit",
        action="store_true",
        help="skip the completeness audit (counts of taxon records the selection leaves out, "
        "and records it may miss, listed in audit.tsv)",
    )
    r.add_argument(
        "-b",
        "--batch-size",
        type=_positive,
        default=500,
        metavar="N",
        help="records per request and batch file (default: %(default)s)",
    )
    r.add_argument(
        "-w",
        "--workers",
        type=_positive,
        default=None,
        metavar="N",
        help="parallel NCBI requests (default: 3; 8 with an API key, which allows 10 requests/s)",
    )
    r.add_argument("-q", "--quiet", action="store_true", help="no progress output")
    r.add_argument("-v", "--verbose", action="store_true", help="also print and log DEBUG lines")


def default_workers(api_key: str | None = None) -> int:
    """3 parallel requests (NCBI: 3/s without a key); 10 with an API key (10/s; requests are still
    paced at 0.11 s). Annelida, 6,000 records per run: 3 workers 152-173 records/s, 8 workers
    254-258, 10 workers 331 (2026-11-13)."""
    return 10 if (api_key or saved_api_key()) else 3


def options_from_args(a: argparse.Namespace) -> DownloadOptions:
    return DownloadOptions(
        all=a.all,
        mito=a.mito,
        mitogenome=a.mitogenome,
        gene=a.gene,
        minlen=a.minlen,
        maxlen=a.maxlen,
        query=a.query,
        include_wgs=a.include_wgs,
        include_mrna=a.include_mrna,
        include_tsa=a.include_tsa,
        include_refseq=not a.no_refseq,
        include_large=a.include_large,
        since=a.since,
        no_store=a.no_store,
        header_only=a.header_only,
        summary_only=getattr(a, "summary_only", False),
        batch=a.batch_size,
        workers=a.workers or default_workers(getattr(a, "api_key", None)),
        tag=a.tag,
    )


EPILOG = """examples:
  g2t-download -t Polynoidae -o gb                 first download (markers)
  g2t-download -t Polynoidae -o gb --since auto    later: only new or modified records
  g2t-download -t Polynoidae -o gb -n              counts only
  g2t-download -t 46593 -o gb --mitogenome
  g2t-download -t Annelida -o gb --mitogenome --header-only   metadata only (~1/12 of the size)
  g2t-download -t Metazoa -o gb --mitogenome --summary-only    lengths/dates/taxa only, no records
  g2t-download -a my_accessions.txt -o gb                      exactly these records

Re-running skips records already downloaded. Exit status 1 if records failed."""


def main(argv: list[str] | None = None) -> int:
    p = ArgumentParser(
        prog="g2t-download",
        description="Download GenBank records of a taxon from NCBI.",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog=EPILOG,
    )
    src = p.add_mutually_exclusive_group(required=True)
    src.add_argument("-t", "--taxon", metavar="NAME|TAXID", help="taxon name or NCBI taxid")
    src.add_argument(
        "-a",
        "--accessions",
        metavar="FILE",
        help="file with one accession per line (or first column of a .csv/.tsv), instead of -t",
    )
    p.add_argument("-o", "--output", metavar="DIR", help="output root; records go to DIR/TAG/ (default: <taxon>_gb)")
    p.add_argument("-e", "--email", metavar="ADDR", help="e-mail for NCBI (default: $NCBI_EMAIL)")
    p.add_argument(
        "-k",
        "--api-key",
        metavar="KEY",
        help="NCBI API key (default: $NCBI_API_KEY, else api_key= in ~/.config/g2t/credentials)",
    )
    p.add_argument("--validate", action="store_true", help="parse the batch files with Biopython afterwards")
    p.add_argument("--resume", action="store_true", help=argparse.SUPPRESS)  # resuming is automatic
    add_selection_args(p)
    a = p.parse_args(argv)
    accs = read_accession_file(a.accessions) if a.accessions else None
    if a.accessions and not accs:
        p.error(f"no accessions found in {a.accessions}")
    name = a.taxon or Path(a.accessions).stem
    out = a.output or f"{str(name).replace(' ', '_')}_gb"
    from g2t import runlog

    # dry runs write nothing, not even the log file
    rl = runlog.start(
        "g2t.download",
        "g2t-download",
        None if a.dry_run else Path(out) / "g2t-download.log",
        quiet=a.quiet,
        verbose=a.verbose,
    )
    try:
        res = _run_main(a, out, accs)
    except KeyboardInterrupt:
        log.error("interrupted; records fetched so far are kept: run the same command again to resume")
        rl.close("stopped")
        return 130
    except Exception as e:
        log.exception("failed: %s: %s", type(e).__name__, e)
        log.error("run the same command again to resume; records fetched so far are kept")
        rl.close("failed")
        return 1
    for line in describe(res, a.dry_run):
        print(line)  # the result goes to stdout (and the log file), progress to stderr
        rl.to_file("summary: " + line)
    if a.validate and not a.dry_run:
        from Bio import SeqIO

        n = sum(1 for f in sorted(Path(res.out_dir).glob("batch_*.gb")) for _ in SeqIO.parse(str(f), "genbank"))
        print(f"validated: {n} records parse with Biopython")
        log.info("validated: %d records parse with Biopython", n)
    rl.close("finished" if not res.failed else f"finished with {res.failed} failed records")
    return 1 if res.failed else 0


def _run_main(a: argparse.Namespace, out: str, accs: list[str] | None) -> DownloadResult:
    return download(
        a.taxon or "",
        out,
        options_from_args(a),
        dry_run=a.dry_run,
        email=a.email,
        api_key=a.api_key,
        progress=not a.quiet,
        store=a.store,
        report=a.report,
        accessions=accs,
        audit=not getattr(a, "no_audit", False),
    )


if __name__ == "__main__":
    sys.exit(main())

"""ENA portal look-ups for ``g2t-lookup --scan / --family``: sequence metadata (length, topology, taxid, voucher,
isolate, date, lat_lon, BioSample, BioProject, PubMed) in bulk, and the raw-read runs behind a BioSample / BioProject.

Measured: 2000 accessions per POST take ~9 s (parallel requests do not help); ENA agrees with the NCBI header on length,
topology, voucher, isolate, taxid, BioSample, BioProject and PubMed for 994 of 994 records. ENA has no COMMENT,
references or DBLINK-SRA, and its country field is the country name only. One RefSeq id (NC_ / NZ_ ...) in the request
makes the whole POST fail with HTTP 400, so those are filtered out first (status ``skipped``).
"""
from __future__ import annotations

import re
from collections.abc import Iterable

from g2t import netsrc

URL = "https://www.ebi.ac.uk/ena/portal/api/search"
CHUNK = 2000
SEQ_FIELDS = ["accession", "sequence_version", "base_count", "topology", "tax_id", "scientific_name",
              "specimen_voucher", "isolate", "collection_date", "country", "location", "sample_accession",
              "secondary_sample_accession", "study_accession", "pubmed_id", "first_public", "last_updated",
              "description"]
RUN_FIELDS = ["run_accession", "sample_accession", "secondary_sample_accession", "study_accession",
              "instrument_platform", "library_strategy", "base_count"]
_REFSEQ = re.compile(r"^[A-Z]{2}_")


def split_ids(value: str) -> list[str]:
    """'SAMN1;SAMN2' / 'SAMN1, SAMN2' -> ['SAMN1', 'SAMN2'] (ENA answers HTTP 500 to a joined value)."""
    return [x for x in re.split(r"[;,\s]+", value or "") if x]


def parse_tsv(text: str) -> list[dict[str, str]]:
    lines = [ln for ln in text.splitlines() if ln.strip()]
    if not lines:
        return []
    head = lines[0].split("\t")
    return [dict(zip(head, ln.split("\t") + [""] * len(head), strict=False)) for ln in lines[1:]]


def _post(data: dict[str, str]) -> list[dict[str, str]]:
    return parse_tsv(netsrc.request("ena", URL, {**data, "format": "tsv", "limit": "0"}, timeout=120).decode())


def _seq_chunk(bare: list[str]) -> list[dict[str, str]]:
    return _post({"result": "sequence", "includeAccessions": ",".join(bare), "fields": ",".join(SEQ_FIELDS)})


def fetch_meta(accs: Iterable[str], chunk: int = CHUNK) -> tuple[dict[str, dict[str, str]], dict[str, str]]:
    """-> (rows by accession as asked, status by accession: ok | absent | failed | skipped).
    ``absent``: ENA answered but does not have the record (or only another version of it)."""
    asked = list(dict.fromkeys(a for a in accs if a))
    status: dict[str, str] = {}
    rows: dict[str, dict[str, str]] = {}
    todo = []
    for a in asked:
        if _REFSEQ.match(a):
            status[a] = "skipped"
        else:
            todo.append(a)
    bare_of = {a: a.partition(".")[0] for a in todo}
    by_bare: dict[str, dict[str, str]] = {}
    failed_bare: set[str] = set()
    uniq = list(dict.fromkeys(bare_of.values()))
    for i in range(0, len(uniq), chunk):
        res, bad = netsrc.bisect_fetch(uniq[i : i + chunk], _seq_chunk)
        for part in res:
            for r in part:
                by_bare[r.get("accession", "")] = r
        failed_bare.update(bad)
    for a in todo:
        b = bare_of[a]
        row = by_bare.get(b)
        ver = a.partition(".")[2]
        if row is not None and (not ver or row.get("sequence_version", "") in ("", ver)):
            rows[a], status[a] = row, "ok"
        elif b in failed_bare:
            status[a] = "failed"
        else:
            status[a] = "absent"
    return rows, status


def to_columns(r: dict[str, str]) -> dict[str, str]:
    """ENA row -> the g2t scan column names (only what ENA states)."""
    out = {
        "Length": f"{r['base_count']} bp" if r.get("base_count") else "",
        "Topology": r.get("topology", "").capitalize(),
        "TaxonID": r.get("tax_id", ""),
        "Organism": r.get("scientific_name", ""),
        "specimen_voucher": r.get("specimen_voucher", ""),
        "isolate": r.get("isolate", ""),
        "collection_date": r.get("collection_date", ""),
        "country": r.get("country", "").split(":")[0].strip(),
        "lat_lon": r.get("location", ""),
        "BioSample": r.get("sample_accession", ""),
        "BioProject": r.get("study_accession", ""),
        "pmids": r.get("pubmed_id", "").replace(";", "; "),
    }
    return {k: v for k, v in out.items() if v}


def read_runs(ids: Iterable[str], by: str = "sample",
              chunk: int = CHUNK) -> tuple[dict[str, list[dict[str, str]]], set[str]]:
    """Runs by BioSample (``by='sample'``) or BioProject (``'project'``). -> (id -> runs, ids whose request failed).
    An id absent from the result with no failure has no runs in ENA."""
    uniq = list(dict.fromkeys(i for v in ids for i in split_ids(v)))
    field = "sample_accession" if by == "sample" else "study_accession"

    def one(part: list[str]) -> list[dict[str, str]]:
        return _post({"result": "read_run", "query": " OR ".join(f"{field}={x}" for x in part),
                      "fields": ",".join(RUN_FIELDS)})

    out: dict[str, list[dict[str, str]]] = {}
    failed: set[str] = set()
    for i in range(0, len(uniq), chunk):
        part = uniq[i : i + chunk]
        res, bad = netsrc.bisect_fetch(part, one)
        failed.update(bad)
        wanted = set(part)
        for rows in res:
            for r in rows:
                keys = split_ids(r.get(field, "")) + (split_ids(r.get("secondary_sample_accession", ""))
                                                       if by == "sample" else [])
                for k in dict.fromkeys(keys):
                    if k in wanted:
                        out.setdefault(k, []).append(r)
    return out, failed

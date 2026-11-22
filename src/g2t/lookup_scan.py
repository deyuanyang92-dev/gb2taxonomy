"""Fast metadata scan of many GenBank records without downloading them: header-only efetch (the record without
its sequence, ~2.5 kb instead of ~16 kb for a mitogenome), parsed with the same code as ``g2t-extract``.

Per record it keeps everything the header carries: LOCUS (length, topology, molecule, division, date), definition,
keywords, organism + lineage, ALL source qualifiers (voucher, isolate, country, lat_lon, collection date, collector,
identifier, host, ...), DBLINK (BioProject / BioSample / SRA / Assembly), every REFERENCE (authors, title, journal,
PubMed, remark), the free-text COMMENT and structured comments, and the assembly data (assembly method, sequencing
technology, coverage; structured comment first, else the regex over the comment text, with its source named).
Added: ``published_journal`` (first reference that is not just a submission) and ``pmids``.
Rows are stored in the ``headers`` table of the lookup library and never expire unless ``max_age`` is given.
"""
from __future__ import annotations

import io
import json
import re
import sqlite3
import time

import pandas as pd
from Bio import SeqIO

from g2t import download
from g2t._extract.parse import extract_assembly_from_record, extract_metadata

BATCH = 200
LEAD = ["accession", "Organism", "Length", "Topology", "Definition", "specimen_voucher", "isolate", "country",
        "collection_date", "published_journal", "pmids", "Assembly Method", "Sequencing Technology",
        "Genome Coverage", "assembly_steps", "assembly_source", "BioProject", "BioSample", "SRA", "fetched_at"]

_DDL = """CREATE TABLE IF NOT EXISTS headers(
  accession TEXT, version TEXT, data TEXT, fetched_at REAL, PRIMARY KEY(accession, version))"""


PLATFORMS = ["PacBio", "HiFi", "Nanopore", "Oxford Nanopore", "ONT", "Illumina", "HiSeq", "NovaSeq", "MiSeq", "BGISEQ",
             "DNBSEQ", "MGISEQ", "Ion Torrent", "454", "Sanger", "Hi-C"]
ASSEMBLERS = ["Hifiasm", "MitoHiFi", "NOVOPlasty", "GetOrganelle", "MitoZ", "SPAdes", "MEGAHIT", "Unicycler", "Flye",
              "Canu", "Velvet", "MITObim", "IDBA-UD", "IDBA", "ABySS", "SOAPdenovo", "Trinity", "Newbler", "MIRA",
              "Geneious", "CLC", "Ray", "wtdbg2", "Raven", "Falcon", "MitoFinder", "MitoGeneExtractor", "Miniasm"]
_COV = re.compile(r"\b(\d+(?:\.\d+)?)\s*[xX]\b")


def _words(comment: str, names: list[str]) -> list[str]:
    found = [(m.start(), n) for n in names if (m := re.search(rf"(?<![\w-]){re.escape(n)}(?![\w-])", comment, re.I))]
    return [n for _, n in sorted(found)]


_BASED = re.compile(r"\bbased on (.+?)(?:\s+generated\b|\s+produced\b|\s+obtained\b|[.;]\s|[.;]?$)", re.S)
_STEPS = re.compile(r"sequence of steps:\s*(.+?)\.(?:\s+[A-Z]|\s*$)", re.S)
_TOOL = re.compile(r"\b(?:with|using|via)\s+((?:[A-Z][\w.+-]*|[a-z]+\d[\w.-]*)(?:\s+v(?:ersion)?\.?\s*\d[\w.]*)?)"
                   r"|\b([A-Z][A-Za-z0-9.+-]{2,})\s+(?:was|were)\s+used\b")
_NOT_TOOL = {"The", "This", "These", "Hi", "Hi-C", "HiC", "Chromosome", "Chromosomes", "Dr", "Mr"}


def free_text_assembly(comment: str) -> dict[str, str]:
    """Platform / coverage / assembly steps and tools written as prose, e.g. the Earth BioGenome / DToL comment
    "is based on 43x PacBio data and Arima2 Hi-C data ... initial PacBio assembly generation with Hifiasm ... The
    mitochondrial genome was assembled using MitoHiFi". Sentence patterns first; the name lists only fill gaps."""
    c = " ".join(comment.split())
    out: dict[str, str] = {}
    if m := _BASED.search(c):
        techs, covs = [], []
        for item in re.split(r",\s*|\s+and\s+", m.group(1)):
            item = re.sub(r"\s+(?:data|reads?|sequencing)$", "", item.strip())
            if cm := _COV.match(item):
                covs.append(cm.group(1) + "x")
                item = item[cm.end():].strip()
            if item and len(item) < 40:
                techs.append(item)
        if techs:
            out["Sequencing Technology"] = "; ".join(dict.fromkeys(techs))
        if covs:
            out["Genome Coverage"] = "; ".join(covs)
    if m := _STEPS.search(c):
        out["assembly_steps"] = m.group(1).strip()
    tools = [(a or b).rstrip(".,;:") for a, b in _TOOL.findall(c)]
    tools = [t for t in dict.fromkeys(tools) if t.split()[0] not in _NOT_TOOL]
    if tools:
        out["Assembly Method"] = "; ".join(tools)
    if "Sequencing Technology" not in out and (plat := _words(c, PLATFORMS)):
        out["Sequencing Technology"] = "; ".join(dict.fromkeys(plat))
    if "Assembly Method" not in out and (asm := _words(c, ASSEMBLERS)):
        out["Assembly Method"] = "; ".join(asm)
    if "Genome Coverage" not in out and (m := _COV.search(c)):
        out["Genome Coverage"] = m.group(1) + "x"
    return out


def parse_text(text: str) -> list[dict[str, str]]:
    """GenBank (header-only) text -> one metadata dict per record."""
    rows = []
    for chunk in re.split(r"^//\s*$", text, flags=re.M):
        if "LOCUS" not in chunk:
            continue
        rec = SeqIO.read(io.StringIO(chunk.strip() + "\n//\n"), "genbank")
        d = extract_metadata(rec, include_taxonomy=False)
        asm, src = extract_assembly_from_record(rec)
        d.update(asm or {})
        d["assembly_source"] = src
        extra = {k: v for k, v in free_text_assembly(d.get("Comment", "")).items() if not d.get(k)}
        if extra:
            d.update(extra)
            d["assembly_source"] = f"{src}+comment_freetext" if src else "comment_freetext"
        refs = rec.annotations.get("references") or []
        pub = [r for r in refs if r.journal and not r.journal.startswith("Submitted")]
        d["published_journal"] = " | ".join(r.journal for r in pub)
        d["pmids"] = "; ".join(r.pubmed_id for r in refs if r.pubmed_id)
        d["accession"] = f"{d.get('ACCESSION', '')}.{d.get('Version', '')}".rstrip(".")
        rows.append({k: str(v) for k, v in d.items()})
    return rows


def _fetch(accs: list[str]) -> tuple[list[dict[str, str]], list[str]]:
    """-> (rows, accessions that could not be fetched). A failing batch is retried, then split in single ones."""
    for attempt in range(3):
        try:
            return parse_text(download._efetch_text(accs, header_only=True)), []
        except Exception:  # noqa: BLE001 - network / parse
            time.sleep(2 ** (attempt + 1))
    if len(accs) == 1:
        return [], accs
    rows, bad = [], []
    for a in accs:
        r, b = _fetch([a])
        rows += r
        bad += b
    return rows, bad


def _real_size(rows: list[dict[str, str]]) -> None:
    """The header-only record is cut to 1 base (LOCUS says 1 bp, linear): take length and topology from esummary."""
    from g2t import lookup_family

    try:
        docs = lookup_family._esummary_json([r["accession"] for r in rows])
    except Exception:  # noqa: BLE001 - keep the header data; the length stays unknown rather than wrong
        docs = []
    by = {str(d.get("accessionversion", "")): d for d in docs}
    for r in rows:
        d = by.get(r["accession"])
        if d:
            r["Length"] = f"{d.get('slen', '')} bp"
            r["Topology"] = str(d.get("topology", "")).capitalize()
        else:
            r["Length"] = r["Topology"] = ""


def _stored(con: sqlite3.Connection, acc: str, max_age: float | None) -> dict[str, str] | None:
    bare, _, ver = acc.partition(".")
    q = "SELECT data, fetched_at FROM headers WHERE accession=?"
    args: list = [bare]
    if ver:
        q += " AND version=?"
        args.append(ver)
    rows = con.execute(q, args).fetchall()
    if not rows:
        return None
    data, at = max(rows, key=lambda r: json.loads(r[0]).get("Version", "0").zfill(6))
    if max_age is not None and time.time() - at > max_age:
        return None
    out: dict[str, str] = json.loads(data)
    return out


def scan(con: sqlite3.Connection, accessions: list[str], max_age: float | None = None,
         refresh: bool = False, email: str | None = None) -> tuple[pd.DataFrame, list[str]]:
    """Header metadata of the accessions; stored ones come from the library. -> (table, failed accessions)."""
    con.execute(_DDL)
    accs = list(dict.fromkeys(a.strip() for a in accessions if a.strip()))
    have: dict[str, dict[str, str]] = {}
    todo = []
    for a in accs:
        d = None if refresh else _stored(con, a, max_age)
        if d is None:
            todo.append(a)
        else:
            have[a] = d
    failed: list[str] = []
    if todo:
        delay = download.setup_entrez(email)
        for i in range(0, len(todo), BATCH):
            part = todo[i : i + BATCH]
            rows, bad = _fetch(part)
            failed += bad
            _real_size(rows)
            now = time.time()
            for r in rows:
                r["fetched_at"] = time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime(now))
                con.execute("INSERT OR REPLACE INTO headers VALUES(?,?,?,?)",
                            (r.get("ACCESSION", ""), r.get("Version", ""), json.dumps(r, ensure_ascii=False), now))
            con.commit()
            by = {r["accession"]: r for r in rows} | {r.get("ACCESSION", ""): r for r in rows}
            for a in part:
                if a in by:
                    have[a] = by[a]
            time.sleep(delay)
    got = [have[a] for a in accs if a in have]
    keys = list(dict.fromkeys(k for r in got for k in r))
    skip = {"ACCESSION", "Version", "LocusID"}
    cols = [c for c in LEAD if c in keys] + sorted(c for c in keys if c not in LEAD and c not in skip)
    failed += [a for a in accs if a not in have and a not in failed]
    return pd.DataFrame(got, columns=cols).fillna(""), failed


FAMILY_EXTRA = ["Sequencing Technology", "Assembly Method", "assembly_steps", "Genome Coverage", "BioProject",
                "BioSample", "SRA", "published_journal", "pmids"]


def add_header_columns(con: sqlite3.Connection, tab: pd.DataFrame, max_age: float | None = None,
                       refresh: bool = False) -> tuple[pd.DataFrame, list[str]]:
    """Append the header-derived columns (platform, assembly, coverage, DBLINK, journal) to a --family table."""
    hdr, failed = scan(con, list(tab["accession"]), max_age=max_age, refresh=refresh)
    keep = ["accession"] + [c for c in FAMILY_EXTRA if c in hdr.columns]
    out = tab.merge(hdr[keep], on="accession", how="left").fillna("")
    for c in FAMILY_EXTRA:
        if c not in out.columns:
            out[c] = ""
    return out, failed

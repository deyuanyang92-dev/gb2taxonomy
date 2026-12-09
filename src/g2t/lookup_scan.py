"""Fast metadata scan of many GenBank records without downloading them: header-only efetch (the record without
its sequence, ~2.5 kb instead of ~16 kb for a mitogenome), parsed with the same code as ``g2t-extract``.

Per record it keeps everything the header carries: LOCUS (length, topology, molecule, division, date), definition,
keywords, organism + lineage, ALL source qualifiers (voucher, isolate, country, lat_lon, collection date, collector,
identifier, host, ...), DBLINK (BioProject / BioSample / SRA / Assembly), every REFERENCE (authors, title, journal,
PubMed, remark), the free-text COMMENT and structured comments, and the assembly data (assembly method, sequencing
technology, coverage; structured comment first, else the regex over the comment text, with its source named).
Added: ``published_journal`` (first reference that is not just a submission) and ``pmids``.
Rows are stored in the ``headers`` table of the lookup library and never expire unless ``max_age`` is given.

Sources (``--source``, default ``ena,ncbi,ddbj``): the core fields (length, topology, taxid, voucher, isolate, date,
lat_lon, BioSample, BioProject, PubMed) come from ENA in bulk (2000 ids per request); COMMENT / references / DBLINK
come from the NCBI header efetch (200 per request, a failing batch is bisected, see ``g2t.netsrc``); records NCBI
cannot deliver come from DDBJ getentry. What each source answered per accession (``ok`` / ``absent`` / ``failed`` /
``skipped``) is kept in the ``src_cache`` table and shown in ``source_status``; only ``ok`` / ``absent`` are skipped
on a rerun. An empty value means "none" only if some source answered ok for that accession; an accession no source
answered ok for is not in the table but listed as failed. Raw-read runs: DBLINK SRA of the record (``SRA_level``
record), else ENA read_run by BioSample (sample), by BioProject (project; mixes specimens, see ``SRA_n_samples``), else
the DDBJ BioSample links. ``--source ncbi`` restores the NCBI-only scan (length from esummary).
"""
from __future__ import annotations

import io
import json
import re
import sqlite3
import time

import pandas as pd
from Bio import SeqIO

from g2t import download, netsrc
from g2t._extract.parse import extract_assembly_from_record, extract_metadata

BATCH = 200
LEAD = ["accession", "Organism", "Length", "Topology", "Definition", "specimen_voucher", "isolate", "country",
        "collection_date", "published_journal", "pmids", "Assembly Method", "Sequencing Technology",
        "Genome Coverage", "assembly_steps", "assembly_source", "BioProject", "BioSample", "SRA", "SRA_source",
        "SRA_level", "SRA_n_samples", "meta_source", "source_status", "fetched_at"]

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
            item = re.sub(r"^and\s+", "", re.sub(r"\s+(?:data|reads?|sequencing)$", "", item.strip()))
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




SOURCES = ("ena", "ncbi", "ddbj")
_SRC_DDL = """CREATE TABLE IF NOT EXISTS src_cache(
  accession TEXT, source TEXT, status TEXT, data TEXT, fetched_at REAL, PRIMARY KEY(accession, source))"""
ANSWERED = ("ok", "absent", "skipped")  # the source gave an answer; "failed" is retried on the next run
MAX_RUNS_SHOWN = 100


def _fetch(accs: list[str]) -> tuple[list[dict[str, str]], list[str]]:
    """NCBI header efetch -> (rows, accessions that could not be fetched). A failing batch is halved (never split in
    singles at once, see g2t.netsrc); the NCBI source applies the rate limit, retries and the circuit breaker."""
    ncbi = netsrc.get("ncbi")

    def one(part: list[str]) -> list[dict[str, str]]:
        return parse_text(ncbi.call(lambda: download._efetch_text(part, header_only=True)))

    res, bad = netsrc.bisect_fetch(accs, one)
    return [r for rows in res for r in rows], bad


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


Entry = tuple[str, dict, float]  # status, data, fetched_at


def _load(con: sqlite3.Connection, accs: list[str]) -> dict[str, dict[str, Entry]]:
    out: dict[str, dict[str, Entry]] = {}
    for i in range(0, len(accs), 500):
        part = accs[i : i + 500]
        marks = ",".join("?" * len(part))
        q = f"SELECT accession, source, status, data, fetched_at FROM src_cache WHERE accession IN ({marks})"
        for a, s, st, d, at in con.execute(q, part):
            out.setdefault(a, {})[s] = (st, json.loads(d) if d else {}, at)
    return out


def _put(con: sqlite3.Connection, acc: str, source: str, status: str, data: dict | None = None) -> None:
    """Store one source's answer. A failed answer never replaces an earlier ok / absent one."""
    if status == "failed":
        old = con.execute("SELECT status FROM src_cache WHERE accession=? AND source=?", (acc, source)).fetchone()
        if old and old[0] in ("ok", "absent"):
            return
    con.execute("INSERT OR REPLACE INTO src_cache VALUES(?,?,?,?,?)",
                (acc, source, status, json.dumps(data, ensure_ascii=False) if data else "", time.time()))


def _migrate(con: sqlite3.Connection, accs: list[str]) -> None:
    """Rows of the earlier NCBI-only scan (``headers`` table, no src_cache rows) count as an ok NCBI answer."""
    have = _load(con, accs)
    for a in accs:
        if a not in have and (d := _stored(con, a, None)) is not None:
            _put(con, a, "ncbi", "ok", d)
    con.commit()


def _row_of(rows: list[dict[str, str]]) -> dict[str, dict[str, str]]:
    by: dict[str, dict[str, str]] = {}
    for r in rows:
        by[r["accession"]] = r
        by.setdefault(r.get("ACCESSION", ""), r)
    return by


def _ena_row(a: str, ena: dict[str, str]) -> dict[str, str]:
    from g2t import ena_meta

    acc, ver = ena.get("accession", a.partition(".")[0]), ena.get("sequence_version", "")
    row = ena_meta.to_columns(ena)
    row.update({"accession": f"{acc}.{ver}".rstrip("."), "ACCESSION": acc, "Version": ver,
                "Definition": ena.get("description", "")})
    return row


def _merge(a: str, ent: dict[str, Entry], sources: tuple[str, ...]) -> dict[str, str] | None:
    """One row from the stored answers: core fields ENA -> NCBI -> DDBJ, the header-only fields NCBI -> DDBJ.
    None when no source answered ok (then nothing is known about the accession)."""
    ok = {s: e[1] for s, e in ent.items() if e[0] == "ok" and s in SOURCES}
    if not ok:
        return None
    base = ok.get("ncbi") or ok.get("ddbj")
    if "ena" in ok:
        from g2t import ena_meta

        cols = ena_meta.to_columns(ok["ena"])
        if base is None:
            row = _ena_row(a, ok["ena"])
        else:
            row = dict(base)
            for k in ("Length", "Topology"):  # ENA states the real size; the header-only record says 1 bp
                if cols.get(k):
                    row[k] = cols[k]
            for k, v in cols.items():
                if not row.get(k):
                    row[k] = v
        meta = "ena"
    else:
        row = dict(base or {})
        meta = "ncbi" if "ncbi" in ok else "ddbj"
    row["meta_source"] = meta
    stat = {s: ent[s][0] if s in ent and s in sources else "skipped" for s in SOURCES}
    row["source_status"] = ";".join(f"{s}:{stat[s]}" for s in SOURCES)
    row["SRA_source"] = row["SRA_level"] = row["SRA_n_samples"] = ""
    if row.get("SRA"):
        row.update(SRA_source="record", SRA_level="record")
    elif "ena_run" in ent:
        st, d, _ = ent["ena_run"]
        row["source_status"] += f";ena_run:{st}"
        if st == "ok":
            runs = d.get("runs", [])
            shown = "; ".join(runs[:MAX_RUNS_SHOWN]) + (f" (+{len(runs) - MAX_RUNS_SHOWN} more)"
                                                        if len(runs) > MAX_RUNS_SHOWN else "")
            row.update(SRA=shown, SRA_source=d.get("source", ""), SRA_level=d.get("level", ""),
                       SRA_n_samples=str(d.get("n_samples", "")))
        else:
            row["SRA_source"] = "none" if st == "absent" else "unknown"
    ats = [e[2] for e in ent.values() if e[0] == "ok"]
    row["fetched_at"] = time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime(max(ats)))
    return row


def _runs_phase(con: sqlite3.Connection, rows: dict[str, dict[str, str]], sources: tuple[str, ...]) -> None:
    """Runs for the rows whose record carries no SRA link: ENA by BioSample, by BioProject, then DDBJ BioSample
    links. The answer per accession goes to src_cache as source ``ena_run``."""
    from g2t import ddbj_meta, ena_meta

    todo = {a: r for a, r in rows.items() if not r.get("SRA")}
    ids = {a: (ena_meta.split_ids(r.get("BioSample", "")), ena_meta.split_ids(r.get("BioProject", "")))
           for a, r in todo.items()}
    ids = {a: v for a, v in ids.items() if v[0] or v[1]}
    found: dict[str, tuple[str, str, list[dict[str, str]]]] = {}
    unsure: set[str] = set()

    def level(by: str, pos: int, name: str) -> None:
        left = [a for a in ids if a not in found]
        want = [i for a in left for i in ids[a][pos]]
        if not want or "ena" not in sources:
            return
        got, bad = ena_meta.read_runs(want, by)
        for a in left:
            hit = [r for i in ids[a][pos] for r in got.get(i, [])]
            if hit:
                found[a] = (name, "ena_read_run", hit)
            elif any(i in bad for i in ids[a][pos]):
                unsure.add(a)

    level("sample", 0, "sample")
    level("project", 1, "project")
    if "ddbj" in sources:
        for a in [a for a in ids if a not in found and ids[a][0]]:
            runs: list[str] = []
            try:
                for smp in ids[a][0]:
                    runs += ddbj_meta.biosample_runs(smp)
            except Exception:  # noqa: BLE001 - network / JSON
                unsure.add(a)
                continue
            if runs:
                found[a] = ("sample", "ddbj_dblink", [{"run_accession": x, "sample_accession": ids[a][0][0]}
                                                      for x in runs])
    for a in ids:
        if a in found:
            lv, src, hit = found[a]
            runs_l = sorted(dict.fromkeys(r["run_accession"] for r in hit if r.get("run_accession")))
            samples = {r.get("sample_accession", "") for r in hit} - {""}
            _put(con, a, "ena_run", "ok", {"runs": runs_l, "level": lv, "source": src, "n_samples": len(samples)})
        else:
            _put(con, a, "ena_run", "failed" if a in unsure else "absent", {"none": True})
    con.commit()


def scan(con: sqlite3.Connection, accessions: list[str], max_age: float | None = None,
         refresh: bool = False, email: str | None = None, sources: tuple[str, ...] = SOURCES,
         runs: bool = True) -> tuple[pd.DataFrame, list[str]]:
    """Metadata of the accessions; answers already stored in the library are not asked again (``refresh`` asks
    again, a failed answer never replaces a stored one). -> (table, accessions no source answered ok for)."""
    from g2t import ddbj_meta, ena_meta

    con.execute(_DDL)
    con.execute(_SRC_DDL)
    sources = tuple(s for s in SOURCES if s in sources)
    accs = list(dict.fromkeys(a.strip() for a in accessions if a.strip()))
    _migrate(con, accs)

    def todo(source: str) -> list[str]:
        if source not in sources:
            return []
        have = _load(con, accs)
        now = time.time()
        return [a for a in accs if refresh
                or not ((e := have.get(a, {}).get(source)) and e[0] in ANSWERED
                        and (max_age is None or now - e[2] <= max_age))]

    if need := todo("ena"):  # 1. ENA: core fields in bulk
        rows, st = ena_meta.fetch_meta(need)
        for a in need:
            _put(con, a, "ena", st[a], rows.get(a))
        con.commit()
    if need := todo("ncbi"):  # 2. NCBI header efetch: COMMENT, references, DBLINK
        delay = download.setup_entrez(email)
        netsrc.get("ncbi").rate = 1.0 / delay if delay else 1000.0
        from Bio import Entrez

        workers = 3 if Entrez.api_key else 1
        ena_ok = {a for a, e in _load(con, accs).items() if e.get("ena", ("",))[0] == "ok"}
        parts = [need[i : i + BATCH] for i in range(0, len(need), BATCH)]

        def work(part: list[str]) -> tuple[list[str], list[dict[str, str]], list[str]]:
            return (part, *_fetch(part))

        from concurrent.futures import ThreadPoolExecutor

        with ThreadPoolExecutor(max_workers=workers) as ex:
            for part, rows_l, bad in ex.map(work, parts):
                by = _row_of(rows_l)
                if short := [by[a] for a in part if a in by and a not in ena_ok]:  # ENA has no length for these
                    _real_size(short)
                for a in part:
                    if a in by:
                        _put(con, a, "ncbi", "ok", by[a])
                    elif a in bad:
                        _put(con, a, "ncbi", "failed")
                    else:
                        _put(con, a, "ncbi", "absent")
                con.commit()
    if "ddbj" in sources:  # 3. DDBJ getentry for what NCBI did not deliver
        have = _load(con, accs)
        need = [a for a in todo("ddbj") if have.get(a, {}).get("ncbi", ("",))[0] != "ok"]
        if need:
            texts, bad = ddbj_meta.fetch_text(need)
            by = _row_of([r for t in texts for r in parse_text(t)])
            for a in need:
                if a in by:
                    _put(con, a, "ddbj", "ok", by[a])
                else:
                    _put(con, a, "ddbj", "failed" if a.partition(".")[0] in {b.partition(".")[0] for b in bad}
                         else "absent")
            con.commit()
    have = _load(con, accs)
    merged = {a: r for a in accs if (r := _merge(a, have.get(a, {}), sources)) is not None}
    if runs and ("ena" in sources or "ddbj" in sources):  # 4. runs behind BioSample / BioProject
        now = time.time()
        pending = {a: r for a, r in merged.items() if not r.get("SRA") and (refresh or not (
            (e := have.get(a, {}).get("ena_run")) and e[0] in ("ok", "absent")
            and (max_age is None or now - e[2] <= max_age)))}
        if pending:
            _runs_phase(con, pending, sources)
            have = _load(con, accs)
            merged = {a: r for a in accs if (r := _merge(a, have.get(a, {}), sources)) is not None}
    for r in merged.values():
        con.execute("INSERT OR REPLACE INTO headers VALUES(?,?,?,?)",
                    (r.get("ACCESSION", ""), r.get("Version", ""), json.dumps(r, ensure_ascii=False), time.time()))
    con.commit()
    got = [merged[a] for a in accs if a in merged]
    keys = list(dict.fromkeys(k for r in got for k in r))
    skip = {"ACCESSION", "Version", "LocusID"}
    cols = list(LEAD) + sorted(c for c in keys if c not in LEAD and c not in skip)
    failed = [a for a in accs if a not in merged]
    return pd.DataFrame(got, columns=cols).fillna(""), failed


FAMILY_EXTRA = ["Sequencing Technology", "Assembly Method", "assembly_steps", "Genome Coverage", "BioProject",
                "BioSample", "SRA", "SRA_source", "SRA_level", "SRA_n_samples", "meta_source", "source_status",
                "published_journal", "pmids"]


def add_header_columns(con: sqlite3.Connection, tab: pd.DataFrame, max_age: float | None = None,
                       refresh: bool = False, sources: tuple[str, ...] = SOURCES) -> tuple[pd.DataFrame, list[str]]:
    """Append the header-derived columns (platform, assembly, coverage, DBLINK, journal) to a --family table."""
    hdr, failed = scan(con, list(tab["accession"]), max_age=max_age, refresh=refresh, sources=sources)
    keep = ["accession"] + [c for c in FAMILY_EXTRA if c in hdr.columns]
    out = tab.merge(hdr[keep], on="accession", how="left").fillna("")
    for c in FAMILY_EXTRA:
        if c not in out.columns:
            out[c] = ""
    return out, failed

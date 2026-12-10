"""g2t-blastcheck: where does BLAST say a sequence belongs, and does that disagree with its name?

For each query sequence the BLAST hits (outfmt 6 with taxids, see ``OUTFMT``) are reduced to a
taxon-aware consensus (a weighted LCA, as in MEGAN / BASTA) and compared with the lineage the record
declares. The result is evidence, not a verdict: g2t-screen's other layers (k-mer, tree) and the
final judgement add to it.

Rules that keep it honest:
  * the query's own record (same accession, version ignored) is dropped from its hits;
  * hits are merged into *independent units*: one species submitted in one batch of consecutive
    accessions counts once, so 200 sequences of a well-sampled genus do not outvote 1 of a rare one,
    and a batch of contaminants cannot vouch for itself;
  * only hits within 5% of the best bitscore and covering >= 50% of the query vote; a rank is
    accepted when >= 80% of the units agree;
  * the identity of the best hit limits how fine a rank may be judged (a 78% COI hit cannot say
    "genus"); below the lowest threshold the result is ``no_close_reference`` (new lineage or sparse
    database), never a conflict;
  * a conflict needs the foreign taxon to beat the declared genus / family by ``MARGIN`` points and to
    rest on >= 2 independent units (or 1 unit from the query's own batch: a batch mix-up).
"""

from __future__ import annotations

import logging
import re
import sqlite3
import subprocess
from collections import defaultdict
from dataclasses import dataclass, field
from pathlib import Path

import pandas as pd

logger = logging.getLogger("g2t.blastcheck")

OUTFMT = "6 qseqid sseqid pident length qlen slen qcovs evalue bitscore staxids sscinames sstart send"
COLS = OUTFMT.split()[1:]
RANKS = ["phylum", "class", "order", "family", "genus", "species"]
TOP = 0.95  # votes: bitscore >= TOP * best
MIN_QCOV = 50.0
AGREE = 0.80  # share of units that must agree for a rank
MARGIN = 2.0  # foreign best identity must exceed the declared taxon's by this many points
DISTANT = 85.0  # phylum / class conflicts need a best hit at least this close
SINGLE_PIDENT = 97.0  # one foreign unit is enough if it is this close and far better than the declared taxon
SINGLE_MARGIN = 10.0
BATCH_SPAN = 500  # accessions of one prefix this close are one submission batch

# best-hit identity needed to judge a rank, per marker class
FAST_LIMITS = {"species": 97.0, "genus": 90.0, "family": 82.0, "order": 75.0, "class": 75.0, "phylum": 0.0}
CONSERVED_LIMITS = {"species": 101.0, "genus": 101.0, "family": 99.0, "order": 97.0, "class": 95.0, "phylum": 90.0}
LOWEST = {"fast": 75.0, "conserved": 90.0}  # below this: no_close_reference
CONSERVED = {"18s", "28s", "18-28s", "h3", "h4", "h2a"}


# ------------------------------------------------------------------ taxonomy (ete3's taxa.sqlite, read directly)


class Taxonomy:
    """Lineage by taxid from the NCBI taxonomy database that ete3 keeps in ~/.etetoolkit/taxa.sqlite."""

    def __init__(self, path: str | Path | None = None):
        p = Path(path) if path else Path.home() / ".etetoolkit" / "taxa.sqlite"
        self.ok = p.exists()
        self.db = sqlite3.connect(f"file:{p}?mode=ro", uri=True) if self.ok else None
        self._node: dict[int, tuple[int, str, str]] = {}
        self._lin: dict[int, dict[str, str]] = {}

    def node(self, taxid: int) -> tuple[int, str, str] | None:
        if taxid not in self._node and self.db is not None:
            row = self.db.execute("SELECT parent, rank, spname FROM species WHERE taxid=?", (taxid,)).fetchone()
            if row is None:  # a taxid merged into another one (NCBI merged.dmp)
                m = self.db.execute("SELECT taxid_new FROM merged WHERE taxid_old=?", (taxid,)).fetchone()
                if m:
                    row = self.db.execute(
                        "SELECT parent, rank, spname FROM species WHERE taxid=?", (int(m[0]),)
                    ).fetchone()
            self._node[taxid] = (int(row[0] or 0), row[1], row[2]) if row else None  # type: ignore[assignment]
        return self._node.get(taxid)

    def lineage(self, taxid: int) -> dict[str, str]:
        """{rank: name} for the ranks in ``RANKS`` (those the taxon has)."""
        if taxid in self._lin:
            return self._lin[taxid]
        out: dict[str, str] = {}
        t, seen = taxid, set()
        while t and t not in seen:
            seen.add(t)
            n = self.node(t)
            if not n:
                break
            parent, rank, name = n
            if rank in RANKS:
                out[rank] = name
            if parent == t:
                break
            t = parent
        self._lin[taxid] = out
        return out

    def accepted(self, name: str) -> tuple[int, str] | None:
        """(taxid, accepted name) of a scientific name or a synonym; None if unknown or ambiguous. A name that is
        itself an accepted name wins over a synonym of another taxon."""
        if not self.ok or not name:
            return None
        for sql in ("SELECT taxid FROM species WHERE spname=?", "SELECT taxid FROM synonym WHERE spname=?"):
            ids = {int(r[0]) for r in self.db.execute(sql, (name,)).fetchall()}  # type: ignore[union-attr]
            if len(ids) == 1:
                tid = ids.pop()
                n = self.node(tid)
                return (tid, n[2]) if n else None
            if ids:
                return None
        return None

    def by_name(self, name: str) -> dict[str, str]:
        """Lineage of a taxon given by scientific name ({} if unknown or the name is ambiguous)."""
        if not self.ok or not name:
            return {}
        rows = self.db.execute("SELECT taxid FROM species WHERE spname=?", (name,)).fetchall()  # type: ignore[union-attr]
        if len(rows) != 1:
            return {}
        return self.lineage(int(rows[0][0]))


# ------------------------------------------------------------------ hits


def read_hits(path: str | Path) -> pd.DataFrame:
    with open(path) as fh:
        ncol = len(fh.readline().rstrip("\n").split("\t")) if Path(path).stat().st_size else len(COLS)
    names = COLS[:ncol]  # COLS starts with qseqid; older files have no sstart / send
    df = pd.read_csv(
        path, sep="\t", header=None, names=names, dtype={"staxids": str, "sseqid": str}, keep_default_na=False
    )
    if "sstart" not in df:
        df["sstart"], df["send"] = 0, 1
    return df


def acc_key(acc: str) -> str:
    """Accession without version, and without a ``|gb|`` style wrapper."""
    a = acc.split("|")[-2] if acc.count("|") >= 2 else acc
    return a.split(".")[0]


def batch_of(acc: str) -> tuple[str, int]:
    """(prefix, number // BATCH_SPAN): consecutive accessions of one prefix are one batch (HM7467xx)."""
    m = re.match(r"([A-Za-z_]+)(\d+)", acc_key(acc))
    return (m.group(1), int(m.group(2)) // BATCH_SPAN) if m else (acc_key(acc), 0)


def same_batch(a: str, b: str) -> bool:
    pa, na = batch_of(a)
    pb, nb = batch_of(b)
    if pa != pb:
        return False
    ma, mb = re.search(r"\d+", acc_key(a)), re.search(r"\d+", acc_key(b))
    return bool(ma and mb and abs(int(ma.group()) - int(mb.group())) <= BATCH_SPAN)


@dataclass
class Result:
    accession: str
    lca_rank: str = ""  # finest rank at which the units agree
    lca_taxon: str = ""
    best_pident: float = 0.0
    n_units: int = 0
    gate: str = "no_hit"  # actionable | no_close_reference | no_hit
    conflict_rank: str = ""  # highest rank where the consensus differs from the declared lineage
    own_best: float = 0.0  # best identity to a hit of the declared genus
    own_species_best: float = 0.0  # best identity to a hit of the declared species
    other_best: float = 0.0
    same_batch_hit: bool = False
    agrees: bool = False  # consensus matches the declared lineage (positive evidence)
    confirmed_rank: str = ""  # finest rank at which the consensus equals the declared lineage
    declared_rank: str = ""  # finest of species / genus / family the record declares
    species_thin: bool = False  # the species consensus is one named hit among many open names
    weak: bool = False  # conflict rests on one reference and the declared taxon is absent from the hits
    resolved: bool = False  # confirmed_rank reaches the declared rank: the name itself is confirmed
    reverse: bool = False  # best hit is on the minus strand: the record is probably reverse-complemented
    note: str = ""
    units: list = field(default_factory=list, repr=False)


OPEN_EPITHETS = {"sp", "cf", "aff", "nr", "gen", "environmental", "uncultured"}


def species_of(organism: str) -> str:
    """'Genus species' of an organism name; '' for 'Genus sp.', 'cf.', 'aff.', 'environmental sample' etc."""
    w = str(organism).split()
    if len(w) < 2 or not w[0][:1].isupper() or w[1] in OPEN_EPITHETS or not re.fullmatch(r"[a-z][a-z-]+", w[1]):
        return ""
    return f"{w[0]} {w[1]}"


def limits_for(gene: str) -> tuple[dict[str, float], float]:
    cons = gene.lower() in CONSERVED
    return (CONSERVED_LIMITS, LOWEST["conserved"]) if cons else (FAST_LIMITS, LOWEST["fast"])


def hit_lineage(
    tax: Taxonomy, staxids: str, sseqid: str, fallback: dict[str, dict[str, str]] | None = None
) -> dict[str, str]:
    """Lineage of a hit from its taxid; when the local taxonomy does not know the taxid (an older ete3 database
    than the BLAST database), the lineage the g2t table gives that accession (``fallback``: acc_key -> lineage)."""
    tid = str(staxids).split(";")[0]
    lin = tax.lineage(int(tid)) if tid.isdigit() else {}
    return lin or (fallback or {}).get(acc_key(str(sseqid)), {})


def check_query(
    q: str,
    hits: pd.DataFrame,
    declared: dict[str, str],
    gene: str,
    tax: Taxonomy,
    fallback: dict[str, dict[str, str]] | None = None,
) -> Result:
    """Consensus of the hits of one query against its declared lineage ({rank: name})."""
    res = Result(accession=q)
    h = hits[(hits["sseqid"].map(acc_key) != acc_key(q)) & (hits["qcovs"] >= MIN_QCOV)]
    if h.empty:
        return res
    limits, lowest = limits_for(gene)
    best = h["bitscore"].max()
    # only the hits that vote (bitscore within TOP of the best) count for identity: a shorter, lower-scoring
    # 99% alignment must not unlock a fine rank that the voting references do not support
    voters = h[h["bitscore"] >= TOP * best]
    res.best_pident = float(voters["pident"].max())
    top = h.loc[h["bitscore"].idxmax()]
    res.reverse = bool("sstart" in top and top["sstart"] > top["send"])
    if res.best_pident < lowest:
        res.gate = "no_close_reference"
        return res
    # independent units: (species taxid, batch); the unit keeps its best identity
    units: dict[tuple, dict] = {}
    own_genus = declared.get("genus", "")
    own_family = declared.get("family", "")
    own_species = declared.get("species", "")
    for r in h.itertuples():
        lin = hit_lineage(tax, r.staxids, r.sseqid, fallback)
        if not lin:
            continue
        tid = str(r.staxids).split(";")[0] if str(r.staxids).split(";")[0].isdigit() else acc_key(r.sseqid)
        sb = same_batch(q, r.sseqid)
        if own_genus and lin.get("genus") == own_genus:
            res.own_best = max(res.own_best, float(r.pident))
        if own_family and lin.get("family") == own_family:
            res.own_best = max(res.own_best, float(r.pident)) if not own_genus else res.own_best
        if own_species and lin.get("species") == own_species:
            res.own_species_best = max(res.own_species_best, float(r.pident))
        if r.bitscore < TOP * best:
            continue
        key = (tid, batch_of(r.sseqid))
        u = units.setdefault(key, {"lin": lin, "pident": 0.0, "same_batch": False, "acc": r.sseqid})
        u["pident"] = max(u["pident"], float(r.pident))
        u["same_batch"] = u["same_batch"] or sb
    res.n_units = len(units)
    if not units:
        res.note = "taxids_unknown: hit taxids missing from the local taxonomy (update ete3: ete3 ncbiupdate)"
        return res
    res.units = list(units.values())
    res.gate = "actionable"
    # finest accepted rank, and the finest rank the identity allows
    allowed = [rk for rk in RANKS if res.best_pident >= limits[rk]]
    finest_ok = RANKS.index(allowed[-1]) if allowed else 0
    consensus: dict[str, str] = {}
    for rk in RANKS[: finest_ok + 1]:
        votes: dict[str, int] = defaultdict(int)
        for u in units.values():
            name = u["lin"].get(rk)
            if rk == "species" and name and not species_of(name):
                name = ""  # 'Nereis aff. zonata', 'Nereididae sp. X': an open name is no species
            if name:  # a hit without this rank (no 'order' in annelids, 'Polychaeta sp.') abstains
                votes[u["lin"][rk]] += 1
        if not votes:
            continue
        top, n = max(votes.items(), key=lambda kv: kv[1])
        # units that carry no genus / species (family-only labels) are unresolved, not absent: they stay in
        # the denominator, so one labelled unit among nine family-only ones cannot give a species consensus
        denom = sum(1 for u in units.values() if u["lin"].get("family")) if rk == "genus" else sum(votes.values())
        if rk == "species":  # one named species among open-named / unnamed hits can flag but not confirm a name
            genus_units = sum(1 for u in units.values() if u["lin"].get("genus"))
            res.species_thin = n < 2 and n / max(genus_units, 1) < 0.5
        if n / max(denom, 1) >= AGREE:
            consensus[rk] = top
            res.lca_rank, res.lca_taxon = rk, top
        elif rk in ("genus", "species"):
            break  # fine ranks disagree: stop here, coarser ranks stay
        else:
            break
    # conflict with the declared lineage: highest rank where they differ
    for rk in RANKS:
        if rk in consensus and declared.get(rk) and consensus[rk] != declared[rk]:
            res.conflict_rank = rk
            break
    if res.conflict_rank:
        foreign = [u for u in units.values() if u["lin"].get(res.conflict_rank) == consensus[res.conflict_rank]]
        res.other_best = max(u["pident"] for u in foreign)
        res.same_batch_hit = any(u["same_batch"] for u in foreign)
        # species-level conflict (same genus, other species): compare with the declared *species* only,
        # not the whole genus, which contains the foreign species itself
        own_cmp = res.own_species_best if res.conflict_rank == "species" else res.own_best
        ok_margin = res.other_best - own_cmp >= MARGIN
        ok_units = len(foreign) >= 2 or res.same_batch_hit
        single = not ok_units and res.other_best >= SINGLE_PIDENT and res.other_best - own_cmp >= SINGLE_MARGIN
        ok_units = ok_units or single
        if res.conflict_rank in ("phylum", "class") and res.best_pident < DISTANT:
            res.note = f"distant_hit_only: best hit below {DISTANT:.0f}%, a new lineage cannot be told from a stranger"
            res.conflict_rank = ""
        elif not (ok_margin and ok_units):
            res.note = "discordant but not independent / not clearly better than declared taxon"
            res.conflict_rank = ""
        elif single and own_cmp == 0:
            # one foreign reference, and the declared taxon has no reference among the hits at all: unknown,
            # not evidence against the declared name
            res.weak = True
            res.note = "single_reference_declared_absent: one close foreign hit, no reference for the declared taxon"
        elif res.own_best == 0 and res.conflict_rank in ("genus", "family"):
            # the declared taxon is absent from the top hits: still a conflict, but a weaker one
            res.note = "declared taxon absent from top hits"
        elif res.conflict_rank == "species":
            res.note = f"species_conflict: best hit {consensus['species']} at {res.other_best:.1f}%"
        elif single and len(foreign) < 2 and not res.same_batch_hit:
            res.note = "single_reference: one foreign hit, very close"
    elif consensus:
        # positive evidence: consensus reaches family or finer and agrees with the declared lineage
        both = [rk for rk in consensus if declared.get(rk)]
        res.agrees = any(RANKS.index(rk) >= RANKS.index("family") for rk in both) and not res.note
        if res.species_thin:
            consensus.pop("species", None)
            both = [rk for rk in both if rk != "species"]
        agreeing = [rk for rk in both if consensus[rk] == declared[rk]]
        res.confirmed_rank = agreeing[-1] if agreeing else ""
        # a rank this marker can never resolve (conserved rRNA / histone at species level) is not demanded
        fine = [rk for rk in ("family", "genus", "species") if declared.get(rk) and limits[rk] <= 100]
        res.declared_rank = fine[-1] if fine else ""
        res.resolved = bool(res.agrees and res.declared_rank and res.confirmed_rank == res.declared_rank)
    return res


def check_all(
    hits: pd.DataFrame,
    declared: dict[str, dict[str, str]],
    genes: dict[str, str],
    tax: Taxonomy | None = None,
    fallback: dict[str, dict[str, str]] | None = None,
) -> list[Result]:
    """``declared``: accession -> {rank: name}; ``genes``: accession -> gene type."""
    tax = tax or Taxonomy()
    out = []
    for q, g in hits.groupby("qseqid", sort=False):
        out.append(check_query(q, g, declared.get(q, declared.get(acc_key(q), {})), genes.get(q, "coi"), tax, fallback))
    return out


# ------------------------------------------------------------------ plain LCA of the BLAST hits

LCA_BAND = 0.02  # hits within 2% of the best bitscore
DS_MIN_PIDENT = 85.0  # a record of the set only vouches for / against a family when this close


def hits_lca(
    hits: pd.DataFrame, tax: Taxonomy, band: float = LCA_BAND, fallback: dict[str, dict[str, str]] | None = None
) -> pd.DataFrame:
    """One row per query: the lowest rank shared by every hit within ``band`` of the best bitscore.

    Simple and independent of the declared name: self hits are dropped, nothing else is filtered.
    Columns: accession, blast_lca_rank, blast_lca_taxon, blast_lca_n (hits used), blast_lca_best_pident.
    ``blast_lca_rank`` is empty and the taxon ``mixed`` when the hits already differ at phylum."""
    rows = []
    for q, g in hits.groupby("qseqid", sort=False):
        g = g[g["sseqid"].map(acc_key) != acc_key(q)]
        if g.empty:
            continue
        top = g[g["bitscore"] >= (1 - band) * g["bitscore"].max()]
        lins = []
        for t, s in zip(top["staxids"], top["sseqid"]):
            lin = hit_lineage(tax, t, s, fallback)
            if lin:
                lins.append(lin)
        rank, name = "", ""
        if lins:
            name = "mixed"
            for rk in RANKS:  # a rank a hit lacks (no 'order' in annelids) is skipped, not a disagreement
                vals = {lin[rk] for lin in lins if rk in lin}
                if len(vals) > 1:
                    break
                if vals:
                    rank, name = rk, vals.pop()
        rows.append(
            {
                "accession": q,
                "blast_lca_rank": rank,
                "blast_lca_taxon": name,
                "blast_lca_n": len(lins),
                "blast_lca_best_pident": float(top["pident"].max()),
            }
        )
    return pd.DataFrame(
        rows, columns=["accession", "blast_lca_rank", "blast_lca_taxon", "blast_lca_n", "blast_lca_best_pident"]
    )


def append_lca(
    hits_file: str | Path, hits: pd.DataFrame, tax: Taxonomy, fallback: dict[str, dict[str, str]] | None = None
) -> pd.DataFrame:
    """Write ``<hits>.lca.tsv`` = the BLAST rows with the query's LCA appended; return the per-query table."""
    lca = hits_lca(hits, tax, fallback=fallback)
    hf = Path(hits_file)
    hits.merge(lca, left_on="qseqid", right_on="accession", how="left").drop(columns="accession").to_csv(
        hf.with_suffix(".lca.tsv"), sep="\t", index=False
    )
    return lca


# ------------------------------------------------------------------ the dataset as its own reference

DS_COLS = ["accession", "ds_best_pident", "ds_best_organism", "ds_family", "ds_genus", "ds_n", "ds_family_conflict"]


def dataset_blast(
    fa: str | Path, rows: dict, blastn: str = "blastn", threads: int = 16, band: float = LCA_BAND
) -> pd.DataFrame:
    """BLAST the downloaded sequences of one marker against themselves (self hit dropped).

    The external database often has no close relative of a rare lineage (a ~78% hit to a barnacle says nothing);
    the other records of the same taxon do. Per query: best identity among the other records, and the family /
    genus those top hits (within ``band`` of the best bitscore) share (``mixed`` when they differ, '' when no
    record of the set aligns). ``rows``: accession (no version) -> table row with Family / Genus / Organism."""
    import os
    import shutil

    fa = Path(fa)
    mk = str(Path(blastn).with_name("makeblastdb")) if Path(blastn).parent != Path(".") else "makeblastdb"
    if not Path(mk).exists():
        mk = shutil.which("makeblastdb") or "makeblastdb"
    db = fa.with_suffix(".dsdb")
    subprocess.run([mk, "-in", str(fa), "-dbtype", "nucl", "-out", str(db)], check=True, capture_output=True)
    out = fa.with_suffix(".ds.tsv")
    cols = "qseqid sseqid pident length qcovs bitscore"
    subprocess.run(
        [
            blastn,
            "-task",
            "megablast",
            "-db",
            str(db),
            "-query",
            str(fa),
            "-num_threads",
            str(threads),
            "-max_target_seqs",
            "100",
            "-outfmt",
            f"6 {cols}",
            "-out",
            str(out),
        ],
        check=True,
        env={**os.environ},
    )
    res = []
    if out.stat().st_size:
        h = pd.read_csv(out, sep="\t", header=None, names=cols.split(), dtype={"qseqid": str, "sseqid": str})
        h = h[(h["qseqid"].map(acc_key) != h["sseqid"].map(acc_key)) & (h["qcovs"] >= MIN_QCOV)]
        for q, g in h.groupby("qseqid", sort=False):
            top = g[g["bitscore"] >= (1 - band) * g["bitscore"].max()]
            fams = {str(rows.get(acc_key(a), {}).get("Family", "")) for a in top["sseqid"]} - {""}
            gens = {str(rows.get(acc_key(a), {}).get("Genus", "")) for a in top["sseqid"]} - {""}
            best = top.loc[top["pident"].idxmax()]
            res.append(
                {
                    "accession": q,
                    "ds_best_pident": float(best["pident"]),
                    "ds_best_organism": str(rows.get(acc_key(best["sseqid"]), {}).get("Organism", "")),
                    "ds_family": (next(iter(fams)) if len(fams) == 1 else "mixed" if fams else ""),
                    "ds_genus": (next(iter(gens)) if len(gens) == 1 else "mixed" if gens else ""),
                    "ds_n": len(top),
                    "ds_family_conflict": bool(
                        float(best["pident"]) >= DS_MIN_PIDENT
                        and len(fams) == 1
                        and str(rows.get(acc_key(q), {}).get("Family", "")) not in ("", *fams)
                    ),
                }
            )
    for f in fa.parent.glob(fa.stem + ".dsdb*"):
        f.unlink()
    return pd.DataFrame(res, columns=DS_COLS)


# ------------------------------------------------------------------ running BLAST


def run_blast(
    fasta: str | Path, db: str | Path, out: str | Path, threads: int = 16, blastn: str = "blastn", max_targets: int = 30
) -> Path:
    """megablast of ``fasta`` against a nucleotide database; writes ``out`` (outfmt ``OUTFMT``)."""
    db = Path(db)
    env = {"BLASTDB": str(db.parent)}
    cmd = [
        blastn,
        "-task",
        "megablast",
        "-db",
        db.name,
        "-query",
        str(fasta),
        "-num_threads",
        str(threads),
        "-max_target_seqs",
        str(max_targets),
        "-outfmt",
        OUTFMT,
        "-out",
        str(out),
    ]
    logger.info("BLAST: %s", " ".join(cmd))
    import os

    subprocess.run(cmd, check=True, env={**os.environ, **env})
    return Path(out)


# ------------------------------------------------------------------ whole g2t run


def table_lineages(a: pd.DataFrame, tax: Taxonomy) -> dict[str, dict[str, str]]:
    """acc_key -> lineage of every record of a g2t table, from its Family / Genus columns: the fallback for hits
    whose taxid is newer than the local taxonomy (25 false conflicts in the Opheliidae pilot, 2026-12-02)."""
    out: dict[str, dict[str, str]] = {}
    by_fam: dict[str, dict[str, str]] = {}
    for acc, fam, gen in zip(a["ACCESSION"], a.get("Family", [""] * len(a)), a.get("Genus", [""] * len(a))):
        fam, gen = str(fam or ""), str(gen or "")
        if not fam and not gen:
            continue
        if fam not in by_fam:
            by_fam[fam] = tax.by_name(fam) if fam else {}
        lin = {k: v for k, v in by_fam[fam].items() if k not in ("genus", "species")}
        lin.update({k: v for k, v in (("family", fam), ("genus", gen)) if v})
        out[acc_key(str(acc))] = lin
    return out


def run_blastcheck(
    inputs, g2t_dir, db, threads: int = 16, blastn: str = "blastn", genes=None, tax: Taxonomy | None = None
) -> pd.DataFrame:
    """BLAST every marker of a g2t run against ``db`` and compare with the declared Family / Genus."""
    from g2t import phylo

    d = Path(g2t_dir)
    work = d / "organized_genes" / "blastcheck"
    work.mkdir(parents=True, exist_ok=True)
    tax = tax or Taxonomy()
    a = phylo._table(d)
    rows = {r["ACCESSION"]: r for _, r in a.iterrows()}
    fallback = table_lineages(a, tax)
    sets = phylo.marker_sets(list(inputs), d, True, "")
    out: list[dict] = []
    lca_tab: list[pd.DataFrame] = []
    ds_tab: list[pd.DataFrame] = []
    for g, entries in sets.items():
        if genes and g not in genes or not entries:
            continue
        fa, hf = work / f"{g}.fa", work / f"{g}.hits.tsv"
        with open(fa, "w") as fh:
            for acc, (seq, _tip) in entries.items():
                fh.write(f">{acc}\n{seq}\n")
        run_blast(fa, db, hf, threads=threads, blastn=blastn)
        ds_tab.append(dataset_blast(fa, rows, blastn=blastn, threads=threads).assign(gene=g))
        if hf.stat().st_size == 0:
            out += [
                {
                    "accession": acc,
                    "gene": g,
                    "organism": rows.get(acc_key(acc), {}).get("Organism", ""),
                    "gate": "no_hit",
                    "note": "no BLAST hit",
                }
                for acc in entries
            ]
            continue
        hits = read_hits(hf)
        lca_tab.append(append_lca(hf, hits, tax, fallback).assign(gene=g))
        declared, org, syn = {}, {}, {}
        for q in hits["qseqid"].unique():
            r = rows.get(acc_key(q))
            if r is None:
                continue
            org[q] = r["Organism"]
            lin = tax.by_name(r["Family"]) or tax.by_name(r["Genus"])
            declared[q] = {
                **lin,
                **({"family": r["Family"]} if r["Family"] else {}),
                **({"genus": r["Genus"]} if r["Genus"] else {}),
            }
            sp = species_of(r["Organism"])
            if sp:
                acc_sp = tax.accepted(sp)
                if acc_sp and acc_sp[1] != sp and tax.lineage(acc_sp[0]).get("species") == acc_sp[1]:
                    # a synonym (Nereis diversicolor = Hediste diversicolor): compare with the accepted lineage
                    syn[q] = f"{sp} = {acc_sp[1]}"
                    declared[q] = {**declared[q], **tax.lineage(acc_sp[0])}
                    sp = acc_sp[1]
                declared[q]["species"] = sp
        seen = set(hits["qseqid"].unique())
        for acc in entries:  # a query without any hit is 'unchecked', not absent from the table
            if acc not in seen:
                out.append(
                    {
                        "accession": acc,
                        "gene": g,
                        "organism": rows.get(acc_key(acc), {}).get("Organism", ""),
                        "gate": "no_hit",
                        "note": "no BLAST hit",
                    }
                )
        for x in check_all(hits, declared, {q: g for q in declared}, tax, fallback):
            out.append(
                {
                    "accession": x.accession,
                    "gene": g,
                    "organism": org.get(x.accession, ""),
                    "gate": x.gate,
                    "lca_rank": x.lca_rank,
                    "lca_taxon": x.lca_taxon,
                    "best_pident": x.best_pident,
                    "n_units": x.n_units,
                    "conflict_rank": x.conflict_rank,
                    "own_best": x.own_best,
                    "other_best": x.other_best,
                    "same_batch_hit": x.same_batch_hit,
                    "agrees": x.agrees,
                    "reverse": x.reverse,
                    "note": x.note,
                    "confirmed_rank": x.confirmed_rank,
                    "declared_rank": x.declared_rank,
                    "resolved": x.resolved,
                    "weak": x.weak,
                    "synonym": syn.get(x.accession, ""),
                    "declared_lineage": ";".join(
                        f"{rk}:{declared.get(x.accession, {})[rk]}"
                        for rk in RANKS
                        if declared.get(x.accession, {}).get(rk)
                    ),
                }
            )
    df = pd.DataFrame(out)
    if lca_tab and not df.empty:
        df = df.merge(pd.concat(lca_tab), on=["accession", "gene"], how="left")
    if ds_tab and not df.empty:
        df = df.merge(pd.concat(ds_tab), on=["accession", "gene"], how="left")
    return df

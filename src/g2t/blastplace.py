"""g2t-screen --place: test BLAST conflicts in a gene tree with the taxa BLAST pointed to.

BLAST (and its LCA) is unreliable when the best hits are distant (~70-80% COI): the reference database may simply
lack close relatives, and saturated third codon positions make unrelated taxa look as similar as the true family.
A sequence of Armandia (Opheliidae) came out as 'genus Ficus' (Mollusca) at 71.6% that way, although a tree places
it with Opheliidae and an AU test rejects the mollusc placement (p = 2e-103; pilot 2026-12-02).

Only records BLAST disputes are tested (blastcheck ``conflict_rank`` set, or a plain BLAST LCA outside the declared
lineage). For each one:

  1. tips: the query, <= 3 records per genus of the declared family from the dataset itself, and the foreign BLAST
     hits (aligned region, fetched with blastdbcmd; <= 4 per hypothesis group). A foreign group is a phylum when the
     hit's phylum differs from the declared one, else a family;
  2. FastTree (stage ``fasttree``): when the query's sister clade is one foreign group with SH-like support >= 0.9,
     the tree agrees with BLAST and the record is ``foreign:<group>``. Overturning BLAST needs more than that, so
     every other outcome goes to stage 2;
  3. IQ-TREE (stage ``iqtree``): ML tree with UFBoot, one constrained tree per hypothesis (query monophyletic with the
     declared family = H0, or with foreign group k = Hk), AU test (Shimodaira 2002, Syst Biol 51:492,
     doi:10.1080/10635150290069913). ``declared``: H0 not rejected and every foreign hypothesis rejected (p < 0.05);
     ``foreign:<group>``: H0 rejected and exactly one foreign hypothesis kept; otherwise ``unresolved``.

The result is evidence for the verdict, not a verdict: ``declared`` withdraws the BLAST conflict, ``foreign``
confirms it, ``unresolved`` leaves it as it was.
"""

from __future__ import annotations

import logging
import os
import re
import shutil
import subprocess
from collections.abc import Callable
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass, field
from io import StringIO
from pathlib import Path

import pandas as pd

from g2t.blastcheck import RANKS, Taxonomy, acc_key, read_hits

logger = logging.getLogger("g2t.blastplace")

ALPHA = 0.05  # AU p below this rejects a hypothesis
SH_SUPPORT = 0.90  # FastTree SH-like local support for a stage-1 decision
REFS_PER_GENUS = 3
HITS_PER_GROUP = 4
MAX_HYPOTHESES = 3
TOP_HITS = 40
MIN_QCOV = 50.0
DEFAULT_MODEL = "GTR+F+I+G4"  # fixed: ModelFinder (MFP) costs 5-30 min per tree; --place-model MFP for it
COLS = [
    "accession",
    "gene",
    "placement_hypothesis",
    "placement_stage",
    "placement_sister",
    "placement_support",
    "ufboot",
    "au_p",
    "placement_n_tips",
    "placement_note",
]


# ------------------------------------------------------------------ which records, which groups


def parse_lineage(s: str) -> dict[str, str]:
    """'phylum:Annelida;family:Opheliidae' -> {'phylum': 'Annelida', 'family': 'Opheliidae'}."""
    out = {}
    for part in str(s or "").split(";"):
        if ":" in part:
            k, v = part.split(":", 1)
            if k.strip() and v.strip():
                out[k.strip()] = v.strip()
    return out


def format_lineage(lin: dict[str, str]) -> str:
    return ";".join(f"{rk}:{lin[rk]}" for rk in RANKS if lin.get(rk))


PLACE_RANKS = ("phylum", "class", "order", "family")  # the tree tests family membership, nothing finer


def lca_conflict(
    rank: str, taxon: str, declared: dict[str, str], lineage_by_name: Callable[[str], dict[str, str]] | None = None
) -> bool:
    """A plain BLAST LCA (rank, taxon) outside the declared family: it contradicts the declared lineage at family
    or above, or (a genus / species LCA) its own family, looked up by name, is not the declared family. A genus or
    species dispute inside the declared family is not a placement question (Thoracophelia arctica records 100%
    identical to T. minuta came back 'declared' in the Opheliidae run, 2026-12-02, and would have hidden it)."""
    if not rank or not taxon or taxon == "mixed" or rank not in RANKS:
        return False
    if rank in PLACE_RANKS:
        return bool(declared.get(rank)) and declared[rank] != taxon
    fam = (lineage_by_name(taxon) if lineage_by_name else {}).get("family", "")
    return bool(fam and declared.get("family")) and fam != declared["family"]


def is_candidate(row: dict, lineage_by_name: Callable[[str], dict[str, str]] | None = None) -> bool:
    """A blastcheck row BLAST places outside the declared family: a consensus conflict at family or above, a BLAST
    LCA outside the declared family, or an LCA already mixed at phylum."""
    if str(row.get("gate") or "") == "no_hit":
        return False  # no hit covers half the query: nothing to put in a tree (an LCA of short partial hits)
    cr = str(row.get("conflict_rank") or "").strip()
    if cr:
        return cr in PLACE_RANKS
    if str(row.get("blast_lca_taxon") or "") == "mixed":
        return True
    return lca_conflict(
        str(row.get("blast_lca_rank") or ""),
        str(row.get("blast_lca_taxon") or ""),
        parse_lineage(str(row.get("declared_lineage") or "")),
        lineage_by_name,
    )


def group_label(lin: dict[str, str], declared: dict[str, str]) -> str:
    """Hypothesis group of a foreign hit: its phylum when that differs from the declared phylum, else its family
    (order / class / phylum when the family is unknown). '' when it is the declared family or unknown."""
    if not lin:
        return ""
    dp, dfam = declared.get("phylum", ""), declared.get("family", "")
    if lin.get("phylum") and dp and lin["phylum"] != dp:
        return lin["phylum"]
    if dfam and lin.get("family") == dfam:
        return ""
    for rk in ("family", "order", "class", "phylum"):
        if lin.get(rk):
            return lin[rk]
    return ""


# ------------------------------------------------------------------ tree reading and decisions


def sister(
    newick: str, query: str, group_of: dict[str, str], cover: dict[str, float], min_cover: float = 0.5
) -> tuple[list[str], float]:
    """Groups in the query's sister clade (smallest clade with >= 1 usable other tip, any support) and its
    support (0-1)."""
    from g2t import phylo

    names, parts = phylo.splits(newick)
    if query not in names:
        return [], 0.0
    usable = sum(1 << i for i, n in enumerate(names) if n != query and cover.get(n, 0) >= min_cover)
    mask, sup = phylo.neighbours(names.index(query), len(names), parts, usable, 0.0, min_others=1)
    return sorted({group_of.get(names[j], "?") for j in range(len(names)) if mask >> j & 1}), sup


def stage1_decide(sis: list[str], sup: float, h0: str, support: float = SH_SUPPORT) -> str:
    """FastTree can only *confirm* BLAST: the sister clade is one foreign group with good support."""
    if len(sis) == 1 and sis[0] not in (h0, "query", "?") and sup >= support:
        return f"foreign:{sis[0]}"
    return ""


def parse_au(iqtree_report: str) -> list[float]:
    """p-AU of each user tree, in input order, from an IQ-TREE .iqtree report (last column of the table)."""
    sec = iqtree_report[iqtree_report.find("USER TREES") :]
    out = []
    for line in sec.splitlines():
        if not re.match(r"\s*\d+\s+-\d", line):
            continue
        vals = re.findall(r"(\d+(?:\.\d+)?(?:e[-+]?\d+)?)\s*[+-]", line)
        if len(vals) >= 5:
            out.append(float(vals[-1]))
    return out


def au_decide(p: dict[str, float], h0: str, alpha: float = ALPHA) -> str:
    """'declared', 'foreign:<group>' or 'unresolved' from AU p-values per hypothesis ({group: p})."""
    if h0 not in p:
        return "unresolved"
    kept = [g for g, v in p.items() if g != h0 and v >= alpha]
    if p[h0] >= alpha and not kept:
        return "declared"
    if p[h0] < alpha and len(kept) == 1:
        return f"foreign:{kept[0]}"
    return "unresolved"


# ------------------------------------------------------------------ sequences


def fetch_ranges(db: str | Path, blastdbcmd: str, ranges: list[tuple[str, int, int]]) -> dict[str, str]:
    """{sseqid: subsequence} of (sseqid, sstart, send) BLAST coordinates; minus strand when sstart > send."""
    out: dict[str, str] = {}
    db = Path(db)
    env = {**os.environ, "BLASTDB": str(db.parent)}
    for acc, s, e in ranges:
        lo, hi, strand = (s, e, "plus") if s <= e else (e, s, "minus")
        entry = acc.split("|")[-2] if acc.count("|") >= 2 else acc
        r = subprocess.run(
            [blastdbcmd, "-db", db.name, "-entry", entry, "-range", f"{lo}-{hi}", "-strand", strand, "-outfmt", "%s"],
            capture_output=True,
            text=True,
            env=env,
        )
        seq = r.stdout.strip().split("\n")[0] if r.returncode == 0 else ""
        if seq:
            out[acc] = seq
        else:
            logger.info("blastdbcmd: no sequence for %s (%s)", acc, r.stderr.strip()[:200])
    return out


@dataclass
class Case:
    accession: str
    gene: str
    declared: dict[str, str]
    h0: str
    seqs: dict[str, str] = field(default_factory=dict)
    group_of: dict[str, str] = field(default_factory=dict)
    note: str = ""


def assemble(
    query: str,
    gene: str,
    qseq: str,
    declared: dict[str, str],
    study: dict,
    family_of: dict[str, str],
    hits: pd.DataFrame,
    lineage_of: Callable[[str, str], dict[str, str]],
    fetch: Callable[[list[tuple[str, int, int]]], dict[str, str]],
    exclude: set[str],
    context: pd.DataFrame | None = None,
) -> Case:
    """Tips for one disputed record. ``study``: {acc: (seq, Tip)} of this gene; ``family_of``: acc_key -> declared
    Family of the dataset records; ``lineage_of(staxids, sseqid)`` -> {rank: name};
    ``fetch(ranges)`` -> {sseqid: seq}; ``context``: the hits of all records of this marker (a third group)."""
    h0 = declared.get("family", "")
    c = Case(query, gene, declared, h0)
    c.seqs[query], c.group_of[query] = qseq, "query"
    # H0: the declared family from the dataset itself (other disputed records excluded), longest first
    per: dict[str, int] = {}
    for acc, (s, t) in sorted(study.items(), key=lambda x: -len(x[1][0])):
        k = acc_key(acc)
        if k in exclude or k == acc_key(query) or not h0 or family_of.get(k) != h0:
            continue
        g = getattr(t, "genus", "") or acc
        if per.get(g, 0) < REFS_PER_GENUS:
            per[g] = per.get(g, 0) + 1
            c.seqs[acc], c.group_of[acc] = s, h0
    # foreign groups from the BLAST hits, best first
    have = {acc_key(a) for a in c.seqs}
    order: list[str] = []
    count: dict[str, int] = {}
    want: list[tuple[str, int, int]] = []
    wgrp: dict[str, str] = {}

    def take(tab: pd.DataFrame, new_groups: int) -> None:
        h = tab[(tab["sseqid"].map(acc_key) != acc_key(query)) & (tab["qcovs"] >= MIN_QCOV)]
        added = 0
        for r in h.sort_values("bitscore", ascending=False).itertuples():
            if len(want) >= TOP_HITS:
                break
            k = acc_key(str(r.sseqid))
            if k in have or k in exclude:
                continue
            lab = group_label(lineage_of(str(r.staxids), str(r.sseqid)), declared)
            if not lab or count.get(lab, 0) >= HITS_PER_GROUP:
                continue
            if lab not in order:
                if len(order) >= MAX_HYPOTHESES or added >= new_groups:
                    continue
                order.append(lab)
                added += 1
            count[lab] = count.get(lab, 0) + 1
            have.add(k)
            want.append((str(r.sseqid), int(r.sstart), int(r.send)))
            wgrp[str(r.sseqid)] = lab

    take(hits, MAX_HYPOTHESES)
    if order and len(order) < 2 and context is not None and len(context):
        # H0 + one foreign group is untestable in an unrooted tree: 'query with A' and 'query with B' are both met
        # by the query on the branch between them (every 18S Opheliidae-vs-Streptophyta AU came back p > 0.05 for
        # both, 2026-12-02). A third group from the other records' hits of this marker separates them.
        take(context, 1)

    for acc, s in fetch(want).items():
        c.seqs[acc_key(acc)], c.group_of[acc_key(acc)] = s, wgrp[acc]
    n0 = sum(1 for v in c.group_of.values() if v == h0)
    nf = len(c.group_of) - n0 - 1
    groups = {v for v in c.group_of.values() if v not in ("query", h0)}
    if not n0:
        c.note = f"no reference of the declared family {h0 or '?'} in the dataset"
    elif not want:
        c.note = f"no foreign BLAST hit covering >= {MIN_QCOV:.0f}% of the query"
    elif not nf:
        c.note = "no foreign BLAST hit sequence available (blastdbcmd)"
    elif len(groups) < 2:
        c.note = "only one foreign group: an unrooted tree cannot tell the hypotheses apart"
    return c


# ------------------------------------------------------------------ running the trees


def _rename(newick: str, real: dict[str, str]) -> str:
    from Bio import Phylo

    t = Phylo.read(StringIO(newick), "newick")
    for tip in t.get_terminals():
        tip.name = real[tip.name]
    buf = StringIO()
    Phylo.write(t, buf, "newick")
    return buf.getvalue().strip()


def _ml_and_au(c: Case, work: Path, iqtree: str, model: str, threads: int) -> tuple[dict[str, float], list[str], float]:
    """Stage 2 on the stage-1 alignment (trim.aln, tips s0..sN in ``c.seqs`` order)."""
    code = {k: f"s{i}" for i, k in enumerate(c.seqs)}
    real = {v: k for k, v in code.items()}
    base = [iqtree, "-s", str(work / "trim.aln"), "-m", model, "-T", str(threads), "-quiet", "-redo"]
    subprocess.run(base + ["-B", "1000", "--prefix", str(work / "ml")], check=True, capture_output=True)
    if model.upper() in ("MFP", "TEST", "MF"):
        m = re.search(r"Best-fit model according to BIC: (\S+)", (work / "ml.iqtree").read_text())
        base[base.index("-m") + 1] = m.group(1) if m else DEFAULT_MODEL
    ml = _rename((work / "ml.treefile").read_text().strip(), real)
    (work / "ml.nwk").write_text(ml + "\n")
    sis, sup = sister(ml, c.accession, c.group_of, {k: 1.0 for k in c.seqs})
    hyps = [c.h0] + [g for g in dict.fromkeys(c.group_of.values()) if g not in ("query", c.h0)]
    trees = []
    for k, g in enumerate(hyps):
        ins = [code[a] for a, gg in c.group_of.items() if gg == g] + [code[c.accession]]
        rest = [code[a] for a, gg in c.group_of.items() if gg not in (g, "query")]
        cons = work / f"H{k}.cons"
        cons.write_text(f"(({','.join(ins)}),{','.join(rest)});\n")
        subprocess.run(base + ["-g", str(cons), "--prefix", str(work / f"H{k}")], check=True, capture_output=True)
        trees.append((work / f"H{k}.treefile").read_text().strip())
    # the unconstrained ML tree goes in last: an AU candidate set without it makes the best hypothesis look
    # better than it is (Shimodaira 2002); its own p-value is not a hypothesis and is dropped
    trees.append((work / "ml.treefile").read_text().strip())
    (work / "cands.trees").write_text("\n".join(trees) + "\n")
    subprocess.run(
        base + ["-z", str(work / "cands.trees"), "-n", "0", "-zb", "10000", "-au", "--prefix", str(work / "au")],
        check=True,
        capture_output=True,
    )
    ps = parse_au((work / "au.iqtree").read_text())
    if len(ps) != len(hyps) + 1:
        raise ValueError(f"AU table has {len(ps)} trees, expected {len(hyps) + 1}")
    return dict(zip(hyps, ps)), sis, sup


def place_case(c: Case, work: Path, tools, iqtree: str | None, model: str, threads: int) -> dict:
    from g2t import phylo

    row = {
        "accession": c.accession,
        "gene": c.gene,
        "placement_hypothesis": "unresolved",
        "placement_stage": "",
        "placement_sister": "",
        "placement_support": "",
        "ufboot": "",
        "au_p": "",
        "placement_n_tips": len(c.seqs),
        "placement_note": c.note,
    }
    if c.note:
        row["placement_hypothesis"] = ""  # not tested (no tree), unlike 'unresolved' (tested, undecided)
        return row
    work.mkdir(parents=True, exist_ok=True)
    try:
        nwk, cover = phylo.build_tree(c.seqs, tools, work, threads=threads)
    except Exception as e:  # noqa: BLE001 - one failed tree must not stop the others
        row["placement_note"] = f"tree failed: {e}"
        return row
    (work / "fasttree.nwk").write_text(nwk + "\n")
    sis, sup = sister(nwk, c.accession, c.group_of, cover)
    row.update(placement_stage="fasttree", placement_sister="/".join(sis), placement_support=round(sup * 100))
    notes = []
    if cover.get(c.accession, 0) < 0.5:
        notes.append(f"query covers {cover.get(c.accession, 0):.0%} of the aligned core")
    d = stage1_decide(sis, sup, c.h0)
    if d:
        row.update(placement_hypothesis=d, placement_note="; ".join(notes))
        return row
    if not iqtree:
        row["placement_note"] = "; ".join(notes + ["IQ-TREE not found: AU test skipped"])
        return row
    try:
        p, sis2, sup2 = _ml_and_au(c, work, iqtree, model, threads)
    except (subprocess.CalledProcessError, OSError, ValueError) as e:
        row["placement_note"] = "; ".join(notes + [f"IQ-TREE failed: {e}"])
        return row
    row.update(
        placement_stage="iqtree",
        placement_sister="/".join(sis2),
        ufboot=round(sup2 * 100),
        au_p=";".join(f"{g}={v:.3g}" for g, v in p.items()),
        placement_hypothesis=au_decide(p, c.h0),
        placement_note="; ".join(notes),
    )
    return row


def parse_only(spec: str) -> set[str]:
    """``--place-only`` value: a file with one accession per line, or accessions separated by commas / spaces.
    Returns version-less accession keys."""
    p = Path(spec)
    text = p.read_text() if p.is_file() else spec
    lines = (ln.split("#")[0] for ln in text.splitlines())
    return {acc_key(t) for ln in lines for t in re.split(r"[,\s;]+", ln) if t}


def place_all(
    blast: pd.DataFrame,
    inputs,
    g2t_dir,
    db,
    hits_dir,
    blastn: str = "blastn",
    threads: int = 16,
    model: str = DEFAULT_MODEL,
    jobs: int = 4,
    tax: Taxonomy | None = None,
    fallback: dict[str, dict[str, str]] | None = None,
    only: set[str] | None = None,
) -> pd.DataFrame:
    """Tree placement of every disputed record of a blastcheck table (``blastcheck.run_blastcheck`` output).
    ``hits_dir`` holds the ``<gene>.hits.tsv`` files of that run; ``fallback``: acc_key -> lineage for hit taxids the
    local taxonomy does not know. ``only`` (acc_key set): place exactly these records, disputed or not, and no
    others."""
    from g2t import phylo

    cols = pd.DataFrame(columns=COLS)
    if blast is None or blast.empty:
        return cols
    tax = tax or Taxonomy()
    rows = blast.fillna("").to_dict("records")
    if only is not None:
        cand = [r for r in rows if acc_key(str(r["accession"])) in only]
        for miss in sorted(only - {acc_key(str(r["accession"])) for r in cand}):
            logger.warning("--place-only: %s not in the BLAST table (no marker record?)", miss)
    else:
        cand = [r for r in rows if is_candidate(r, tax.by_name)]
    if not cand:
        return cols
    fb = fallback or {}
    tools = phylo.Tools.find(iqtree=False)
    iqtree = phylo.find_tool("iqtree3", "iqtree2", "iqtree")
    bdc = str(Path(blastn).with_name("blastdbcmd")) if Path(blastn).parent != Path(".") else ""
    if not bdc or not Path(bdc).exists():
        bdc = shutil.which("blastdbcmd") or phylo.find_tool("blastdbcmd") or "blastdbcmd"
    a = phylo._table(g2t_dir)
    family_of = {str(k): str(f) for k, f in zip(a["ACCESSION"], a["Family"])}
    sets = phylo.marker_sets(list(inputs), g2t_dir, True, "")
    exclude = {acc_key(str(r["accession"])) for r in cand}

    def lineage_of(staxids: str, sseqid: str) -> dict[str, str]:
        tid = staxids.split(";")[0]
        lin = tax.lineage(int(tid)) if tid.isdigit() else {}
        return lin or fb.get(acc_key(sseqid), {})

    cases = []
    hits_cache: dict[str, pd.DataFrame] = {}
    for r in cand:
        g, q = str(r["gene"]), str(r["accession"])
        hf = Path(hits_dir) / f"{g}.hits.tsv"
        if g not in hits_cache:
            hits_cache[g] = read_hits(hf) if hf.exists() and hf.stat().st_size else pd.DataFrame()
        allh = hits_cache[g]
        hq = allh[allh["qseqid"] == q] if len(allh) else allh
        study = sets.get(g, {})
        declared = parse_lineage(str(r.get("declared_lineage", "")))
        if not declared.get("family"):
            declared["family"] = family_of.get(acc_key(q), "")
        if q not in study or hq.empty:
            cases.append(
                Case(q, g, declared, declared.get("family", ""), note="query sequence or its BLAST hits not found")
            )
            continue
        cases.append(
            assemble(
                q,
                g,
                study[q][0],
                declared,
                study,
                family_of,
                hq,
                lineage_of,
                lambda rg: fetch_ranges(db, bdc, rg),
                exclude,
                context=allh,
            )
        )
    work = Path(hits_dir) / "place"
    jobs = max(1, min(jobs, len(cases)))
    per = max(1, threads // jobs)
    logger.info("tree placement of %d BLAST-disputed records (%d at a time, %d threads each)", len(cases), jobs, per)
    with ThreadPoolExecutor(jobs) as ex:
        rows = list(
            ex.map(lambda c: place_case(c, work / f"{c.gene}_{acc_key(c.accession)}", tools, iqtree, model, per), cases)
        )
    return pd.DataFrame(rows, columns=COLS)

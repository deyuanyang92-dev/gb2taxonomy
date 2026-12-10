"""g2t-attrib: six ways to check whether a sequence belongs to the genus / family it is named for.

Every method writes into its own sub-directory of one output directory, so the user always knows where
a result is:

    OUT/input/               queries.csv + query_<gene>.fasta   (written by `prepare`)
    OUT/M1_kmer/             k-mer outliers               (from a g2t-screen run)
    OUT/M2_genetree/         gene-tree placement          (from a g2t-screen run)
    OUT/M3_blast_topn/       BLAST top-N: best hit's genus / family
    OUT/M4_blast_lca/        BLAST top-N: weighted LCA of the hits
    OUT/M5_pdist/            MAFFT p-distance: nearest same-genus vs nearest other-genus
    OUT/M6_placement_au/     tree placement + AU test on the online hit sequences
    OUT/shared/blast_online/ raw online BLAST results used by M3 and M4
    OUT/compare/             per_sequence_table.csv (one column per method) and combination counts

Each method directory holds `flags.csv` (qid, gene, acc, organism, verdict), `detail.csv` and a README.md.
`g2t-attrib check OUT` verifies the layout: every flags.csv covers every query, nothing is missing.

Sub-commands: prepare, kmer, tree, blast, blasttop, blastlca, pdist, place, compare, check.
"""

from __future__ import annotations

import argparse
import collections
import json
import logging
import re
import shutil
import subprocess
import sys
import time
from collections.abc import Callable, Iterable
from pathlib import Path

import pandas as pd

from g2t._argparse import ArgumentParser

logger = logging.getLogger("g2t.attrib")

METHODS = {
    "kmer": ("M1_kmer", "M1", "k-mer outliers (g2t-screen)"),
    "tree": ("M2_genetree", "M2_tree", "gene tree (g2t-screen phylo)"),
    "blasttop": ("M3_blast_topn", "M3", "BLAST top-N best hit"),
    "blastlca": ("M4_blast_lca", "M4", "BLAST top-N weighted LCA"),
    "pdist": ("M5_pdist", "M5", "MAFFT p-distance"),
    "place": ("M6_placement_au", "M6", "tree placement + AU test"),
}
FLAG_COLS = ["qid", "gene", "acc", "organism", "verdict"]
QUERY_COLS = ["qid", "gene", "acc", "organism", "genus", "len", "source"]
GATE = {"coi": 85.0, "16s": 80.0}  # best-hit identity below this = no_ref (never called contamination)
BLAST_COLS = [
    "qseqid",
    "sseqid",
    "stitle",
    "pident",
    "length",
    "mismatch",
    "gapopen",
    "qstart",
    "qend",
    "sstart",
    "send",
    "evalue",
    "bitscore",
    "qcovs",
]
PDIST_MIN_OVERLAP = 100
LCA_SHARE = 0.8
README_TXT = (
    "# {title}\n\n{desc}\n\n- flags.csv: qid, gene, acc, organism, verdict ({values})\n- detail.csv: {detail}\n"
)
VALUES = {
    "kmer": "empty = not flagged; otherwise the g2t-screen flag",
    "tree": "empty = not flagged; otherwise the g2t phylo flag",
    "blasttop": "ok / genus / family / phylum / no_ref",
    "blastlca": "ok / genus / family / phylum / no_ref",
    "pdist": "ok / genus / no_ref / na",
    "place": "ok / foreign / unres / untested (detail.csv has the foreign group)",
}


# ------------------------------------------------------------------ layout


def method_dir(out: str | Path, key: str) -> Path:
    d = Path(out) / METHODS[key][0]
    d.mkdir(parents=True, exist_ok=True)
    return d


def read_queries(out: str | Path) -> pd.DataFrame:
    p = Path(out) / "input" / "queries.csv"
    if not p.exists():
        raise SystemExit(f"{p} not found: run 'g2t-attrib prepare' first")
    return pd.read_csv(p, dtype=str, keep_default_na=False)


def write_method(
    out: str | Path,
    key: str,
    verdicts: dict[str, str],
    detail: pd.DataFrame,
    detail_note: str = "method-specific columns",
) -> Path:
    """Write OUT/<method dir>/{flags.csv, detail.csv, README.md}; `verdicts` maps qid -> verdict (missing = '')."""
    q = read_queries(out)
    d = method_dir(out, key)
    f = q[["qid", "gene", "acc", "organism"]].copy()
    f["verdict"] = f.qid.map(lambda x: verdicts.get(x, ""))
    f.to_csv(d / "flags.csv", index=False)
    detail.to_csv(d / "detail.csv", index=False)
    title = f"{METHODS[key][1]} {METHODS[key][2]}"
    (d / "README.md").write_text(
        README_TXT.format(
            title=title, desc="Written by g2t-attrib " + key + ".", values=VALUES[key], detail=detail_note
        ),
        encoding="utf-8",
    )
    return d


def check_layout(out: str | Path) -> list[str]:
    """Problems of an output directory (empty list = fine): every method dir present has a flags.csv with
    the query ids of input/queries.csv exactly once each, and a README.md."""
    out = Path(out)
    problems: list[str] = []
    qp = out / "input" / "queries.csv"
    if not qp.exists():
        return [f"missing {qp}"]
    ids = list(pd.read_csv(qp, dtype=str, keep_default_na=False).qid)
    if len(ids) != len(set(ids)):
        problems.append("input/queries.csv: duplicate qid")
    for _key, (dname, _col, _desc) in METHODS.items():
        d = out / dname
        if not d.is_dir():
            problems.append(f"{dname}/ missing (method not run)")
            continue
        fp = d / "flags.csv"
        if not fp.exists():
            problems.append(f"{dname}/flags.csv missing")
            continue
        f = pd.read_csv(fp, dtype=str, keep_default_na=False)
        if list(f.columns) != FLAG_COLS:
            problems.append(f"{dname}/flags.csv columns {list(f.columns)}")
            continue
        miss, extra = set(ids) - set(f.qid), set(f.qid) - set(ids)
        if miss:
            problems.append(f"{dname}/flags.csv lacks {len(miss)} queries, e.g. {sorted(miss)[:3]}")
        if extra or len(f) != len(set(f.qid)):
            problems.append(f"{dname}/flags.csv has {len(extra)} unknown / duplicate rows")
        if not (d / "README.md").exists():
            problems.append(f"{dname}/README.md missing")
    return problems


# ------------------------------------------------------------------ M3 / M4: BLAST top-N


def genus_of_title(title: str) -> str:
    """Genus of a BLAST subject title ('gb|X|  Ophelia limacina ...'; UNVERIFIED:/PREDICTED: prefixes skipped)."""
    m = re.search(r"(?:gb|emb|dbj)\|[A-Z0-9_]+\.\d+\|\s*(\S+)\s*(\S*)", title)
    if m:
        g = m.group(2) if m.group(1) in ("UNVERIFIED:", "PREDICTED:", "MAG:", "TPA:") else m.group(1)
        return g
    w = title.split()
    if w and w[0] in ("UNVERIFIED:", "PREDICTED:", "MAG:", "TPA:") and len(w) > 1:
        return w[1]
    return w[0] if w else ""


def hit_accessions(title: str) -> list[str]:
    return [m.group(1) for m in re.finditer(r"(?:gb|emb|dbj)\|([A-Z0-9_]+)\.\d+\|", title)]


def blast_summary(
    hits: pd.DataFrame, own_acc: str, own_genus: str, family: str, n: int, lineage_of: Callable[[str], list[str]]
) -> dict:
    """Reduce the BLAST hits of one query (best bitscore first) to the top-N facts.
    The query's own record is skipped. `lineage_of(genus)` returns the lineage list (root ... genus)."""
    sub = hits.sort_values("bitscore", ascending=False)
    top: list[tuple[str, str, float, float, float]] = []
    for r in sub.itertuples():
        if own_acc in hit_accessions(r.stitle):
            continue
        top.append((r.sseqid, genus_of_title(r.stitle), float(r.pident), float(r.qcovs), float(r.bitscore)))
        if len(top) >= n:
            break
    genera = [t[1] for t in top]
    lin = [lineage_of(g) or [g] for g in genera]
    fams = [(lin_i[-2] if len(lin_i) >= 2 else "?") for lin_i in lin]
    w = [t[4] for t in top]
    tot = sum(w) or 1.0
    lca: list[str] = []
    for d in range(max((len(x) for x in lin), default=0)):
        c: dict[str, float] = collections.defaultdict(float)
        for x, wi in zip(lin, w):
            if len(x) > d and len(x) > 1:
                c[x[d]] += wi
        if not c:
            break
        taxon, v = max(c.items(), key=lambda kv: kv[1])  # first max = Counter.most_common tie order
        if v / tot < LCA_SHARE:
            break
        lca.append(taxon)
    return dict(
        n=len(top),
        own=own_genus,
        top1_genus=genera[0] if genera else "",
        top1_lineage=";".join(lin[0]) if lin else "",
        top1_family=fams[0] if fams else "",
        top1_pident=top[0][2] if top else None,
        top1_qcov=top[0][3] if top else None,
        share_own=sum(g == own_genus for g in genera) / max(len(genera), 1),
        genus_set=",".join(sorted(set(genera))),
        family_set=",".join(sorted(set(fams))),
        lca=";".join(lca),
        lca_deepest=lca[-1] if lca else "",
        lca_has_own=own_genus in lca,
        lca_has_family=family in lca,
    )


def verdict_top(s: dict, gene: str, family: str, phylum: str = "Annelida") -> str:
    """M3: best hit's lineage vs the declared family / genus. Below the identity gate: no_ref."""
    if s["top1_pident"] is None or s["top1_pident"] < GATE.get(gene, 80.0):
        return "no_ref"
    lin = s["top1_lineage"].split(";")
    if family in lin:
        return "ok" if (s["top1_genus"] == s["own"] or s["share_own"] >= 0.5) else "genus"
    return "family" if phylum in lin else "phylum"


def verdict_lca(s: dict, gene: str, family: str, phylum: str = "Annelida") -> str:
    """M4: weighted LCA of the top-N hits vs the declared genus / family."""
    if s["top1_pident"] is None or s["top1_pident"] < GATE.get(gene, 80.0):
        return "no_ref"
    lca = s["lca"].split(";") if s["lca"] else []
    if s["own"] in lca:
        return "ok"
    if family in lca:
        return "ok" if (s["share_own"] >= 0.5 or s["top1_genus"] == s["own"]) else "genus"
    return "family" if phylum in lca else "phylum"


class GenusLineage:
    """Genus -> lineage list from NCBI Taxonomy (Entrez), cached in a json file."""

    def __init__(self, cache: Path, email: str):
        self.path, self.email = cache, email
        self.cache: dict[str, list[str] | None] = json.loads(cache.read_text()) if cache.exists() else {}

    def __call__(self, genus: str) -> list[str] | None:
        if genus in self.cache:
            return self.cache[genus]
        if not re.fullmatch(r"[A-Z][a-z]+", genus or ""):
            return None
        from Bio import Entrez

        Entrez.email = self.email  # type: ignore[assignment]
        try:
            r = Entrez.read(Entrez.esearch(db="taxonomy", term=genus + "[Scientific Name]"))
            time.sleep(0.4)
            if r["IdList"]:
                rec = Entrez.read(Entrez.efetch(db="taxonomy", id=r["IdList"][0], retmode="xml"))[0]
                time.sleep(0.4)
                self.cache[genus] = [x["ScientificName"] for x in rec["LineageEx"]] + [rec["ScientificName"]]
            else:
                self.cache[genus] = None
        except Exception as e:  # network: leave uncached, retry next run
            logger.warning("lineage of %s: %s", genus, e)
            return None
        return self.cache[genus]

    def save(self) -> None:
        self.path.parent.mkdir(parents=True, exist_ok=True)
        self.path.write_text(json.dumps(self.cache))


def read_blast_tables(paths: Iterable[Path]) -> pd.DataFrame:
    frames = [pd.read_csv(p, sep="\t", dtype=str, header=None, names=BLAST_COLS) for p in paths]
    raw = pd.concat(frames, ignore_index=True) if frames else pd.DataFrame(columns=BLAST_COLS)
    raw["qseqid"] = raw.qseqid.str.replace(r"\.1\.1$", ".1", regex=True)  # blast2metadata appends a batch suffix
    for c in ("pident", "qcovs", "bitscore"):
        raw[c] = raw[c].astype(float)
    return raw


def run_blast_top(
    out: str | Path, family: str, n: int, email: str, lineage_of: Callable[[str], list[str] | None] | None = None
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Summarise OUT/shared/blast_online/**/batch_*_blast.tsv (+ the lineages) into the M3 and M4 detail tables."""
    out = Path(out)
    q = read_queries(out)
    paths = sorted((out / "shared" / "blast_online").rglob("batch_*_blast.tsv"))
    if not paths:
        raise SystemExit("no BLAST results under shared/blast_online/: run 'g2t-attrib blast' first")
    raw = read_blast_tables(paths)
    gl = lineage_of or GenusLineage(out / "shared" / "blast_online" / "genus_lineage_cache.json", email)
    rows = []
    for r in q.itertuples():
        h = raw[raw.qseqid == r.qid]
        if h.empty:
            rows.append(dict(qid=r.qid, gene=r.gene, n=0, M3="no_ref", M4="no_ref"))
            continue
        s = blast_summary(h, r.acc.split(".")[0], r.genus, family, n, lambda g: gl(g) or [g])
        rows.append(
            dict(qid=r.qid, gene=r.gene, **s, M3=verdict_top(s, r.gene, family), M4=verdict_lca(s, r.gene, family))
        )
    if hasattr(gl, "save"):
        gl.save()
    d = pd.DataFrame(rows)
    d3 = d[
        [
            c
            for c in [
                "qid",
                "gene",
                "n",
                "own",
                "top1_genus",
                "top1_family",
                "top1_pident",
                "top1_qcov",
                "share_own",
                "M3",
            ]
            if c in d
        ]
    ]
    d4 = d[
        [
            c
            for c in [
                "qid",
                "gene",
                "n",
                "lca",
                "lca_deepest",
                "lca_has_own",
                "lca_has_family",
                "genus_set",
                "family_set",
                "M4",
            ]
            if c in d
        ]
    ]
    return d3, d4


# ------------------------------------------------------------------ M5: p-distance


def pdist_table(
    aln: dict[str, str], genus_of: dict[str, str], queries: set[str], min_overlap: int = PDIST_MIN_OVERLAP
) -> pd.DataFrame:
    """p-distance (differences / compared ACGT sites, >= min_overlap sites) of each query to every other
    sequence of an alignment; reports the nearest of the same genus and the nearest of another genus."""
    import numpy as np

    ids = list(aln)
    X = np.array([list(aln[i].upper()) for i in ids])
    ok = np.isin(X, list("ACGT"))
    rows = []
    for i, acc in enumerate(ids):
        if acc not in queries:
            continue
        ov = (ok[i][None, :] & ok).sum(1)
        diff = ((X[i][None, :] != X) & ok[i][None, :] & ok).sum(1)
        with np.errstate(divide="ignore", invalid="ignore"):
            p = np.where(ov >= min_overlap, diff / ov, np.nan)
        p[i] = np.nan
        own = genus_of.get(acc, "")
        same = [p[j] for j in range(len(ids)) if j != i and genus_of.get(ids[j], "") == own and not np.isnan(p[j])]
        oth = [
            (p[j], genus_of.get(ids[j], ""), ids[j])
            for j in range(len(ids))
            if genus_of.get(ids[j], "") != own and not np.isnan(p[j])
        ]
        j = int(np.nanargmin(p)) if np.isfinite(p).any() else None
        om = min(oth) if oth else (float("nan"), "", "")
        rows.append(
            dict(
                acc=acc,
                P_nn=p[j] if j is not None else float("nan"),
                P_nn_genus=genus_of.get(ids[j], "") if j is not None else "",
                P_nn_acc=ids[j] if j is not None else "",
                P_same_min=min(same) if same else float("nan"),
                P_oth_min=om[0],
                P_oth_genus=om[1],
                P_oth_acc=om[2],
                P_n_same=len(same),
            )
        )
    return pd.DataFrame(rows)


def verdict_pdist(r: dict) -> str:
    """ok: the nearest sequence is of the same genus; genus: it is of another genus (the query may be
    misassigned); no_ref: nothing within 15% to judge by; na: no sequence overlapping >= 100 sites."""
    nn = r["P_nn"]
    if nn != nn:
        return "na"
    if nn > 0.15:
        return "no_ref"
    return "ok" if r["P_nn_genus"] == r.get("genus", r["P_nn_genus"]) else "genus"


# ------------------------------------------------------------------ CLI


def _read_fasta(path: Path) -> dict[str, str]:
    from Bio import SeqIO

    return {r.id: str(r.seq) for r in SeqIO.parse(path, "fasta")}


def cmd_prepare(a) -> int:
    from g2t.screen import mitogenome_genes
    from g2t.verify import read_sequences

    out = Path(a.out)
    (out / "input").mkdir(parents=True, exist_ok=True)
    asg = pd.read_csv(
        Path(a.g2t) / "labeled_genes" / "assigned_genes_types_all.csv",
        dtype=str,
        keep_default_na=False,
        low_memory=False,
    )
    org, gen = dict(zip(asg.ACCESSION, asg.Organism)), dict(zip(asg.ACCESSION, asg.Genus))
    mt = set(asg.loc[asg.gene_type == "mtgenome", "ACCESSION"])
    b = asg[asg.gene_type.isin(a.genes)]
    seqs = {acc.split(".")[0]: (acc, s) for acc, _, s in read_sequences(a.input, set(b.ACCESSION))}
    rows: list[tuple[str, str, str, str]] = []
    fa: dict[str, list[str]] = {g: [] for g in a.genes}
    for acc, g in zip(b.ACCESSION, b.gene_type):
        if acc in seqs:
            rows.append((g, seqs[acc][0], seqs[acc][1], "marker"))
    for acc, genes in mitogenome_genes(a.input, mt).items():
        for g, s in genes.items():
            if g in a.genes:
                rows.append((g, acc, s, "mitogenome"))
    recs = []
    for g, acc, s, src in rows:
        base = acc.split(".")[0]
        recs.append(
            dict(
                qid=f"{g}|{acc}",
                gene=g,
                acc=acc,
                organism=org.get(base, ""),
                genus=gen.get(base, ""),
                len=len(s),
                source=src,
            )
        )
        fa[g].append(f">{g}|{acc}\n{s}\n")
    pd.DataFrame(recs, columns=QUERY_COLS).to_csv(out / "input" / "queries.csv", index=False)
    for g, lines in fa.items():
        (out / "input" / f"query_{g}.fasta").write_text("".join(lines))
    print(f"{len(recs)} queries -> {out / 'input'}")
    return 0


def _flags_from_csv(path: Path, key_cols: tuple[str, str], q: pd.DataFrame) -> dict[str, str]:
    """g2t-screen style tables (gene, accession, flag) -> {qid: flag}."""
    if not path.exists():
        return {}
    t = pd.read_csv(path, dtype=str, keep_default_na=False)
    acc2q = {a.split(".")[0] + "|" + g: qid for qid, a, g in zip(q.qid, q.acc, q.gene)}
    res = {}
    for r in t.itertuples():
        d = r._asdict()
        k = str(d[key_cols[0]]).split(".")[0] + "|" + str(d[key_cols[1]])
        if k in acc2q:
            res[acc2q[k]] = d.get("flag", "") or "flag"
    return res


def cmd_kmer(a) -> int:
    q = read_queries(a.out)
    src = Path(a.g2t) / "organized_genes" / "screen.csv"
    t = pd.read_csv(src, dtype=str, keep_default_na=False)
    v = _flags_from_csv(src, ("accession", "gene"), q)
    d = write_method(a.out, "kmer", v, t, "the g2t-screen table (flag, note, nearest, distance)")
    print(f"{len(v)} flagged -> {d}")
    return 0


def cmd_tree(a) -> int:
    q = read_queries(a.out)
    src = Path(a.g2t) / "organized_genes" / "phylo" / "phylo_flags.csv"
    t = pd.read_csv(src, dtype=str, keep_default_na=False)
    v = _flags_from_csv(src, ("accession", "gene"), q)
    d = write_method(a.out, "tree", v, t, "the g2t phylo_flags table; trees copied alongside")
    for tre in (Path(a.g2t) / "organized_genes" / "phylo").glob("*.tre"):
        shutil.copy(tre, d / tre.name)
    print(f"{len(v)} flagged -> {d}")
    return 0


def cmd_blast(a) -> int:
    """Online BLAST (nt) of all queries via the external blast2metadata tool, into shared/blast_online/."""
    out = Path(a.out)
    d = out / "shared" / "blast_online"
    inp = d / "in"
    inp.mkdir(parents=True, exist_ok=True)
    q = read_queries(out)
    allfa = inp / "query_all.fasta"
    with open(allfa, "w") as f:
        for g in q.gene.unique():
            fp = out / "input" / f"query_{g}.fasta"
            f.write(fp.read_text())
    cmd = [
        *a.blast2metadata.split(),
        "--input",
        str(inp),
        "--output",
        str(d / "raw"),
        "--online_engine",
        "biopython",
        "--batch_size",
        str(a.batch_size),
        "--email",
        a.email,
    ]
    print("running:", " ".join(cmd))
    return subprocess.call(cmd)


def _run_blast_methods(a, which: str) -> int:
    d3, d4 = run_blast_top(a.out, a.family, a.top, a.email)
    if which == "blasttop":
        dd = write_method(
            a.out, "blasttop", dict(zip(d3.qid, d3.M3)), d3, "top-1 genus/family, identity, share of own genus"
        )
    else:
        dd = write_method(a.out, "blastlca", dict(zip(d4.qid, d4.M4)), d4, "weighted LCA lineage and genus/family sets")
    print(f"-> {dd}")
    return 0


def cmd_blasttop(a) -> int:
    return _run_blast_methods(a, "blasttop")


def cmd_blastlca(a) -> int:
    return _run_blast_methods(a, "blastlca")


def cmd_pdist(a) -> int:
    out = Path(a.out)
    q = read_queries(out)
    d = method_dir(out, "pdist")
    frames = []
    for g in q.gene.unique():
        sub = q[q.gene == g]
        seqs = _read_fasta(out / "input" / f"query_{g}.fasta")
        seqs = {k.split("|")[1]: v for k, v in seqs.items()}
        if a.background:
            seqs.update({k: v for k, v in _read_fasta(Path(a.background) / f"{g}.fasta").items() if k not in seqs})
        fa = d / f"{g}.unaligned.fa"
        fa.write_text("".join(f">{k}\n{v}\n" for k, v in seqs.items()))
        res = subprocess.run(
            ["mafft", "--auto", "--adjustdirection", "--thread", str(a.threads), str(fa)],
            capture_output=True,
            text=True,
            check=True,
        )
        (d / f"{g}.aln.fa").write_text(res.stdout)
        aln = {k.replace("_R_", ""): v for k, v in _read_fasta(d / f"{g}.aln.fa").items()}
        fa.unlink()
        gmap = dict(zip(sub.acc, sub.genus))
        gmap.update({k: "" for k in aln if k not in gmap})
        t = pdist_table(aln, gmap, set(sub.acc))
        t["gene"] = g
        t["genus"] = t.acc.map(gmap)
        frames.append(t)
    det = pd.concat(frames, ignore_index=True) if frames else pd.DataFrame()
    acc2q = dict(zip(q.acc, q.qid))
    verd = {acc2q[r["acc"]]: verdict_pdist(r) for r in det.to_dict("records")}
    dd = write_method(
        out, "pdist", verd, det.rename(columns={"acc": "acc"}), "nearest same-genus / other-genus p-distance"
    )
    print(f"-> {dd}")
    return 0


def cmd_place(a) -> int:
    from g2t.attrib_place import place_online

    return place_online(a)


def cmd_compare(a) -> int:
    out = Path(a.out)
    q = read_queries(out)
    t = q.copy()
    for _key, (dname, col, _desc) in METHODS.items():
        fp = out / dname / "flags.csv"
        if fp.exists():
            f = pd.read_csv(fp, dtype=str, keep_default_na=False)
            t[col] = t.qid.map(dict(zip(f.qid, f.verdict)))
    cdir = out / "compare"
    cdir.mkdir(exist_ok=True)
    t.to_csv(cdir / "per_sequence_table.csv", index=False)
    cols = [v[1] for v in METHODS.values() if v[1] in t]
    bad = {"M1": lambda s: s != "", "M2_tree": lambda s: s != ""}
    default_bad = {"ok", "no_ref", "na", "untested", "unresolved", ""}
    flag = pd.DataFrame({c: t[c].map(lambda s, c=c: bad[c](s) if c in bad else s not in default_bad) for c in cols})
    lines = ["# method comparison", "", f"queries: {len(t)}", "", "| method | flagged |", "|---|---|"]
    lines += [f"| {c} | {int(flag[c].sum())} |" for c in cols]
    (cdir / "summary.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(f"-> {cdir}")
    return 0


def cmd_check(a) -> int:
    probs = check_layout(a.out)
    for p in probs:
        print("PROBLEM:", p)
    print("layout OK" if not probs else f"{len(probs)} problem(s)")
    return 1 if probs else 0


def build_parser() -> argparse.ArgumentParser:
    ap = ArgumentParser(prog="g2t-attrib", description=__doc__.split("\n")[0])
    sp = ap.add_subparsers(dest="cmd", required=True)

    def add(name, fn, help_):
        p = sp.add_parser(name, help=help_)
        p.add_argument("-o", "--out", required=True, help="output directory (all methods write below it)")
        p.set_defaults(fn=fn)
        return p

    p = add("prepare", cmd_prepare, "build input/queries.csv and query_<gene>.fasta from a g2t run")
    p.add_argument("-i", "--input", nargs="+", required=True, help="GenBank directories/files")
    p.add_argument("--g2t", required=True, help="g2t output dir holding labeled_genes/")
    p.add_argument("--genes", nargs="+", default=["coi", "16s"])
    for name, fn, h in (("kmer", cmd_kmer, "M1 from a g2t-screen run"), ("tree", cmd_tree, "M2 from a g2t-screen run")):
        p = add(name, fn, h)
        p.add_argument("--g2t", required=True, help="g2t output dir (organized_genes/ below it)")
    p = add("blast", cmd_blast, "online BLAST via blast2metadata into shared/blast_online/")
    p.add_argument("--blast2metadata", default="blast2metadata", help="command line of the external tool")
    p.add_argument("--email", required=True)
    p.add_argument("--batch-size", type=int, default=20)
    for name, fn, h in (
        ("blasttop", cmd_blasttop, "M3 BLAST top-N best hit"),
        ("blastlca", cmd_blastlca, "M4 BLAST weighted LCA"),
    ):
        p = add(name, fn, h)
        p.add_argument("--family", required=True, help="declared family, e.g. Opheliidae")
        p.add_argument("--top", type=int, default=10)
        p.add_argument("--email", required=True, help="for NCBI Taxonomy lookups")
    p = add("pdist", cmd_pdist, "M5 MAFFT p-distance")
    p.add_argument("--background", help="directory with <gene>.fasta of reference sequences (optional)")
    p.add_argument("--threads", type=int, default=8)
    p = add("place", cmd_place, "M6 tree placement + AU on the online hit sequences")
    p.add_argument("--family", required=True)
    p.add_argument("--email", required=True)
    p.add_argument("--threads", type=int, default=6)
    add("compare", cmd_compare, "per_sequence_table.csv over all methods run so far")
    add("check", cmd_check, "verify the output layout")
    return ap


def main(argv=None) -> int:
    logging.basicConfig(level=logging.INFO, format="%(message)s")
    a = build_parser().parse_args(argv)
    return int(a.fn(a))


if __name__ == "__main__":
    sys.exit(main())

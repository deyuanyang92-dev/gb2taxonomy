"""g2t-attrib place (M6): tree placement + AU test on the online BLAST hits' sequences.

For each query the BLAST hit ranges are fetched from NCBI (nuccore, only the aligned region), a MAFFT / IQ-TREE
tree is built with the study sequences, and the hypotheses "declared family" / "family of the sister group" are
compared by the AU test (g2t.blastplace.place_case). Results: OUT/M6_placement_au/{flags.csv,detail.csv,trees/}.
"""

from __future__ import annotations

import json
import re
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from types import SimpleNamespace

import pandas as pd

from g2t import blastplace as bp
from g2t import phylo
from g2t.attrib import GenusLineage, method_dir, read_blast_tables, read_queries, write_method
from g2t.blastcheck import acc_key

DECLARED_RANKS = {"phylum": "Annelida", "class": "Polychaeta"}


def verdict_place(row: dict) -> str:
    """ok (declared family) / foreign (another group) / unres / untested, from one blastplace result row."""
    hyp = row.get("placement_hypothesis") or ""
    if hyp == "declared":
        return "ok"
    if hyp.startswith("foreign"):
        return "foreign"
    return "unres" if hyp == "unresolved" else "untested"


def place_online(a) -> int:
    from Bio import Entrez

    Entrez.email = a.email
    out = Path(a.out)
    q = read_queries(out)
    bdir = out / "shared" / "blast_online"
    raw = read_blast_tables(sorted(bdir.rglob("batch_*_blast.tsv")))
    mdir = method_dir(out, "place")
    gl = GenusLineage(bdir / "genus_lineage_cache.json", a.email)

    def genus_of(st: str) -> str:
        m = re.search(r"(?:gb|emb|dbj)\|[A-Z0-9_]+\.\d+\|\s*(\S+)\s*(\S*)", st)
        if not m:
            return ""
        return m.group(2) if m.group(1) in ("UNVERIFIED:", "PREDICTED:", "MAG:", "TPA:") else m.group(1)

    genus_of_subject = {r.sseqid: genus_of(r.stitle) for r in raw.drop_duplicates("sseqid").itertuples()}
    ranks_cache_path = mdir / "genus_rank_cache.json"
    ranks_cache: dict = json.loads(ranks_cache_path.read_text()) if ranks_cache_path.exists() else {}

    def lineage_of(_staxids, sseqid):
        g = genus_of_subject.get(sseqid, "")
        if g not in ranks_cache:
            lin = gl(g)
            ranks_cache[g] = {}
            if lin:
                # ranks from Entrez: re-query only for the four ranks placement needs
                r = Entrez.read(Entrez.esearch(db="taxonomy", term=g + "[Scientific Name]"))
                time.sleep(0.35)
                if r["IdList"]:
                    rec = Entrez.read(Entrez.efetch(db="taxonomy", id=r["IdList"][0], retmode="xml"))[0]
                    time.sleep(0.35)
                    ranks_cache[g] = {
                        x["Rank"]: x["ScientificName"]
                        for x in rec["LineageEx"]
                        if x["Rank"] in ("phylum", "class", "order", "family")
                    }
        return ranks_cache[g]

    seq_cache_path = mdir / "hit_seq_cache.json"
    seq_cache: dict = json.loads(seq_cache_path.read_text()) if seq_cache_path.exists() else {}

    def fetch(ranges):
        from Bio.Seq import Seq

        res = {}
        for acc, s0, s1 in ranges:
            k = f"{acc}:{s0}-{s1}"
            if k not in seq_cache:
                lo, hi = min(s0, s1), max(s0, s1)
                try:
                    t = Entrez.efetch(
                        db="nuccore", id=acc, rettype="fasta", retmode="text", seq_start=lo, seq_stop=hi
                    ).read()
                    time.sleep(0.35)
                except Exception:
                    continue
                s = "".join(t.split("\n")[1:]).upper()
                seq_cache[k] = str(Seq(s).reverse_complement()) if s0 > s1 else s
            res[acc] = seq_cache[k]
        return res

    seqs: dict[str, dict[str, str]] = {}
    from Bio import SeqIO

    for g in q.gene.unique():
        seqs[g] = {
            r.id.split("|")[1]: str(r.seq).upper() for r in SeqIO.parse(out / "input" / f"query_{g}.fasta", "fasta")
        }
    genus_by_qid = dict(zip(q.qid, q.genus))
    family_of = {acc_key(x): a.family for x in q.acc}
    cases = []
    for r in q.itertuples():
        study = {
            acc: (s, SimpleNamespace(genus=genus_by_qid.get(f"{r.gene}|{acc}", ""))) for acc, s in seqs[r.gene].items()
        }
        h = raw[raw.qseqid == r.qid].copy()
        h["staxids"] = ""
        cases.append(
            bp.assemble(
                r.acc,
                r.gene,
                seqs[r.gene][r.acc],
                {**DECLARED_RANKS, "family": a.family},
                study,
                family_of,
                h,
                lineage_of,
                fetch,
                set(),
            )
        )
    seq_cache_path.write_text(json.dumps(seq_cache))
    ranks_cache_path.write_text(json.dumps(ranks_cache))
    gl.save()
    tools = phylo.Tools.find(iqtree=False)
    iq = phylo.find_tool("iqtree3", "iqtree2", "iqtree")
    work = mdir / "trees"
    with ThreadPoolExecutor(a.threads) as ex:
        rows = list(
            ex.map(
                lambda c: bp.place_case(c, work / f"{c.gene}_{acc_key(c.accession)}", tools, iq, bp.DEFAULT_MODEL, 1),
                cases,
            )
        )
    det = pd.DataFrame(rows, columns=bp.COLS)
    acc2q = dict(zip(q.acc, q.qid))
    verd = {acc2q.get(r["accession"], ""): verdict_place(r) for r in det.to_dict("records")}
    write_method(out, "place", verd, det, "placement hypothesis, sister group, support, AU p-values; trees/ per query")
    print(f"-> {mdir}")
    return 0

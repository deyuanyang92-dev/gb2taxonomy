"""Protein check of records g2t could not type: six-frame translation searched with Pfam models.

g2t types a record from its annotation (DEFINITION, then /gene, /product). A record whose title names no
known gene (e.g. "Hesionidae sp. isolate X sequence") stays unmatched although its sequence may be COI.
This step translates such records in six frames (invertebrate mitochondrial code, stop codons as X) and
searches them with the Pfam models of the mitochondrial proteins and a few nuclear markers
(data/marker_pfam.hmm.gz, Pfam 37.x, CC0), using each model's gathering threshold.

A model that names one gene (COX1 -> coi, NADH5_C -> nd5) types the record; models shared by several genes
(Proton_antipo: nd2/nd4/nd5; Histone: every histone; GTP_EFTU: every translation factor) only make it a
candidate. Unmatched records with a gene-specific hit become assigned (g2t pipeline step 2b); filtered
records (e.g. too short) and records with shared models only are listed for a manual check."""

from __future__ import annotations

import gzip
import logging
import re
from importlib import resources
from pathlib import Path
from typing import Any

import pandas as pd

logger = logging.getLogger(__name__)

# Pfam accession (no version) -> gene type of the classify dictionary
SPECIFIC = {
    "PF00115": "coi",  # COX1
    "PF00116": "cox2",  # COX2 (cupredoxin domain)
    "PF02790": "cox2",  # COX2_TM
    "PF00510": "cox3",  # COX3
    "PF00033": "cob",  # Cytochrome_B (N-terminal)
    "PF00032": "cob",  # Cytochrom_B_C
    "PF00146": "nd1",  # NADH_dehy
    "PF06444": "nd2",  # NADH_dehy_S2_C
    "PF00507": "nd3",  # Oxidored_q4
    "PF01059": "nd4",  # Oxidored_q5_N
    "PF00420": "nd4l",  # Oxidored_q2
    "PF00662": "nd5",  # Proton_antipo_N
    "PF06455": "nd5",  # NADH5_C
    "PF00499": "nd6",  # Oxidored_q3
    "PF00119": "atp6",  # ATP-synt_A
    "PF00895": "atp8",  # ATP-synt_8
    "PF00016": "rbcl",  # RuBisCO_large
    "PF02788": "rbcl",  # RuBisCO_large_N
    "PF01824": "matk",  # MatK_N
}
SHARED = {
    "PF00361": "nd2/nd4/nd5",  # Proton_antipo
    "PF00125": "h3?",  # Histone (H2A, H2B, H3, H4)
    "PF00009": "ef-1?",  # GTP_EFTU (EF-1alpha, EF-Tu, EF-2, ...)
    "PF03143": "ef-1?",  # GTP_EFTU_D3
    "PF03144": "ef-1?",  # GTP_EFTU_D2
}
MITO_GENES = {"coi", "cox2", "cox3", "cob", "nd1", "nd2", "nd3", "nd4", "nd4l", "nd5", "nd6", "atp6", "atp8"}
MODEL_FILE = "marker_pfam.hmm.gz"
COLUMNS = ["accession", "organism", "length", "g2t_status", "g2t_type", "protein_type", "candidates", "action", "hits"]


def _s(x: Any) -> str:
    return x.decode() if isinstance(x, bytes) else str(x or "")


def model_path() -> Path:
    return Path(str(resources.files("g2t") / "data" / MODEL_FILE))


def load_models(path: Path | None = None) -> list[Any]:
    from pyhmmer import plan7

    p = path or model_path()
    opener: Any = gzip.open if str(p).endswith(".gz") else open
    with opener(p, "rb") as fh, plan7.HMMFile(fh) as hf:
        models = list(hf)
    return models


def six_frames(seq: str, table: int = 5) -> list[tuple[str, str]]:
    """(frame, protein) for +1..+3, -1..-3; stop codons become X so a frameshift or a wrong code does not
    end the search."""
    from Bio.Seq import Seq

    # GenBank allows IUPAC letters only, but a gap or stray character would raise TranslationError: make it N
    s = Seq(re.sub(r"[^ACGTRYKMSWBDHVN]", "N", seq.upper().replace("U", "T")))
    out = []
    for strand, x in (("+", s), ("-", s.reverse_complement())):
        for f in range(3):
            sub = x[f:]
            sub = sub[: len(sub) // 3 * 3]
            if len(sub) >= 90:
                out.append((f"{strand}{f + 1}", str(sub.translate(table=table)).replace("*", "X")))
    return out


_TRANSL = re.compile(r"/transl_table=(\d+)")
_PLASTID = re.compile(r'/organelle="(?:plastid|chloroplast)')


def genetic_code(record: str) -> int:
    """NCBI translation table for a GenBank record's text: its CDS /transl_table, else 11 for plastids,
    1 for plants (nuclear and mitochondrial alike), 2 for vertebrates only when the record is
    mitochondrial (a nuclear vertebrate gene such as H3 or EF1A uses table 1: table 2 would turn AGA/AGG
    into stops), else 5 (invertebrate mitochondrial: the markers g2t checks are mostly invertebrate
    mitochondrial genes). Untyped records rarely carry a CDS, so the organelle and lineage decide."""
    m = _TRANSL.search(record)
    if m:
        return int(m.group(1))
    if _PLASTID.search(record):
        return 11
    i = record.find("\n  ORGANISM")
    j = record.find("\nREFERENCE", i)
    lin = record[i : j if j > 0 else i + 2000] if i >= 0 else ""
    if "Viridiplantae" in lin:
        return 1
    if "Vertebrata" in lin:
        return 2 if '/organelle="mitochondri' in record else 1  # source feature only: titles also say "mitochondrial"
    if "Platyhelminthes" in lin or "Echinodermata" in lin:
        return 9  # NCBI Taxonomy mitochondrial code of both phyla
    return 5


def search(
    seqs: dict[str, str], models: list[Any], cpus: int = 0, tables: dict[str, int] | None = None
) -> dict[str, list[dict[str, Any]]]:
    """Accession -> hits (model, gene, frame, aa span, bits) above each model's gathering threshold.
    tables: translation table by accession (default 5)."""
    from pyhmmer import easel, hmmsearch

    alpha = easel.Alphabet.amino()
    prot = []
    for a, s in seqs.items():
        for fr, p in six_frames(s, (tables or {}).get(a, 5)):
            prot.append(easel.TextSequence(name=f"{a}|{fr}".encode(), sequence=p).digitize(alpha))
    if not prot:
        return {}
    block: Any = easel.DigitalSequenceBlock(alpha, prot)
    out: dict[str, list[dict[str, Any]]] = {}
    hmms: Any = models
    for top in hmmsearch(hmms, block, cpus=cpus, bit_cutoffs="gathering"):
        q = top.query
        acc = _s(getattr(q, "accession", "")).split(".")[0]
        name = _s(getattr(q, "name", ""))
        for hit in top:
            if not hit.included:
                continue
            a, fr = _s(hit.name).rsplit("|", 1)
            for d in hit.domains.included:
                out.setdefault(a, []).append(
                    {
                        "pfam": acc,
                        "name": name,
                        "frame": fr,
                        "from": d.env_from,
                        "to": d.env_to,
                        "bits": round(d.score, 1),
                        "gene": SPECIFIC.get(acc) or SHARED.get(acc, "?"),
                    }
                )
    return out


def call(hits: list[dict[str, Any]]) -> tuple[list[str], list[str]]:
    """(gene types from gene-specific models, candidates from shared models)."""
    spec = sorted({h["gene"] for h in hits if h["pfam"] in SPECIFIC})
    cand = sorted({h["gene"] for h in hits if h["pfam"] in SHARED})
    return spec, cand


def check(
    recs: dict[str, tuple[str, str]],
    status: dict[str, str],
    gtype: dict[str, str],
    models: list[Any],
    cpus: int = 0,
    tables: dict[str, int] | None = None,
) -> pd.DataFrame:
    """recs: accession -> (organism, sequence) of the records to check; status / gtype: g2t status and gene
    type by accession without version; tables: translation table by accession (genetic_code)."""
    hits = search({a: s for a, (_, s) in recs.items()}, models, cpus, tables) if recs else {}
    rows = []
    for a, (org, s) in recs.items():
        b = a.split(".")[0]
        hs = hits.get(a, [])
        spec, cand = call(hs)
        st = status.get(b, "")
        have = {t.strip() for t in str(gtype.get(b) or "").split(",") if t.strip()}
        mito = {g for g in spec if g in MITO_GENES}
        if not hs:
            action = "none"
        elif "mtgenome" not in have and (len(mito) >= 4 or (len(s) >= 10000 and len(mito) >= 3)):
            action = "mito_genome_suspect"  # several mitochondrial genes in a record not typed as a mitogenome
        elif spec and st == "unmatched":
            action = "assign"
        elif spec and st == "assigned":
            action = "agree" if "mtgenome" in have or set(spec) <= have else "conflict"
        else:
            action = "candidate"  # filtered records, or shared models only
        rows.append(
            {
                "accession": a,
                "organism": org,
                "length": len(s),
                "g2t_status": st,
                "g2t_type": gtype.get(b) or "",
                "protein_type": ",".join(spec),
                "candidates": ",".join(cand),
                "action": action,
                "hits": "; ".join(
                    f"{h['name']} {h['frame']}:{h['from']}-{h['to']} {h['bits']} bits"
                    for h in sorted(hs, key=lambda h: (h["frame"], h["from"]))
                ),
            }
        )
    return pd.DataFrame(rows, columns=COLUMNS)


def describe(t: pd.DataFrame) -> str:
    n = t["action"].value_counts().to_dict()
    return (
        f"protein check of {len(t)} records: assigned {n.get('assign', 0)}, "
        f"candidates {n.get('candidate', 0)}, no protein hit {n.get('none', 0)}"
        + (f", annotation conflicts {n['conflict']}" if n.get("conflict") else "")
        + (f", suspected unlabeled mitogenomes {n['mito_genome_suspect']}" if n.get("mito_genome_suspect") else "")
    )

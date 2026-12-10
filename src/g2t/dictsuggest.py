"""Suggest gene-dictionary additions from g2t-verify results.

verify finds records whose DEFINITION the dictionary did not recognise but whose sequence proves the gene
(verdict "new"). This module collects the gene wording of those titles. The result is only a suggestion:
check it, then use dict_suggestions.txt with g2t-classify --path-dict."""

from __future__ import annotations

import logging
import re
from pathlib import Path

import pandas as pd

from g2t._classify import text
from g2t._classify.genedict import default_gene_dict
from g2t._classify.text import _SPECIMEN_TOKEN

logger = logging.getLogger("g2t.classify")

COLUMNS = [
    "phrase",
    "suggested_gene",
    "status",
    "reason",
    "n_records",
    "compartment",
    "in_dict",
    "collides_with",
    "accessions",
    "example_definition",
]
GENERIC = {"sequence", "gene", "genes", "partial", "complete", "dna", "rna", "region", "genomic", "cds"}
_COMPARTMENT = re.compile(r"[;,]?\s*\(?\bmitochondri(?:on|al)\b\)?", re.I)
_TAIL = re.compile(
    r"[\s,;.:]*(?:\b(?:partial|complete)\s+(?:sequence|cds|genome)|\bgenomic\s+sequence"
    r"|\b(?:genes?|sequence|region|dna)|\b(?:partial|complete))\s*$",
    re.I,
)


def compartment(definition: str) -> str:
    """ "mito" when the title names the mitochondrion, else "other"."""
    return "mito" if re.search(r"\bmitochondri(?:on|al)\b", str(definition), re.I) else "other"


def gene_phrase(definition: str, organism: str) -> str:
    """The gene wording of a DEFINITION: organism, specimen numbers, compartment and
    "gene, partial sequence" style endings removed, lower case. May be empty."""
    d = str(definition or "").strip()
    org = str(organism or "").strip()
    if org and d.lower().startswith(org.lower()):
        d = d[len(org) :]
    d = _SPECIMEN_TOKEN.sub(" ", d)
    d = _COMPARTMENT.sub(" ", d)
    d = re.sub(r"\s+", " ", d).lower().strip()
    while True:
        n = _TAIL.sub("", d)
        if n == d:
            break
        d = n
    d = re.sub(r"\s+", " ", d).strip(" \t,;.:-")
    return d


def _generic(phrase: str) -> bool:
    words = re.findall(r"[a-z]+", phrase)
    return len(phrase) < 4 or all(w in GENERIC for w in words)


def suggest(
    verify_df: pd.DataFrame, g2t_dir: str | Path, gene_dict: dict[str, list[str]] | None = None
) -> pd.DataFrame:
    """One row per (phrase, gene) found in titles of records verify typed "new"."""
    from g2t.verify import read_status

    gd = default_gene_dict() if gene_dict is None else gene_dict
    v = verify_df[verify_df["verdict"].astype(str) == "new"].copy()
    if v.empty:
        return pd.DataFrame(columns=COLUMNS)
    st = read_status(g2t_dir)
    for c in ("Organism", "Definition", "gene_type", "status", "reason"):
        if c not in st.columns:
            st[c] = ""
    st = st.fillna({"Organism": "", "Definition": "", "gene_type": "", "status": "", "reason": ""})
    info = st.drop_duplicates("acc_base").set_index("acc_base")
    v["acc_base"] = v["accession"].astype(str).str.split(".").str[0]
    v = v[v["acc_base"].isin(info.index)]
    assigned = st[st["status"] == "assigned"]
    a_def = [
        (text.clean_definition(d), {g.strip() for g in str(t).split(",")})
        for d, t in zip(assigned["Definition"], assigned["gene_type"])
    ]
    groups: dict[tuple[str, str], dict] = {}
    for row in v.itertuples(index=False):
        rec = info.loc[row.acc_base]
        phrase = gene_phrase(rec["Definition"], rec["Organism"])
        genes = [g.strip().lower() for g in str(row.sequence_type).split(",") if g.strip()]
        gene = ",".join(genes)
        g = groups.setdefault(
            (phrase, gene), {"acc": [], "ex": rec["Definition"], "comp": compartment(rec["Definition"]), "filtered": []}
        )
        g["acc"].append(str(row.accession))
        if rec["status"] == "filtered":  # dropped by a filter (e.g. length), not missed by the dictionary
            g["filtered"].append(str(rec["reason"]))
        if compartment(rec["Definition"]) == "mito":
            g["comp"] = "mito"
    rows = []
    for (phrase, gene), g in groups.items():
        in_dict = [k for k, syn in gd.items() if phrase and text.any_match(syn, phrase)]
        coll: dict[str, int] = {}
        if phrase:
            for cd, types in a_def:
                if gene not in types and text.smart_match(phrase, cd):
                    key = ",".join(sorted(types))
                    coll[key] = coll.get(key, 0) + 1
        collides = "; ".join(f"{k}:{n}" for k, n in sorted(coll.items(), key=lambda x: -x[1]))
        if g["filtered"] and len(g["filtered"]) == len(g["acc"]):
            status, reason = "check", "filtered by g2t, not a dictionary gap: " + g["filtered"][0]
        elif not phrase:
            status, reason = "check", "no gene name in title"
        elif "," in gene or not gene:
            status, reason = "check", "several genes"
        elif "," in phrase or ":" in phrase:  # dict_suggestions.txt is split at commas and colons
            status, reason = "check", "phrase contains a comma or colon: add it to the dictionary by hand"
        elif in_dict:
            status, reason = "check", "already in dictionary: " + ", ".join(in_dict)
        elif collides:
            status, reason = "check", "collides: " + collides
        elif _generic(phrase):
            status, reason = "check", "too generic"
        else:
            status, reason = "add", ""
        if phrase and _generic(phrase) and status == "check" and not reason.startswith("too"):
            reason += "; too generic"
        rows.append(
            {
                "phrase": phrase,
                "suggested_gene": gene,
                "status": status,
                "reason": reason,
                "n_records": len(g["acc"]),
                "compartment": g["comp"],
                "in_dict": ", ".join(in_dict),
                "collides_with": collides,
                "accessions": "; ".join(g["acc"][:10]),
                "example_definition": g["ex"],
            }
        )
    df = pd.DataFrame(rows, columns=COLUMNS)
    df["_o"] = (df["status"] != "add").astype(int)
    return df.sort_values(["_o", "n_records"], ascending=[True, False]).drop(columns="_o").reset_index(drop=True)


def write_suggestions(df: pd.DataFrame, out_dir: str | Path) -> tuple[Path, Path | None]:
    """dict_suggestions.csv (all rows) and dict_suggestions.txt (status add only, ``gene: a, b`` lines,
    readable by g2t-classify --path-dict). No txt when nothing is addable."""
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    csv = out / "dict_suggestions.csv"
    df.to_csv(csv, index=False)
    txt = out / "dict_suggestions.txt"
    add = df[df["status"] == "add"] if len(df) else df
    if add.empty:
        logger.info("no addable suggestions: dict_suggestions.txt not written")
        if txt.exists():
            txt.unlink()
        return csv, None
    by: dict[str, list[str]] = {}
    for g, p in zip(add["suggested_gene"], add["phrase"]):
        by.setdefault(g, []).append(p)
    txt.write_text("".join(f"{g}: {', '.join(ps)}\n" for g, ps in by.items()), encoding="utf-8")
    return csv, txt

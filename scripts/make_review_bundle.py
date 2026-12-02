#!/usr/bin/env python3
"""Build the numbered code-review bundle (01_*.txt ... 10_*.txt) of the g2t package.

Every source line is prefixed with "NNNN| " so a reviewer can cite <file>:<line>.
Usage: python3 scripts/make_review_bundle.py OUT_DIR
Fails if a file under src/g2t is not assigned to a group (so the bundle never silently omits code).
"""

from __future__ import annotations

import sys
from pathlib import Path

SRC = Path(__file__).resolve().parent.parent / "src"

GROUPS: list[tuple[str, str, list[str]]] = [
    (
        "01_download",
        "step0 NCBI 检索与下载（--gene 检索式、SQLite 存储、增量）",
        ["download.py", "ncbi_genes.py", "utils.py"],
    ),
    (
        "02_extract",
        "step1 GenBank 解析与元数据抽取",
        [
            "extract.py",
            "_extract/__init__.py",
            "_extract/files.py",
            "_extract/parse.py",
            "_extract/taxonomy.py",
            "_extract/status.py",
            "_extract/batch.py",
            "_extract/process.py",
        ],
    ),
    (
        "03_classify",
        "step2 基因类型分类（核心逻辑）+ 基因词典",
        [
            "classify.py",
            "_classify/__init__.py",
            "_classify/config.py",
            "_classify/text.py",
            "_classify/genedict.py",
            "_classify/match.py",
            "_classify/conflict.py",
            "_classify/recheck.py",
            "_classify/flows.py",
            "_classify/tables.py",
            "_classify/report.py",
            "data/gene_dict.yaml",
        ],
    ),
    (
        "04_verify_protein",
        "QC：rRNA HMM 校验、蛋白 Pfam 检查、翻译/numt 检查",
        ["verify.py", "protein_check.py", "translate_check.py"],
    ),
    ("05_screen_blast", "去污：k-mer 距离筛查 + BLAST 加权 LCA 冲突", ["screen.py", "blastcheck.py"]),
    (
        "06_phylo_verdict",
        "去污：系统发育筛查 + 多证据合并裁决",
        ["phylo.py", "verdict.py", "dictsuggest.py"],
    ),
    ("07_reconcile_voucher", "step3/3b 凭证号构建与跨基因合并（标本归并）", ["reconcile.py", "voucher.py"]),
    ("08_organize_curate", "step4/5 标本×基因表与元数据规范化", ["organize.py", "curate.py"]),
    (
        "09_pipeline_cli",
        "流程编排、CLI、记录存储、运行日志",
        [
            "__init__.py",
            "_argparse.py",
            "_cli.py",
            "_pipeline.py",
            "runlog.py",
            "genes.py",
            "recstore.py",
            "sramap.py",
            "genomeasm.py",
            "methodmerge.py",
        ],
    ),
    (
        "10_reports",
        "线粒体基因组统计、引用、方法文献（外围）",
        ["mitostats.py", "cite.py", "litmethods.py", "data/mito_methods.yaml"],
    ),
]


def build(out_dir: Path) -> list[Path]:
    pkg = SRC / "g2t"
    assigned = {f for _, _, files in GROUPS for f in files}
    present = {str(p.relative_to(pkg)) for p in pkg.rglob("*") if p.suffix in {".py", ".yaml"}}
    missing = sorted(present - assigned)
    if missing:
        raise SystemExit(f"not assigned to any bundle group: {missing}")
    gone = sorted(assigned - present)
    if gone:
        raise SystemExit(f"bundle group lists files that do not exist: {gone}")
    out_dir.mkdir(parents=True, exist_ok=True)
    written = []
    for name, desc, files in GROUPS:
        parts = [
            f"# g2t code bundle {name}: {desc}\n",
            '# Line numbers are prefixed as "NNNN| ". Cite as <file>:<line>.\n\n',
        ]
        for rel in files:
            lines = (pkg / rel).read_text(encoding="utf-8").splitlines()
            parts.append(f"\n======== FILE: g2t/{rel}  ({len(lines)} lines) ========\n")
            parts.extend(f"{i:04d}| {ln}\n" for i, ln in enumerate(lines, 1))
        path = out_dir / f"{name}.txt"
        path.write_text("".join(parts), encoding="utf-8")
        written.append(path)
    return written


def main() -> None:
    if len(sys.argv) != 2:
        raise SystemExit(__doc__)
    for p in build(Path(sys.argv[1])):
        print(f"{p}  {p.stat().st_size // 1024} KB")


if __name__ == "__main__":
    main()

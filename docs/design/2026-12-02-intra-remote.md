# 设计稿：属内异常序列排查（--intra）+ 在线 BLAST（--remote）

日期 2026-12-02。目标：排查污染或异常数据（不是做分类修订）。输出只给提示（CHECK + 数字），不自动删除。

## 现状（已确证）
- k-mer 筛查：near_other_genus / same_species_far（src/g2t/screen.py:152）。
- 科级树筛查：inside_other_genus / outside_family + 距离复核（src/g2t/phylo.py:283, 507）。
- BLAST 共识 + 属/种冲突 → verdict suspect（src/g2t/verdict.py:215-219）；--place 用树检验 BLAST 冲突（src/g2t/blastplace.py）。
- 缺：属内长枝检测；比对后的 p-distance；不建本地库时无法 BLAST。

## A. --remote（在线 BLAST）
- blastcheck.run_blast（src/g2t/blastcheck.py:444）加分支：`-db core_nt -remote`，代替 `-db DB -num_threads`。OUTFMT 不变（staxids 远程可用；sscinames 远程为 N/A，谱系由 ete3 taxa.sqlite 按 taxid 查，已有 Taxonomy 类）。
- NCBI 规范（wgs_skim docs/tools/BLAST.md:84 汇总 developerinfo）：提交间隔 ≥10 s；>50 次检索宜在美国东部夜间/周末；CPU 配额 → 每批 ≤20 条；每批写一个文件，已完成的批跳过（断点续跑）。
- 照 wgs_skim/workflow/scripts/blast_taxonomy.py:156 blast_topn 的做法（每批一次提交，-max_target_seqs ≥50 再按 bitscore 排序）。
- 报告里写明数据库为 core_nt（远程 nt 自 2024-09 起即 core_nt）。

## B. --intra（属内长枝 + p-distance）
每个（属, 基因）序列数 ≥ N_MIN（暂定 6）时：
1. mafft --auto --adjustdirection；FastTree -nt -gtr -gamma（--iqtree 时用 IQ-TREE）。
2. 每条序列三个数：
   - shrink：去掉该 tip 后树直径下降的比例（TreeShrink 思路，Mai & Mirarab 2018, BMC Genomics 19:272, doi:10.1186/s12864-018-4620-2；不调用 TreeShrink 本体，只取其统计量，避免新依赖）。
   - p_min：到最近同属序列的未校正 p-distance（比对后、成对删除 gap/N，重叠 ≥100 位才算）。
   - ratio = p_min / 该属全部成对 p 的中位数。
3. 判定 intra_long_branch（CHECK）：shrink ≥ 0.3 且 ratio ≥ 2.5。两条都要：shrink 单独会把真实的深分化谱系报出（小样本），ratio 单独在属内中位数极小（18S）时不稳。
4. 与 BLAST 联合：intra 报出且 BLAST 共识为其他门/纲 → suspect；BLAST 无命中或同科 → CHECK 并写数字。
5. 序列数 < N_MIN 的属：不建属内树（待定，见问题 Q3）。

## 为什么不用 MAD（数据）
终端枝长的 MAD 在有相同单倍型时 ≈ 0，z 值爆炸。试点：普通 tip（如 Ophelia COI HQ023625，p_min 0.003）z = 3.9e5；HQ025072 z = 6e8。MAD 无法区分。见试点表。

## 试点（Opheliidae，GenBank 全部，25 组 属×基因，n≥6）
数据：/mnt/p/gb2taxonomy-data/recall/intra_pilot/（intra_metrics.json、trees/）。
OR 条件（shrink≥0.3 或 ratio≥2.5）报出 11 条，AND 条件报出 6 条：

| 属 基因 登录号 | n | shrink | p_min | 属中位 p | ratio | 旁证 | AND |
|---|---|---|---|---|---|---|---|
| Ophelia coi AY364856 (O. rathkei) | 111 | 0.669 | 0.341 | 0.079 | 4.3 | 本地 BLAST 最佳 Mitrella（腹足纲）77.8%；--place unresolved | 是 |
| Ophelina 28s HQ025072 | 15 | 0.852 | 0.455 | 0.081 | 5.6 | 本地 BLAST 最佳 Ophelia 99.7%（错名/混样） | 是 |
| Armandia 28s LC788066 | 10 | 0.890 | 0.492 | 0.073 | 6.7 | 本地 BLAST 无命中 | 是 |
| Armandia 18s AY040681 | 6 | 0.849 | 0.133 | 0.023 | 5.9 | 本地 BLAST 无命中 | 是 |
| Thoracophelia 18s KU900473 | 13 | 0.589 | 0.024 | 0.0025 | 9.8 | 本地 BLAST 无命中 | 是 |
| Ophelina 18s KF511834 | 26 | 0.400 | 0.022 | 0.0073 | 3.0 | 本地 BLAST 无命中 | 是 |
| Ammotrypanella 16s MN217413 | 7 | 0.368 | 0.096 | 0.064 | 1.5 | BLAST 与属一致 | 否（对） |
| Ophelia h3 HM746764 | 6 | 0.408 | 0.033 | 0.031 | 1.1 | — | 否 |
| Thoracophelia 28s LC919484 | 14 | 0.356 | 0.022 | 0.027 | 0.8 | — | 否 |
| Travisia 16s DQ779637 | 52 | 0.423 | 0.265 | 0.130 | 2.0 | k-mer 已报 same_species_far | 否 |
| Thoracophelia 18s ON775354 | 13 | 0.218 | 0.009 | 0.0025 | 3.7 | — | 否 |

在线 BLAST（core_nt，作真值）正在跑，结果将补入此表。

## 审查与复核后的修订（2026-12-02 晚，Opus + Codex + 数据）
真值（NCBI nt，Biopython qblast）：
- AY040681 Armandia maculata 18S：最近非自身命中 Marphysa 94.9%、Pectinaria 94.6%，与同属仅 88–90% → 异常（疑污染/嵌合）。本地库 BLAST 曾报无命中。
- AY364856 Ophelia rathkei COI：87.1% 到 O. neglecta 线粒体基因组，其余 ≤78.8% → 属内高度分化的真谱系，不是污染。本地库曾报 Neogastropoda（库内缺 O. neglecta）。
- LC788066 28S：97.7% Armandia brevis → 正常；HQ025072 28S 两两比对 98.1% 到 Ophelina DQ790045 → 正常。两者 MSA p≈0.45–0.49 是不重叠片段强行对齐的假象（Opus #1，已复核）。
- KU900473 Thoracophelia 18S：到各属均 97.0–97.4% → 科内一致，疑测序质量差。
- MN217413：91% 同属 → 正常（AND 规则未报，正确）。
- 命令行 blastn -remote 两次各挂 2 h 无输出；同时段 qblast（URL API）单条 6–69 s，后来 NCBI 队列也变慢（>10 min/条）。

修订：
1. 距离改用两两局部比对（blastn HSP），重叠 ≥100 bp 且 ≥50% 较短序列；无同属重叠 → intra_no_overlap（不判）。
2. ratio 分母取 max(属中位 p, 0.01)（Opus Q2）。
3. 树只作旁证：先修剪比对（列占有率 ≥50%，序列覆盖 ≥50%），shrink 照 TreeShrink 迭代剔除，防两条同源污染互相遮蔽（Opus #3）。
4. intra 只追加 CHECK 证据，由 verdict 统一裁决（Codex #6）；intra 报出后查 BLAST：最近非自身命中在科外 → suspect；同属/同科 → 「属内高度分化，BLAST 一致」提示。
5. 与 screen/phylo 去重：已被 same_species_far / 跨属报出的不重复报（Opus #4）。
6. n<6 不建属内树，靠科级树 + BLAST（Opus、Codex 一致）。
7. --remote 用 NCBI URL API（Put/Get，保存 RID 以断点续查，提交间隔 ≥10 s），不用 blastn -remote；默认只查三路并集 + unchecked，--remote-all 查全部。
8. 阈值冻结后验证：Hesionidae 抽样阴性 + 人工混入外科/外门序列作阳性测召回（Opus #2、Codex #1）。

## 待审问题（原稿）
- Q1 阈值 0.3 / 2.5 只由一个科定出，会过拟合吗？还要哪个科验证（已有 Glyceridae、Hesionidae、Pisionidae、Sigalionidae 下载）？
- Q2 18S/28S 属内差异极小，ratio 分母极小。是否加绝对下限（如 p_min ≥ 0.01）？
- Q3 小属（n<6，如 Polyophthalmus 18S n=5）怎么办：放到科级树里用同样统计量，还是只靠 BLAST？
- Q4 FastTree 枝长对 shrink 是否够稳；是否需要 IQ-TREE 复核报出的几条？
- Q5 远程 BLAST 慢（20 条一批，单批 >5 min）。全科几百条时是否只对 k-mer/intra 已报出的序列做远程 BLAST？

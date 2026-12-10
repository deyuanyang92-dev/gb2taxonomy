# 去污工作台账（每轮开工先读；做过的不要再做）

最后更新：2026-12-03。维护规则：每做完一轮在「按时间」末尾加一行，在「已确证结论」或「已排除做法」里更新，不另开新文档。

## 一、相关文档与数据（全部在这里，不要重新找）

| 类型 | 路径 | 内容 |
|---|---|---|
| 设计稿 | docs/design/2026-12-02-intra-remote.md | --intra（属内长枝 + p-distance）、--remote（在线 BLAST）设计，Opheliidae 25 组试点，Codex/Opus 复核 |
| 调研 | docs/design/2026-12-03-decontam-research.md | Opus + agy 文献/工具调研（BLAST-LCA、树放置、NUMT、PAFTOL concordance） |
| 设计+测评 | docs/design/2026-12-03-decontam-explore.md | E1–E12 方法对比、嵌合体、E12 --place、三份调研对照、方案 v1、**真值集测评与方案 v2** |
| 早期测评 | docs/evaluation/decontam.md、screen.md、phylo-screen.md | 2026-11 注入基准（297 基线 / 23 注入）、k-mer 与树筛查评估 |
| 功能盘点 | /mnt/p/gb2taxonomy-data/recall/g2t_decontam_inventory.md | g2t 已有去污功能逐项（入口、file:line、测试、缺口） |
| 试点数据 | /mnt/p/gb2taxonomy-data/recall/intra_pilot/ | 属内试点、codex_review.md、opus_review.md |
| BLAST 放置 | /mnt/p/gb2taxonomy-data/recall/blastplace/ | 代理线粒体库 db/mito、placement.csv、AU 检验 |
| E1–E12 | /mnt/p/gb2taxonomy-data/recall/decon_explore/ | evidence.csv、method_comparison.csv、e3b 嵌合体、e12 --place |
| v2 测评 | /mnt/p/gb2taxonomy-data/recall/decon_v2/ | truth.csv、blast_ev.csv、internal_*.csv、eval_all.csv |
| Sigalionidae 复验 | /mnt/p/gb2taxonomy-data/recall/decon_v2_sigal/ | v2 在第二个科上的复验（2026-12-03 进行中） |
| 5 条放置 | /mnt/p/gb2taxonomy-data/recall/place_only_poly/ | --place-only 判 Polyophthalmus COI（2026-12-03 进行中） |
| 调研原稿 | /mnt/p/gb2taxonomy-data/research/ | sonnet_research.md、agy_raw.md、opus_research.md、gold 基准脚本 |

## 二、按时间

| 日期 | 做了什么 | 产出 / 提交 |
|---|---|---|
| 2026-11-13 | g2t-screen k-mer 筛查（near_other_genus、same_species_far、ncbi_unverified）；--tree 基因树放置 | v0.05、v0.06、8bb89eb |
| 2026-11-21 | blastcheck 加权 LCA；translate_check NUMT；verdict.csv 统一判定（intrinsic vs reference 两类证据一致才升级）；注入基准 0/297 误报、23/23 抓到 | d451c56…42220ff、docs/evaluation/decontam.md |
| 2026-11-22 | 数据集自比对 ds_*、纯 LCA 列；PR #6 #7 合并 | af4373d、d06fe00 |
| 2026-12-02 | verify 蛋白检查、全蛋白基因翻译检查；--intra/--remote 设计与试点；--place（FastTree → IQ-TREE+AU） | 57f59fb、c01fda1、4b18fea、intra-remote.md |
| 2026-12-03 上午 | 批量在线 BLAST（blast2metadata 合并提交，29 条 128 s）；E1–E12 方法探索（196 条查询）；三份调研对照；方案 v1 | decontam-explore.md、decontam-research.md |
| 2026-12-03 中午 | 真值集测评（153 真实 + 176 注入，S0/S2）；方案 v2（V3 规则） | decon_v2/eval_all.csv，未改代码 |
| 2026-12-03 下午 | Sigalionidae 复验 v2：真实 71 条中 V3 剔除 10 条，其中 ≥3 条像真污染（Polynoidae 99–100%）；另有 4 条只靠内部距离被剔除，属样本稀疏时会误报。v2 规则 3 需修改 | decon_v2_sigal/summary.md |
| 2026-12-03 下午 | g2t-screen 新增 --place-only（未提交；blastplace.py/screen.py + 2 测试）；5 条 Polyophthalmus COI 姐妹群均为 Opheliidae，无外来支持，不判污染 | place_only_poly/summary.md |
| 2026-12-03 下午 | 并行：Sigalionidae 复验 v2；g2t-screen 加 --place-only 并判 5 条 Polyophthalmus COI；功能盘点；建本台账 | 见上表路径 |

## 三、已确证结论（不要重测）

- g2t 只标记不删序列（screen.py、verdict.py）。
- BLAST top1 科不符且 pident≥85：科级 0 误报；但真实属不在库中时召回降到 13/38。
- 属级靠比对后最近邻 p-distance（D_nn，nn_p<0.25）：属缺席时仍 61–68/70，0 误报。
- topN 只看 top1–10；N≥20 的"声明属占比"规则 42/153 误报，不用。
- FastTree SH≥0.9 太严（属级 17/70），树只作辅助证据。
- 种级不能自动判（S0 19/30 带 4 误报；S2 0/30），只送复核。
- 嵌合体：整条 BLAST 的 top 命中 qcovs≈50% 就是信号，不必默认跑半段 BLAST。
- 代理库（不全）会让 --place 的争议集膨胀到 364 条、约 3 h；--place 只能用于少量预筛后的记录。
- BLAST top1 <85% 且命中外门类：常是缺参考，不是污染（Polyophthalmus 5 条 --place-only 证实），只能复核不能剔除。
- 在线 BLAST 要合并提交（blast2metadata），逐条提交太慢。
- Opheliidae：AY040681 确证异常；PX620130 阳性；HM746718 仅树可见；LC670759–65（Travisia COI）是 NUMT/移码，不是归属错。

## 四、已排除做法（不要再提）

- NCBI FCS-GX（用户 2026-12-03 定：不用）。
- 自建 BLAST 库、自写比对（用户定：在线 BLAST + mafft/现成包）。
- 大 N 多数票、MAD 长枝判定（数据不支持，见 intra-remote.md「为什么不用 MAD」）。
- 用 SATIVA/EPA-ng 替换现有 --place：调研无证据表明更好。

## 五、未定 / 待做

- 属内嵌合体：剔除 4/10、复核 9/10，阈值未调。
- 已判（2026-12-03）：5 条 Polyophthalmus COI 落在 Opheliidae，不是污染；BLAST 低相似度外类群命中是缺参考造成的噪声。
- 18S/28S 未测；同研究命中排除未做。
- v2 规则 3（仅内部距离）在 Sigalionidae 属样本稀疏时会误报：需加"声明属 ≥2 条"前提，或降为复核（推测，待两科重跑）。
- v2 规则（D_nn、top1–10、qcovs<60 复核）尚未写进 g2t。

## 2026-12-03 Oph/Poly 六方法评估
结果与推荐见 /mnt/p/gb2taxonomy-data/recall/oph_poly_eval/compare/summary.md（目录已按方法重排：M1_kmer…M6_placement_au，见 oph_poly_eval/README.md）。推荐：M3(BLAST top10+pident 闸口)主检 + M1/M2 一致性 + M6 复核。M4 LCA 参考少时误报；M5 对 16S 污染 no_ref 漏检。g2t 缺在线命中放置功能。

## 2026-12-03 BLAST top-N 排序方式比较（blast_top_hit，即 M3_blast_topn 目录）
- 比较 bitscore / 只按 pident / pident+qcov / 先过闸口再排序 / 综合分，159 条 Opheliidae COI+16S 离线重算（已确证，实测）
- 只按 pident 错：8 条 ok 被误判 phylum，原因是 pident 只在比对区域内算，短命中可达 100%（已确证）
- 先对每条命中过闸口再排序更差：coi|OZ260669.1 全长命中 84.886 被滤掉，变成 family 误报（已确证）
- 其余方案与 bitscore 逐条一致；决定：保持 bitscore 排序 + top1 闸口，不改代码
- qcovs 公式、"文献反对按 pident 排序"未确证；详见 docs/design/blast-topn-ranking.md
- 命名：用户要求不再用 M1–M6 编号，新文档用描述性名称；目录名 M1–M6 待用户定是否改

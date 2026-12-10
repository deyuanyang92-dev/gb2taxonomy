# GenBank 序列类群归属检查：调研报告（Opus + agy 独立调研，Opus 复核）

日期 2026-12-03。只调研，未改 g2t 代码，未提交。
原始调研：`/mnt/p/gb2taxonomy-data/research/opus_research.md`（Opus）、`/mnt/p/gb2taxonomy-data/research/agy_raw.md`（agy，gemini-4-hydrogen-high，plan 模式）。两份各自独立完成，互不知情。

## 0. 问题与筛选标准

问题：一个属/科下有几十到几百条 COI、16S、18S、28S 或线粒体基因组记录，找出其中归错类群的序列（如多毛类 COI 实为软体动物）。
基准：用户人工流程（BLAST 前 N 条看类群是否一致/近缘 → 建树或 p-distance 综合判断）和 syab035（条形码 BLAST → 系统发育验证 → 决策表）。
只列能回答“这条序列是否归错类群”的方法。FCS-GX、MitoZ、metaxa、PhyloFisher、RESCRIPt、CRABS 两路调研都独立排除（它们做组装筛查、参考库整理或格式处理）。

证据状态：**已确证** = 出处存在且功能经 README/全文核对；**出处已确证** = DOI/仓库存在，功能来自摘要或已有知识；**未确证** = 未查到。

## 1. 对题方法对比表

| 方向 | 方法/工具 | 出处 | 回答什么 | 套用到你的流程 | 证据状态 |
|---|---|---|---|---|---|
| a BLAST | syab035 条形码规则（identity >95%、覆盖 ≥90%，top1 是否同科；多库多数表决 → Confirmed/Rejected/Inconclusive） | Baker et al. 2021 Syst Biol，10.1093/sysbio/syab035；github.com/RBGKew/PAFTOL_Validation_Pipeline | 科级归属 | 直接对应你的 a 步，规则可移植 | 已确证（Opus 读全文；仓库存在，2026-05 仍更新） |
| a BLAST | BASTA（LCA） | Kahlke & Ralph 2019，10.1111/2041-210X.13095；github.com/timkahlke/BASTA | topN 命中的 LCA | 与声明分类比阶元 | 出处已确证 |
| a BLAST | TaxonKit lca | Shen & Ren 2021，10.1016/j.jgg.2021.03.006；github.com/shenwei356/taxonkit | 同上，零件 | 零件 | 出处已确证（Crossref 核到题目） |
| a BLAST | MetaCleaner（R 包） | github.com/sbresnahan/metacleaner；论文未确证 | 序列的最佳命中分类在指定阶元（默认属）与自身标签是否矛盾；也可对“不想要”库做剔除 | 概念最接近你的 a 步，但面向植物 ITS 参考库，自带 C++ 检索，不用 BLAST | 已确证（README）；agy 把它写成 blastn+taxonomizr，与 README 不符 |
| a BLAST | barcode_validator（Naturalis） | github.com/naturalis/barcode_validator | 命中是否落在期望类群 + 阅读框检查 | 可借鉴 | 已确证（README）；JOSS 论文未确证 |
| a/c 自分类 | raxtax | github.com/noahares/raxtax（taxmarker README 提到） | 参考集对自身分类做快速自分类，报告已有把握的误标 | 可能是 E5 数据集内自比对的现成实现 | 仅见于 taxmarker README，未单独核实 |
| a/c 自分类 | IDTAXA `problemSequences` | Murali et al. 2018，10.1186/s40168-018-0521-5 | 训练集中无法分回自身标签的序列 | 把一个科的 COI 当训练集 | 已确证（Opus 查手册；DOI 查到 200） |
| b 树 | SATIVA | Kozlov et al. 2016 NAR，10.1093/nar/gkw396；github.com/amkozlov/sativa | 逐条留一放置，标签与放置分类是否一致，给出建议分类 | 就是你“建树判断”的自动化；仓库 2024-01 后无更新 | 出处已确证 |
| b 树 | nf-core/taxmarker | github.com/nf-core/taxmarker（2026-12-02 仍更新） | SATIVA 的 Nextflow 重实现，含 raxtax 预筛、mafft/hmmalign、RAxML-NG、sativa-epang | 比原版易装；需 Nextflow | 已确证（README）。agy 独有发现 |
| b 树 | EPA-ng + gappa | Barbera 2019，10.1093/sysbio/syy054；Czech 2020，10.1093/bioinformatics/btaa070 | 查询序列放到骨架树的哪一支 | 适合把可疑序列放到可信骨架树 | 出处已确证（gappa DOI 以 Opus 为准，见 §4） |
| b 树 | PAFTOL taxon concordance score | 同 syab035 | 每类群的最佳节点；序列落在节点外即异常；最高分 ≤0.5 记 Inconclusive | 几十行 ETE3 可实现，对非单系的属自动判 Inconclusive | 已确证（Opus 读全文） |
| b 树 | MonoPhy | Schwery & O'Meara 2016，10.7717/peerj-cs.56；github.com/oschwery/MonoPhy | 属/科单系性，列出闯入者 | 建树模块的判读 | 已确证（仓库）；DOI 未单独查 |
| b 树 | ETE3 check_monophyly | Huerta-Cepas 2016，10.1093/molbev/msw046 | 同上，Python | 与 g2t 现有 ete3 一致 | 出处已确证 |
| c 距离 | spider（bestCloseMatch、nearNeighbour） | Brown 2012，10.1111/j.1755-0998.2011.03108.x；Meier 2006，10.1080/10635150600969864；github.com/boopsboops/spider | 最近邻是否同名 | 把“种”换成“属”即可做属级 | 出处已确证 |
| c 距离 | OD-seq | Jehl 2015，10.1186/s12859-015-0702-1 | 比对中平均距离异常的序列 | 抓跨门序列快；agy 独有 | 出处已确证（DOI 200） |
| c 距离 | TreeShrink / PhyKIT lb_score | 10.1186/s12864-018-4620-2（200）；10.1093/bioinformatics/btab096 | 异常长枝 | 长枝只是线索，需交叉解释 | 出处已确证 |
| c 距离 | ABGD / ASAP | 10.1111/j.1365-294X.2011.05239.x；10.1111/1755-0998.13281 | 按距离分 MOTU | 回答“分几个种”，只能间接辅助 | 出处已确证；两路都不建议主用 |
| d BIN | BAGS | Fontes 2021，10.1111/1755-0998.13262；github.com/tadeu95/BAGS | 种名与 BIN 是否冲突 | 只面向 BOLD；agy 称脚本因 BOLD v5 API 失效，我未复核 | 方法已确证，脚本状态未确证 |
| 界级 | Conterminator | Steinegger & Salzberg 2020，10.1186/s13059-020-02023-1 | 跨界污染 | 只能判界级 | 出处已确证（DOI 200） |
| e NUMT | coil | Nugent 2020，10.1139/gen-2019-0206；github.com/CNuge/coil | COI-5P 阅读框、终止密码子、indel | 独立模块，仅 COI | 已确证 |
| e NUMT | MACSE v2 | Ranwez 2018，10.1093/molbev/msy159（Crossref 核到 “MACSE v2”） | 蛋白编码基因的移码、终止密码子 | 独立模块，可覆盖线粒体全部蛋白基因 | 已确证 |
| e NUMT | metaMATE | Andújar 2021，10.1111/1755-0998.13337 | 依赖扩增子丰度 | 不适用于 GenBank 单条记录（两路一致） | 出处已确证 |

## 2. 文献审计要点（Opus 与 agy 一致的部分）

- 属级以上误标率很低：Leray 2019（10.1073/pnas.1911714116）估计属级 <1%；Mioduchowska 2018（10.1371/journal.pone.0199609）按类群 <1% 到 6.9%（腹毛动物）。种级可靠性差得多：Locatelli 2020（10.1073/pnas.2007421117，Crossref 题目为“GenBank’s reliability is uncertain … species-level assignments”）。
- 引物共扩增细菌（*Aeromonas*）会被标成软体动物/腹毛动物，与真序列距离约 65%。结论：BLAST 必须对全库（含细菌）做，不能只建本类群小库。
- Sangster & Luksenburg 2021（10.1093/gbe/evab210）：鸟类线粒体基因组 5% 有问题，含嵌合体。线粒体基因组必须分基因检查，各基因结论不一致提示嵌合。
- 误标会“传染”：新序列按旧序列注释。所以 top1 不够，要看 topN，并排除同一研究/同一批次的命中。
- Leray 2019 与 Sangster 2021 的配套脚本未找到公开仓库（未确证）。Locatelli 2020 的代码，agy 给了 github.com/mistergroot/genbankspecieslevel（仓库存在，未核对内容）。
- agy 搜了“Cote”的 COI 误标研究，未找到对应论文；本报告不列。

## 3. 对现有设计（2026-12-03-decontam-explore.md）的批评

1. **没有统一的模块判定态。** E1–E12 各写一组列，缺 syab035 那样的 Confirmed / Rejected / Inconclusive 三态。没有三态，“DISTANT”“库里没有近缘序列”和“确实不一致”会混在一起。属本身非单系时（多毛类常见），树模块必须能说“不确定”。
2. **模块不独立。** 设计里 E12 只对 E2/E3/E7/E8 已报出的序列运行。上游漏报，E12 就看不到，召回被上游封顶。对 187 条这个规模，留一放置（SATIVA 式）可以对全部序列做，不需要触发条件。
3. **缺 SATIVA 式留一放置和 concordance 打分。** E7/E8 只看长枝和 p-distance。长枝对“落在别的属里但枝不长”的序列无效。建议把 taxmarker 或自写 EPA-ng 留一放置作为独立模块；concordance score 加进 E7。
4. **缺单系性判读。** ETE3 check_monophyly 或 MonoPhy 可直接列出闯入者，比人工看树快，且 g2t 已装 ete3（需先修 cgi 报错）。
5. **E9 只做 COI 翻译。** 线粒体基因组应对全部蛋白基因做阅读框检查（MACSE/coil），并按基因分别跑 BLAST 与放置，以识别嵌合体。E11 按凭证号比对各基因归属，对没有凭证号的线粒体基因组无效。
6. **NUMT 与误标混在一起。** 两路都建议输出分开：`numt_flag` ≠ `taxon_mismatch`。rRNA 没有阅读框，只能靠长枝和距离。
7. **E5 可能重复造轮子。** raxtax、IDTAXA `problemSequences` 是现成的“数据集内自分类”。先看能否直接用（未核实它们对 COI 的效果）。
8. **E6 k-mer、E10 碱基组成没有文献依据。** 两路调研都没找到把它们用于“类群归属”的成文方法。应在设计中标成推测，由真值集结果决定去留。
9. **真值集太小。** 真阳性只有 PX620130、HM746718、OQ417162 三条加人工混入。要标定阈值，应系统性注入：从不同门、科、属各抽序列，改标后混入，按已知距离分层，统计各模块召回与假阳性。
10. **无阈值依据。** BLAST 一致比例、p-distance 离群线、concordance 0.5 等数值多为推测（syab035 的 95%/90% 针对科级植物条形码）。必须在真值集上标定后再写进代码。
11. **做对的部分：** 先用已有实现（blastcheck.py LCA、ds_* 自比对、--place）而不重写；BLAST 合并批量提交；E4 排除同一研究命中；用全库 core_nt。

## 4. Opus 与 agy 的异同

**一致（可信度高）：** 对题工具核心集合相同（SATIVA、EPA-ng+gappa、BASTA/TaxonKit、spider、TreeShrink、coil、MACSE、BAGS、metaMATE 不适用）；排除工具相同；都强调 topN 而非 top1、BLAST 要含细菌、线粒体基因组分基因检查、NUMT 与误标分开；都用 syab035 作骨架。

| 项目 | Opus | agy | 复核结果 |
|---|---|---|---|
| syab035 细节 | 读全文：95%/90%、concordance、决策表 | 只引了“最多 6 轮、64/78 为误鉴定” | agy 的数字我未核实，不采信 |
| 独有发现 | ETE3、tax2tree、IDTAXA、barcode_validator、Conterminator、Sangster 具体数字 | MetaCleaner、nf-core/taxmarker、MonoPhy、OD-seq、PhyKIT、TaxonDNA、ABGD/ASAP、Locatelli 2020、MIDORI2/SILVA/PR2/EukRef、Buhay 2009 | taxmarker、MetaCleaner、MonoPhy 仓库均核实存在；taxmarker 是 SATIVA 的现代重实现，价值最大 |
| gappa DOI | 10.1093/bioinformatics/btaa070 | 10.1093/bioinformatics/btaa170 | Crossref 核实：btaa070 = “Genesis and Gappa”；btaa170 查无。**agy 错** |
| MACSE | 引 2011 PLoS ONE（v1） | 引 2018 MBE（v2） | Crossref 核实 msy159 = MACSE v2。**agy 对**，应引 v2 |
| MetaCleaner 机制 | 未发现 | 写成 blastn + taxonomizr | README：自带 C++ 检索，无需 BLAST。**agy 描述部分错误** |
| SATIVA 依赖 | “少维护，依赖旧 RAxML/EPA” | “依赖 Python 2” | 仓库最后更新 2024-01；Python 2 一说未核实 |
| 决策表方向 | 行=系统发育、列=条形码，注明“按版式推断” | 未给表 | 方向未核对，须对照 syab035 Fig.3 原图再用 |
| Opus 自己的缺口 | 漏掉 taxmarker、MetaCleaner、MonoPhy、OD-seq；JOSS 和 SILVA/PR2 标未确证 | — | 以 agy 补上 |

DOI 复核方法：对 66 个 DOI 取 doi.org，多数出版商返回 403（拦机器人），不能据此判真伪；404 都是我提取时把中文标点带进去的假象。实际用 Crossref API 核了 8 个，GitHub 仓库 14 个全部存在。其余 DOI 为“出处已确证”级别，未逐篇核对内容。

## 5. 模块化接口草图

原则：每个模块单独可跑；输入 FASTA + 声明分类表（accession → 属/科），输出 TSV；整合是可选的最后一步。

```
g2t-check <module> --fasta X.fa --tax tax.tsv --rank genus --out DIR [模块参数]
g2t-check combine --in DIR/*.tsv --table syab035|custom --out final.tsv     # 可选
```

统一输出列：`accession, module, verdict, rank, score, evidence`
- `verdict ∈ {consistent, conflict, inconclusive, na}`（对应 Confirmed / Rejected / Inconclusive / 不适用）
- `rank`：冲突发生的阶元；`score`：模块自己的数值；`evidence`：一行可读说明（命中类群、距离、节点）

| 模块 | 输入额外参数 | 核心做法 | 复用现有代码 | 备注 |
|---|---|---|---|---|
| `blast-topn` | topN、identity/覆盖阈值、排除同研究 | 在线 BLAST 取 topN → 声明类群一致比例 + LCA | blastcheck.py:346 LCA；blast2metadata | 对 core_nt 全库；低相似度判 inconclusive |
| `selfclass` | — | 数据集内自分类（最近邻、raxtax/IDTAXA） | ds_* 列 | 可能直接用现成工具 |
| `pdist` | 比对、阈值 | 到同名 vs 异名的最小 p-distance、IQR 离群、spider bestCloseMatch | intra 模块、ds_* | 单独只给候选，不下结论 |
| `tree` | 外群、比对 | 建树 → concordance score + 单系性闯入者 + 长枝 | phylo.py:283,507 | 非单系的属自动 inconclusive |
| `place` | 骨架树/本科序列 | 留一放置（EPA-ng+gappa 或 taxmarker） | blastplace.py（--place） | 对全部序列运行，不依赖上游触发 |
| `numt` | 遗传密码表 | 阅读框、终止密码子、移码（coil/MACSE）；rRNA 返回 na | translation_flags.csv | 输出 `numt_flag`，不进决策表，单独降级为 review |
| `mito-split` | 基因列表 | 线粒体基因组拆成各基因，分别跑 blast-topn/place，比较一致性 | verify 翻译检查 | 各基因结论不一致 = 嵌合体嫌疑 |
| `combine`（可选） | 决策表 | 把各模块 verdict 映射到 Include/Review/Exclude | verdict.py | 默认用 syab035 表（方向待核），可换自定义 |

建议的执行顺序（不是依赖关系）：numt → blast-topn → pdist/selfclass → tree/place → mito-split → combine。

## 6. 下一步建议（待你确认，未执行）

1. 先把 E1–E12 海蛹科实跑计划按上面第 3 节修改：加三态判定、place 不依赖触发、拆 numt、加单系性和 concordance、真值集改为系统注入。
2. 实跑前先试装并小样试 taxmarker（含 raxtax）与 MonoPhy，决定是直接用还是自写。
3. 对照 syab035 Fig.3 原图核对决策表方向，再写进 `combine`。
4. 阈值全部在真值集上标定后再入代码。

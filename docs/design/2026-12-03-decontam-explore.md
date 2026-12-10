# 设计稿：海蛹科去污方法系统探索（Ophelia、Polyophthalmus）

日期 2026-12-03。状态：用户已确认，待执行（/clear 后开始）。

## 目标
系统比较多种去污方法，不能只用 BLAST + p-distance。对象是 Ophelia 和 Polyophthalmus 的全部基因（COI、16S、18S、28S、H3、12S），
外加标成别属、但落进这两属的序列（如 Armandia sp. HK02/HAW01 → Polyophthalmus）。
海蛹科其他属和近缘科只作背景，不在它们内部判异常。确认前不改 g2t。

## 数据
- 分属分基因 FASTA：/mnt/p/gb2taxonomy-data/recall/intra_pilot/seqs/（Ophelia 140 条，Polyophthalmus 47 条）
- g2t 输出：/mnt/p/gb2taxonomy-data/recall/Opheliidae_g2t/（verdict.csv、translation_flags.csv）
- 旧代理库试点：/mnt/p/gb2taxonomy-data/recall/blastplace/（triage.csv、placement.csv、au.log）
- 结果目录：/mnt/p/gb2taxonomy-data/recall/decon_explore/

## 第 1 步：证据模块（每条序列一行，每个模块写一组列）
| 模块 | 类型 | 做法 / 已有实现 |
|---|---|---|
| E1 在线 BLAST | 外部参考 | blast2metadata（/root/github/Temp_scripts/blast2metadata）blast2topN2metadata 模式，多条合并一次提交 core_nt，得 topN + 元数据 |
| E2 加权 LCA | 外部参考 | g2t blastcheck.py:4,346（MEGAN/BASTA 式，取 bitscore 在最佳值 2% 以内的命中）；相似度 <85% 的门/纲冲突记为 DISTANT（docs/notes/BUGS.md:239） |
| E3 半段 BLAST（嵌合体） | 外部参考 | ≥400 bp 的序列切两半，与 E1 同批提交，比较两半的 LCA |
| E4 元数据核对 | 外部参考 | 最佳命中是否同一研究、同一批次（blastcheck same_batch），避免自我支持 |
| E5 数据集内自比对 | 内部 | 每个基因用自己的序列建库，去掉自身命中，看最近邻落在哪个属（ds_* 列，docs/notes/BUGS.md:283） |
| E6 k-mer | 内部 | g2t-screen 默认（screen.py:152） |
| E7 科级树 | 内部 | g2t-screen --tree（phylo.py:283,507），加近缘科作背景 |
| E8 属内长枝 + p-distance | 内部 | mafft 比对后要求重叠 ≥100 位；shrink + p_min/属中位数（intra_metrics.json 已有 n≥6 组） |
| E9 翻译检查 | 内部 | COI，遗传密码表 5（translation_flags.csv） |
| E10 碱基组成 | 内部 | 属 × 基因内 GC 稳健 z 值；COI 另算第三位 GC |
| E11 跨基因一致性 | 内部 | 同一凭证号/isolate 的各基因归属是否一致（organized_species_voucher.csv） |
| E12 BLAST + 树整合 | 整合 | g2t-screen --place（blastplace.py）：查询 + 本科 + 命中类群建树，FastTree 判不了再用 IQ-TREE + AU。只对 E2 冲突、DISTANT、E3、E7、E8 报出的序列做 |

## 第 2 步：真值集与量化
- 阳性：
  - PX620130（Ophelia translucens 16S → Scalibregmatidae 100%，树 UFBoot 100）
  - HM746718（O. neglecta 16S → Notomastus 89.6%，BLAST 看不出，靠树）
  - OQ417162（Polyophthalmus pictus COI → Armandia 99.8%，旧判定漏报属级冲突）
  - LC6707xx 的 NUMT 组（先核对属于哪个属）
  - 人工混入 5–6 条：软体动物 COI、鳞腹沙蚕科 16S、细菌 16S、人 COI、两条拼接嵌合体，均改标为 Ophelia 或 Polyophthalmus
- 阴性：
  - Polyophthalmus COI 对软体动物 78%（DISTANT；参考 LC661359 的 AU 结果：保留 Opheliidae，p=0.144，拒绝软体动物，p=2.3e-103）
  - AY364856（真实属内分化谱系）
  - ON716040（83.6% 的深分化谱系）
  - HQ025072、LC788066
- 每个模块统计召回、假阳性、耗时。再比较几种组合：任意两层一致即报；快速初筛后再做 E12 复核。

## 第 3 步：判定规则与产出
- 外部参考与内部证据一致才报 suspect。DISTANT 和 BLAST 看不见的情况交给 E12 用建树判，不再一律丢弃。
- 产出：
  - 证据矩阵 decon_explore/evidence.csv
  - 方法对比表
  - 本设计稿补上结果
- 用户认可后再写进 g2t，并加回归测试。

## 开跑前先解决
- PATH 里没有 FastTree 和 IQ-TREE（只有 /root/miniconda3/bin/mafft），要找到它们所在的 conda 环境。blastn 在 /root/miniconda3/envs/blast/bin。
- ete3 在 Python 3.13 下报 ModuleNotFoundError: No module named 'cgi'，影响 Taxonomy/LCA，要先修好。
- blast2metadata 未 pip 安装：用 PYTHONPATH=src，再 python -c 调 cli.main。


## 结果（2026-12-03 探索，196 条查询：187 真实 + 2 嵌套误标 + 7 人工混入）

数据与表：`/mnt/p/gb2taxonomy-data/recall/decon_explore/`（evidence.csv、evidence_flags.csv、method_comparison.csv）。
真值：12 阳性（PX620130、HM746718、OQ417162、2 嵌套误标、7 spike）、2 阴性（AY364856、ON716040）、其余未知。

### 方法对比（TP=抓到的阳性数；FP_neg=误报的阴性数；其他=对其余真实序列的标记数）
```
module,TP,n_pos,FP_neg,n_neg,flag_other_real,n_other
E1/E2 family conflict (>=85%),7,12,0,2,0,181
E2 genus conflict (>=97%),1,12,0,2,2,181
"E2 DISTANT (<85%, outside family)",2,12,1,2,4,181
E3 half-BLAST conflict,0,12,1,2,0,181
E5 dataset NN genus differs,1,12,0,2,2,181
E6 k-mer flag,2,12,0,2,0,181
E7 tree sister conflict,4,12,1,2,1,181
E8 other genus nearer,5,12,1,2,1,181
E10 GC |z_fam|>3.5,1,12,0,2,4,181
E11 cross-gene conflict,0,12,0,2,0,181
COMBO any 2 modules,6,12,1,2,1,181
COMBO E1/E2 family OR E3 OR E6 OR E7 (fast screen),8,12,1,2,1,181
COMBO (E1/E2 or E2genus) AND (E5/E7/E8/E11),6,12,0,2,0,181
```

### 嵌合体（E3）
- 初版嵌合体构造有误（亲本 1535 bp，切点 767 超过软体动物序列长 657，外源部分为空，拼出来是纯 Ophelia），E3 全漏检是造数据的错，不是方法的结论。
- 重建（COI：Ophelia 前 330 bp + 软体动物 330–657；16S：Ophelia 前 260 bp + Scalibregmatidae 后段），online BLAST 结果：
  - 半段：COI L→Ophelia 100%，R→Parachiton politus（多板纲）100%；16S L→Ophelia 100%，R→Hyboscolex（Scalibregmatidae）100%。E3 两条都抓到。
  - 整条序列：top 命中的 qcovs 仅 50%，且 top 命中不止一个类群。**低覆盖度（top 命中 qcovs≈50%）本身就是便宜的嵌合体信号，一次整条 BLAST 即可，不必另跑半段。**
- 注意：嵌合体亲本的近缘序列（同一标本多条）在库里，会得到 100% 命中，不影响半段判断。

### E12 g2t-screen --place（2026-12-03 补跑）
- 命令：`g2t-screen --blast --blast-db blastplace/db/mito --place --threads 8`，对象 Opheliidae 全部记录（副本 `decon_explore/e12/g2t`）。
- 结果：代理库（只含线粒体、无 Ophelia 近缘）使 **364 条**记录被判为 BLAST 争议，全部进入 IQ-TREE + AU。实测约 3 条/1.5 min（4 并行），全量需约 3 h，**中途终止**；仅 16S 组完成 27 条（含 PX620130，AU 表已生成）。
- 结论：`--place` 的耗时与"争议条数"成正比；争议条数取决于参考库完整性。库不全时，--place 不能当常规步骤；**应先用 BLAST 一致性 + 低 qcovs 把争议集压到几十条以内再放置**。HM746718、PP652284、MW284788、AF185194、AY366513 未轮到，**未测**（不得据此判断 --place 能否抓到它们）。
- 要完成这 5 条：给 g2t-screen 加 `--place-only ACC[,ACC]`（只放置指定记录）。这是软件缺口，未改代码，待同意。

### 真值核查：LC6707xx
- LC670759–LC670765 = *Travisia*（Opheliidae）COI。现有 translation 层已对其中 6 条（LC670759/60/62/63/64/65）标 `numt_suspect`（verdict.csv）。这是 NUMT/移码问题，不是类群归属错，与本次 E1–E11 属不同模块。查询集不含这些记录，所以不在对比表内。

## 三份调研对照（Sonnet / agy / Opus-主线程）
核对方式：Crossref 逐 DOI 取题名，gh api 取仓库推送时间。

| 项 | Sonnet | agy | Opus（主线程） |
|---|---|---|---|
| 篇幅 | 11 KB | 29 KB | 17 KB |
| DOI 核对 | 全部对（gappa btaa070 正确） | **gappa 写成 btaa170，实为 GRALL 甘氨酸受体库，错**；其余对 | 全部对 |
| 对口性 | 方向 a–e 都覆盖，含 BOLD/BAGS/文献审计 | 工具最多，含 MetaCleaner、OD-seq、spider、MonoPhy；部分是泛工具 | 紧扣用户流程：读了 syab035 全文，给出 Fig.3 决策表和 PAFTOL concordance score |
| 与 g2t 现状衔接 | 清单未提 g2t 已有模块 | 未提 | 明确指出已有 `screen --place`，M0–M7 可逐项映射 |
| 独有价值 | 2 项独立证据才判"归错"的规则；BOLDigger 独立库交叉 | 提醒库不能只含本类群（与 E12 代理库问题一致）；嵌合体拆基因检查 | 决策表可直接移植；NUMT 不进决策表、单独降级 Review |
| 弱点 | 套用性栏是推断；缺决策表 | 一处 DOI 错；MetaCleaner 无论文（已标未确证） | SATIVA 仓库 2024-01 后无推送，需注意依赖 |

综合：**Opus 版最适合作为 g2t 的蓝本**（可执行、与现有代码对齐）；Sonnet 版补"2 项证据才判"与 BOLD 交叉；agy 版补"全库不能缩小"与嵌合体拆基因，但 DOI 需复核。三份一致的结论：BLAST topN+LCA 与系统发育位置是核心，NUMT 单独成模块，不单靠一个证据下结论。

### 与实测的对照
- 三份都推荐 BLAST-LCA + 树放置 + NUMT 独立模块：g2t 已有（blastcheck LCA、--place、translation）。**调研没有新工具能替代它们**，没有证据表明需换成 SATIVA/EPA-ng。
- 实测补充（调研没有）：①低 qcovs（≈50%）是廉价的嵌合体信号；②代理库会让争议集膨胀，--place 成本失控；③E7/E8（树）比 BLAST 多抓 HM746718 这类 BLAST 看不到的。

## 推荐方案 v1（2026-12-03，依据上方实测 + 三份调研）

原则：BLAST 只在科及以上阶元下结论；属、种级需要 BLAST 与树或距离两类证据一致；单独由树或距离报警只作提示，不下结论。框架参照 PAFTOL（Baker et al. 2021, doi:10.1093/sysbio/syab035）的条形码 × 系统发育二维决策表。

| 规则 | 条件 | 判定 | 实测依据（真值 12 阳 / 2 阴 / 181 未知） |
|---|---|---|---|
| R1 跨界/跨门 | 最佳命中 pident≥85%、qcovs≥70%，LCA 落在声明门之外（人、细菌、软体动物） | 污染，排除 | SPK_human、SPK_bact、SPK_mollusc 全抓，0 误报 |
| R2 科级冲突 | pident≥85%，bitscore 在最佳 2% 以内的命中 LCA 落在声明科之外；排除同一研究的命中 | 误标/污染，排除 | 7/12 阳性，阴性与未知 0 误报 |
| R3 嵌合 | 最佳命中 qcovs<60%，两半段 BLAST 的 LCA 不同 | 嵌合，排除 | 重建的 2 条嵌合都抓到 |
| R4 属级冲突 | BLAST 属冲突（pident≥97%）**且**内部证据至少一项（数据集最近邻属不同 / 树上姐妹群冲突 / 他属更近） | 属级误标，复核 | OQ417162 抓到；组合 0 误报 |
| R5 远缘 | 最佳 pident<85%（库里无近缘序列） | 不下结论，送 --place（IQ-TREE + AU） | ON716040（阴性）在此被 DISTANT 误报，证明不能凭 BLAST 判 |
| R6 仅内部报警 | 只有树、距离或 k-mer 报警，BLAST 一致 | 仅提示 | AY364856（真实深分化谱系）被 E3/E7/E8 误报，证明不能单独下结论 |
| R7 NUMT | 终止密码子或移码（遗传密码表 5） | 单独标 numt_suspect，不进入归属判定 | LC6707xx 6 条 |

R1–R4 合计（≈ 表中 COMBO 行）：召回 6–8/12，阴性与未知中 0–1 误报，精度最高。漏掉的是 R5 那类（PP652284、MW284788），要靠 --place 判定。

效率：R1–R3 只用一次合并提交的在线 BLAST（29 条 128 s）；R4 只对 BLAST 报出的属级冲突建树；--place 只跑 R4/R5 的几十条，不跑全部争议。

未定（需补实测）：
1. R5 三条（PP652284、MW284788、ON716040）的 --place 结果：需要给 g2t-screen 加 --place-only。
2. 真值太小：阳性 12 条（7 条人工混入）、阴性 2 条。需加同科跨属、同属跨种的人工换标签各几十条。
3. 种级完全未测。
4. 阈值 85% / 97% / 60% 只在海蛹科标定，需在第二个科（Sigalionidae）验证。
5. topN=10 与按 bitscore 窗口取命中的差异未测。


## 测评与推荐方案 v2（2026-12-03，真值集量化）

数据：/mnt/p/gb2taxonomy-data/recall/decon_v2/（truth.csv、blast_ev.csv、internal_*.csv、eval_all.csv、eval_fp.json）。脚本在会话 scratchpad（build_truth / internal / eval_blast / eval_all）。
真值集：Opheliidae COI+16S 的 153 条真实序列，作为阴性（未逐条核实）。另有 3 条已知阳性和 176 条人工注入污染：属互换 70、种互换 30、科互换 38、嵌合 20。
S0 指只去掉序列自身；S2 指库中再去掉真实属，模拟真实属在库中缺席。

| 规则 | 真实 153 条误报 | 属 S0/S2 (70) | 科 S0/S2 (38) | 科嵌合 (10) | 属嵌合 (10) | 种 (30) |
|---|---|---|---|---|---|---|
| BLAST top1 科冲突 pident≥85 | 0 | 2/7 | 36/13 | 10 | 0 | 1 |
| BLAST top1 属冲突 pident≥97 | 0 | 60/10 | 31/9 | 6 | 0 | 1 |
| top1–10 内无声明属 | 5* | 65–70/65–69 | 38/36 | 4–10 | 1–5 | 2 |
| top20–100 中声明属 <50% | 42 | 70/69 | 38/36 | 6 | 6 | 6 |
| 距离最近邻属不符 (D_nn) | 1 | 70/68 | 38/38 | 3 | 9 | 3 |
| D_nn + nn_p<0.25 上限 | 0 | 69/61 | 37/30 | 3 | 9 | 0 |
| 树姐妹群属冲突 (T_sis) | 1 | 65 | 35 | 1 | 4 | 2 |
| 种：BLAST≥98 异种 + 距离最近邻异种 | 4 | – | – | – | – | 19 (S2: 0) |
| **V3 剔除** | **0** | **69/60** | **38/31** | **10** | **4** | 1 |
| V3 剔除 + 复核 | 10 | 70/70 | 38/35 | 10 | 9 | 20 |

\* 这 5 条是 PP652280/82/83、ON716040、MW284800，都是 Polyophthalmus COI。top1 为蟹或蛾蚋，pident 77–84%，qcov 50–67%，前 100 条命中中没有一条 Polyophthalmus。它们更可能是真问题，不是误报（未定，需 --place）。

结论：
- 已确证：BLAST 能可靠判科级（pident≥85）和科级嵌合体，且 0 误报。前提是库中有真实属（S0）；真实属缺席（S2）时科级召回降到 13/38。
- 已确证：属级可以靠比对后的最近邻 p-distance（D_nn），在 S2 下仍有 61–68/70，不依赖 BLAST 库。nn_p 加 <0.25 上限后，唯一的误报 AY364856 被去掉。
- 已确证：topN 只需看 1–10 条。N≥20 时，按声明属占比判断会产生 42/153 误报，原因是同属序列在库中太少。
- 已确证：FastTree 的 SH≥0.9 太严（属级 17/70），树证据只作辅助。
- 已确证：种级不可自动判。S0 下 19/30 带 4 条误报；S2 下 0/30。只进入复核，不剔除。
- 未定：属内嵌合体只抓到 4/10 剔除、9/10 复核。所用 16S/COI 半段长度短，阈值未调。

### 推荐方案 v2（V3 规则）
剔除，三条满足任一：
1. 科级：BLAST top1 科不符或窗口 LCA 科不符，且 pident≥85。
2. 属级：BLAST top1 pident≥97 且属不符，同时 D_nn（nn_p<0.25）或 T_sis 也支持。
3. 内部：D_nn（nn_p<0.25）且 d_own−d_oth>0.02，同时 T_sis 或 PAFTOL 一致性也支持。

复核（不剔除），满足任一：qcovs<60（嵌合或局部）；top pident<85（库中无近缘，转 --place）；只有单一证据；种级冲突。
topN：N=10，看 top1 与 top10 是否含声明属。不用大 N 的多数票。
待做：Sigalionidae 验证；18S/28S；同研究命中排除；g2t-screen --place-only 跑 5 条 Polyophthalmus COI。

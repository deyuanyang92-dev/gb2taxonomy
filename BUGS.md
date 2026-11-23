# g2t 已知问题与解决方案

本文档记录 g2t 使用过程中发现的问题及其解决方案。

---

## g2t-lookup --scan：批次失败后 1000 条用了 634 s；代理按源区别 (2026-11-23)

**现象**: 1000 个登录号的 `--scan` 健康时约 40 s，网络抖动时 634 s。
**原因**: `_fetch` 对失败的 200 条批次先整批重试 3 次（2/4/8 s），再把整批拆成 200 个单条请求，每条又各自睡 2/4/8 s；一个坏 id 或一次 TLS 中断就触发全部。
**修复**: `netsrc.bisect_fetch`：失败批对半拆，直到单条才标记失败（一个坏 id 约 2·log2(n) ≈ 16 次请求），每批 120 s 墙钟预算，源熔断（连续 5 次失败停用 10 分钟）时剩余 id 一次性记为 failed，下次运行重试；连接/TLS 错误只在请求内 0.5–1 s 重试 3 次。

**代理（实测）**: ENA 直连可用，经代理 10 次有 4 次 TLS EOF；NCBI 必须经代理，直连超时；DDBJ 直连。因此代理策略按源设置（`netsrc.DEFAULT_PROXY`，环境变量 `G2T_PROXY_<ENA|NCBI|DDBJ>=direct|proxy` 可改），不再全局统一。

**ENA 注意**: includeAccessions 里混入一个 NC_/NZ_ 登录号会让整个请求 HTTP 400，须先滤掉（状态 `skipped`）；read_run 查询的 BioSample 值若是 `SAMN..;SAMN..` 必须按 `;` 拆开，否则 HTTP 500。ENA 的 country 只有国家名，丢弃 `not applicable` 日期；没有 COMMENT / 参考文献 / DBLINK-SRA，这些仍取 NCBI 记录头。
**未实现**: SRA_level = candidate（按同种/同项目推测的候选 run）。

---

## g2t-lookup --fetch：运行错误与已知限制 (2026-11-23)

**运行错误 1**: 查询里混入一个不存在的登录号 (ZZ999999) 时，esummary 整批返回 `Invalid uid`，`download._call` 重试 9 次（约 8 分钟），最后同批的有效登录号也被判为"未找到"。
**原因**: NCBI 对批内任一未知 id 整批报错，而重试对此类确定性错误无意义。
**修复**: `_call` 遇 `Invalid uid` 立即抛出；`_esummary.fetch` 多 id 批次失败时退回逐个查询（有测试）。

**运行错误 2**: 真实数据 `--fetch` 在合并阶段抛 `TypeError: Invalid value '' for dtype Int64`（模拟数据的测试没发现）。
**原因**: `mitostats.build_table_from_text` 产生可空 Int64 列，`methodmerge.merge` 的 `stats.fillna("")` 不接受。
**修复**: `merge` 先 `astype(object)`；加回归测试 `test_merge_accepts_nullable_int_columns`。

**说明（不是 bug）**: 热门登录号（如小鼠线粒体基因组 NC_005089）被大量论文引用，Europe PMC 翻页（每页 6–23 秒，最多 MAX_HITS=100）加取全文会跑很久，表现像卡死。

**真实数据验证**: OZ504400.2、LR632920.1 入库，ZZ999999 报 not found（数秒）；`--refresh` 更新 `fetched_at`；代理不通时 `--refresh` 报 incomplete 且已存数据完好。

**已知限制**:
- `--refresh` 时 ENA 返回的缓存空列表 `[]` 可能与其他登录号共用同一缓存键。
- 全文解析出错计作"全文失败"，该登录号的方法列保守保留旧值。
- 任何登录号失败时，方法列一律保留旧值（保守）。
- 子表层（SRA / 基因组 / 论文）的取回时间不记录，`retrieved:` 只反映 GenBank 记录。
- 裸登录号库里已有 `.1` 时，`--fetch` 不会去取 `.2`，需 `--refresh`。
- `--fetch` 只支持按登录号查询（`--by accession`）。

---

## 组装方法只认 Assembly-Data 块 (2026-11-22)

**现象**: OZ495698.1 (Halla parthenopeia, ATLASea) 没有 `##Assembly-Data##` 块, COMMENT 自由文本写明
"Mitochondrial genome was assembled using OATK", 但 `assembler_group` 为 "Not stated"。测序平台早已有自由文本回退, 组装软件没有。

**修复**: `mitostats.assemblers_from_comment()`: Assembly Method 没识别出软件时, 只扫描 COMMENT 中提到
mito / organelle 的句子 (同一 COMMENT 里核基因组的 Hifiasm / purge_dups / YaHS 不算)。新列 `assembler_basis`
标明依据 (Assembly-Data comment / free-text COMMENT names the mitogenome assembler)。

**仍未覆盖**: 组装软件写在论文正文而非 GenBank 记录里的情况。

---

## 未匹配序列分析 (2026-05-12)

**功能**: g2t 现在会自动生成未匹配序列报告，帮助用户了解哪些序列未被分类。

**报告位置**: `labeled_genes/unmatched_report.txt`

**常见未匹配类型**:

| 类别 | 说明 | 处理建议 |
|------|------|----------|
| mRNA/cDNA | cDNA 克隆序列 | 正常忽略，非标准基因标记 |
| TPA_assembly | 第三方注释组装数据 | 正常忽略 |
| whole_genome_shotgun | 基因组鸟枪法测序 | 正常忽略 |
| genome_assembly | 基因组组装数据 | 正常忽略 |
| creatine_kinase | 肌酸激酶基因 | 可添加到 gene_dict.yaml |
| ATP_synthase | ATP 合酶基因 | 可添加到 gene_dict.yaml |

**如何添加新基因类型**:
编辑 `src/g2t/data/gene_dict.yaml`，添加新的基因类型和同义词。

---

## 2026-05-12: Exit code 1 但处理成功

**问题描述**:
运行 `g2t` 命令时，即使所有步骤都成功完成，程序仍返回 exit code 1。

**原因**（2026-10-22 查明）:
`g2t` 入口 `main_pipeline` 成功时返回 `PipelineResult` 对象，而控制台脚本执行 `sys.exit(main_pipeline())`：
`sys.exit` 收到非整数对象时把它打印到 stderr 并以退出码 1 退出。与未匹配序列无关。

**解决方案**:
已修复：成功时返回 0。旧版本可检查输出文件是否完整生成：如果 `organized_species_voucher.csv` 存在且有内容，则处理成功。

**验证方法**:
```bash
# 检查最终输出文件
ls -la output/organized_genes/organized_species_voucher.csv
```

---

## 2026-05-12: TaxonID 查询失败

**问题描述**:
日志中出现 `WARNING - TaxonID '3268408' query error: 3268408 taxid not found`

**原因**:
ete3 的 NCBI taxonomy 数据库可能未更新，或该 TaxonID 是新提交的序列尚未收录。

**影响**:
仅影响 Class/Order/Family/Genus 列的自动填充，不影响基因分类和凭证构建。

**解决方案**:
- 忽略此警告（不影响核心功能）
- 或更新 ete3 数据库: `ete3 -u`

**2026-10-30 更新**：已修复。本地 ete3 数据库中没有的 TaxonID，在提取前通过 NCBI Entrez 批量查询（每批 200 个，写入 `taxonomy_cache.json`）。

---

## 2026-11-09: 第五轮结构审查核对（拆分后的 main，93ac833）

逐条核对：
- **私有名字仍被重新导出**：属实（classify 9 个、extract 1 个，与审查列的一致）。已删；`classify()` 里用到的 `_clean_outputs`、`_write_all` 改为经 `g2t._classify.tables` 模块调用。外部引用只有两处测试，已改为从私有模块导入。加了 `__all__` 和测试。没有删不带下划线的名字：测试和可能的用户代码在用，删了只是破坏兼容。
- **流水线失败只剩 `Step N failed` 加路径**：属实（extract、classify 失败时路径为空，信息只有 `Step 1 failed`）。已让失败原因随 `StepResult.error` 回到调用方和命令行输出。voucher、reconcile 失败时本来就抛带信息的异常，未改。
- **`PipelineStepError` 定义了没人抛**：属实。未删（公开名字，删除可能影响外部代码）也未启用（各步已用 `StepResult.error` 报原因，再抛异常是第二条路）。
- **“凭证清洗三套：`utils.sanitize_string`、`reconcile._clean_id`、`curate.normalize_voucher`，共用 `VOUCHER_GENE_TOKENS`”**：不准确。`sanitize_string` 不剥基因名，也不用 `VOUCHER_GENE_TOKENS`，它把凭证变成可作文件名/主键的字符串（去引号、括号、标点）。空白判断已是一个函数 `utils.is_blank_value`（voucher、reconcile 共用）。真正剥基因名的两处目的不同：curate 把前后缀各剥 2 轮后转成 `_` 分隔，用于显示和 INSDC 格式；reconcile 剥 3 轮并穿插去掉尾注（如 `(holotype)`），再取匹配用的核心编号。合成一个函数必然改其中一方的结果（例如三个基因名前缀的凭证），审查自己也说不能悄悄改合并结果，所以不合并。两处的正则已经来自同一份 `VOUCHER_GENE_TOKENS`。
- **organize/reconcile/curate/download 先不拆、`(inp, out, config)` 统一签名不单独做、`_CallableModule` 保留**：同意。
验证：610 个测试（3.12、3.13 全过；3.9 仍只差 3 个 openpyxl 测试）；ruff、mypy 无问题；示例数据流水线 21 个输出文件与 main 逐字节相同；`g2t` 对没有 GenBank 文件的输入输出原因并以 1 退出。

## 2026-11-09: 拆分 classify.py

做法同 extract：按原分节把代码块原样搬进 `g2t/_classify/` 九个模块，import 由脚本按语法树生成，并检查模块之间只向前引用（没有循环导入）；`g2t/classify.py` 重新导出全部原有名字（含测试用到的 `_DEFAULT_*_GENES`）。与原文件逐行比对，唯一的代码改动是 `_yaml_path()` 的后备路径：文件深了一层，改为上两级目录找 `data/gene_dict.yaml`（已验证能找到）。classify 没有可被替换的模块全局状态，测试无需改。
验证：605 个测试（3.12、3.13 全过；3.9 仍只差 3 个 openpyxl 测试）；ruff、mypy 无问题；示例数据整条流水线 21 个输出文件、`g2t-classify -wgte coi,16s --organelle mitochondrion`（从 wheel 安装运行，及 `python -m g2t.classify`）的全部输出与 main 逐字节相同。
比对日志时发现的旧问题：`python -m g2t.classify` 运行时 `classify.log` 为 0 行（模块名为 `__main__`，`getLogger(__name__)` 不在 `g2t` 之下，文件 handler 收不到）。修法：`classify.py`、`extract.py` 日志名写死为 `g2t.classify`、`g2t.extract`。新测试 `test_python_m_classify_writes_classify_log` 在 main 上失败、修复后通过；修复后 `python -m` 与 `g2t-classify` 的 classify.log 除输出路径外相同。
外部评审（同日）同意此顺序：公开名字留在 `g2t.classify`，同一笔里不改参数名、不合并三套凭证清洗。

## 2026-11-09: 拆分 extract.py

做法：按原有的分节注释把代码块原样搬进 `g2t/_extract/` 六个模块（脚本按语法树生成模块间的 import，不手改函数体）；`g2t/extract.py` 重新导出全部原有名字。与原文件逐行比对，函数体只变了 batch 里 3 处 `_taxonomy.` → `taxonomy._taxonomy.`（让替换后的分类服务在 batch 模式也生效），以及 `prescan_fieldnames` 里一行多余的局部 `from Bio import SeqIO`（模块顶部已导入）。
坑：测试原来用 `monkeypatch.setattr(ex, "_taxonomy", ...)` 替换分类服务；拆分后代码在 `g2t._extract.taxonomy` 里读这个名字，替换 `g2t.extract` 上的同名属性不起作用。已改测试，并不再从 `g2t.extract` 导出 `_taxonomy`。
验证：604 个测试（3.12、3.13 全过；3.9 仍只差 3 个 openpyxl 测试）；ruff、mypy 无问题；wheel 含 `g2t/_extract/`，从 wheel 装的 `g2t-extract --batch --max_tasks 2` 正常（多进程能找到新模块路径）；示例数据流水线 20 个 CSV、batch 模式 10 个 CSV 与 main 逐字节相同。
下一步：`classify.py`（1667 行）同样处理。

## 2026-11-09: 第四轮结构审查核对

审查所述现状属实（`extract.py` 2137 行、`classify.py` 1667 行；基因名单已收成一份并有测试）。按其建议只做一件事：`g2t-extract`、`g2t-classify` 的 `main` 改为调用 `extract()`、`classify()`。两条路径原来的差别（核对时发现）：
- extract 命令行有分隔符、单半模式、`--no_recursive`、`--update_taxonomy`、错误表、跟踪表、失败文件归档，函数里都没有；命令行全部失败仍退出 0。
- classify 函数不接受 `--organelle` 等过滤，固定 `multiple_matched.csv`/`conflicted_genes.csv` 文件名，会写 `unmatched_report.txt`；命令行不写，异常直接抛出。

现在两者合一（见 CHANGELOG）。验证：示例 haplotaxidae 上 `g2t-extract`+`g2t-classify` 的 11 个输出文件与改动前逐字节相同，文件集合相同，日志除时间外相同；整条流水线 20 个 CSV 逐字节相同；604 个测试在 3.12、3.13 全过（3.9 仍只差 3 个 openpyxl 测试）；ruff、mypy 无问题。
未做（按审查建议放在这之后）：拆分 `extract.py`、统一参数名、三套凭证清洗函数合并、三份手册合并。`_CallableModule` 仍保留（理由见 2026-11-08）。

## 2026-11-08: 结构审查核对（基因词典三份、分类器全局状态）

两份外部结构审查逐条对照代码核对。已修（分支 `refactor/gene-catalog`，见 CHANGELOG）：内置词典与 yaml 重复（逐条相同）；`GENE_DICT` / `_COMPILED_PATTERNS` 全局被 `init_gene_groups`、`load_path_dict` 修改；`--path_dict` 读失败只记日志；`g2t-classify` 每行日志打印两遍、日志写到当前目录 `extract_methods.log`；下载缺 ND3/ND4L/ND6/ATP8；reconcile 缺叶绿体基因 token；reconcile 依赖 `voucher._is_blank_value`。
验证：567 → 585 个测试全过；示例 haplotaxidae（347 条）整条流水线 20 个 CSV 与 main 逐字节相同。

审查漏掉的一点：内置词典存在的原因是 pyyaml 当时为可选依赖，删除它必须同时把 pyyaml 改为必装，否则未装 pyyaml 时分类器没有词典。

未采纳 / 暂缓（及原因）：
- 去掉 `__init__._CallableModule`：`g2t.extract(...)` 是 README 写明的公开用法且有测试；去掉会破坏用户代码，收益只是少一个技巧。保留。
- 统一步骤签名 `(inp, out, config)`、流水线改成列表、只用 `PipelineStepError`：会改所有公开函数的参数名，需要兼容层；每步的回退文件名、reconcile 参数检查各不相同，列表化省不了多少代码。等 classify/extract 拆分之后再评估。
- `curate` 不在 `run()` 里：有意如此，它需要用户的更正表，不是自动步骤。
- 拆分 `classify.py` / `extract.py`、测试文件按行为改名、`scripts/` 移走已被取代的脚本：都是下一步，本次没动，避免一次改动过大。

## 2026-11-09: 第三轮结构审查核对

审查认为 organize 的 mtgenome 默认只复制到 6 列。核对后不对：那 6 列只是一个暗号，等于它时 `_mtgenome_children` 改用全部线粒体列。真正的问题是 ① 用户显式传这 6 列也被扩成 15 列（已修，有测试）；② README/USAGE 照着那 6 列写，文档错（已改）。
已修：curate `DEFAULT_GENES` 缺 nd/atp/叶绿体列；`gene_length_ranges` 里重复的基因名；下载预检名单未说明是抽样；USAGE 安装句漏 pyyaml。
未改：版本写法（作者决定）；三份手册合并与 README 拆分（单独做）；extract/classify 拆分和参数名统一（下一步）。

## 2026-11-09: 第二轮结构审查核对

属实并已修：基因名单仍有多份手写副本（classify 默认集合与命令行默认串、organize `gene_order`/`known_mito`、curate `GENE_TOKENS`）→ 收进 `g2t/genes.py`；`known_mito` 有 yaml 中不存在的 `cytb`；curate 的 token 少 ND4L 和叶绿体基因；`ncbi_genes.py`/reconcile 注释指向不存在的 `tests/test_gene_lists.py`；USAGE 把 pyyaml 放在可选依赖下；README `--gene` 名单缺 4 个线粒体基因。
审查只说了 curate，实际 `docs/CLI_REFERENCE.md` 里 6 个命令的 usage 行都是 `make_cli_reference.py`（argparse 用 `sys.argv[0]` 作程序名），生成脚本已修。
版本写法：作者定为 v0.04（2026-11-09）；包版本保留 0.0.4（PEP 440 会把 0.04 规范成 0.4），`g2t.RELEASE` 由它推出，`--version`、CLI 参考、`g2t_run.json` 的 `release` 字段用 v0.04。未改（原因）：README 拆分（参数表移到 CLI_REFERENCE、reconcile 规则单独成篇）和 README/USAGE/USAGE.en 三份合并，是较大的文档重组，另做；`g2t-extract`/`g2t-classify` 命令行与 `extract()`/`classify()` 函数各走一条路径、`--skip_organize` 不检查矩阵是否存在、日志多处 `basicConfig`，按上一轮顺序放到拆分 classify/extract 时一起处理。
验证：589 个测试（Python 3.12 全过；3.9 除 3 个需 openpyxl 的 Excel 测试外全过）；ruff、mypy 无问题。

（benchmark/build_gold.py）

**问题描述**:
Polynoidae 金标准（Hiley, Mongiardino Koch & Rouse 2024, *Biology* 13:979, Table S1）有 11 个登录号前面带 BOM 字符（`\ufeffON244617`），
正则不匹配而被丢掉（3 个物种：Branchinotogluma nikkoensis、B. pettiboneae、B. sagamiensis）。

**解决方案**:
已修复：解析前去掉 BOM 和零宽字符。重建后 Polynoidae 金标准 292 → 303 条（只增不减），Hesionidae、Opheliidae 不变；
新增的 11 条 g2t 全部归对基因列。论文中 Polynoidae 的基因归类数字需要按新金标准更新。

---

## 2026-10-30: ete3 查询全部失败 `no such column: "1"`，科名大面积为空

**问题描述**:
多毛纲 76,761 条记录运行时，日志中有 10,497 个 TaxonID 报 `query error: no such column: "1" - should this be a string literal in single-quotes?`，
它们的 Class/Order/Family/Genus 为空。旧基准结果也受影响（dev3 Phyllodocida 矩阵中 18,092 行只有 9,672 行有 Family）。

**原因**:
ete3 3.1.3 的 `get_rank()` / `get_taxid_translator()` 在 SQL 中用双引号写 taxid（`"1"`），SQLite ≥ 3.41 默认不再把双引号当字符串，
本机所有环境的 SQLite 为 3.49–3.54。`get_lineage()` 本身不受影响。

**解决方案**:
已修复（`extract.py` `TaxonomyService._ete3_lineage`）：取得 lineage 后，用参数化查询直接读 ete3 数据库的 `species` 表（rank、名称），
不再调用这两个函数。回归测试：`tests/test_extract_fixes.py::TestEte3Backend`。

---

## 2026-05-12: 未匹配序列数量较多

**问题描述**:
处理后有较多未匹配序列（如 426 个）。

**原因**:
这些通常是：
1. 基因组组装数据 (whole genome shotgun)
2. TPA_asm 数据 (Third Party Annotation)
3. 非标准基因命名

**解决方案**:
这些序列不是标准的基因序列，正常情况下可以忽略。如需处理：
1. 检查 `unmatched_sequences.csv` 了解具体内容
2. 在 `gene_dict.yaml` 中添加新的同义词

---

## 性能优化记录

| 日期 | 优化项 | 效果 |
|------|--------|------|
| 2026-05-12 | organize.py: iterrows() → itertuples() | 50-100x 加速 |
| 2026-05-12 | classify.py: to_dict() → itertuples() | 14% 加速 |
| 2026-05-12 | extract.py: 移除双重文件读取 | 19% 加速 |

---

## 提交记录

| Commit | 日期 | 描述 |
|--------|------|------|
| c73bd81 | 2026-05-12 | 性能优化 + cob 同义词修复 |
| 6c6c186 | 2026-05-12 | Initial release v1.0.0 |

---

## 已知限制（v0.01，有意保留）：跨区段 rRNA 记录按整条归类

> **2026-10-23 已改**：含 ITS 与 18S/28S 的记录现在同时放进 18s/28s 列和 its1-its2 列（不切序列；同一登录号在两列，序列是整条记录）。以下为原记录。

**现象**：classify 按 DEFINITION 把整条记录归入一个基因类型。同时包含多个区段的 rRNA 记录被归入 `its1-its2`，其中的 18S 或 28S 序列不会出现在 18s/28s 列。

**实例（Priapulidae，175 条 rRNA 记录中 9 条）**：
- AY210840（*Priapulus caudatus*，4271 bp）、AH010828（*Halicryptus spinulosus*，4135 bp）：5.8S + ITS2 + 约 3.66 kb 28S，特征表有区段坐标。
- OP247717、OP247728、PQ326428 等 7 条：18S（部分）+ ITS1，1.4–1.8 kb，特征表只有一个笼统的 misc_RNA，无区段边界。

**决定**：暂按原逻辑。备选方案：区段层拆分——特征表有坐标的直接切；无坐标的用 ITSx/barrnap 识别边界；都不行标"未拆分"。需要时再实施。

**手动处理**：在 Records 或 assigned_genes_types_all.csv 中筛选 gene_type = its1-its2 且长度 > 1000 bp 的记录，核对 DEFINITION。


---

## 已知未修复（v0.02 代码审查遗留，2026-10-09）

审查报告：yzz 工作流 `docs/g2t_review_legacy.md`、`docs/g2t_review_new_code.md`。

1. **第 2 轮复查**（classify `recheck_match_row`）：`Topology=circular` 直接判 mtgenome，不看长度和细胞器；第 2 轮不使用 `--mtgenes_list/--ntgenes_list`；`--which_gene_types_extract` 只含第 1 轮结果（L-18）。
2. **`g2t` 的 `--extract_extra/--classify_extra/--voucher_extra/--organize_extra`**：解析后未传给 `run()`，目前无效；需要改单步参数时请分步运行各命令。
3. **格式损坏的记录**：Biopython 解析失败后，同一文件中其后的记录不再读取；`extraction_report.json` 标为部分完成并给出应有/实际记录数，但不恢复。
4. **矩阵元数据逐列取首个非空值**（organize `first_nonempty`）：地点、日期等可能来自同一标本的不同记录（L-09 只修了 Conflict 列）。
5. **mtgenome / 18-28s 的列复制**不检查记录是否注释了该基因（默认行为保留；可用 `--mtgenome_includes` 限定）。

## classify：超长记录通过全局长度过滤后报 "cannot reindex on an axis with duplicate labels"（2026-10-09 发现，未修）
- 复现：两条 61,000 bp 记录（一条 `organelle=mitochondrion`、definition "genome assembly, organelle: mitochondrion"，一条 "chromosome 3, partial"），`MatchConfig(global_length_range="1:1000000")` → `Classify failed: cannot reindex on an axis with duplicate labels`。默认 150:50000 时两条都被过滤，不触发。
- 影响：>50 kb 的线粒体基因组（环节动物最大约 47.5 kb，植物常 >100 kb）只能留在 filtered_records.csv，放宽 `--length_range2_all` 会使 classify 失败。

## blastcheck：LCA 在缺少某个等级时提前结束（2026-11-21 发现，已修）
- 现象：NCBI 环节动物谱系没有 order 等级，"Polychaeta sp." 没有 family；共识循环在第一个无票等级就 `break`，导致 genus / family 级冲突被漏掉（OQ417162）。
- 修复：缺少该等级的命中弃权，继续判下一等级；测试 `test_missing_order_rank`、`test_unclassified_hit_abstains`。
- 相关：低相似度（< 85%）的门 / 纲冲突（Polyophthalmus COI 对软体动物 78%）只能说明没有近缘参考，不当冲突报（`DISTANT`）。

## 尚未解决：BLAST 查不到的污染（2026-11-21）
- PX620130、HM746718 在参考库里只有 1 个 80% 命中或只有未分类命中，BLAST 层看不出来，只有基因树能发现。各层互补，所以判定需要多层合并。
- rRNA HMM 本体检查、目标等级自动推断：暂不做（没有真值），记录在 `PLAN_decontam.md`。


## read_hits 新格式（13 列）重复列名（2026-11-21，已修）
原因：`COLS` 已含 qseqid，`read_hits` 又在 names 前加了一次 → `ValueError: Duplicate names are not allowed`。T3 重测时发现；修复 + `test_read_hits_old_and_new_format`。


## verdict 判定逻辑修正（2026-11-21，Codex deep 评审后，已修）
评审：`~/.cache/second-opinion/20261121-133724.xtgx/review.md`。已逐条对照代码，采纳 1、2、3、5（其余未改，见下）。
1. **不同基因被合并**：`_by_acc` 丢掉 gene，COI 的 remote + 16S 的 inside_other_genus 合成 likely_contaminant。改为按 (accession, gene) 一行；无 gene 的证据适用于该登录号全部标记。
2. **科级一致就判 clean**：OQ729919（声明 P. fayedensis，16S 仅属级 92%、12S 仅科级 84%）曾是 clean。blastcheck 新增 `confirmed_rank` / `declared_rank` / `resolved`；只有确认到声明的最细等级（保守标记如 18S 不要求种）才是 `clean`，否则新类别 `coarse_agree`。
3. **「≥2 层独立」只数方法名**：树的标记本来就要过 k-mer 距离复核，k-mer + 树算一个证据族（intrinsic），BLAST 一族（reference）；两族都说「远」→ likely_contaminant，都说「近」→ likely_misidentified，一远一近 → suspect + `layers_disagree`。`combine(strict=False)` 保留旧规则。
5. **被丢弃的命中解锁种级冲突**：`best_pident` 取了所有命中的最大值；现只取 bitscore ≥ 0.95×最佳（投票命中）的最大值。
**未改（待用户决定）**：4 重复污染序列使树/k-mer 证据消失；6 异名造成假种级冲突；7 `ncbi_unverified` 被丢弃；8 树「resolved」假确认；9 登录号分箱 ≠ 独立提交；10–13 翻译侧翼、ND/ATP/COX2-3 未进翻译与 BLAST、未评估记录消失、重跑混入旧树。
**影响**（沙蚕科，缓存命中重算，`recombine_verdict_v2.py`，行单位改为 登录号×基因，故总数不可直接比）：clean 5602→4820、新增 coarse_agree 869、likely_contaminant 4→2、likely_misidentified 20→16、suspect 98→136；OQ729919 不再是 clean。

**第 6 条（异名造成假种级冲突）已修（2026-11-21）：** 声明种若是 NCBI 异名（synonym 表）或旧 taxid（merged 表），先换成接受名及其完整谱系再与 BLAST 共识比较；`blastcheck.csv` 新增列 `synonym`（如 `Nereis diversicolor = Hediste diversicolor`）；一个名字对应多个 taxid 时不解析（保持原样）。测试 `test_accepted_name_resolves_synonym_and_merged_taxid`。
**局限：** 只认 NCBI 的异名。沙蚕科的 58 条种级冲突（P. beaucoudrayi→cultrifera 等）在 NCBI 里是各自独立的接受种，本修复对它们**没有**改变；这类需要 WoRMS 等外部异名表（可加 `--synonyms` 用户表，待用户决定）。


## 2026-11-21: Codex 第 8、13 条（树证据）

- **#8 树“resolved”假确认：** `resolved_tips` 只看有无受支持邻居，不看是否与声明一致，混科或分类问题位置也算 `ok`，进而让 `specimen_check` 断言同一标本另一序列有误。修：邻居须全在本科且至少一个同属，否则 `not judged`。
- **#13 重跑混入旧树：** `_verdict` 读任何已存在的 `phylo_flags.csv`。修：树输出带序列指纹（`phylo_stamp.json`），不一致或无戳则警告并弃用；旧目录需重跑 `--tree`（或补戳）。
- **树标记两次运行不一致（同输入、同代码）：** 实测沙蚕科 18 条树标记中 6 条（支持度 0.90–0.91，贴着阈值）在重跑间出现/消失。两个原因：(1) `representatives()` 用 set，序列顺序随 PYTHONHASHSEED 变；(2) MAFFT `--auto` 多线程迭代精修本身不可复现（同输入同线程数两次比对也不同）。修：`representatives` 保持输入顺序；MAFFT 加 `--threadit 0`（不同线程数、不同 hash seed 下比对与树逐字节一致）。教训：贴阈值（≤0.91）的树标记即使可复现也只是边缘证据。
- 未改：树与 BLAST 来源类群是否一致的比较仍留白。


## 2026-11-21: Codex #4（树放置：没有显著性间隔）——实测后不改

**Codex 的担心：** 长枝、未解析的查询挨着受支持的同属支，只要外来近邻的 k-mer 距离略小就保留树标记，没有间隔；真实并系/旁系同源可满足此规则。
**实测（海蛹科注入基准，`tree.csv` 的 group_distance / own_genus_distance 离线重算）：** 要求 `group_d < m × own_d`，m=1.0/0.9/0.8/0.5：召回（跨科 5/3/3/3，批次 5/4/3/2，其余类别不变）只降不升；基线 297 条里树的唯一标记（OQ417162 *Polyophthalmus pictus* COI 落在 *Armandia*，距离 0.25% vs 本属 22%）是已知真错标，任何 m 都留着。**没有假阳性可被间隔去掉，只会损失真阳性**，所以不加间隔。
**未做：** 放置稳定性（换建树方法/重采样看同属归位是否一致，iqtree3 备选树当前失败）、同源重叠与 patristic 比。基准只有一个科的 COI，换科或标记再测（Nereididae、16S、合法并系对照）后再定。


## 2026-11-22: BLAST 只给“无近缘参考”时的判断（LCA + 数据集内比对）

- **现象：** 海蛹科 *Polyophthalmus* 的 COI（PP652280/82/83、PX640826–29 等）在外部库里最佳命中只有 76–81%（藤壶 *Verruca*、乌贼、螺 *Phymorhynchus*），LCA 落在门或 `mixed`。
- **第一版错误：** 只看 LCA 落在哪一级就标 CHECK，没看相似度，把“库里没有近缘参考”当成“BLAST 指出异源”。修：LCA 的门 / `mixed` 只在最佳命中 ≥85% 时标 CHECK（与 `DISTANT` 一致）。
- **证据（不是污染）：** 这些序列翻译无终止密码子（无脊椎线粒体密码表）；建树嵌在同属 *Polyophthalmus* 序列中，根到尖端距离约 1.0（全树中位 0.89）；同一支的 PZ235364 命中 *Polychaeta* sp. 79.6%。
- **改进：** 新增数据集内 BLAST（每个基因的序列自己建库、去掉自身命中），`ds_*` 列。Opheliidae 上这几条在数据集里都有 99–100% 的同属记录，`ds_family_conflict` 为 0。
- **仍未解决：** 一个类群所有记录都不在外部库、数据集里也只有它自己（单条序列的属）时，两层都无证据，只能靠建树和人工；PP652283 所在大支支持值只有 0.46。

## 组装软件无结构化来源（g2t-litmethods）
- **现象：** 想从 ENA / NCBI Assembly 记录读线粒体组装软件，读不到。
- **原因：** DToL/EBP 的 ENA 组装记录是核基因组（hap1/hap2），`assembly_software` 字段为空；线粒体基因组只作为序列提交，没有对应的软件字段。
- **Europe PMC `databaseLinks`：** 对 OP104125 的论文（PMID 36713295）返回空，不能用来建立论文↔登录号，继续用全文检索 + 报告/引用判断。
- **结论：** 平台可由 ENA read_run 仪器字段确定（`sra_*` 列）；组装软件只有 COMMENT（如 OATK）或原文 Methods 的正则（`lit_assemblers`，建议值）。约 1800 条未发表的 EBP 记录没有论文，组装软件保持“未写明”。

## 待核对：SRA 只查 ENA，可能漏掉 NCBI 独有的 run（g2t-sra / g2t-litmethods）
- **现状：** run 信息只来自 ENA portal API（`read_run`），没有查 NCBI SRA。EBP 6309 条中：记录自带 run 4216，经 BioSample 在 ENA 找到 948，ENA 里没有 run 1145。
- **选 ENA 的原因（推断，当时未留记录）：** ENA 与 NCBI 同属 INSDC，通常同步；ENA 一次请求可用 OR 批量查 50 个 run，能直接按 BioSample 查，返回 TSV；NCBI 需 esearch + efetch 解析 XML，无 key 时 3 次/秒。
- **未验证：** 那 1145 条里有多少在 NCBI SRA 有（ENA 未镜像）。
- **核对做法：** 从 `sra_runs.csv` 中 `note="no run found in ENA"` 的登录号固定种子抽 30 条，用 NCBI esearch（db=sra，BioSample 号）查，统计补回数。补回很少 → 只用 ENA，在文档注明；较多 → 加 NCBI 后备，只查 ENA 没找到的，沿用 litmethods.Cache。
- **状态：** 未做（2026-11-22 登记）。

## g2t-genome：同一 GCA 重复（已修，2026-11-23）
- **现象：** `genome_assemblies.csv` 有 637 行完全重复；`methods_final.csv` 有 394 条记录的 `genome_assembly` 同一格里重复同一个 GCA（如 OZ504400.2）。
- **原因：** `genomeasm._ena_batch` 对 ENA 返回的 GCA 不去重（同一 BioSample 的同一 GCA 会返回多行），旧缓存里也存了重复列表。
- **修复：** `_ena_batch` 追加前去重；`build` 读缓存时也用 `dict.fromkeys` 去重，旧缓存不用重跑。测试 `test_duplicate_gca_from_ena_is_collapsed`。
- **验证：** 用旧缓存重新生成：行数 11578 → 10940，重复 0。`stats_2026-11-22/` 里的现有 CSV 尚未用新代码重写（需重跑 g2t-genome 和 methodmerge，缓存命中约 1 秒）。

## DDBJ getentry：OpenSSL ≥ 3.5 的 Python 握手卡死（已修，2026-11-23）
- **现象：** `g2t-lookup --scan --source ddbj` 在 py310 / apw 等 conda 环境（OpenSSL 3.5 / 3.6）下卡在 `getentry.ddbj.nig.ac.jp` 的 TLS 握手（`handshake operation timed out`），curl 与 OpenSSL 1.1 的 Python 3.8 正常；pip 也在同环境报 `SSLEOFError`。
- **原因：** 新 OpenSSL 默认的 TLS 1.3 ClientHello 与该主机（或途中设备）不兼容；把 `maximum_version` 限为 TLS 1.2 后 0.2 s 完成。
- **修复：** `netsrc._urlopen` 对 `TLS12_HOSTS`（`ddbj.nig.ac.jp`）使用限定 TLS 1.2 的 SSLContext。
- **验证：** 18 条真实记录（13 条 ENA 已确认有 SRR、5 条没有）`--scan --source ddbj`，SRA 列与 ENA 18/18 一致，7 s；tests/test_netsrc.py 16 通过。
- **未做：** TLS 1.2 上限没有专门的单元测试；ENA / NCBI 在新 OpenSSL 下未复测。

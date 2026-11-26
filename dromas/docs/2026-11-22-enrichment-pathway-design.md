# 富集 / GSEA 与通路层（GSVA）

日期：2026-11-22
状态：待评审（设计稿）
范围：DROMAS 引擎新增两个能力层，plumber API / web / MCP 三个壳按 AGENTS
四步链路同步；基因集来源支持内置 MSigDB、用户上传 GMT、手工输入基因。

## 1. 目标

1. 任何产生「基因列表或基因排名」的分析结果，能一步接续到富集 / GSEA，
   不复制粘贴、不重新选参数。
2. 通路得分作为一种 feature type，直接复用现有 Pair / Cross / Batch /
   Batch Advanced 流程，不新增分析面板。
3. 基因集有三种来源，同一套登记与校验：内置 MSigDB（
   `Input/others/gene/msigdb/`）、用户上传 `.gmt`、手工输入基因。
4. 三方对齐：数字只在 R 包算一次，web 与 MCP 是壳。

## 2. 第一性原理

- **排名与基因列表是同一种东西的两种截断。** 显著基因 = 排名前段 + 阈值。
  所以 ORA 与 GSEA 共享一个入口，差异只在取哪些行。
- **通路得分就是连续特征。** GSVA 输出「集合 × 样本」，和 mRNA 矩阵同形。
  它应该走现有的表解析、样本匹配、Spearman 与池化，而不是另起一套统计。
- **基因集是数据，不是代码。** 内置集合只读；用户集合是用户数据，落文件、
  不进 git、不进包。
- **富集只在「被筛单元是基因」时成立。** 药物方向筛选（unit = drug）和
  通路筛选（unit = gene set）都不出现富集入口。

## 3. 现状（代码事实）

- `site.js` 的 batch 结果止步于火山图 + 一张结果表；`top_n` 25（单库）/
  100（Advanced）只是显示上限，排名本身是全量的。
- Advanced batch 已池化：`batchScreenAdvanced()` 走
  `dromas_meta_concon_many()`，一特征一行（pooled rho / p / q /
  n_datasets / n_total / I²），跳过组合进 `skipped`。
- 四个分析（pair / cross / batch / batch_advanced）都有 `min_samples`
  （默认 3），web 有输入框、MCP 工具有参数。
- web 结果表 `pagedDetails(rows, columns, label, pageSize = 10, filename,
  rowAction)`：自带 CSV 下载；`rowAction` 每行一个动作按钮，Advanced
  batch 的「Inspect →」（`openAdvancedHitInCross`）已经实现「带上下文
  跳到另一面板并自动开跑」。图侧同理：`showCrossPlots(…, options.figure)`
  支持 `dataRequest` / `file` 懒取数与 SVG/CSV 下载（`plot_data: false`
  默认不随响应携带）。
- 组学解析接缝：`dromas_resolve_omics_table()` → `dromas_matrix_table()` →
  `dromas_load_matrix()`；feature type 枚举在
  `.dromas_screenable_feature_types()` / `.dromas_available_feature_types()`
  （CMP 分支已合并，`196b262`）。
- 现有 GMT 由 `Input/scripts/make_msigdb_gmt.R` 从 `msigdbr` 生成
  （官方格式，逐集合核对过：KEGG legacy 186/186、GO BP 7538/7538）：
  `h.all.v2025.1` / `h.all.v2026.1`（各 50 集合，48K）、
  `c2.cp.kegg_legacy.v2026.1`（186，128K）、`c2.cp.reactome.v2026.1`
  （1,839，880K）、`c5.go.bp`（7,538，5.1M）、`c5.go.cc`（1,080）、
  `c5.go.mf`（1,872）。
- ref 实现：`runGO()` / `runKEGG()` 用 `clusterProfiler`；GSVA 用
  `GSVA::gsva()`，按 `DromaSet` 对象设计，需按 connection 模式重写。
- `DESCRIPTION` 现无 `clusterProfiler` / `GSVA` 依赖。

## 4. 基因集登记

### 4.1 目录与发现

| 来源 | 目录 | 写权限 |
|---|---|---|
| 内置 | `$DROMAS_MSIGDB_DIR`，默认 `<repo>/Input/others/gene/msigdb`，回落 `system.file("extdata/msigdb", package = "DROMAS")` | 只读 |
| 用户 | `$DROMAS_GENESETS_DIR`，默认 `<MSIGDB_DIR>/custom` | 可写 |

- 一个 `.gmt` = 一个 collection。id = 文件名去 `.gmt`（如
  `h.all.v2026.1.Hs`）。
- 用户集合 id 不得与内置重名，冲突在创建时拒绝。
- 默认集合：磁盘上最新的 Hallmark（当前 `h.all.v2026.1.Hs`）。
- 列表接口返回 `n_sets`、`n_genes`、`source`、`version`。

### 4.2 格式

**GMT（上传）**：UTF-8 文本，每行一个集合：

```
SET_NAME<TAB>description<TAB>GENE1<TAB>GENE2...
```

至少 3 个字段；空行忽略；集合名重复、字段不足、空基因列表都报错并给行号；
上限 20 MB。

**手工输入（UI 两种模式）**：

1. 单个集合：`Name` 输入框 + 基因文本框（换行 / 逗号 / 空格 / 分号分隔）。
2. 多个集合：直接粘贴 GMT 格式文本，走同一个解析器。

校验规则统一：集合名限 `[A-Za-z0-9_.:-]`；基因符号统一转大写；去重；
单集合空列表拒绝；错误信息带模式与行号。

### 4.3 增删与持久化

- `POST /api/genesets` 创建：原子写临时文件后 rename；返回解析摘要。
- `DELETE /api/genesets` 只允许删用户集合；内置集合删除返回 400。
- 用户集合目录不写库、不进 git；Docker 部署挂 volume。
- 写操作要求 `DROMAS_API_KEY`（与现有鉴权一致）。

## 5. 富集 / GSEA 引擎

### 5.1 入口条件

| 结果来源 | 富集入口 | 理由 |
|---|---|---|
| Batch screen，`direction = features` | 出现 | 排名单元是基因 |
| Batch Advanced，同上 | 出现 | 已池化，一基因一行 |
| Batch，`direction = drugs` | 不出现 | 排名单元是药物 |
| 任何 pathway 筛选 | 不出现 | 排名单元是基因集 |
| Pair / Cross / Clinical | 不出现 | 单点结果，无排名 |
| 外部基因列表 | 出现（粘贴） | ORA 卡内提供「粘贴基因列表」 |

### 5.2 统计口径

- **GSEA**：排名 = `sign(effect_size) × -log10(p_value)`，并列时按
  `-|effect_size|` 排序。单库 batch 的 `effect_size` 是 Spearman ρ；
  Advanced batch 是池化 rho（`dromas_meta_concon_many` 口径，与
  cross 的 meta 同源），排名直接用它。`direction = features` 下正 NES
  表示该集合富集于「表达高 → 耐药」一端。非有限值剔除，少于 10 个基因
  报错。
- **ORA**：genes = 本次筛选中通过阈值的基因（与结果表「显著」口径一致）；
  universe = 该次筛选实际检验且通过质控的全部基因（不是全基因组、不是
  用户手填）。粘贴入口没有筛选背景，universe 回退为集合内全部基因，并在
  meta 标注 `universe_source = "collection"`。

`POST /api/enrich` 的两种 source：

```json
{"source": {"kind": "screen", "direction": "features",
            "drug_project": "CCLE", "omics_project": "CCLE",
            "drug": "Paclitaxel", "metric": "auc",
            "feature_type": "mRNA", "p_threshold": 0.05,
            "effect_threshold": 0.2, "min_samples": 3},
 "collection": "h.all.v2026.1.Hs", "method": "both"}
```

```json
{"source": {"kind": "list",
            "ranking": [{"feature_id": "VIM", "effect_size": 0.41, "p_value": 1e-9}],
            "genes": ["VIM", "CDH2"], "universe": ["VIM", "CDH2", "FN1"]},
 "collection": "h.all.v2026.1.Hs", "method": "ora"}
```
- 实现：`clusterProfiler::GSEA()` / `clusterProfiler::enricher()`，输入
  `TERM2GENE` 来自登记的 GMT，不依赖 `org.Hs.eg.db` 与在线 KEGG。
- 默认参数：`minGSSize = 5`、`maxGSSize = 500`、`pAdjustMethod = "BH"`。

### 5.3 返回与图

- 分析函数返回 `{data, meta, plots}`：`data$gsea`（set、NES、p、FDR、
  size、leading_edge）、`data$ora`（set、gene ratio、p、FDR、overlap）。
- `meta` 记录排名口径、universe 大小、集合版本、集合文件 sha。
- 图由包内 ggplot 画：GSEA 用 NES lollipop，ORA 用 dotplot。不引入
  `enrichplot`。

### 5.4 数据来源与缓存

- `POST /api/enrich` 支持两种 source：
  - `screen`：传回筛选参数，服务端复用同一 engine 重算排名；进程内 LRU
    缓存最近 2 份排名（`feature_id / effect_size / p_value`）。避免 web
    依赖被 `top_n` 截断的表。缓存键含全部影响排名的参数：direction、
    drug/feature、drug_project(s)、omic_project(s)、feature_type、metric、
    `min_samples`、`max_features`、tumor_type。
  - `list`：直接给排名数组或基因数组 + universe，供粘贴入口与 MCP 使用。
- 富集本身毫秒级；缓存只解决重算，不改变统计口径。

## 6. 通路层（GSVA）

### 6.1 引擎

```r
dromas_gsva_scores(con, project, collection,
                   method = "gsva", kcdf = "Gaussian",
                   min_size = 5L, max_size = 500L)
```

- 输入：该 project 的 mRNA 矩阵（`dromas_load_matrix()` 读取，原尺度）。
  z-score 数据集（HKUPDO、LICOB）不参与：GSVA 的核密度依赖样本内的表达
  分布，z-score 已经把它抹掉；`dromas_projects_with_pathway()`、四个分析
  端点与 MCP 文档一致拒绝。
- 基因匹配：GMT 符号与矩阵 `feature_id` 统一大写后取交集；匹配后小于
  `min_size` 的集合丢弃，`meta` 记录 `n_sets_used` / `n_sets_dropped`。
- 输出：`sets × samples` 数值矩阵 + meta（集合 id、版本、sha、尺度、
  丢弃统计、计算耗时）。
- 缓存：进程内 LRU，key = db + project + collection id + sha + method +
  kcdf + min/max；容量 `DROMAS_GSVA_CACHE_SIZE`（默认 6）。只缓存矩阵，
  不落盘。
- 并行：`GSVA::gsva()` 默认串行；集合之间互不依赖，按集合并行，
  worker 数取 `min(8, 核数, 保留集合数)`，`DROMAS_GSVA_WORKERS` 可覆盖
  （`1` 强制串行）。实测（mac 10 核，CCLE × HALLMARK）：串行 120.6 s、
  4 worker 38.0 s、8 worker 22.3 s，8 worker 与串行分数最大差 0；8 以上
  未测。只读集合内基因不可行：分数最大差 0.35，核密度要用全基因背景。
- **NA 口径（`use = "na.rm"`）**：GSVA 默认 `everything`，集合里只要有一个
  缺失表达值，该集合在所有样本上的分数都是 NA——cmp_sanger 与 cmp_pdo 的
  KEGG 各有 10 个集合因此整行空。改为 `na.rm` 后按基因逐个剔除，通路保留
  分数：两张表 NA 分数从 4,400 / 2,550 降到 0，其余格子逐位不变；没有缺失
  的数据集（CCLE）两种口径完全相同。`dromas_gsva_scores()` 与预计算脚本
  `Input/scripts/make_pathway_sqlite.R` 使用同一个值，改一处必须改两处。
- **含缺失值时不并行**：`na.rm` 下按块 fork 会退化。实测 `cmp_pdo × GO MF`
  串行 32 s、4 worker 20 分钟未完成；`cmp_sanger × GO MF` 4 worker 351 s
  （串行约 56 s）。构建脚本对含缺失的数据集强制串行。
- **整行无值的基因不算已测**：它不计入集合大小，集合低于 `minSize` 就丢弃。
  `na.rm` 只剔除单个样本里的缺失值；一个基因在所有样本都无值时，集合仍会
  因为「匹配基因数够」而被保留，最终整行 NA。`GOMF_MRNA_CDS_BINDING`
  5 个基因里 2 个（MIR31、MIR485）在 cmp_broad 整行无值，就是这种情形。
  改为按有值的基因计数后该集合被丢弃，其余 1,821 行分数逐位不变。

### 6.2 接入现有分析

- 新参数：`feature_type = "pathway"` + `gene_set_collection = "<id>"`。
  Pair / Cross / Batch / Batch Advanced 全部支持。
- 接缝：`dromas_resolve_omics_table()` 与 `dromas_matrix_table()` 在
  pathway 时返回带 class 的虚拟表对象
  （`dromas_pathway_table`，字段 project / collection），
  `dromas_load_matrix()` 增加一个分支消费它。调用方不感知差异。
- `.dromas_available_feature_types()` 保持不变（只反映数据库物理表）；
  pathway 能力由 API 层在 `pair_sides` / `feature_catalog` / `features`
  里按「该 project 有 mRNA 表」追加。
- pathway 的 `n_matched` 与同 project 的 mRNA 相同（分数由同一批样本算出）。
- Pair 的 `zscore` 选项对通路分数同样适用（连续值，按样本 z-score）。
- pathway 与事件类型互斥：事件筛选不接受 pathway，反之亦然。

### 6.3 明确不做

- **Clinical pathway**：CTRDB 每个 cohort 独立矩阵，需另设 loader 与
  缺失处理；v1 不做，web 里 clinical 面板不出现通路选项。
- 多个 collection 求并集打分。
- GSVA 分数落盘缓存。
- 自动更新 MSigDB。

## 7. API

| 端点 | 方法 | 说明 |
|---|---|---|
| `/api/genesets` | GET | 列 collections；`?collection=` 列集合；`&set=` 返回成员基因 |
| `/api/genesets` | POST | 创建用户集合：`{mode: "gmt"\|"single"\|"multi", name?, genes?, gmt?, description?}` |
| `/api/genesets` | DELETE | `?collection=` 删用户集合 |
| `/api/enrich` | POST | `{source, collection, method: "gsea"\|"ora"\|"both"}`；source 形状见 5.4 |
| `/api/pair` `/api/cross` `/api/batch` `/api/batch_advanced` | POST | 新增 `feature_type="pathway"`、`gene_set_collection` |
| `/api/pair_sides` `/api/feature_catalog` `/api/features` | GET | 有 mRNA 的 project 追加 pathway 行与集合列表 |

- 写接口沿用 Bearer key；GET 只读接口沿用现有鉴权。
- 错误统一 `{status:"error", message}`，消息指出缺哪个参数 / 哪个集合 /
  哪一行。

## 8. Web UX

### 8.1 基因集选择器（一个组件，四处复用：Pair / Cross / Batch / Batch
Advanced 的 pathway 表单，以及富集块）

```
Gene set collection   [ HALLMARK · 50 sets          ▾ ]   [＋ Add…]
                      ┌───────────────────────────────────┐
                      │ Built-in                          │
                      │   HALLMARK      · 50 sets         │
                      │   REACTOME      · 1,839 sets      │
                      │   GO BP         · 7,538 sets      │
                      │   KEGG legacy   · 186 sets        │
                      │ Custom                            │
                      │   MY_SIGNATURE  [custom]      ✕   │
                      └───────────────────────────────────┘
```

- 当前集合的 `n_sets` 直接显示在下拉标签里，不用点开才知道规模。
- Custom 分组在前、内置在后；内置不提供删除。
- 新集合保存后自动选中并刷新下游集合列表，无需重新进入表单。

### 8.2 添加面板（内联展开，不用弹窗）

```
┌ Add gene sets ─────────────────────────────────────────────┐
│  ( Upload GMT )   ( Type genes )                           │
│                                                            │
│  Upload:   [ Choose file ]   *.gmt                         │
│            → 12 sets · 1,204 genes                         │
│                                                            │
│  Type:     Name   [ MY_SIGNATURE                ]          │
│            Genes  [ CD44 VIM CDH1 …             ]          │
│                   newline / comma / space separated        │
│            [ ] 多个集合（粘贴 GMT 格式）                   │
│                                                            │
│  [ Save ]   status: line 7: empty gene set "FOO"           │
└────────────────────────────────────────────────────────────┘
```

- 上传走 `FileReader` 读文本再 POST JSON：与粘贴共用同一条后端校验路径，
  不需要 multipart 解析。
- 保存前显示解析摘要（集合数、基因数）；保存后摘要留一行在状态区。
- 校验失败显示行号与原因，不关闭面板，不清空已输入内容。
- 删除需二次确认（inline confirm，不用浏览器 `confirm()`）。

### 8.3 富集接续块（只出现在 batch 结果）

```
┌ Results ───────────────────────────────────────────────────┐
│ Paclitaxel × mRNA expression · CCLE                        │
│ 312 of 1,024 features met both thresholds.                 │
│  ┌────────────────────┐  Volcano                            │
│  └────────────────────┘                                    │
│  ┌ ⤷ What do these hits tell us? ─────────────────────────┐│
│  │ Collection [HALLMARK · 50 sets ▾] [＋ Add…]            ││
│  │ ┌──────────────────────────┐ ┌────────────────────────┐ ││
│  │ │ GSEA  all ranked   [Run] │ │ ORA  312 hits      [Run]│ ││
│  │ └──────────────────────────┘ └────────────────────────┘ ││
│  │ ▸ Enrichment results                                    ││
│  └─────────────────────────────────────────────────────────┘│
│  ▸ Batch screen results                            1,024   │
└─────────────────────────────────────────────────────────────┘
```

- 块内没有任何需要重选的参数：数据集、药、metric、阈值、min_samples、
  universe 全部来自产生这张结果的筛选。
- ORA 卡带「粘贴基因列表」链接，供外部列表使用；粘贴后 universe 回退为
  集合内全部基因并在 meta 标注。
- 结果原地展开：NES lollipop / ORA dotplot + 表；图沿用
  `showCrossPlots(…, options.figure)` 的下载约定（SVG/CSV、懒取数）。
  表用 `pagedDetails(…, rowAction)`：每行「Inspect →」跳 pathway Pair，
  复用 Advanced batch 现成的 `openAdvancedHitInCross` 模式（带上下文
  填表单并自动开跑）；行展开显示 leading-edge / 成员基因。
  带药物上下文时该动作预选药物、数据集、集合与 set。
- 筛选方向为 drugs 或 feature_type 为 pathway 时，整块不渲染。

### 8.4 Pathway feature type

```
Feature type  [ Pathway score (Hallmark)   ▾ ]
                mRNA expression
                …
                Gene fusions
                ──────────────────────
                Pathway score (Hallmark)     ← 有 mRNA 才出现
Gene set      [ HALLMARK · 50 sets     ▾ ] [＋ Add…]
Feature       [ Search gene sets (EMT, apoptosis…) ]
```

- 选项只在「该 omics project 有 mRNA 表」时出现，沿用「列出来的都能算」。
  pathway 枚举加在 API 层，不进 `.dromas_screenable_feature_types()`
  （那是数据库物理表枚举）。
- 选择器出现在 `data-pair-mode-panel`（single / cross）与
  `data-batch-mode-panel`（single / advanced）四张表单的 omics 组里，
  与 `pair-ftype` / `cross-ftype` / `batch-ftype` / `batch-adv-ftype`
  联动：切到 pathway 时 Feature 字段变 Gene set 搜索。
- 首次用某 project 的 GSVA 时，状态区显示
  `Computing pathway scores for CCLE (first use of this dataset)…`；
  之后再选即时返回。
- 事件类型筛选（mutation/fusion）不出现 pathway 选项。

## 9. MCP

| 工具 | 说明 |
|---|---|
| `list_gene_sets(collection=None, query=None)` | 列 collections；给 collection 时列集合名与大小 |
| `gene_set_genes(collection, set)` | 成员基因 |
| `save_gene_set(name, genes, description=None)` | 手工输入的单集合；等价 web 的 Type genes |
| `enrich(collection, method, source…)` | 支持 screen 参数或直接 ranking / genes |

- 扩展 `drug_omic_pair` / `cross_dataset_pair` / `batch_screen` /
  `batch_screen_advanced`：新增 `feature_type="pathway"` 与
  `gene_set_collection`，docstring 列出合法值与「集合文件不存在时的报错」。
- **不提供删除工具。** 删除是破坏性操作，MCP 侧没有确认机制；删除只在
  web 做。写进对照文档。
- 文件上传在 MCP 没有对应物，`save_gene_set` 用文本覆盖同一能力。

## 10. 配置与部署

| 变量 | 默认 | 用途 |
|---|---|---|
| `DROMAS_MSIGDB_DIR` | `Input/others/gene/msigdb` → `system.file` | 内置集合目录 |
| `DROMAS_GENESETS_DIR` | `<MSIGDB_DIR>/custom` | 用户集合目录 |
| `DROMAS_GSVA_CACHE_SIZE` | `6` | GSVA 矩阵缓存条数 |
| `DROMAS_GSVA_WORKERS` | `min(8, 核数, 集合数)` | GSVA 并行 worker 数；`1` 串行 |

- Dockerfile：构建时把 `Input/others/gene/msigdb` 复制进镜像（或挂 volume），
  用户集合目录挂 volume。
- 内置集合用 `Input/scripts/make_msigdb_gmt.R` 从 `msigdbr` 再生成
  （官方格式，脚本自检逐集合一致），升级 MSigDB 版本走同一脚本。
- 许可：MSigDB 为 CC BY 4.0，需保留归属；`KEGG_LEGACY` / `KEGG_MEDICUS`
  子集有额外条款。`dromas/README.md` 与 `deploy/README.md` 各补一段。

## 11. 测试

| 层 | 内容 |
|---|---|
| 单元 | GMT 解析（空行、重复集合、字段不足、行号）；三种手输模式；集合名冲突；大小上限；LRU 命中 |
| 单元 | GSVA 形状与 meta（`skip_if_not_installed("GSVA")`）；匹配丢弃统计 |
| 单元 | GSEA 方向（构造集合在排名顶端 → 正 NES）；ORA universe；命中过少报错 |
| API | `/api/genesets` CRUD（临时目录）；`/api/enrich` 的 screen source 与 batch 结果同源同值（含 min_samples）；pathway pair 等于手工 GSVA + Spearman |
| MCP | smoke 覆盖四个新工具与 pathway 参数 |
| Web | 手工清单：上传、手输、删除、pathway 首次计算状态、接续块隐藏条件 |

## 12. 实施顺序

1. **提交一**：`R/genesets.R` + `R/enrich.R` + `/api/genesets*` +
   `/api/enrich` + web 富集块与基因集选择器（仅富集块内使用） +
   MCP 四个工具 + README 矩阵行。
2. **提交二**：`R/pathway.R`（GSVA + 虚拟表）+ resolver 分支 + 四个分析
   端点参数 + web pathway 选项 + MCP docstring + 测试。
3. **提交三**：部署 env、许可说明、文档收尾。

每步独立可回滚；每步按 AGENTS 走完 R 函数、端点、壳、README 矩阵。

## 13. 风险与取舍

| 风险 | 处理 |
|---|---|
| GSVA 首次计算慢（秒级到分钟级） | 进程内缓存 + 状态文案；不阻塞其他请求以外的事情 |
| GO BP 7,538 集合直接跑 GSVA 很慢 | 默认 Hallmark；GO BP 定位为富集与 GSEA 集合，不设为 GSVA 默认 |
| 排名口径有争议 | 固定 `sign(ρ) × -log10(p)`，写入 meta 与结果页脚注 |
| plumber 单进程串行 | 缓存天然一致；无需并发锁 |
| 基因别名与大小写 | 统一大写、不猜别名；匹配数低于阈值时提示 |
| 用户上传非法文件 | 解析前置校验 + 行号错误 + 不落盘 |

## 14. 验收标准

1. Batch 结果到 GSEA 结果 ≤ 2 次点击，过程中零文本输入。
2. Pathway pair 的 ρ 与「手工 `dromas_gsva_scores()` + Spearman」一致。
3. 上传 GMT 后 5 秒内出现在选择器并被任何分析使用。
4. 三个壳同一数字；MCP smoke 全绿。
5. README 能力矩阵新增行三列填齐。

## 13. 2026-11-24 补记：添加弹窗返工

8.2 的"内联展开"实际实现成了 `<dialog>`，并在使用中暴露四个问题，本次改壳层
（`index.html` / `site.js` / `site.css`），引擎与 API 不动：

- **三种输入各自成页签**：Paste genes / Upload GMT / Paste GMT。原先
  "More than one set" 复选框叠在 Type genes 里，切换后共用一条状态文案，
  隐藏的集合名还会被上传分支读取。现在每页有独立草稿、预览与错误位。
- **保存只作用于发起入口**：原先保存后四个分析表单全部切到新集合，而富集
  块的下拉框不刷新。现在 `data-collection-context` 标记入口，保存后仅该
  入口选中并触发 `change` 重校验；删除同理，其余入口保持原选择。
- **管理移出添加弹窗**：`Manage` 按钮放在集合下拉旁，有自定义集合时出现，
  弹窗内切换到管理视图。
- **布局**：文件输入改自定义按钮 + 文件名，集合名可编辑（文件名带空格时
  预填合法形式）；textarea 纳入站内表单样式；GMT 示例允许断行，390 px 下
  保存按钮不再被裁；保存期间按钮禁用防重复提交。

本地预览（`parseGmtPreview`）复刻 `dromas_parse_gmt()` 的规则与行号，
最终校验仍在服务端。

## 14. 2026-11-25 补记：ORA 方向筛选与图导出

详细设计见 `2026-11-25-enrichment-ora-direction-design.md`，本节只记与本文
原则的衔接。

- **方向是效应符号，不是差异表达。** `positive` = 特征值越高响应越高
  （AUC / log10 IC50 高 = 耐药端），`negative` = 敏感端。GSEA 不设方向，
  NES 符号即结果。
- **背景 universe 不缩。** 分方向只缩小命中集；每个方向各自 BH，
  `meta.ora.p_adjust_scope = "within_direction"`，图与表都注明。
- **命中口径统一。** screen 来源改为只传 ranking，由引擎用
  `getSignificantFeatures()` 推导命中（p 值默认，`use_q` 可选），不再有
  screen 用 p、list 用 q 的两套规则。
- **图与全站一致。** `plotEnrichGsea()` / `plotEnrichOra()` 改用
  `.dromas_theme()`。`/api/enrich` 支持 `format`（png/svg/pdf）与
  `plot_data`，web 用 `figures()` 出 PNG / SVG / PDF / CSV 按钮。
- **2026-11-26 图改版。** ORA 双方向不再 facet：单面板 x 轴用有符号
  gene ratio（down 负 / 左，up 正 / 右）；GSEA 点色按 NES 符号。两图统一
  Up 红 `#B23A48`、Down 蓝 `#2C6E9B`，透明度编码 `-log10 FDR`。
- **MCP** `enrich(ora_direction=)` 与 API 同值；粘贴 `genes` 无符号，
  只接受 `both`。

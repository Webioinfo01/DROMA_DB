# DROMAS 展示层补强 — 计划

> **状态（2026-11-21）**：Task 1–2 已完成；另完成「浏览数据 + 下载 + Drug Feature
> 分析 + Browse all 选择器」（`6284c9e`、`5cff6b2`、`bc3400f`、`5efcc39`）。
> 范围限定：**只做数据展示**（数据资产 → 统计 → 展示层）。
> ML 预测线（PharmaFormer 预训练/微调/kshot、旧仓 `v1/` 管线）本次不碰。

## 2026-11-21：浏览数据与 Drug Feature（已落地）

按「先浏览数据、再分析」的顺序补了展示层入口：

**Browse Data**（主导航，原 Datasets 标签改名）：下分 Datasets / Samples / Drugs
三栏。Samples 按数据集、癌种过滤并可搜 Sample ID 或 Cellosaurus ID；Drugs 按
数据集过滤并可搜药名、MOA、靶点。两栏都分页浏览，Download CSV 翻遍所有匹配
页导出完整结果。后端 `dromas_api_annotations()` 直查 `sample_anno` / `drug_anno`。

**Drug Feature**（Analysis 第一个 tab）：选一款药，列出哪些数据集测过、各多少
实测样本；按模型类型/癌种过滤后，逐样本展开响应值与注释，导出 CSV，或带
参数跳转 Pair analysis。后端 `dromas_api_drug_feature()` 复用 `dromas_load_drug()`
保证浏览值与统计值同源；不做跨库 z-score，存储尺度原样呈现。

**Browse all 选择器**（解决空输入只提示 "Type a feature name" 的问题）：
Drug Feature 与 Pair 表单的药/特征字段旁加 Browse all。弹窗可搜索、分页，
显示每药实测样本数或覆盖数据集数；点选回填并保留其他表单项，Esc/×/点遮罩
关闭。全局药物目录按覆盖数据集数降序（Paclitaxel 第一）。特征目录用新端点
`/api/feature_catalog`，宽表与稀疏事件表都可翻页。

**验收**：`devtools::test()` 全绿（新增 40+ 测试）；CDP 驱动实测 Drug Feature
14 项目出表、弹窗搜索/回填/Esc、Browse Data 点击→搜索→分页均通过，无 console
异常。所有值经 API 直连核对（CCLE Paclitaxel：503 样本 / 498 实测值）。

**仍未做**：尺度口径披露（Task 3，现在 Drug Feature 只原样显示尺度但不解释）、
剂量-反应曲线（Task 5）、药物/样本注释的深入统计画像（旧站 StatAnno 的计数/
重叠/MOA 图）。

**目标**：把「库里有��么数据」这件事讲清楚、能查、能对比。当前展示层只到
「有哪些数据集 + 能不能跑分析」，缺三块：**尺度口径披露**、**样本/明细浏览**、
**剂量-反应原始曲线**。同时修两个实测 bug。

---

## 实测发现的 bug（本次必修）

### Bug 1：变异/融合表是长表，但 API 按宽表处理 → 用户点一下就 400

`CCLE_mutation_gene` / `CCLE_mutation_site` / `CCLE_fusion` 的结构是
`(samples, features)` 两列长表，**没有 `feature_id` 列**。但：

- `dromas_api_projects()` 把 `mutation_gene` / `mutation_site` / `fusion`
  列为 CCLE 的可用 feature type（`Input/README.md` 的 `data_types` 里也写着）
- 网页 Batch screen 的 feature-type 下拉框直接用它 → 提交后：

```
POST /api/batch  {"project":"CCLE","drug":"Paclitaxel","feature_type":"mutation_gene"}
→ {"status":"error","message":"Feature column not found in CCLE_mutation_gene: feature_id"}
```

- `GET /api/features?project=CCLE&type=mutation_gene&q=TP53`
  → `{"status":"error","message":"no such column: feature_id"}`

即：**下拉框里给用户看的选项，点下去必崩**。mRNA/cnv/meth/protein 走宽表
路径，正常。

> 顺带确认：`dromas_api_pair_sides()` 里 `mutation_*` 的 `n_matched = 0`
> 是**正确**的（长表没有样本列，无法与药敏表对齐），不是 bug。

### Bug 2：已安装的 R 包过期 → 网页 Pair 分析整个面板失效

`plumber.R` 用 `library(DROMAS)` 加载**已安装**的包。mac 上已安装版本是
2026-11-18 23:01 装的，缺 `dromas_api_pair_sides` / `dromas_api_pair_selection`
（这两个是 07:42 的 commit `4b1e596` 才加的）：

```
GET /api/pair_sides
→ {"status":"error","message":"could not find function \"dromas_api_pair_sides\""}
```

网页 `loadPairFields()` 抛错 → 走 catch → 下拉框显示 "Datasets unavailable"，
Pair analysis 面板**整个不可用**（截图确认）。

> 注意：Chrome 的 `--dump-dom` 会命中磁盘缓存，看起来"正常"，但
> `curl` 和真实浏览器直接访问该 JSON 端点都返回 error。
> **以 curl / API 直连为准**。

Docker 部署走 `R CMD INSTALL`（`deploy/Dockerfile.api:26`）所以容器里是对的；
问题只在「本地已安装包 ≠ 源码树」的场景。

---

## 展示层缺的三块

### 缺口 A：尺度口径完全没披露（最要紧）

库内各数据集的表达谱**尺度不同**，`Input/README.md` §2 明确记着：

| 数据集 | 尺度 | 可逆 |
|---|---|---|
| GDSC / CCLE / UMPDO1-3 / Xeva / GSE280749 | log2(TPM+1) | 是 |
| **LICOB / HKUPDO** | **z-score** | **否** |
| **Tavor / NCI60** | **log2 微阵列** | 否 |
| CNV（CCLE/GDSC/gCSI/LICOB/UMPDO2） | log2 ratio | 是 |
| **Xeva_cnv** | **绝对拷贝数**（≠ log2 ratio） | 是（可转） |
| `*_meth` | 0–1 甲基化比例 | 是 |
| `*_protein*_zscore` | z-score | 否 |

实测值域佐证：`CCLE_mRNA` 0–14.2 / 中位 3.34；`LICOB_mRNA_zscore` −1.25–3.17
/ 中位 0.053；`HKUPDO_mRNA_zscore` −9.97–9.96 / 中位 0；`Tavor_mRNA` 0–17.7
/ 中位 8.37；`CCLE_cnv` −7.58–5.49；`CCLE_meth` 0–1。

**现状**：网页 Datasets 页只写一句 "Lower dose-response AUC and log10(IC50)
values indicate greater drug sensitivity"，对表达谱尺度一字未提。用户
把 LICOB 和 CCLE 的 mRNA 放一起比较，没有任何提示。

### 缺口 B：没有样本级 / 明细浏览

`sample_anno` 有 12,639 行 × 18 列（`SampleID` / `HarmonizedIdentifier` /
`TumorType` / `MolecularSubtype` / `Gender` / `Age` / `TNMstage` /
`Primary_Metastasis` / `Response` / `CliUsedDrug` / `DataType` …），是全库
最富的元数据表。展示层只用它做了个癌种下拉框和计数。

跨数据集共享情况（harmonized id 去重）：13 个库共享 1 个模型、12 个共享 4 个、
9 个共享 9 个；**CCLE × GDSC2 共享 801 个**。

### 缺口 C：剂量-反应原始曲线没露出来

6 个项目有原始 dose/viability 长表：

| 项目 | dose 行数 | viability 行数 |
|---|---|---|
| CCLE | 11,670 | 11,670 |
| CTRP2 | 395,263 | 395,263 |
| GDSC1 | 377,305 | 377,305 |
| GDSC2 | 215,780 | 215,780 |
| Prism | 723,738 | 723,738 |
| gCSI | 16,688 | 16,688 |

每个 drug × cell 有 8 个剂量点（`doses1..8`）+ 对应活力值。药名在 dose 表与
`<project>_drug_auc` 表中**完全一致**（6 个项目 overlap 均为 100%）。

已核实的坑：CCLE 有 23 对 `(cells, drugs)` 重复行（重复出现在 dose 和
viability 两边）→ 展示时必须去重或标注。

这是"展示"而非"建模"：画一条曲线给用户看，不做拟合、不做预测。

---

## 关键设计决策

| 决策 | 选择 | 理由 |
|---|---|---|
| 尺度信息放哪 | **R 包内一张显式表** `dromas_scale_info()`，不建库表 | 库是共享事实，改它要三边同步；尺度是展示元数据，跟着包走更省事 |
| 尺度怎么表达 | 每个 (project, feature_type) → `scale` / `unit` / `reversible` / `note` | 尺度是 per-table 属性，per-project 粒度不够（CNV 就有两种） |
| z-score 表怎么处理 | 明确标 `reversible = FALSE`，网页在跨数据集分析时提示 | 不可逆是硬约束，必须说 |
| 样本浏览放哪 | 新端点 `GET /api/samples`，网页加 "Samples" 页签 | `sample_anno` 已有全部字段，不需要新造数据 |
| 曲线放哪 | 新端点 `POST /api/curve`，网页 Pair 页签下加 | 复用现有 pair 表单的 drug/dataset 选择，不另起炉灶 |
| 长表（mutation/fusion） | **从可分析 feature type 中剔除**，并在 UI 标注"仅浏览" | 本轮不实现稀疏长表的矩阵化；先让用户点不崩 |
| 图表实现 | R ggplot 渲染 → base64 PNG，与现有三个端点一致 | 单一实现，网页/MCP 数字不可能分叉 |

---

## Task 1：修 Bug 1 —— 长表不再让用户崩 ✅ 已完成

**Files:**
- Modify: `dromas/Rpackage/DROMAS/R/load.R`（表型判定 + 可筛查类型解析）
- Modify: `dromas/Rpackage/DROMAS/R/api.R`（`dromas_api_projects` 拆
  `feature_types` / `sparse_feature_types`）
- Modify: `dromas/Rpackage/DROMAS/inst/web/site.js`（Datasets 页新增
  "Screenable omics" / "Sparse omics" 两列）
- Test: `dromas/Rpackage/DROMAS/tests/testthat/test-sparse.R`（新建）、
  `test-load.R`

**实现要点（与计划不同，以实��为准）：**

库内表型判别**不能只看 `feature_id` 在不在**——`UMPDO1_mutation_gene` 的特征
列就叫 `feature_id`，但它仍是稀疏表。判别依据是 **`samples` 列**：

| 布局 | 判据 | 含义 |
|---|---|---|
| `wide` | 有 `feature_id`，无 `samples` | 特征 × 样本矩阵，可作矩阵载入 |
| `sparse` | 有 `samples` | 一行一个事件（突变/融合），不可作矩阵 |
| `other` | 两者皆无 | 注释表、原始剂量表等 |

新增 `.dromas_table_layout()`、`.dromas_feature_type_tables()`、
`.dromas_screenable_feature_types()`、`.dromas_long_table_feature_types()`、
`.dromas_sparse_feature_message()`。

`dromas_matrix_table()` 命中稀疏表 → 结构化错误 + 列出可筛查类型；
`dromas_resolve_omics_table()` 的跨项目回退只考虑宽表（否则会回退到别的
项目的稀疏表）。

**验收**：`devtools::test()` 全绿（0 fail）；`POST /api/batch` 选
`mutation_gene` 返回可读错误而非 SQL 报错；网页 Datasets 页两列分离，
稀疏项标注 `(sparse)`。

---

## Task 2：修 Bug 2 —— 包版本漂移不再静默 ✅ 已完成

**Files:**
- Create: `dromas/Rpackage/DROMAS/inst/api/package-check.R`
- Modify: `dromas/Rpackage/DROMAS/inst/api/plumber.R`
- Modify: `dromas/Rpackage/DROMAS/README.md`（quick start 补安装步骤）
- Test: `dromas/Rpackage/DROMAS/tests/testthat/test-package-check.R`（新建）

**实现要点：**

`package-check.R` 是无副作用的纯比较逻辑，因此可以脱离数据库单测：

- `.dromas_namespace_exports()` 解析 NAMESPACE 的 `export(...)`
- `.dromas_drift_message()` 比对导出集，返回缺失函数名 + `R CMD INSTALL` 命令
- `.dromas_package_root()` 从脚本路径向上找含 `NAMESPACE` 的目录
  （源码树 `<root>/inst/api/plumber.R` 与安装后 `<lib>/DROMAS/api/plumber.R`
  两种布局都成立）
- `.dromas_check_api_runtime()` 两者同源时跳过检查（Docker 走
  `R CMD INSTALL`，源码与安装物一致）

**验收**：源码 NAMESPACE 多一个导出时，启动即报错并给出安装命令；正常情况
静默通过；`devtools::test()` 全绿。

---

## 追加：分析表单三栏化 + Model type 筛选 ✅ 已完成（2026-11-21）

用户看图反馈「排版有点乱」，要求分成 drug / omics / 过滤三栏，并再加一个
model type 筛选。

**Files:**
- Modify: `dromas/Rpackage/DROMAS/inst/web/index.html`（三个表单改成分组
  结构；新增 `pair-model`）
- Modify: `dromas/Rpackage/DROMAS/inst/web/site.css`（`.form-groups` /
  `.form-group` / `.group-title`）
- Modify: `dromas/Rpackage/DROMAS/inst/web/site.js`（model type 分面）
- Modify: `dromas/README.md`（表单结构说明）

**设计决策：** model type 取**数据集级**语义（`projects.dataset_type`），
作为**分面**收窄两侧数据集下拉框；不取样本级语义。理由：实测每个有药敏的
数据集内部 model type 恒定（唯一混合的 GSE280749 里 Tumor 样本没有药敏
数据），样本级过滤器在当前库里永远筛不掉任何东西，等于死控件。分组用
`div role="group"` + `h3`（不用 `fieldset/legend`，避免 Chrome 里 legend
参与 flex 布局的渲染差异）。

**验收**：三个表单在 1600px 下各占三栏；model type 选 PDO 时药敏下拉框只剩
6 个 PDO 数据集、选 PDX 只剩 Xeva；`devtools::test()` 全绿；golden anchors
不变（pair rho 0.1063 / n 467，batch 18,879 / 8,149，clinical ROC 0.6693）。

---

## 追加：补全建议下拉与 Batch 特征类型 ✅ 已完成（2026-11-21）

用户反馈 Advanced 的药品下拉「不全」，随后发现 Batch 也有同类问题、Single
comparison 正常。实测有两个独立原因：

1. **共享建议框没有空状态。** 空输入直接列目录里字母序前 24 项，NCI60 的
   前 24 个药名全是 `((1H-Indol-...` 这类 IUPAC 名；结果又被 14rem 高度
   截住，看起来像只加载了一小部分。
2. **Batch 的特征类型只列本项目自己的表。** Batch 引擎其实通过
   `dromas_resolve_omics_table()` 借用其他项目的矩阵：NCI60 可以筛 CCLE 的
   cnv/meth/protein，GDSC1 可以筛 GDSC 的矩阵。UI 却只给
   `projects.feature_types`，于是 NCI60/GDSC1/gCSI 都只剩 1 个类型；反过来
   PDTXBreast 没有任何可筛矩阵，UI 仍给它一个必定失败的 mRNA 选项。Single
   comparison 的类型来自 `compatible_pairs`，所以没有这个问题。

**Files:**
- Modify: `dromas/Rpackage/DROMAS/inst/web/suggestions.js`（空输入提示；
  结果触顶时说明「前 N 条」；点击已填字段按当前文本搜索；弹层高度 20rem）
- Modify: `dromas/Rpackage/DROMAS/inst/web/site.js`（`suggestionLimit` 50；
  `batchFeatureTypes()` 改从 `compatible_pairs` 取；无类型时禁用；
  结果披露借用矩阵的 `omics_project`）
- Modify: `dromas/Rpackage/DROMAS/inst/web/index.html`、`site.css`（版本号、
  tumor type ≥3 样本说明）
- Modify: `dromas/Rpackage/DROMAS/R/batch.R`、`R/api.R`（返回
  `omics_project`）
- Modify: `dromas/Rpackage/DROMAS/tests/testthat/test-batch.R`、`test-api.R`
- Modify: `scratch/pair-web-smoke.cjs`（空状态、触顶提示、Batch 类型与借用
  矩阵端到端验证）

**验收**：NCI60/GDSC1/gCSI 的 Batch 类型均为
`cnv, mRNA, meth, proteinms, proteinrppa`，默认仍是 mRNA；PDTXBreast 不再
出现在 Batch 数据集里；NCI60 + cnv 跑完后结果显示
`Feature matrix from CCLE (Copy number)`；Advanced 空输入只显示目录规模提示，
输入 `a` 时显示「前 50 条」提示。

---

## 追加：Batch 双向扫描 + Advanced 多数据集 ✅ 已完成（2026-11-21）

用户要求 Batch 不只「一个药 × 全部特征」，而是能选药或选组学跟另一侧全量比；
并且像 Single comparison 一样分「挑两个数据集」和「多个数据集」两档。

**Files:**
- Add: `dromas/Rpackage/DROMAS/R/batch-screen.R`（`batchScreen()`、
  `batchScreenAdvanced()`）
- Modify: `dromas/Rpackage/DROMAS/R/api.R`（`dromas_api_batch()` 支持
  `direction`；新增 `dromas_api_batch_advanced()`）
- Modify: `dromas/Rpackage/DROMAS/R/db.R`（`dromas_sample_aliases()` 按连接
  缓存，批量扫描时省掉重复的 0.3 s 查询）
- Modify: `dromas/Rpackage/DROMAS/inst/api/plumber.R`（新增
  `POST /api/batch_advanced`）
- Modify: `dromas/Rpackage/DROMAS/inst/web/index.html`、`site.js`、`site.css`
  （Batch 分 Single dataset / Advanced 两档；方向开关；两个数据集选择器）
- Modify: `dromas/mcp/server.py`（`batch_screen` 支持 `direction`；
  新增 `batch_screen_advanced`）
- Add: `dromas/Rpackage/DROMAS/tests/testthat/test-batch-dir.R`

**设计决策：**

- **方向切换而不是两个表单。** 「固定药物扫特征」和「固定特征扫药物」共用同一
  套统计（Spearman + BH），差别只在固定哪一侧，所以做成一个下拉开关，而不是
  两个入口。
- **Single dataset 也让用户显式选两个数据集。** 原来 Batch 只选药敏数据集，
  组学矩阵由 `dromas_resolve_omics_table()` 暗中借用。现在组学数据集也是下拉
  框，默认给出匹配样本最多的那个（NCI60 → CCLE），行为跟旧版一致但可见。
- **Advanced 复用 cross 的 chip 交互**，跳过项单独列一张可分页表。
- **别名表按连接缓存。** `dromas_sample_aliases()` 每次调用约 0.3 s，128 个
  数据集组合就要 40 s；缓存后整轮 1.6 s。`sample_anno` 在连接生命周期内不变，
  所以按连接缓存是安全的。
- **`max_features` 下推到 SQL。** 原来先载入整张 1.8 万行的矩阵再截断，
  现在先取前 N 个 feature_id 再载。

**验收**：`GDSC2` × `GDSC` 固定 TP53 扫药物，得到 759 个药物的排序结果；固定
Paclitaxel 扫特征得到 750 个基因的排序结果；Advanced 一次跑 33 个数据集组合
（约 1.6 s），95 个组合因样本不足进跳过表。R 全量测试通过，浏览器 10 项验证
通过，MCP smoke 10 个工具通过。

---

## Task 3：尺度口径披露

**Files:**
- Create: `dromas/Rpackage/DROMAS/R/scale.R`（`dromas_scale_info()`）
- Modify: `dromas/Rpackage/DROMAS/R/api.R`（`dromas_api_projects` 每项目带
  `scales`；新增 `dromas_api_scales()`）
- Modify: `dromas/Rpackage/DROMAS/inst/api/plumber.R`（`GET /api/scales`）
- Modify: `dromas/Rpackage/DROMAS/inst/web/index.html`、`site.js`、`site.css`
  （Datasets 页加 "Expression scale" 列 + 不可逆标记）
- Modify: `dromas/mcp/server.py`（`list_scales` tool）
- Test: `test-scale.R`（新建）

**Step 1（失败测试）:**
```r
test_that("尺度元数据覆盖每个项目", {
  con <- dromas_connect(dromas_test_db())
  s <- dromas_scale_info(con)
  expect_true(s$CCLE$mRNA$scale == "log2(TPM+1)")
  expect_false(s$LICOB$mRNA$reversible)
  expect_true(s$Xeva$cnv$scale == "absolute copy number")
})
```

**Step 3:** 实现 `dromas_scale_info()`：按 (project, feature_type) 给出
`scale` / `unit` / `reversible` / `note`；数据来自一张包内静态表 +
`Input/README.md` §2 的事实。
**Step 4:** PASS。

---

## Task 4：样本浏览

**Files:**
- Modify: `dromas/Rpackage/DROMAS/R/api.R`（`dromas_api_samples()`）
- Modify: `dromas/Rpackage/DROMAS/inst/api/plumber.R`（`GET /api/samples`）
- Modify: `dromas/Rpackage/DROMAS/inst/web/*`（新 "Samples" 页签：癌种/亚型/
  响应筛选 + 表格）
- Modify: `dromas/mcp/server.py`（`list_samples` tool）
- Test: `test-api.R`

**Step 3:** `dromas_api_samples(con, project, tumor_type, subtype, limit)` 直接
查 `sample_anno`，返回 `SampleID` / `HarmonizedIdentifier` / `TumorType` /
`MolecularSubtype` / `Gender` / `Age` / `TNMstage` / `Response`。
**Step 4:** PASS。

---

## Task 5：剂量-反应曲线

**Files:**
- Create: `dromas/Rpackage/DROMAS/R/curve.R`（`dromas_api_curve()`）
- Modify: `dromas/Rpackage/DROMAS/R/plot.R`（`plotDoseResponse()`）
- Modify: `dromas/Rpackage/DROMAS/inst/api/plumber.R`（`POST /api/curve`）
- Modify: `dromas/Rpackage/DROMAS/inst/web/*`（Pair 页签下加曲线）
- Modify: `dromas/mcp/server.py`（`dose_response_curve` tool）
- Test: `test-curve.R`（新建）

**Step 3:** 读 `<project>_drug_dose` + `<project>_drug_viability`，按
`(cells, drugs)` join，**去重**（CCLE 23 对重复），画 dose–viability 散点 +
连线，标出该 drug 在该 dataset 的 AUC 值。仅 6 个有原始曲线的项目可用，
其余给明确错误。
**Step 4:** PASS + 抽查 CCLE/Paclitaxel 的曲线与 AUC 方向一致（高 AUC = 活力
高 = 耐药）。

---

## 验收清单

1. `devtools::test()` 全绿（FAIL 0）。
2. Batch screen 选任何下拉框里的 feature type 都不再 500/400。
3. `R CMD INSTALL` 后起 API，`/api/pair_sides` 与 `/api/pair_selection` 正常；
   未 install 的旧包起 API 时给出明确的 "out of date" 提示。
4. 网页 Datasets 页能看到每个数据集表达谱的尺度，z-score / 微阵列 / 绝对
   拷贝数被显式标出。
5. 网页能按癌种/亚型浏览样本明细（含 harmonized id）。
6. 有原始曲线的 6 个项目能画出 dose–response 曲线，重复行已去重。
7. MCP 与网页数值一致（同一份 R 实现）。

## 追加：离散事件特征（突变/融合）的 Pair 比较 ✅ 已完成（2026-11-21）

用户明确要把 `mutation_gene` / `mutation_site` / `fusion` 做成 Pair 比较，
参考 `ref/DROMA_R/R/FuncPairDrugOmicPair.R` 的图表风格：有事件的样本 vs
无记录的样本，两组药敏做 Wilcoxon + Cliff's delta，画箱线图。

**数据现实**：事件表只存阳性事件行，没有「测过但零事件」的样本。所以不能把
表外样本当野生型。沿用旧版 `pairDiscreteFeatures()` 的三态口径：

- **Recorded**：表里对该特征有记录 → 组 1
- **Not recorded**：表里出现过，但是别的事件 → 组 0
- **Not profiled（排除）**：整张表都没这个样本 → 既不计入，也不填 0

**关键决策**：
1. 分组用**直接样本名**做成员判断，不走 harmonized 别名。实测用别名会把
   `769P`（CVCL_1050）换成另一条细胞系的名字，改变分组人群；直接名匹配与
   参考实现逐字一致（BRAF/Dabrafenib = 63/642/48，BCR–ABL1/Nilotinib =
   5/383/28）。
2. 事件表跨项目解析（GDSC1/GDSC2 用 `GDSC_*` 事件表）：优先同前缀家族
   （`stem("GDSC2")=="GDSC"`），外来家族需覆盖 ≥50% 药敏样本才采用，
   避免用更大的 CCLE 表悄悄替换样本集。
3. `dromas_resolve_omics_table()` 现在也解析稀疏表并返回 `layout="sparse"`，
   矩阵调用方通过 `.dromas_reject_sparse_omics()` 显式拒绝；批筛仍不支持
   事件类型（需要连续矩阵）。
4. 事件样本集合按连接缓存，否则 `pair_sides` 对每个药敏项目全表扫事件表，
   首次请求 41 秒；缓存后 2.5 秒。

**Files:**
- Create: `R/events.R`（`dromas_event_samples` / `dromas_event_table` /
  `analyzeDrugEventPair`）
- Modify: `R/api.R`（`dromas_api_features` 搜事件特征；`pair_sides` 列出事件
  配对；`pair_selection` 三态计数；`POST /api/pair` 分派到事件分支）
- Modify: `R/plot.R`（`plotEventComparison` / `plotMultipleEventComparisons`；
  `createForestPlot` 支持 Cliff's delta 的 SE）
- Modify: `R/load.R`（resolver 返回稀疏表 + 拒绝函数）
- Modify: `inst/web/*`（hint 随类型切换；结果图表头改 Cliff's delta，
  增加 Recorded / Not recorded / Not profiled 三列）
- Modify: `dromas/README.md`、`dromas/mcp/server.py` 文档
- Test: `test-events.R`（新建）、`test-sparse.R`（更新契约）

**验收**：全量 `devtools::test()` 全绿；golden anchors（63/642/48 与
5/383/28）；BRAF p=2.03e-29、delta=-0.85；`/api/pair_sides` 返回 57 个事件
配对且 2.5 秒；Chrome 验证 GDSC2×BRAF 与 CCLE×融合的前端分组图、表头与
排除说明。

---

## 明确不做（本次）

GSVA / 通路富集、优先级漏斗、模型训练、鉴权、任务队列、ECharts 交互图。
（稀疏长表已在上面的追加章节完成 Pair 比较，不再属于未做项。）

---

## 追加：CMP 拆为三个普通项目（2026-11-22）✅ 已完成

用户决定（此前排查结论：CMP 被三处显式排除 + 一处静默替换成 CCLE 表，
omics 下拉全缺 CMP）：

1. **样本配对看实测匹配，不是僵硬剔除**——Broad/Sanger 两批细胞系各与
   11 个 AUC 项目、6 个 IC50 项目有 ≥3 匹配（CCLE 433/52、GDSC1 557/396、
   GDSC2 479/304、Prism 432/42 …）。
2. **CMP 拆成三个并列项目**：`cmp_broad` / `cmp_sanger` / `cmp_pdo`
   （Broad/Sanger 是 RNA-seq 测序来源，不是 CCLE/GDSC 的别名）。
3. **PDO 药敏**：Herranz-Ors et al. 2026（Nature 类器官生物库）补充表 9
   有 21 个结直肠类器官 × 8 药 IC50（µM），21/21 模型可映射到
   `cmp_pdo_mRNA` 列；入库为 `cmp_pdo_drug_ic50_log10`。

落地：

- `Input/scripts/split_cmp_projects.py`（一次性迁移，VACUUM INTO 备份 +
  单事务 + 校验）：`cmp_mrna_*` 三表改名 `cmp_{broad,sanger,pdo}_mRNA`，
  `projects`/`sample_anno` 由单一 CMP 行拆为三行，`cmp_subsets` 删除，
  药敏表按策展 CSV（`Input/others/CMP_PDO_panel/cmp_pdo_ic50_um.csv`）写入。
- R 包删除全部 CMP 特殊分支（`load.R` / `api.R` / `cross.R` / `db.R` /
  `plumber.R` / `site.js`）：`dromas_matrix_table()` 去掉 `subset` 参数，
  `dromas_api_pair_sides()` 不再排除 CMP，`dromas_projects_with_feature_type()`
  同理，`/api/features` 去掉 `subset`。`dromas_cmp_subsets()` 保留但标记
  deprecated（从现存表推导）。
- 测试改写（`test-api.R` / `test-load.R` / `test-pair-options.R`）：
  三个项目走通用断言；计数锚点更新（n_datasets 23→25、IC50 项目 9→10）。

**验收**：`devtools::test()` 111 文件 0 失败（15 个既有编码警告不变）；
API 实测——`/api/projects` 返回 cmp_broad/cmp_sanger/cmp_pdo，
`pair_sides` 的 omic 侧含三个 cmp 项目、cmp_pdo 进 drug 侧（21 匹配），
`POST /api/pair`（cmp_pdo EGFR×Afatinib）与 `POST /api/cross`
（GDSC2×cmp_sanger，n=284）跑通；旧名 `CMP` 报可读错误。

**遗留**：Table 1 的 CMP 行文案与 GDSC/PDTXBreast 来源列修正
（`article/scripts/sync_table1.py` 的 5 格改动仍在工作区未提交，等拍板）；
快照 `droma_v1.0.0.sqlite` 仍是拆分前布局（其锚点测试不涉 CMP，不受影响），
下次升版本号时随库一起更新。

---

## 追加：Batch screen 的 CMP 可见性修正（2026-11-22）

排查结论：**CMP 数据一直在 batch screen 里**（`batch-project` 有 cmp_pdo、
`batch-omic-project` 有 cmp_broad/cmp_sanger；`/api/pair_sides` 的
compatible_pairs 含 cmp_pdo × cmp_pdo 21 匹配；`POST /api/batch` 与
`/api/batch_advanced` 实跑通过）。看起来"没有"有三个原因，其中两个是显示缺陷：

1. **Single dataset 模式的项目下拉用原始名**（`cmp_pdo`），而 Pair 分析页、
   Datasets 页、Advanced 模式的 chips 都用友好名（`CMP (PDO)`）。且 cmp_pdo
   按库表顺序落在下拉末尾（Xeva 与 gCSI 之间），肉眼容易漏看。
   → 修：batch 的两个下拉改用 `projectLabel`，与其余入口一致。
2. **换数据集后 anchor 被清空**：默认 drug 是 Paclitaxel，不在 cmp_pdo 的
   8 药面板里，于是 Drug 框被清空并提示"Choose a drug from the selected
   dataset"，那 8 个药不手打就看不见。
   → 修：anchor 在新数据集里不存在时，自动落到该数据集的第一个真实
   drug/feature（`firstBatchAnchor()`），表单保持可跑。
3. cmp_pdo 不出现在别的药敏数据集的 omics 下拉里——不是 bug：它的 21 个类器官
   样本 ID（WTSI-COLIVM_*）与其它数据集零样本名重叠，只有它自己的 IC50 面板
   能配对（21 匹配）。Advanced 模式下 cmp_pdo 只在 metric=log10(IC50) 时出现，
   因为它没有 AUC 数据。

**验收**：Chrome 实测——下拉显示 `CMP (PDO)` / `CMP (Broad)` / `CMP (Sanger)`；
选中 CMP (PDO) 后 metric=log10(IC50)、omics=CMP (PDO)、drug 自动填 ACBI3；
跑出 "64 of 1,742 features met both thresholds"（n=21）。
`devtools::test()` 111 文件 0 失败。

**注意**：静态资源用 `Last-Modified` 启发式缓存，浏览器可能拿旧 site.js——
改前端后需硬刷新（Cmd+Shift+R）。

**Advanced 模式的补充修正（同日）**：用户反馈 Advanced 界面看不到 CMP。
根因是 metric 静默决定可列出的数据集——CMP (PDO) 只有 log10(IC50)，
默认 metric=AUC 时它根本不在候选里，界面没有任何提示。三处修正：

1. **metric 下拉带计数**：`Dose-response AUC (16 drug · 10 omics)` /
   `log10(IC50) (10 drug · 9 omics)`——切 metric 会换数据集这件事写进选项里。
   Dataset selection 的计数也带上当前 metric（`10 drug · 9 omics · log10(IC50)`）。
2. **anchor 覆盖度提示**（新增 `batch-adv-{drug,feature}-note`）：anchor 是同一个
   值套在所有所选数据集上，但各数据集药面板不重叠——Paclitaxel 在 9/10 个里，
   CMP (PDO) 的 8 个药只在自己的面板里。缺 anchor 的组合会整对跳过，所以直接
   显示"In N of M selected datasets."。
3. **anchor 自动补位**：所选数据集里一个都没有该 anchor 时（只留 CMP (PDO)
   时 Paclitaxel 就是这种情况），自动换成存在的第一个值（ACBI3），否则整轮
   筛选会被跳过。

**验收**：Chrome 实测 Advanced——metric 切 log10(IC50) 后两侧都出现 CMP (PDO)；
只留 CMP (PDO) 时 anchor 自动变 ACBI3、提示"In all 1 selected datasets."；
跑出"84 significant hits across 1 dataset combinations"（n=21）。

## 追加：CTRDB 表达口径统一（2026-11-22）

**问题**：46 张队列表的数值尺度不统一，旧的 `dromas_load_patient_expression()`
用逐基因启发式（`max > 50 || median > 20` 才 log2）猜，结果同一张表里一部分基因
是 log2、一部分是原始计数；`GSE59515` 是常数表却照常参与统计。

**根因**：尺度由平台决定（15 张 RNA-seq 是原始 counts、28 张微阵列是 log2、
GSE5122 是线性强度、GSE9782 是含负值的 MAS5），而 `sample_anno.ProjectRawName`
本来记了平台（`CTR_Microarray_*` / `CTR_RNAseq_*`），代码却没用。

**改动**：
- 新增 `inst/extdata/ctrdb-cohorts.csv`：46 行，每行记录
  `platform` / `value_scale` / `log2_rule` / `usable` / `note`。
  放在包里而不是库里——这是对数据的判断，不是数据本身，且要在 diff 里可审。
- 新增 `dromas_ctrdb_cohorts(ctrdb = NULL)`：读清单；给连接时补 `present` /
  `n_expression`。
- `dromas_load_patient_expression()` 改为按清单换算，参数 `auto_log` → `log_transform`；
  未知队列报错而不是回落，不可用队列报错并给出原因。
- 新增 `dromas_ctrdb_matrix(ctrdb, cohort, features = NULL)`：与
  `dromas_load_matrix()` 同形的 features × samples 矩阵，46 个队列同一尺度。

**换算规则**：`identity` / `log2p1` = `log2(x+1)` / `log2clamp1` = `log2(pmax(x,1))`。

**验收**：
- 45 张可用表逐表读取，返回的 log2 值域 0–21.5，无负值。
- `ERBB2` 跨队列中位：GSE194040 8.96、GSE163882 8.53、GSE5122 6.28、GSE9782 7.08
  （换算前分别为 8.96 / 499 / 285.8 / 112.75）。
- `A1CF` 在 GSE163882 里原始 counts 上限 10，旧启发式不触发（停在 0–10），
  现在稳定得到 `log2(11) = 3.46`。
- 金标准不变：CACNA1H × Paclitaxel 合并 δ −0.2418 / p 0.02733 / ROC 0.6693
  （该基因本来就被旧启发式 log 了）。
- `GSE59515` 被拒，Letrozole 只剩 GSE20181 一个队列（原来两个队列里有半数是纯噪声）。
- `devtools::test()` 0 失败（仅剩 15 条已知的 macOS 编码 warning）。

**未做（待定）**：合并 ROC 仍把各队列原始值直接拼接（`clinical.R`），
Paclitaxel 的 0.6693 在 z-score 下是 0.5914——这是口径问题，不是本次换算能解决的。

---

## 追加：Pair / Batch 四个面板的初始状态统一（2026-11-22）

用户要求 Pair analysis 与 Batch screen 的 Advanced 初始操作对齐，single 部分一并统一。
实测（无头 Chrome 逐面板 dump）后落地：

**统一项**

| 项 | 统一为 |
|---|---|
| Dataset selection 展开状态 | 两个 Advanced 都展开（原本只有 Batch 展开） |
| 默认 anchor 基因 | 四个面板都用 `TP53`（原本 Pair 两处是 `CACNA1H`） |
| metric 选项标签 | 带数据集计数。Advanced：`Dose-response AUC (16 drug · 10 omics)`；Single：`Dose-response AUC (6 omics)` |
| Dataset selection 计数 | 带当前 metric：`16 drug · 10 omics · Dose-response AUC` |
| anchor 覆盖度提示 | 两个 Advanced 都有：`In 13 of 16 selected datasets.` |
| anchor 自动补位 | 所选数据集里一个都没有该 anchor 时换成存在的第一个值 |
| Browse all 入口 | 8 个药物/特征输入框全部配 `Browse all drugs →` / `Browse all features →`（原本只有 Pair/Single 与 Drug feature 有） |
| Feature type 排序 | 四个下拉都用规范序（mRNA expression 在前），不再有一处按字母序 |
| 首次进入的初始态 | Pair/Single 也在加载时初始化（原本首次进入前下拉是 `Loading…`、Run 禁用） |

**刻意不统一**（语义不同，不是遗漏）：Pair/Advanced 有 Model type / Tumor type 筛选和
说明行，Batch 侧没有（`batchScreen()` 不收 `tumor_type`，加筛选属于后端功能扩展）；
Batch 侧有 Screen direction、Feature limit、p / effect 阈值（它筛特征，cross 只算每个组合
一个相关系数）；Clinical validation 的默认基因仍是 `CACNA1H`——那是手稿里的
GSE194040 锚点，不参与这两组面板。

**实现**

- `site.js`：抽出 `sortFeatureTypes()` / `advancedMetricLabel()` / `singleMetricLabel()` /
  `anchorCoverage()` / `firstAvailableAnchor()` / `refreshAnchorNote()` / `chooseFeature()` /
  `applyPickedValue()`；`refreshBatchAdvAnchor()` 与新增的 `refreshCrossAnchor()` 共用同一套
  覆盖度逻辑；`batchFeatureTypes()` 去掉 `.sort()`；`loadPairFields()` 不再按可见性跳过 Pair 表单。
- `index.html`：cross 的 details 加 `open`，四个面板的默认基因统一 TP53，8 个 Browse 入口，
  四个 note 容器，静态资源版本升 `panel-uniform1`。
- `site.css`：`.cross-filters .field-wide { grid-column: span 2 }` 给带计数的 metric 下拉让位；
  `.cross-query` 补 18px 下边距，避免 Browse 链接贴上下一组标题。

**验收**：无头 Chrome——四个面板的 metric 选项、计数、ftype 顺序、默认值全部一致；
8 个 picker 各自打开、scope 文案正确、选中值落位，控制台无异常；Pair/Single
（CCLE×Paclitaxel×TP53，ρ=-0.1236，n=467）、Batch/Single（500 特征 34 显著）、
Batch/Advanced（53 组合 2,652 显著）、Cross（53 analyzed / 107 skipped，
pooled ρ=-0.098，p=6.66e-8）全部跑通；`devtools::test()` 120 文件 0 失败。

---

## 追加：单数据集筛选改成「先数据集、后锚点」（2026-11-22）✅ 已完成

原表单把锚点（药物/特征）放在两个数据集选择器上面：锚点的可选范围由下面的
数据集定义，表单却先问最窄的那一项。用户选好 Paclitaxel 再切到只有 8 个药的
`cmp_pdo` 时，旧代码会**静默**把输入框改成该数据集第一个药（ACBI3），结果页
也不回显锚点——用户以为自己筛的是 Paclitaxel。

改动：

- `index.html`：`Single dataset` 表单顺序改为 药敏组 → 组学组 → Anchor →
  Screen settings。锚点输入框下加 scope 行（`CCLE · Dose-response AUC`）与
  就地提示区（错误文案 + 最多 6 个候选值按钮）；三个筛选设置排成一行。
- `site.js`：`refreshBatchAnchor()` 不再改写输入框。新增
  `checkBatchAnchor()` / `showAnchorProblem()`，失效时保留用户输入、说明原因、
  给出该数据集实际测过的候选值；只在**确认失效**时禁用 Run（校验中不禁用，
  避免 blur→校验→按钮变灰吞掉点击）。锚点通过校验后状态行显示匹配样本数。
  结果表格上方回显完整组合：`Fixed drug ACBI3 · response CMP (PDO), log10(IC50)
  · omics CMP (PDO), mRNA expression`。
- `site.css`：`.form-anchor`（整行、0.6fr/1fr 两列）、`.anchor-meta`、
  `.anchor-warning`、`.anchor-choice`、`.form-filters-3`。

**验收**：无头 Chrome（CDP 驱动，1440 宽 + 390 宽手机）——默认态 CCLE×Paclitaxel
显示 472 matched samples；切到 `CMP (PDO)` 出现红色提示与 6 个候选药、Run 置灰；
点 ACBI3 后提示消失、状态 21 matched samples；运行后结果首行回显组合、
1,049/28,451 显著；切到「Fix a feature」后 scope 变为 `CMP (PDO) · mRNA expression`；
手机单列堆叠正常。`devtools::test()` 120 文件 0 失败。

## 追加：临床模式合并证据改为逐队列 meta（2026-11-22）

**用户要求**：CTRDB 只出现在 Clinical validation，其他入口一律不显示；
某个药×基因有多个队列时，像 Pair/Batch 一样用 meta 合并证据。

**与 ref/DROMA_R 的对照**：参考实现的逐队列 Cliff's delta + `metaCalcConDis`
我们已经逐字等价（同一 SE 公式、同一 metagen）。但参考实现的合并 ROC
把各队列原始值拼接，其 "zscore" 选项是**拼完再整体 z**（保序变换，AUC 不变），
真正能改跨队列排序的只有 ComBat——参考实现自己也只敢 `warning()` 一下照用。
所以这一块不照抄，做得比参考好。

**改动**：

- `meta.R` 新增 `dromas_meta_auc()`：逐队列 AUC 走 logit 尺度随机效应合并
  （REML + HK），SE 用 Hanley-McNeil；AUC 夹到 [0.02, 0.98] 防 logit 发散；
  单队列退化为 `method="single"` 带 Wald CI。
- `analyzeClinicalDrugResponse()`：
  - 逐队列加 `auc` 列（`dromas_roc`，方向与 delta 一致）；
  - `roc_auc` 改为 **meta 合并 AUROC**（主指标）；
  - 旧的拼接值保留为 `merged_roc_auc`，仅供口径对照；
  - 新增样本账 `sample_ledger`：每行带 `status`——`excluded`（没进分析：无表达/
    坏表/覆盖太少/每组不足 2 例）或 `partial`（进了 meta 但批次没导全），记原因
    和条数。以前三种情况全是静默 `next`。（首版字段叫 `skipped` 且无状态列，
    partial 队列混在里面会被误读成"被跳过"——当天改掉。）
- `batchFindClinicalSigResponse()` 加 `auc` 列（同样 meta 合并）。
- `plotClinicalDrugResponseRoc()` 副标题同时标注两个口径。
- API：`dromas_api_clinical` 透传 `auc_meta` / `sample_ledger`；
  `dromas_api_coverage` 加 `n_clinical_samples`（2745），CTRDB 不进数据集清单。
- Web：临床面板表格加 AUROC 列；状态行改为
  `Pooled AUROC x (95% CI a–b, I² c%)`，注明"meta of per-cohort AUCs, not the raw
  pooled values"；样本账单列一张表（标注 partial 队列仍在合并里）；首页 coverage 加
  "Clinical samples" 一栏；`loadProjects()` 过滤掉 CTRDB 行。

**验收**：
- 金标准双口径锚定：CACNA1H×Paclitaxel（乳腺）meta 合并 AUROC **0.6117**，
  拼接 0.6693，逐队列 delta −0.135/−0.354 与合并 δ −0.2418 / p 0.0273 全部不变。
- 样本账：Imatinib×ESR1 → E-MEXP-433（26/45）、GSE2535（12/28）记为 partial，
  GSE14671（59/59）不在账上，三个队列都进 meta；
  Letrozole → GSE59515 记为 no usable expression，单队列退化 single。
- 方向验证：Imatinib×ESR1 拼接 0.549 < meta 0.655——拼接既会高估也会低估，
  不是保守偏误，是不能用。
- `devtools::test()` 0 失败（仅 16 条已知编码 warning）。
- 8760 端口 API 已用新包重启，`POST /api/clinical` 实测返回新口径 + 图。

**明确不做**：ComBat（sva 依赖重，与逐队列 AUC meta 收益重叠）；
CTRDB 进 Pair/Batch/跨数据集模式（它没有细胞系药敏）。

## 追加：所有 drug/feature 搜索框统一为可发现的选择器（2026-11-22）

**用户要求**：Drug feature 的 Drug 框空白时会列出一批药，Pair 等页面没有；
而且弹层底部那句 "Showing 8 of 56,475 drugs" 只能看，不能点进
"Browse all drugs"。

**盘点（改前）**：`wireSuggestions()` 只有 `df-drug` 传了 `defaultSearch`。
Pair / Pair Advanced / Batch / Batch Advanced 的 drug 与 feature 框空白时只有
一句提示；Clinical 两个框连外部 Browse 按钮都没有。弹层底部只有状态文字，
没有任何浏览入口。

**改动**：

- `suggestions.js`：弹层底部新增 `Browse all … →` 按钮。点击时带着当前输入
  的关键词关闭弹层、打开同一个 picker（`openPicker(..., initialQuery)`），
  所以"输入 pac → 弹层只剩 Paclitaxel → 点底部 → picker 里仍然是 pac"。
- `site.js`：其余 10 个 drug/feature 输入框全部补 `defaultSearch` 与 `browse`。
  - 单数据集 drug：`/api/drugs?project=…&sort=prevalence`，按该数据集里
    **有测量值的样本数**排序；NCI60 这种 5 万药的表也不会退化成字母序。
  - 多数据集 drug：`/api/drugs?projects=A,B,…`，按"被其中几个数据集测量"排序。
    一次请求完成，不再每个数据集各扫一遍。
  - feature：矩阵类型按目录顺序取前 8 个；mutation/fusion 事件类型按
    **事件出现频率**取前 8 个（GDSC 的 TP53、KRAS…），因为事件表只有
    观测到的行，字母序没有意义。
  - Clinical：drug 用 34 个临床药的样本数排序；gene 用当前 drug + tumor
    过滤后的队列基因目录。新增 `Browse all drugs` / `Browse all genes`
    两个按钮，picker 直接调 CTRDB 接口并支持分页。
- 后端：`dromas_api_drug_catalog()` 新增 `projects`（多数据集池）与
  `sort="prevalence"`；`dromas_api_features()` / `dromas_api_feature_catalog()`
  新增 `sort="prevalence"`（只对事件类型生效）；`dromas_api_clinical_features()`
  新增 `offset` 与 `total`，供 picker 翻页。
- `index.html`：suggestions.js/site.js 的 cache-busting 版本号同步更新。

**验收**：
- 11 个输入框空白时都能列出真实候选，且底部都有可点击的 Browse all 入口。
- Pair（CCLE）：`Lapatinib, TKI258, … Paclitaxel`，状态
  `Showing 8 of 24 drugs measured in CCLE`；feature 为 `A1BG, A1CF, …`。
- Pair Advanced（16 个数据集）：一次 `projects=` 请求约 0.3 s 返回
  `Paclitaxel, Bortezomib, …`，不再 16 个请求串行。
- Batch 事件类型：`TTN, TP53, MUC16, …`，状态 `Most frequent gene mutations`。
- Clinical：drug 框 `Showing 8 of 34 clinical drugs`；gene 框
  `Showing 8 of 36,419 genes measured in these cohorts`；picker 实测可翻页、
  点选后回填并触发分析。
- 浏览器实测无 console error；`devtools::test()` 0 失败。

---

## 追加：首页 Surprise me（2026-11-22）

**方向已定并落地**：首页 hero 加 🎲 Surprise me。**不预生成卡池**——每次点击
从真实组合里随机抽一组，调 `/api/pair` 现算现画（用户原话："直接就是随机各种
组合，类似用户的 pair analysis，只是这次是我们替用户随机选择"）。首卡维持
CCLE Paclitaxel×CACNA1H 散点密度（论文锚点，零额外请求）。

**实现（纯前端，`index.html` / `site.css` / `site.js`，无新端点）**：

- 组合池：`/api/pair_sides` 已返回全类型全 metric 的 `compatible_pairs`
  （258 个），页面加载时就载入。骰子复用这份内存数据，不再发请求。
- 抽组规则：`n_matched ≥ 30`（排除 3 样本的空面板）、排除上一次抽中的组合、
  **排除 NCI60 药敏侧**（化合物库，随机抽出的名字像 bug 不像多样性，与
  coverage 脚注同一口径）。实测 300 次抽样出 158 个不同组合、30 个组学侧
  每个约 10%，分布均匀。
- 抽值与现算：药/特征从 prevalence 排序的目录页各抽一个（前 50，按请求缓存，
  重复 roll 不重取；事件类型按出现频率排，min_samples 失败率极低），
  `POST /api/pair` 渲染返回的 base64 散点/分组图；眉行显示
  「药敏数据集 · metric × 组学数据集 · 特征类型」，脚注给统计量
  （rho+p 或 记录/未记录+Wilcoxon p）。失败自动换组重抽，最多 3 次。
- 跳转：「Open in Pair analysis」落 **Single dataset（simple comparison）**
  面板（`#pair` 路由默认 `pairMode: "single"`），按 project → metric →
  type → omics 的级联顺序预填（每级在其选项就绪后设值），再触发
  `checkPairSelection()`，用户落到的是已校验、Run 可用的表单。

**顺带修掉的既有 bug**：`/api/pair_selection` 的事件分支用 `project` 解析
事件表、忽略 `omic_project`，而 `/api/pair` 走 `event_project`——「药敏项目 ≠
事件表所属项目」的组合（CTRP1×CCLE fusion 等，`compatible_pairs` 里本来就有）
在 Single 表单里永远校验失败。改为按 omics 项目解析，内部校验的
`analyzeDrugEventPair()` 同样传 `event_project`，与 `/api/pair` 读同一张表。
回归测试锚定 CTRP1×CCLE fusion（8 记录 / 226 未记录 / 7 未 profiling）。

**验收**：无头 Chrome CDP 实测（5 次 roll）——卡片全不同（覆盖 AUC/IC50、
mRNA/蛋白组/甲基化/融合/突变）、图与统计量正确、跳转后表单预填且 Run
可用、无 console error；`devtools::test()` 0 失败。

**未做**：lucky today（按日期定种子的「今日一卡」）——用户选择纯骰子随机；
相邻卡强制换组学类型（均匀抽样下已自然多样，未加约束）。

## 追加：首页分类（事件）图卡视觉模板（2026-11-22）

Surprise me 的事件组合直接复用 `/api/pair` 的 `plotEventComparison()`
（灰底箱线 + jitter）。为了让事件卡和首页深绿散点卡等质感，另做了**视觉
模板**：深绿卡片底上画蜂群 + 半边小提琴 + 迷你箱线。

- 蜂群 + 半边小提琴 + 迷你箱线（IQR + 白色中位线）三件套：点即样本，形状即
  分布，箱即分位数；两组共用一条 AUC 轴，组名下标 `n =`。
- 深绿卡片底（#17372D）+ 浅绿标记（组色调 #9BC9B8 / #BDEDBC）+ Source
  Sans 3，与 hero 视觉一致。
- 案例取 GDSC2 Dabrafenib AUC × GDSC `mutation_gene` BRAF：63 记录 /
  642 无记录 / 48 无匹配突变谱——与 `analyzeDrugEventPair()` 金标准锚点
  逐数一致，绘制前校验，不符拒画。
- 落盘 `dromas/scripts/hero_category_card.py`（快照取数 + matplotlib 渲染
  一体，`-o` 重定向输出，站点 woff2 可选参数实例成字重）；`groups.csv`
  随产物落盘作数据溯源。
- 密度核带宽 0.045 AUC、0/1 镜像反射；蜂群 jitter 仅在分组轴、AUC 值不动。
- QA：validate_figure 17 pass（4 WARN 均为网页卡 vs 投稿图口径差：无
  TIFF、300 dpi、269 mm 宽、DEMO-DATA 实为 jitter 随机数）；PDF 碰撞
  审计 0 fail 0 warn；字形下限 10.75 pt。

**正式实现时的落点**：升级 R 包 `plotEventComparison()`（现在是灰底箱线 +
jitter），不改 API 契约；本模板是视觉规范，不是线上渲染路径。

## 追加：hero 连续卡审美对齐（2026-11-23）

Surprise me 的连续组合走 `plotCorrelation(surface = "dark")`，原实现只画
`geom_density_2d` 近白细轮廓（bins=5），与静态 hero（ccle-density.webp）的
「KDE 洋葱色带 + 淡轮廓 + 浅绿点」差距明显：无线框感、白线在深绿底上发炸、
无轴缘线、网格色与事件卡不一致。本次只动 R 包 `plot.R`，API 契约不变：

- `plotCorrelation(surface="dark")`：`stat_density_2d(geom="polygon")` 9 层
  填充色带（tint `#9BC9B8`，alpha 0.03→0.50 渐变）+ 同色淡轮廓
  （alpha 0.65, lw 0.45）+ 点 alpha 0.35 / size 1.05；n < 10 退化为纯散点
  （hero 路径上游已拒薄图，分析路径仍可出图）。
- `.dromas_hero_theme()`：网格 `#47685A`→`#537263`（与事件卡、静态卡一致），
  补轴缘线 `#668D7C`，y 轴标题近白、x 轴标题压暗（静态卡的双色处理）。
- `.dromas_hero_event_plot()`：删掉与 theme 重复的网格/轴缘覆盖，AUC 刻度
  改用 `.dromas_auc_labels()`（`0, 0.25, 0.50, 0.75, 1.00`，与静态卡逐字一致，
  ggplot 默认会写成 `0.00`）。
- 新增内部工具 `.dromas_alpha()`（`grDevices::adjustcolor`，已在 Imports；
  不引 `scales`）。

**验收**：mac 实测库内锚点对（CCLE Paclitaxel×CACNA1H n=467；GDSC2
Dabrafenib×BRAF 63/642/48 与金标准一致），卡片比例 8×4.05 in 渲 PNG 目视
比对静态 hero；`test-plot.R` 24 pass（新增锚点：填充色带存在、轮廓/点为 tint
非白、薄图退化、hero theme 网格/轴缘色），全量 `test_dir` 见
`scratch/hero-figure/test-full.log`。

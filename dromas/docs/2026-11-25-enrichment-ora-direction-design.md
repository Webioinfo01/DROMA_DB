# 富集增强：ORA 方向筛选与图导出

日期：2026-11-25
状态：已实现（2026-11-25）
范围：在 `2026-11-22-enrichment-pathway-design.md` 的富集层上增加 ORA
方向维度，并让富集图与全站图卡统一（主题、色标、下载）。引擎、API、web、
MCP 四个面按 AGENTS 四步链路同步；统计口径只在 R 包实现一次。

## 1. 目标

1. ORA 可以按效应方向筛选：只富集上调（positive）或下调（negative）
   的命中基因，或两个方向一起出。
2. 富集图与 Pair / Cross / Batch / Drug Feature 的图卡一致：同一主题、
   同一配色逻辑、同一组下载按钮（PNG / SVG / PDF / Data CSV）。
3. 富集图的 CSV 与图一致（图上画的行），结果表的 CSV 仍是全量。
4. 三个壳同一数字：web、MCP、R 都走 `POST /api/enrich` 与
   `dromas_enrich()`。

## 2. 现状（代码事实）

| 层 | 现状 | 问题 |
|---|---|---|
| 引擎 | `dromas_enrich()` 的 ORA 用 `getSignificantFeatures()` 取双方向命中 | 无法只富集上调或下调 |
| 命中口径 | screen 来源用 p 值；list 来源无 `genes` 时回落到 q 值（`R/enrich.R` 的 `is_significant` 分支） | 两条路径口径不一致；`is_significant` 列从未被生成 |
| 图 | `plotEnrichGsea()` / `plotEnrichOra()` 用 `theme_minimal()`，红蓝 diverging 色标 | 与全站 `.dromas_theme()` 和站点 palette 不一致 |
| API | `/api/enrich` 只出 PNG，无 `format`、无 `plot_data` | 无法 SVG/PDF；图的 CSV 只能拿全量表代替 |
| Web | enrich 结果直接插入 `<img>` | 没有图下载按钮，与其它图卡体验割裂 |
| MCP | `enrich` 没有方向参数 | 三方少一个维度 |

方向语义必须钉死：这里的「上调/下调」是**效应符号**，不是差异表达。
`batchFindSignificantFeatures()` 已写入
`direction = ifelse(rho < 0, "negative", "positive")`：

- **positive / Up**：特征值越高，响应值越高。AUC 与 log10 IC50 都是
  「高 = 耐药」，所以 Up = 耐药相关。
- **negative / Down**：特征值越高，响应越低 = 敏感相关。
- 单库 Spearman ρ 与 Advanced 池化 ρ 同义；GSEA 不需要方向筛选，
  NES 的符号本身就是结果。

## 3. 统计口径

1. 方向 = `sign(effect_size)`。`effect == 0` 两边都不进；
   `effect_threshold` 仍按绝对值先行过滤。
2. **背景 universe 不随方向收缩**：始终是该次筛选实际检验的全部特征
   （或粘贴来源给出的 universe）。只缩小命中集，不缩小背景，否则
   Up / Down 的 FDR 不可比。
3. **FDR 在方向内各自 BH**。两个方向是两组独立假设，用户分开读；
   `meta.ora.p_adjust_scope = "within_direction"` 写清楚，页面加脚注。
4. `both` 时某方向命中 < 3：跳过该方向（`directions_skipped`），不整单
   报错；单方向请求命中 < 3 正常返回 400（UI 会禁用该选项）。
5. 富集只出现在 `direction = features` 的 screen；药物方向与 pathway
   方向继续不出现，维持现有判断。

## 4. 引擎改动（`R/enrich.R`）

### 4.1 `dromas_enrich()` 新增 `ora_direction`

```r
dromas_enrich(
  ranking = NULL, genes = NULL, universe = NULL,
  collection,
  method = c("both", "ora", "gsea"),
  ora_direction = c("both", "positive", "negative"),   # 新增
  p_threshold = 0.05, effect_threshold = 0,
  use_q = FALSE                                          # 新增，仅 list 来源
)
```

规则：

- `ranking` 非空：命中集一律由
  `getSignificantFeatures(ranking, p_threshold, effect_threshold, use_q,
  n_samples_min = NULL)` 推导。
  - 这是口径修复：ranking 已经过 screen 的 `min_samples` 质控，不再二次
    过滤；p/q 显式可选，默认 p，与 batch 的 `n_significant` 完全一致。
  - 删除不存在的 `ranking$is_significant` 分支。
- `genes` 显式给出：以 `genes` 为准；此时 `ora_direction` 必须是
  `"both"`，否则报错
  `"ora_direction applies only when a ranking is available"`。
- screen 来源改为只传 `ranking`，不再传 `genes`，避免两个真相源。
- `both`：分别跑 positive / negative，`rbind`，加 `direction` 列；各自 BH。
- `positive` / `negative`：只跑一支。
- 返回 `meta$ora` 增加 `direction`、`n_genes_positive`、
  `n_genes_negative`、`p_adjust_scope`、`directions_skipped`。

`dromas_enrich_ora()` 保持单列表原语，加可选 `direction = NULL` 仅用于
打标签（写 `data$direction` 与 `meta$direction`），统计不变。

### 4.2 图

```r
plotEnrichOra(x, max_sets = 20L)
plotEnrichGsea(x, max_sets = 20L)
```

- 统一 `.dromas_theme()`，不再 `theme_minimal()`。
- 颜色从「红蓝 diverging 映射 FDR」改为 **`-log10(FDR)` 的 sequential
  色标**：低 = `grey78`，高 = `.dromas_surface()$accent`（#B23A48，
  站内强调色）。FDR 不是有符号量，原 diverging 色标是误用。
- ORA 双方向：
  `facet_wrap(~direction, nrow = 1, scales = "free_y", drop = TRUE)`，
  facet 标题为 `Up (positive effect)` / `Down (negative effect)`；
  单方向不画 facet。
- GSEA：x = NES，0 处虚线；caption 写
  「positive NES = 富集于耐药端」。
- `max_sets` 改为**每个方向取前 20**；y 轴标签清洗：`_` 换空格、超过
  42 字符截断加 `…`（表格保留原始 set id）。
- subtitle：`HALLMARK · 50 sets · 18,879 ranked features`。
- 空结果仍返回 `theme_void()` 占位图。

## 5. API（`R/api-enrich.R`）

### 5.1 请求

```json
{
  "collection": "h.all.v2026.1.Hs",
  "method": "ora",
  "ora_direction": "positive",
  "format": "svg",
  "source": { "kind": "screen", "drug_project": "CCLE", "...": "..." }
}
```

- `ora_direction`：`both`（默认）/ `positive` / `negative`，非法值 400。
- `format`：复用 `.dromas_param_format()`，`png/svg/pdf`。
- screen 来源处理：`ranking = screen$ranking; genes = NULL`。

### 5.2 响应

```json
{
  "data": {
    "ora": [
      {"direction": "positive", "set": "HALLMARK_...", "n_overlap": 12},
      {"direction": "negative", "set": "HALLMARK_...", "n_overlap": 9}
    ]
  },
  "meta": {
    "ora": {
      "direction": "both",
      "n_genes_positive": 862,
      "n_genes_negative": 632,
      "p_adjust_scope": "within_direction",
      "directions_skipped": []
    }
  },
  "plots": {"ora": "<base64 svg>"},
  "plot_data": {"ora": [/* 图上画的行，≤20 行/方向 */]}
}
```

- `plot_data` 用现成的 `dromas_plot_data(plot)`：图卡的 Data (CSV) = 图上
  那批行；下方结果表的 CSV = 全量。
- 图尺寸：GSEA `7×5`；ORA 单方向 `7×5`，双方向 `9.5×5.5`。
- 格式校验与 base64 编码复用现有函数，不新增格式。

### 5.3 Batch 响应补两个计数

`/api/batch` 与 `/api/batch_advanced` 增加：

```r
n_significant_positive = sum(sig$effect_size > 0, na.rm = TRUE),
n_significant_negative = sum(sig$effect_size < 0, na.rm = TRUE)
```

供 ORA 卡显示「862 up / 632 down」并禁用无意义选项；与 ORA 命中数同一
口径（都用 `getSignificantFeatures()`）。

## 6. Web UX（`site.js` / `site.css` / `index.html`）

### 6.1 ORA 卡

```
┌ ORA ──────────────────────────────────────────────────────┐
│ Uses the 1,494 features that passed this screen's         │
│ thresholds.                                               │
│ Genes  (•) Both 862↑ 632↓   ( ) Up   ( ) Down             │
│        Up = higher feature → higher response (resistance) │
│ [ Run ORA ]                                               │
└───────────────────────────────────────────────────────────┘
```

- 三选一 radio（`data-ora-direction`），默认 Both；计数来自 batch 响应。
- `< 3` 的方向禁用并置灰；当前选择被禁用时自动落回 Both。
- 说明文字只出现一次；radio 的 `title` 带同样解释。
- 兼容旧 API：计数缺失时隐藏计数、保留 Both 单选，不报错。

### 6.2 结果区

- 用 `figures({ [method]: b64 }, captions, options)` 渲染，而不是裸
  `<img>`：

```js
const body = {
  collection: select.value, method, ora_direction,
  source: enrichSource(payload)
};
const res = await post("/api/enrich", body);
result.insertAdjacentHTML("beforeend", figures(
  { [method]: res.plots[method] },
  { [method]: caption },
  {
    name: `DROMAS_${method}`,
    file: format => post("/api/enrich", { ...body, format }).then(r => r.plots),
    data: res.plot_data
  }
));
```

自动获得 **PNG / SVG / PDF / Data (CSV)** 四个按钮，样式、禁用态、错误
提示全部复用 `figureActions` / `downloadFigure`，与全站一致。

- 表格加 `Direction` 列（`positive → Up`，`negative → Down`），排序按
  direction + FDR；`pagedDetails` 的 CSV 仍是全量。
- ORA 行也接上 `Inspect →`（现在只有 GSEA 有）：跳到 pathway Pair，
  复用 `openPathwayInPair`。
- 状态文案：`38 gene sets tested (21 up · 17 down).`

### 6.3 样式

`site.css` 增加 `.enrich-direction`（segmented radio，沿用 `.button` 的
边框与 focus ring），390 px 下换行不裁切；图卡本身不加新样式，完全走
`.figures` 现有规则。

## 7. MCP（`mcp/server.py`）

`enrich` 增加参数：

```python
ora_direction: str = "both"   # "both" | "positive" | "negative"
```

- docstring 写清楚：只对 screen / ranking 来源生效；`positive` = Up =
  耐药端；粘贴 `genes` 时只接受 `both`。
- 响应 summary 原样带 `meta` 与 `data.ora`（含 `direction` 列），
  不需要新工具。
- 不新增图片格式参数：MCP 继续返回 PNG，格式导出是 web 的下载动作。

## 8. 顺带修掉的逻辑问题

1. **命中口径统一**：ranking 有数据时不再走 q 值兜底，改用
   `getSignificantFeatures()`；`use_q` 显式暴露给 list 来源。这是唯一会
   改变既有数字的地方（仅影响「list 且没传 genes」的调用），测试锁住。
2. **screen 来源不再同时传 `genes` 和 `ranking`**：消除阈值改动后两个
   来源可能不一致的隐患。
3. **词汇统一**：R 里 `positive/negative`，UI 映射 Up/Down，不做第三套。
4. **零效应值**：明确两边都不进，测试覆盖。
5. **FDR 作用域**：`both` 与单方向的 FDR 数值不同是设计使然，写进 meta
   和页面脚注，避免用户以为算错。

## 9. 边界与错误

| 场景 | 行为 |
|---|---|
| `ora_direction` 非法 | 400，列出合法值 |
| 粘贴 `genes` + 方向非 both | 400，说明只对 ranking 生效 |
| `both` 下某方向 < 3 命中 | 跳过该方向，`directions_skipped` 记录 |
| 单方向 < 3 命中 | 400（UI 已禁用） |
| `effect_size == 0` | 两边都不进 |
| `method = "gsea"` + `ora_direction` | 忽略，不影响 GSEA |
| `format` 非 png/svg/pdf | 400，复用 `.dromas_param_format()` |
| 某方向无集合通过 size filter | 该 facet 不画，subtitle 记录原因 |

## 10. 测试与验收

| 层 | 用例 |
|---|---|
| `test-enrich.R` | 正/负拆分；universe 不变；方向内 BH（both 的单方向列 == 单独跑）；<3 命中跳过；显式 genes + 方向报错；`effect = 0` 不进任何一边；p 值口径修复（p=0.04/q=0.2 在 p_threshold=0.05 下应入选） |
| `test-enrich-api.R` | `format=svg` 返回 SVG；非法 `ora_direction` 400；`data.ora$direction` 存在；screen 来源计数与 `/api/batch` 的 `n_significant_positive/negative` 一致；`plot_data` 行数 = 图上限 |
| `mcp/smoke_test.py` | list ranking + `ora_direction="positive"` 只回 positive；非法值报错 |
| Web 手工清单 | 三态切换、禁用态、双方向 facet、四个下载按钮、表格 Direction 列、Inspect 跳转 |
| 文档 | `README.md` 富集那一行三列补「ORA direction / 图导出」；`2026-11-22-enrichment-pathway-design.md` 加日期补记 |

验收：

1. Batch 结果 → 选 Down → Run ORA ≤ 2 次点击。
2. 图可下 PNG / SVG / PDF / CSV，CSV = 图上行。
3. MCP 同参数同数字。
4. `R CMD check` + testthat + MCP smoke 全绿。

## 11. 实施拆分

1. **提交一（引擎 + API）**：`R/enrich.R` 方向拆分与口径修复、
   `R/api-enrich.R` 的 `ora_direction` / `format` / `plot_data`、
   batch 两个计数、对应测试。
2. **提交二（壳层）**：`site.js` 方向控件与图卡导出、`site.css`、
   MCP `enrich` 参数、README 矩阵、设计文档补记、smoke。

两步在同一会话推 origin；第二步不落地不推第一步，避免半截能力。

## 12. 风险与取舍

| 风险 | 处理 |
|---|---|
| 方向内 BH 与合并 BH 结果不同 | meta 与页面脚注写明作用域；不提供合并口径 |
| Up/Down 被误读成差异表达 | 卡片固定解释句 + 图 caption + MCP docstring |
| 方向筛选缩小命中集导致检验力下降 | UI 显示每方向计数，< 3 禁用；universe 不缩 |
| 现有 list 来源 q 值口径被改变 | 仅影响「有 ranking、无 genes」的调用；测试锁死并写进补记 |
| 导出重算富集 | 排名 LRU 缓存命中；富集本身毫秒级 |
| 长集合名截断丢信息 | 仅图轴截断；表格与 CSV 保留原始 id |

## 13. 改动文件清单

| 文件 | 改动 |
|---|---|
| `R/enrich.R` | `ora_direction`、`use_q`、命中口径统一、图主题与单面板有符号图 |
| `R/api-enrich.R` | `ora_direction`、`format`、`plot_data`、screen 来源去重 |
| `R/api.R` | batch / batch_advanced 两个方向计数 |
| `inst/web/site.js` | ORA 方向控件、计数、图卡与下载、Direction 列 |
| `inst/web/site.css` | `.enrich-direction` |
| `mcp/server.py` | `enrich(ora_direction=)` 与 docstring |
| `README.md` | 富集能力矩阵行 |
| `docs/2026-11-22-enrichment-pathway-design.md` | 日期补记 |
| `tests/testthat/test-enrich.R`、`test-enrich-api.R` | 新增用例 |
| `mcp/smoke_test.py` | 方向参数 smoke |

## 14. 实现补记（2026-11-25）

- ORA 双方向的方向解释放进图 caption；长集合名在轴上截断，表格与 CSV
  保留原始 id。
- `meta.ora$n_genes` = 本次请求实际参与 ORA 的命中数：`both` 为
  up + down，单方向为该方向命中数；另给 `n_genes_positive` /
  `n_genes_negative`。
- clusterProfiler 在 `pvalueCutoff = 1` 时会保留零重叠集合，现统一剔除
  （`n_overlap > 0`），否则方向拆分后的表会被对面的零行污染。
- 高级批量结果也接入富集块：`source.kind = "advanced"` 走
  `batchScreenAdvanced()`，与单库同一套方向与图。
- `matrix-cache.R` 与富集排名缓存的 key 改为 `rlang::hash()`。原先把
  特征列表直接拼进 key，1,500 个特征时超过 R 变量名 10,000 字节上限，
  API 返回 `variable names are limited to 10000 bytes`（本次实测复现并修复）。
- `use_q` 只对 list 来源显式暴露；screen 来源保持筛选页的 p 值口径，
  保证 ORA 命中数与批量结果的 `n_significant` 一致。

## 15. 2026-11-26 图改版：有符号单面板

- ORA 双方向不再 `facet_wrap`：单面板，x = 有符号 gene ratio（down 取负，
  落在 0 左侧；up 取正，落在右侧）。同集合两方向都显著时保留两行，用
  虚线分隔两个方向块。`plot_data` 增加 `signed_ratio`，`ratio` 仍为原值。
- GSEA 行按 NES 降序，红色块在上、蓝色块在下；点色按 NES 符号。
- 两图统一 Up 红 `#B23A48`、Down 蓝 `#2C6E9B`（来自
  `.dromas_surface("light")` 的 `up` / `down`）；`-log10 FDR` 改由点
  透明度编码，不再占色标。单方向 ORA 保留对应颜色但不出图例。
- subtitle 把 collection 与计数拆成两行，避免 7 英寸画布裁切；
  ORA 双方向图尺寸改为 7×7。

# 全站表格：排序、搜索、筛选

日期：2026-11-26
状态：已实现（2026-11-26）
范围：`site.js` 的表格渲染层，以及少量需要引擎出力的接口
（`/api/annotations` 排序、BATCH 表全量行）

## 1. 目标

1. 每张结果表都能按列排序。
2. 每张表都能搜索：输入关键词缩小到关心的行。
3. 常用维度能筛选：方向、模型类型、癌种、显著性阈值。
4. 排序 / 筛选的语义全站一致：一套组件、一套排序规则、一套 CSV 行为。
5. 交互在浏览器内完成，不重算统计量：不碰 R 包的统计与图形实现。

## 2. 现状（代码事实）

| 表 | 位置 | 行数来源 | 现排序 | 搜索 | 筛选 |
|---|---|---|---|---|---|
| Over-representation / GSEA | `site.js:1146` `pagedDetails` | 全量（`pvalueCutoff=1`，`qvalueCutoff=1`） | ORA：方向分块（positive→negative），块内 p 升序；GSEA：p 升序 | 无 | 无 |
| Dataset 清单 | `site.js:1307` `pagedDetails` | 全量（`/api/projects`） | 项目返回序 | 无 | 无 |
| Samples / Drugs 注释表 | `site.js:5047` `renderBrowseTable` | **服务端分页**（`/api/annotations`，limit≤1000） | SQLite 自然序（无 `ORDER BY`） | 已有（`q`，服务端） | 已有（数据集、癌种，服务端） |
| Batch screen 结果 | `site.js:3144` `pagedDetails` | **截断 25 行**（`top_n: 25`） | p 升序（`R/batch.R:127`） | 无 | 无 |
| Advanced batch 结果 | `site.js:3569` `pagedDetails` | **截断 100 行**（`top_n: 100`） | p 升序（`R/meta.R:280`） | 无 | 无 |
| Advanced batch 数据集清单 / 跳过组合 | `site.js:3582` / `3588` | 全量 | — | 无 | 无 |
| Drug feature 样本值 | `site.js:4686` `pagedTable` | 全量（单数据集） | — | 无 | 无 |
| Drug feature 数据集汇总 | `site.js:4645` `tableBlock` | 全量 | — | 无 | 无 |
| Pair analysis 结果 | `site.js:2507` `tableBlock` | 全量 | — | 无 | 无 |
| Clinical validation 结果 / 样本账 | `site.js:4225` / `4206` `tableBlock` | 全量 | — | 无 | 无 |

关键事实：

- `table()`（`site.js:270`）只渲染 HTML 字符串，列定义 `{key, label, digits, format, wide}`。
- `pagedTable()`（`site.js:2019`）在浏览器内切片分页，`PAGE_SIZES = [10, 20, 50]`，
  CSV 导出的是**该表全部行**，不是当前页。
- `tableBlock()`（`site.js:421`）是 `table()` + CSV 下载，无分页。
- `renderBrowseTable()`（`site.js:5047`）是另一套实现：服务端分页 + 页码跳转 +
  服务端筛选器（表单在 `index.html` 的 `.browse-filters`）。
- `dromas_api_annotations()`（`R/browse.R:360`）的 SQL **没有 `ORDER BY`**，
  计数与分页的行序依赖 SQLite 自然序。
- `sample_anno` 12,639 行、`drug_anno` 58,365 行（`DrugName|ProjectID` 唯一键
  有 2 行重复）。

**两处必须先解决的口径问题：**

1. **ORA 的排序不是全局 p 升序。** `.dromas_enrich_ora_directions()`
   （`R/enrich.R:308`）把 positive 方向和 negative 方向的结果 `rbind` 起来，
   每块内部按 p 升序（实测）。所以「按 p 升序」不是现成的默认序；跨方向
   排序会打散方向分块。用户看到的第一行 FDR=1.00，是 negative 块的开头，
   不是全局最显著的一行。
2. **Batch 两张表的行数被截断。** 普通版只回 25 行、高级版只回 100 行
   （`site.js:3085`、`site.js:3483`）。在浏览器里搜索这 25 行，
   「没搜到」等于「没进前 25」。

## 3. 设计

### 3.1 一套表格组件

新增 `inst/web/tables.js`，导出一个 `dataTable()`，包住现有的
`table()` / `pagedTable()` / `tableBlock()`。三套实现合并成一套：

```
dataTable({
  rows, columns, label,
  sort: {key, dir},            // 默认排序列
  filters: [...],              // 筛选项声明
  search: {key, placeholder},  // 搜索框
  pageSize, filename, rowAction,
  server: {fetch, total}       // 可选：服务端分页模式
})
```

组件职责：

- 渲染工具条（搜索框 + 筛选控件 + 匹配行数）。
- 点表头排序：点一次升序，再点降序，第三次回到默认序。
- 筛选 → 排序 → 分页，顺序固定。改筛选或排序后回到第一页。
- 底部显示 `N / 总行数`；筛出 0 行时给出提示而不是空表。
- CSV 导出**筛选 + 排序后的全部行**（不是当前页）。这一点沿用现有
  `pagedTable` 的行为：文件里的表就是屏幕上的表。

### 3.2 排序规则

- 数字列按数值排，不按显示字符串排（`0.1` 与 `0.05` 的字符串序会错）。
- 文本列按不区分大小写的字符串排。
- 空值永远排在最后。
- 稳定排序：相同键保持原有相对顺序。
- 默认序 = 表声明的 `sort.key`。表未声明则保持到达顺序。
- 表头加 `aria-sort`，排序状态对读屏可见。

### 3.3 筛选器

每个表声明自己的筛选器，组件只负责渲染与求值：

| 筛选器 | 形态 | 用在哪 |
|---|---|---|
| 关键词 | 文本框 | 所有表 |
| 枚举 | `<select>` | Direction（Up/Down/All）、Model type、Dataset、Tumor type、Status |
| 阈值 | 文本框（数字） | FDR ≤ x、p ≤ x |

关键词匹配的列逐表声明。搜索是子串匹配（大小写不敏感），不是前缀。

### 3.4 各表的具体配置

```
Over-representation (ORA)
  默认序    direction 块（Up 先、Down 后），块内 FDR 升序
  搜索      Gene set、Genes
  筛选      Direction（All/Up/Down）、FDR ≤

GSEA
  默认序    FDR 升序
  搜索      Gene set、Leading edge
  筛选      FDR ≤

Batch screen / Advanced batch
  默认序    p-value 升序
  搜索      Feature / Drug
  筛选      Direction、p-value ≤

Advanced batch 数据集清单
  默认序    保持到达序
  搜索      两个数据集名
  筛选      无

Drug feature 样本值
  默认序    响应值升序（低 = 更敏感）
  搜索      Sample
  筛选      Tumor type、Model type、Gender、Measured only

Dataset 清单（模型数据集 / 临床队列）
  默认序    保持到达序
  搜索      Dataset / Cohort 名
  筛选      Model type / Tumor type

Samples / Drugs 注释表
  默认序    服务端排序，见 3.5
  搜索      已有（q）
  筛选      已有（数据集、癌种）

Pair analysis / Clinical validation
  默认序    保持到达序
  搜索      Cohort / 数据集名
  筛选      Tumor type
```

### 3.5 服务端排序（仅 Samples / Drugs 注释表）

这两张表 58,365 行，浏览器里没有全量，只能服务端排。

- `dromas_api_annotations()`（`R/browse.R:360`）加 `order` 参数：
  `"sample_id" | "tumor_type" | "age" | "drug_name" | "moa" | "targets"`，
  加 `"asc" | "desc"`。SQL 里拼 `ORDER BY`，列名从白名单取，
  不接受任意字符串（防注入）。
- 默认排序：`sample_anno` 按 `SampleID, ProjectID`；
  `drug_anno` 按 `DrugName, ProjectID`。这同时给分页一个稳定序，
  修掉现在依赖 SQLite 自然序的问题。
- 现有 `q` 搜索与 `project` / `tumor_type` 筛选不动。
- `/api/annotations` 路由（`inst/api/plumber.R:212`）透传新参数。
- MCP `search_annotations`（`dromas/mcp/server.py:765`）加 `order` /
  `order_dir`，docstring 列出合法值。

### 3.6 Batch 的搜索范围

Batch 两张表只回 25 / 100 行。在浏览器里搜索是假搜索。

方案：**BATCH 表改为全量返回 + 浏览器内搜索**。

- `site.js:3085` 的 `top_n: 25` 与 `site.js:3483` 的 `top_n: 100` 去掉，
  让 `res$data` 整表回来，由组件分页。
- 代价：普通 batch 的 `res$data` 可能有上万行，一并回给浏览器会拖慢页面。

权衡后选**保留截断，但把搜索范围说清楚**：

- 保留 `top_n`（页面上写着「Showing the 25 lowest p-values」，
  `site.js:3100` 已经这么写了）。
- 搜索框只在这 25 行内搜，搜索框旁写明「在显示的 N 行内搜索」。
- 要找的行没进前 25 时，用户改用 CSV 下载（图卡的 Data (CSV) 是全量）
  或调 `top_n`。

这样不用动引擎，也不假装搜索是全量的。**若将来要全量搜索，**
需要单独一次改动：给 `/api/batch` 加 `q` 参数，在 `R/batch.R` 的
`res$data` 上过滤，并给 `top_n` 一个「全部」的取值。这条写进
README 的待办，不在本次范围。

### 3.7 CSV 的口径

- CSV 导出筛选 + 排序后的全部行，与屏幕一致。
- 现有 `pagedTable` 的 CSV 已是全表，改动只是加上筛选与排序的影响。
- `renderBrowseTable` 的 CSV 走服务端分页拉全部页（`site.js:5255`），
  保持不变；但要带上当前的 `order`，否则文件里的行序与屏幕不一致。

### 3.8 样式

`site.css` 增加：

- `.table-toolbar`：工具条，flex 布局，搜索框 + 筛选控件 + 匹配数。
- `.table-sort`：表头可排序标记（悬停出现箭头，排序后常显）。
- `.table-empty`：筛选后无匹配时的提示。
- 复用现有 `--accent` / `--line` / `--tint` 变量，不引入新色。
- 窄屏（≤720px）工具条换行，筛选控件占满一行。

## 4. 三方对齐

| 能力 | Web | R | HTTP | MCP |
|---|---|---|---|---|
| 表内排序 / 搜索 / 筛选 | `dataTable()` 组件 | `dromas_api_annotations(order=)` 供程序化排序；其余表本来就在 R 里排好序返回 | `GET /api/annotations?order=` | `search_annotations(order=)` |
| 注释表的服务端排序 | 表头点击 → 参数 | `dromas_api_annotations()` 新参数 | 同左 | `search_annotations` 新参数 |

判据：用户会问的问题是「这 25 行里有没有我的基因」和「按效应量排一下」。
排序与筛选是**读同一批数据的方式**，不产生新的统计量，所以
**不需要新的 MCP 工具**，只需要在已有的 `search_annotations` 上加参数。

其余表的排序不进 MCP：MCP 返回的本来就是排好序的整表，
AI 客户端可以自己排。

## 5. 边界与错误

| 场景 | 行为 |
|---|---|
| `order` 非法值 | 400，列出合法值 |
| `order_dir` 非法值 | 400 |
| 筛选后 0 行 | 显示提示与「清除筛选」按钮，不显示空表头 |
| 搜索无结果 | 同上 |
| 数值列有空值 | 空值排最后，不参与数值比较 |
| 关键词含正则字符 | 按字面子串匹配，不当正则 |
| `dromas_api_annotations` 排序列含特殊字符 | 白名单映射，不拼用户输入 |

## 6. 测试与验收

| 层 | 用例 |
|---|---|
| `test-browse.R` | `order="sample_id"` 升序结果有序；`order_dir="desc"` 反序；非法 `order` 报错并列出合法值；默认序稳定（同一查询两次的行序一致） |
| `test-web.R` | `dromas_stamp_asset_versions` 对新增 `tables.js` 同样生效 |
| 浏览器手工 | 每张表的表头点击三态（升 / 降 / 默认）；筛选后行数变化；改筛选后回到第一页；CSV 行数等于筛选后的行数；ORA 默认序仍是方向分块 |

## 7. 不做

- 不给 Batch 表做全量搜索（见 3.6）。
- 不给散列表加筛选器（只有一张表的目录页，筛了也没有第二个维度）。
- 不改 R 包的统计与图形实现。
- 不做多列排序（一次只排一列）。
- 不把表格状态写进 URL（现在分页选择也是每次访问重置，保持一致）。

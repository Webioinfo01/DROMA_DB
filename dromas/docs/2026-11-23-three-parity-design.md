# 三方同等体验：能力对齐 + MCP 双模式 + 单服务器部署

日期：2026-11-23
状态：已批准（设计定稿，待实施）
范围：壳层（MCP 适配器、API 布局、部署、文档），不动 DROMAS 计算引擎

## 第一性原理

系统的本质是回答「药 × 组学」关联问题。用户工作流五步：
定向（库里有什么）→ 发现（药/特征/数据集）→ 探索（这药在库里长什么样）→
分析（E/E+/F/F+/G）→ 查验（注释、库级图）。

三条铁律：

1. **单引擎**：所有数字只在 DROMAS R 包算一次。web、MCP、R 会话是同
   一引擎的三个壳，数字不可能分叉。
2. **能力对齐的判据是"用户会问的问题"，不是端点镜像**。web 的下拉级联
   端点（pair_sides/pair_selection/feature_catalog/clinical_features）在
   MCP 侧的等价体验 = 工具 docstring 列合法值 + list\_\* 发现工具 + 服务
   端校验报错，不镜像。每个 MCP 工具是 AI 会话的永久 context 成本。
3. **R 是完整功能面**：R 用户直接拿到分析函数 + plot 函数（`plot*(x)`
   吃分析返回值），本来就是最全的一侧。对齐工作的主体永远是往 web/MCP
   补，不是往 R 补。

## 三层结构（既有事实，本设计延续）

```
上层 R 函数（≈ droma_R 的角色）
├─ analyzeDrugOmicPair()      → web Pair tab      / MCP drug_omic_pair
├─ analyzeDrugOmicCross()     → web Cross tab     / MCP cross_dataset_pair
├─ batchScreen()/Advanced()   → web Batch         / MCP batch_screen(_advanced)
├─ analyzeClinicalDrugResponse() → web Clinical   / MCP clinical_validate
├─ plotCorrelation(x)/forest/volcano/roc …  ← 直接吃分析返回值
└─ 探索层：dromas_api_drug_catalog / drug_feature(+_plot) /
   inventory_plot / annotations          ← web 有、MCP 缺（本设计补齐）
```

## A. MCP 能力对齐（补 4 个探索层工具）

全部转发现有 GET 端点，适配器不新增统计：

| 新工具 | 端点 | 返回 |
|---|---|---|
| `drug_catalog(query, project, metric, limit, offset, sort)` | `/api/drugs` | 药名搜索 + 每库计数（AI 侧目前无任何药物发现途径，最致命缺口） |
| `drug_response_profile(drug, metric, project, tumor_type, data_type)` | `/api/drug_feature` | 每数据集 n_samples/n_measured + 分布图（datasets 视图）。不回传逐样本表（token 成本） |
| `library_overview(view, top)` | `/api/inventory_plot` | matrix/counts/sample_overlap/drug_overlap/moa 五视图 |
| `search_annotations(kind, query, project, tumor_type, limit, offset)` | `/api/annotations` | 样本/药物注释查询 |

- `drug_response_profile` 附带 `_plot` 的 datasets 视图图（R 渲染，图和计数同源）。
- 分析工具的 docstring 加 "see drug_catalog" 交叉引用。
- `table_preview` 明确为测试/调试端点，文档注明，不进 MCP。

## B. MCP 双模式

同一 `server.py`，按环境变量自选模式，共享全部工具实现：

- **本地模式（默认，stdio）**：MCP 进程自动拉起 plumber 子进程（R 包已
  安装、`Rscript system.file("api/plumber.R", package="DROMAS")`、随机
  端口、DB 路径来自 `DROMAS_DB`/`DROMAS_CTRDB`），用完随 MCP 退出。
  用户只需：装 R 包 + 有 sqlite + MCP 客户端配一条 stdio 命令。
  依赖健康检查（`/api/health` 轮询）确认子进程就绪。
- **远程模式（http，服务器）**：`DROMAS_API_URL` 已设时直接连远端 API，
  行为与现在一致。

模式判定：`DROMAS_API_URL` 设了 → 远程；否则 → 本地拉起。fastmcp 4.x
一行切换 `mcp.run(transport=...)`。

## C. 单服务器部署（web + API + MCP）

plumber 一个进程已同时出 web 和 API（`pr_static`），docker-compose 已是
api+mcp。优化收敛为三点：

1. **入口统一**：对外只暴露 8000（web+API 同源）；MCP 走 8001 或反代子
   路径 `/mcp`（部署文档写清两种等价方式）。
2. **安全**：环境变量 `DROMAS_API_KEY`（API 和 MCP 同值）。API 侧
   plumber filter 校验 `Authorization: Bearer`（本地环回豁免）；MCP 侧
   fastmcp Middleware 校验后转发。公网部署必配。
3. **部署文档**：`deploy/README.md` 补公网拓扑（caddy/nginx TLS 终止 →
   8000 web+API、8001 MCP）、鉴权配置、健康检查。

## D. 文档同步机制（防再漂移）

防漂移的锚是 README 能力矩阵：**加功能必须同时补三列**。落地：

- `dromas/README.md` 能力矩阵为唯一权威表，补 4 行、填 MCP 列、删"—"。
- `dromas/mcp/README.md` 工具表补全（现有表已过期：列 6 个实际 11 个）。
- 规则写入 AGENTS.md（见下）：**新增能力 = R 函数 + API 端点 + web 或
  MCP 暴露 + README 矩阵行，同一提交**；web/MCP 任一侧新增功能，另一侧
  必须同步评估。

## 实施顺序

1. server.py：4 个新工具 + docstring 交叉引用
2. server.py：本地 stdio 模式（拉起 plumber 子进程 + 健康检查）
3. plumber filter + MCP Middleware：API key
4. deploy/README.md：公网拓扑 + 鉴权；docker-compose 补 DROMAS_API_KEY
5. 两份 README 同步；AGENTS.md 加「三方对齐」节
6. smoke_test.py 补 4 个新工具断言（含本地模式端到端）
7. 全量验证：compileall + R testthat + 本地模式 smoke + 远程模式 smoke
8. 提交推送（一次提交一个主题分批）

## 明确不做

- 不镜像 web 下拉级联端点到 MCP（pair_sides/pair_selection/feature_catalog/clinical_features）
- 不暴露 table_preview 到 MCP
- GSVA/富集/priority（v2 欠账，与对齐无关）
- web UI 改版（本设计只保证能力等价，不改交互）

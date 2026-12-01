# AGENTS.md

DROMA（Drug Response Omics association MAp）数据资产驱动的药物响应与组学关联
研究：GitHub 仓名 `Webioinfo01/DROMA_DB`
（2026-11-18 从 `droma` 改名，2026-11-29 再次改为 `droma_database` 并重构目录；
2026-12-01 迁到组织 `Webioinfo01` 下并改名 `DROMA_DB`）。
本地目录名仍是 `droma_database`，与 GitHub 仓名无关。

## 机器与路径

| 机器 | 仓库根 | 职责 |
|---|---|---|
| mac | `~/Desktop/Project/phd/droma/droma_database` | 代码与数据库主仓；测试、提交、推送、汇总 |

论文自 2026-11-30 起单独放在
`~/Library/CloudStorage/OneDrive-Personal/28PHD_peng/droma/droma_database/article/`，
由 OneDrive 同步，不再进入本仓 Git。本机 `article` 仅是通往该目录的软链接，
不入库；其他目录保持原位。论文脚本用 `DROMA_REPO` 指定代码仓库，默认就是
上表路径，图表输出到论文目录。迁移记录见
`docs/plans/2026-11-30-article-onedrive-migration.md`。

本机只保留上表主仓的 worktree，本地分支保留 `main`、`server`；
GitHub 远端同样只剩这两条分支。旧的 `~/Desktop/Project/phd/dromas` 和
`~/Desktop/Project/phd/dromas_2` worktree 已于 2026-12-01 移除。旧服务检查点提交
`8aa002c8535a723afb812c08ec62f59e6f0f1bec` 和旧 `dromas_2` 快照
`8bd58dbbb0e3244ea0ba6973b6fd0eb915006ad8` 都是 `main` 的祖先，代码本体留在
main 历史里（按 SHA checkout 即可复现），原来的
`backup/dromas-2026-11-29` 和 `opt/dromas_2` 分支已于 2026-12-01 删除；
环境记录 `checkpoint.json` 和 `checkpoint-requirements.txt` 已保存到主仓本地
`scratch/backups/worktrees/dromas-2026-11-29/`（不入 Git）。
数据库仍放在主仓 `Input/`。

mac 上配 remote：`origin`（GitHub，私有）。

## 代码流（铁律）

### 1. 每次代码修改都要提交 GitHub

**任何对代码的修改——哪怕一行——都要在同一个会话里走完：**

```bash
# 在 droma/droma_database/ 根目录
git status                      # 确认要入库的只有代码与文档
git add -A
git commit -m "..."             # 提交信息写清楚改了什么、为什么
git push origin main            # 推到 GitHub（origin = Webioinfo01/DROMA_DB，私有）
```

- **不许留未提交的改动过夜**，不许把「下次一起提交」当常态。GitHub 是本仓
  代码的备份与溯源点；独立论文目录由 OneDrive 管理。
- 提交前先在 mac 跑通最小验证（`python -m compileall`、`python -m pytest`、
  或对应脚本的 smoke）；验证不过不提交。
- 一次提交只做一件事：数据构建脚本的改动不要跟论文表格的改动混在一起。

R 包日常验证用 `Rscript droma/scripts/test-r.R '<文件名正则>'`，一次加载包后
跑完所选文件。按改动选择相关测试，开发时小范围运行，提交前跑一次相关回归；
只改图形、文案时不必反复跑加载器、GSVA 或任务调度测试。
不带正则跑全部常规测试；`DROMA_SLOW_TESTS=1` 加跑完整规模测试，适用于
加载/筛选逻辑修改或发布前。命令和覆盖范围见 `droma/README.md`。

### 2. 推送

```bash
git push origin main
```

## 数据

- 数据以mac 的Input/droma.sqlite 为准
- **数据库是 WAL 模式**：直接 `sqlite3 -readonly` 会报 `database is locked`
  （残留 `-wal` / `-shm` 文件），要用 URI 免锁打开：
  `sqlite3 "file:droma.sqlite?immutable=1" "SELECT ..."`。
- `ctrdb.sqlite`（350M，46 张队列表表达）。响应标注在
  `droma.sqlite` 的 `sample_anno` / `CTRDB_raw`，不在 ctrdb 里。
- **尺度口径不能混**（详见 `Input/README.md`）：
  - `*_drug_auc` 是**归一化活力 AUC**（0–1，**高 = 不敏感/耐药**），与 Sanger 官方
    AUC **同向**。
    `*_drug_ic50_log10` 是 **log10(µM)**，同向（都是高 = 耐药）。两者量纲不同，
    不许混用。µM 原值用 `10 ** log10表` 还原。
  - 表达谱：`GDSC_mRNA` / `CCLE_mRNA` / `UMPDO*_mRNA` / `Xeva_mRNA` 是
    log2(TPM+1)；`LICOB_mRNA_zscore` / `HKUPDO_mRNA_zscore` 是 z-score，
    **不可逆**，单独使用。
  - **跨数据集 AUC 分布差一个量级**（各研究最高测试浓度不同，天花板效应），
    混训前必须 per-drug 归一化，否则模型学的是"数据集指纹"而不是药效。
- 数据永不进 git。
- 数据库统一放在 `Input/`，冻结快照放在 `Input/snapshots/`；`droma/` 服务代码目录不存数据库。

## droma 三方对齐（web / MCP / R）

`droma/` 子仓是单引擎架构：**所有统计与图形只在 droma R 包算一次**，
plumber API、浏览器页、MCP 适配器都是同一引擎的壳。设计文档见
`droma/docs/2026-11-23-three-parity-design.md`。

### 1. 新增能力的完整链路

一项新能力 = 同一提交里走完四件事：

1. **R 函数**：分析函数（返回 data/meta 结构）+ plot 函数（`plot*(x)`
   直接吃分析返回值）；
2. **API 端点**：`droma_api_*` 包装 + `inst/api/plumber.R` 注册；
3. **壳暴露**：web（`inst/web/site.js`）或 MCP（`droma/mcp/server.py`
   工具 + docstring 列合法值）——**任一侧新增，另一侧必须同步评估**，
   不做就写进 README 说明为什么；
4. **README 矩阵行**：`droma/README.md` 的能力矩阵是三方对齐的唯一
   权威表，新能力必须当天补行，三列（web/R/MCP）填齐。

**判据**：能力对齐看"用户会问的问题"，不看端点镜像。web 的下拉级联
端点（pair_sides / pair_selection / feature_catalog / clinical_features）
不进 MCP——MCP 侧等价体验 = docstring 合法值 + `list_*` 发现工具 +
服务端校验。`table_preview` 是测试/调试端点，不对外。

### 2. MCP 双模式（`droma/mcp/server.py`）

- **本地模式（默认）**：不设 `DROMA_API_URL` 时，MCP 进程自动拉起
  plumber 子进程（本地已装 droma R 包，随机端口），用完随 MCP 退出。
  用户只需装 R 包 + 有 sqlite。
- **远程模式**：设了 `DROMA_API_URL` 直连远端 API。公网部署必须配
  `DROMA_API_KEY`（API 与 MCP 同值，Bearer 校验，本地环回豁免）。
- 部署拓扑与鉴权见 `droma/deploy/README.md`。

### 3. 改壳不改引擎

对齐、部署、鉴权类改动只动壳层（server.py / plumber.R 的路由与
filter / site.js / 部署文件 / 文档），不动 `R/` 里的统计与图形实现。
引擎的行为改动走独立提交，先过 testthat。

## 脏测试

- 脏尝试放 `scratch/`（已 gitignore）。
- **不进** `preprocess/tests/`（那是入库的回归门禁），也不写入独立论文目录
  或本机的 `article` 软链接（会被论文素材扫描带进去）。

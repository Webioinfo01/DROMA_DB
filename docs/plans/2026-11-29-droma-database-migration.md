# DROMA 主仓迁移与服务检查点实施计划

> **For Claude:** REQUIRED SUB-SKILL: Use superpowers:executing-plans to implement this plan task-by-task.

**Goal:** 将完整主仓移到 `~/Desktop/Project/phd/droma/droma_database`，原 `~/Desktop/Project/phd/dromas` 只保留可运行的固定版本 web/MCP 服务。

**Architecture:** 主仓保留 `.git`、全部数据和研究文件。旧目录成为固定提交的 sparse worktree，保留完整 R 包、MCP、启动脚本和服务文档；三个 SQLite 文件及内置 GMT 软链接到主仓。Python 环境、自定义基因集与日志单独保留，系统 R 依赖记录版本。

**Tech Stack:** Git worktree / sparse-checkout、R/pkgload/plumber、Python venv/FastMCP、SQLite、macOS 同文件系统 rename。

---

### Task 1: 将历史快照移出服务代码目录

**Files:** `Input/snapshots/`、根 `.gitignore`、`dromas/.gitignore`、相关 README、测试 setup/helpers/matrix-cache。

1. 核对原数据库 SHA-256 与 MANIFEST。
2. 将数据库与未改动的 MANIFEST 移至 `Input/snapshots/`，删除空的 `dromas/data`。
3. 缓存隔离测试使用两个值不同的临时 SQLite 数据库，移除快照测试 helper。
4. 运行 `DROMAS_TEST_WORKERS=1 Rscript dromas/scripts/test-r.R '^(helpers|matrix-cache)$'`，验证哈希、表数及 Git 忽略规则。
5. 单独提交并推送。已完成提交：`7c62fcd`。

### Task 2: 记录布局与迁移前状态

**Files:** `AGENTS.md`、`dromas/README.md`、本计划；状态记录放在已忽略的 `scratch/migration-2026-11-29/`。

1. 确认主仓及 `dromas_2` 的 Git 状态，目标目录仅有系统元数据。
2. 记录根目录和三个 SQLite 文件的 inode、大小；记录 Python 包版本和 R 包版本。
3. 更新主仓路径、检查点用途和两套端口的启动命令。
4. 检查文档差异并提交推送；以该已提交版本创建检查点。

### Task 3: 搬迁主仓并修复工作树

1. 在原目录运行 `bash dromas/scripts/dev-stack.sh stop`，确认三个受管服务退出。
2. 保留目标目录的系统元数据到 `scratch/migration-2026-11-29/`，只移除已空的目标目录。
3. 同文件系统 rename：`/Users/peng/Desktop/Project/phd/dromas` → `/Users/peng/Desktop/Project/phd/droma/droma_database`。核对根目录及数据库 inode。
4. 将当前 OpenCode 会话工作目录切换到新主仓。
5. 从新主仓执行 `git worktree repair /Users/peng/Desktop/Project/phd/dromas_2`，保留其原有分支及内容。
6. 确认主仓 `git status`、origin 和现有工作树状态正常。

### Task 4: 在原位置建立固定服务检查点

1. `git worktree add --detach /Users/peng/Desktop/Project/phd/dromas HEAD`。
2. 启用 worktree 独立配置；在旧目录执行 `git sparse-checkout set --cone dromas/Rpackage/DROMAS dromas/mcp dromas/scripts dromas/docs`。核对主仓及 `dromas_2` 未启用稀疏检出。
3. 在旧目录创建 `Input/`，将三个 SQLite 文件逐个链接到新主仓。
4. 内置 GMT 文件逐个链接到主仓；`msigdb/custom` 是检查点自己的目录，初始化时复制已有自定义集合。
5. 将原 `.venv` 放回原绝对路径；在新主仓用同一基础 Python 重建环境，安装记录的相同版本。
6. 保存 `scratch/checkpoint.json`、Python 版本清单和 R 版本记录；不在检查点放论文、原始下载或历史数据库。

### Task 5: 验证服务与收尾

1. 核对链接目标、数据 inode、快照哈希、Git 状态及各工作树提交号。
2. 在新主仓和检查点运行相关 R 回归：`DROMAS_TEST_WORKERS=1 Rscript dromas/scripts/test-r.R '^(helpers|matrix-cache)$'`。
3. 检查点启动 `:8760/:8001/:8010`，验证 Web、`/api/health`、panel 和真实 MCP HTTP 工具调用。
4. 临时在新主仓启动 `:8761/:8002/:8011`，同样验证后停止开发栈，保留检查点服务运行。
5. 运行 `dromas/mcp/smoke_test.py`，核对日志中的 R 源码路径属于对应工作树。
6. 确认新主仓与 origin/main 一致、检查点没有代码改动、旧目录体积只包含服务环境与运行产物。验证记录保存在主仓 `scratch/migration-2026-11-29/`。

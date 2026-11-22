# DROMAS 三方对齐 + MCP 双模式 + 单服务器部署 实施计划

> **For Claude:** REQUIRED SUB-SKILL: Use superpowers:executing-plans to implement this plan task-by-task.

**Goal:** 补齐 MCP 的 4 个探索层工具、给 MCP 加本地/远程双模式、给公网部署加 API key 鉴权，并让 README 能力矩阵反映真实状态。

**Architecture:** 全部改动在壳层——`dromas/mcp/server.py`（新工具 + 子进程管理 + 鉴权 Middleware）、`dromas/Rpackage/DROMAS/inst/api/plumber.R`（鉴权 filter）、`dromas/deploy/`（配置与文档）、两份 README（能力矩阵）、`dromas/mcp/smoke_test.py`（防漂移断言）。不动 `R/` 里的任何统计与图形实现。

**Tech Stack:** fastmcp 4.2.1（http + stdio 双传输、Middleware）、httpx、plumber 1.3.3（filter 钩子）、R 4.5。

**设计文档：** `dromas/docs/2026-11-23-three-parity-design.md`（判据、边界、明确不做的事）

**约定（全计划适用）：**
- 仓库根 = `/Users/peng/Desktop/Project/phd/dromas`，以下路径均相对仓库根。
- MCP venv：`dromas/mcp/.venv/bin/python`（已存在）。
- 每个任务结束都要 `git add` + `git commit`（一次提交一个主题）。
- 验证不过不提交；计划末尾 Task 11 做全量验证后统一 push。
- smoke test 需要本地 `Input/droma.sqlite` 与 `Input/ctrdb.sqlite`（均在）。

---

### Task 1: MCP 工具 `drug_catalog`

**Files:**
- Modify: `dromas/mcp/server.py`（在 `list_features` 后插入）
- Modify: `dromas/mcp/smoke_test.py`

**Step 1: 在 server.py 写工具（转发层，无统计）**

插入位置：`list_features` 函数之后。风格对齐现有工具（Args 段列合法值）：

```python
@mcp.tool
def drug_catalog(
    query: str | None = None,
    project: str | None = None,
    metric: str = "auc",
    limit: int = 50,
    offset: int = 0,
    sort: str = "name",
) -> list[TextContent]:
    """Search the drug catalogue across every dataset.

    This is the discovery path for the `drug` argument of the analysis
    tools (drug_omic_pair, batch_screen, clinical_validate): use it before
    guessing a drug name.

    Args:
        query: optional case-insensitive substring, e.g. "paclitaxel".
        project: restrict to one project; None = every project with the
            requested metric (counts per project are returned).
        metric: "auc" (default) or "log10_ic50".
        limit: maximum number of drugs (max 500).
        offset: paging offset.
        sort: "name" (default) or "prevalence" (most measured first,
            single project with empty query only).
    """
    params: dict[str, Any] = {
        "metric": metric,
        "limit": limit,
        "offset": offset,
        "sort": sort,
    }
    if query is not None:
        params["q"] = query
    if project is not None:
        params["project"] = project
    data = _get("/api/drugs", params)
    return [_text(data)]
```

**Step 2: 编译检查**

Run: `cd dromas/mcp && .venv/bin/python -m compileall server.py`
Expected: 无输出（成功）

**Step 3: smoke_test.py 加断言**

在 `cmp_features` 断言块后插入（对齐现有代码风格，第 78 行附近）：

```python
        catalog = _json_block(await client.call_tool(
            "drug_catalog", {"query": "paclitaxel", "limit": 5},
        ))
        assert catalog["total"] >= 1
        assert any("aclitaxel" in d["drug"].lower() for d in catalog["drugs"])
```

**Step 4: 提交**

```bash
git add dromas/mcp/server.py dromas/mcp/smoke_test.py
git commit -m "feat(dromas/mcp): drug_catalog 工具补上药物发现缺口"
```

---

### Task 2: MCP 工具 `drug_response_profile`

**Files:**
- Modify: `dromas/mcp/server.py`
- Modify: `dromas/mcp/smoke_test.py`

**Step 1: 写工具**

插入位置：`drug_catalog` 之后。

```python
@mcp.tool
def drug_response_profile(
    drug: str,
    metric: str = "auc",
    project: str | None = None,
    tumor_type: str = "all",
    data_type: str = "all",
) -> list[TextContent | ImageContent]:
    """Show how one drug's response is distributed across datasets.

    Returns per-dataset sample counts (n_samples / n_measured) and the
    R-rendered distribution figure the web Drug Feature page shows. Raw
    per-sample values are not included (use the R package or the web table
    for those).

    Args:
        drug: drug name, e.g. "Paclitaxel" (see drug_catalog).
        metric: "auc" (default) or "log10_ic50".
        project: restrict to one project; None = every measuring dataset.
        tumor_type: "all" or a tumor type filter.
        data_type: "all" or a model type filter (cell line / organoid ...).
    """
    params: dict[str, Any] = {
        "drug": drug,
        "metric": metric,
        "tumor_type": tumor_type,
        "data_type": data_type,
    }
    if project is not None:
        params["project"] = project
    data = _get("/api/drug_feature", params)
    summary = {
        "drug": data["drug"],
        "metric": data["metric"],
        "metric_note": _metric_blurb(metric),
        "n_datasets": data["n_datasets"],
        "datasets": [
            {
                "project": d["project"],
                "dataset_type": d["dataset_type"],
                "n_samples": d["n_samples"],
                "n_measured": d["n_measured"],
            }
            for d in data["datasets"]
        ],
    }
    blocks: list[TextContent | ImageContent] = [_text(summary)]
    png = _get("/api/drug_feature_plot", {
        "drug": drug, "metric": metric, "view": "datasets",
    }).get("plot")
    if png:
        blocks.append(_image(png))
    return blocks
```

**Step 2: 编译检查**

Run: `cd dromas/mcp && .venv/bin/python -m compileall server.py`
Expected: 无输出

**Step 3: smoke_test.py 加断言**（`catalog` 块后）

```python
        profile = await client.call_tool(
            "drug_response_profile", {"drug": "Paclitaxel"},
        )
        profile_data = _json_block(profile)
        assert profile_data["n_datasets"] >= 1
        assert _count_images(profile) == 1
```

**Step 4: 提交**

```bash
git add dromas/mcp/server.py dromas/mcp/smoke_test.py
git commit -m "feat(dromas/mcp): drug_response_profile 工具（分布图 + 计数）"
```

---

### Task 3: MCP 工具 `library_overview` + `search_annotations`

**Files:**
- Modify: `dromas/mcp/server.py`
- Modify: `dromas/mcp/smoke_test.py`

**Step 1: 写两个工具**（`drug_response_profile` 之后）

```python
@mcp.tool
def library_overview(view: str = "matrix", top: int = 15) -> list[TextContent | ImageContent]:
    """Whole-library shape figures (same as the web Browse Data tab).

    Args:
        view: "matrix" (project x feature-type coverage, default),
            "counts" (log-scale sample/drug counts), "sample_overlap"
            (UpSet of shared samples), "drug_overlap" (UpSet of shared
            drugs), or "moa" (mechanism-of-action landscape).
        top: intersections or categories to show, where applicable.
    """
    data = _get("/api/inventory_plot", {"view": view, "top": top})
    return [_text({"view": data["view"]}), _image(data["plot"])]


@mcp.tool
def search_annotations(
    kind: str = "samples",
    query: str | None = None,
    project: str | None = None,
    tumor_type: str | None = None,
    limit: int = 20,
    offset: int = 0,
) -> list[TextContent]:
    """Search sample or drug annotation tables.

    Args:
        kind: "samples" (sample_anno) or "drugs" (drug_anno).
        query: optional case-insensitive substring across text columns.
        project: optional project filter.
        tumor_type: optional tumor type filter (samples only).
        limit: max rows (max 1000); offset for paging.
    """
    params: dict[str, Any] = {"kind": kind, "limit": limit, "offset": offset}
    if query is not None:
        params["q"] = query
    if project is not None:
        params["project"] = project
    if tumor_type is not None:
        params["tumor_type"] = tumor_type
    return [_text(_get("/api/annotations", params))]
```

**Step 2: 编译检查**

Run: `cd dromas/mcp && .venv/bin/python -m compileall server.py`
Expected: 无输出

**Step 3: smoke_test.py 加断言**

```python
        overview = await client.call_tool(
            "library_overview", {"view": "moa"},
        )
        assert _count_images(overview) == 1

        anno = _json_block(await client.call_tool(
            "search_annotations",
            {"kind": "drugs", "query": "paclitaxel", "limit": 5},
        ))
        assert anno["total"] >= 1
```

**Step 4: 提交**

```bash
git add dromas/mcp/server.py dromas/mcp/smoke_test.py
git commit -m "feat(dromas/mcp): library_overview 与 search_annotations 工具"
```

---

### Task 4: 分析工具 docstring 交叉引用

**Files:**
- Modify: `dromas/mcp/server.py`

**Step 1: 四处 docstring 的 `drug:` 行后加一句**

- `drug_omic_pair`：`drug: drug name; see drug_catalog for valid ids.`
- `cross_dataset_pair`：同上
- `batch_screen` / `batch_screen_advanced`：同上
- `clinical_validate`：同上

（只改 docstring 文本，不动签名与实现。）

**Step 2: 编译检查 + 提交**

```bash
cd dromas/mcp && .venv/bin/python -m compileall server.py
git add dromas/mcp/server.py
git commit -m "docs(dromas/mcp): drug 参数指引 drug_catalog 交叉引用"
```

---

### Task 5: API key 鉴权（plumber filter + MCP Middleware）

**Files:**
- Modify: `dromas/Rpackage/DROMAS/inst/api/plumber.R`（`pr` 创建后、路由注册前）
- Modify: `dromas/mcp/server.py`

**Step 1: plumber 加 filter**

插入位置：`pr <- plumber::pr_set_serializer(pr, .serializer())` 之后：

```r
# Shared-secret auth. Enabled only when DROMAS_API_KEY is set; loopback
# and same-host requests are always allowed so the local MCP mode and
# health checks keep working without configuration.
.api_key <- Sys.getenv("DROMAS_API_KEY", unset = "")
if (nzchar(.api_key)) {
  pr <- plumber::pr_hook(pr, "preexit", function(...) {})
  pr <- plumber::filter(pr, "auth", function(req, res) {
    remote <- req$HTTP_HOST %||% ""
    host_only <- sub(":[0-9]+$", "", remote)
    loopback <- tolower(host_only) %in% c("localhost", "127.0.0.1", "[::1]")
    if (loopback) return(forward())
    auth <- req$HTTP_AUTHORIZATION %||% ""
    if (identical(auth, paste("Bearer", .api_key))) return(forward())
    res$status <- 401L
    list(error = "401 unauthorized")
  })
}
```

注意：`%||%` 需要 `rlang`（DESCRIPTION 已依赖）。`pr_hook("preexit")` 一行是占位无操作，若不需要可删——以实测为准：**唯一硬要求是「未配 key 时行为与现在完全一致；配了 key 后非环回请求无 Bearer 得 401，环回永远放行」**。实现方式以 plumber 1.3.3 实测为准（filter 在静态文件之前生效）。

**Step 2: server.py 的 `_get`/`_post` 加鉴权头 + Middleware**

模块顶部（`API_URL` 定义附近）：

```python
API_KEY = os.environ.get("DROMAS_API_KEY", "")
```

`_client` 请求处（`_get` 与 `_post` 的 `_client.get/post` 调用加 `headers`）：

```python
def _headers() -> dict[str, str]:
    return {"Authorization": f"Bearer {API_KEY}"} if API_KEY else {}
```

`_get`: `response = _client.get(f"{API_URL}{path}", params=params, headers=_headers())`
`_post`: `response = _client.post(f"{API_URL}{path}", json=payload, headers=_headers())`

入站鉴权（远程 MCP 自身也要保护），在 `mcp = FastMCP(...)` 之后：

```python
from fastmcp.server.middleware import Middleware, MiddlewareContext

if API_KEY:
    class _Auth(Middleware):
        def on_request(self, context: MiddlewareContext, call_next):
            token = (context.request.headers.get("authorization") or "").removeprefix("Bearer ").strip()
            if token != API_KEY:
                raise ToolError("401 unauthorized")
            return call_next(context)

    mcp.add_middleware(_Auth())
```

注意：`MiddlewareContext.request.headers` 的确切访问路径以 fastmcp 4.2.1 实测为准（打印一次 context 确认）。本地 stdio 模式不启用（无网络面）。web 前端（同源静态页）由环回豁免 + 反代同机转发覆盖；若反代与 plumber 不同机，反代注入 `Authorization` 头即可。

**Step 3: 快速验证鉴权（API 侧）**

Run: `cd dromas/Rpackage/DROMAS && R CMD INSTALL . 2>&1 | tail -2 && DROMAS_API_KEY=test123 DROMAS_DB=$OLDPWD/../../Input/droma.sqlite DROMAS_PORT=8901 Rscript inst/api/plumber.R &` 然后：
- `curl -s http://127.0.0.1:8901/api/health` → 200（环回豁免）
- `curl -s -H 'Host: example.com' http://127.0.0.1:8901/api/health` → 401（非环回无 key）

**Step 4: 提交**

```bash
git add dromas/Rpackage/DROMAS/inst/api/plumber.R dromas/mcp/server.py
git commit -m "feat(dromas): DROMAS_API_KEY 共享密钥鉴权（plumber filter + MCP Middleware）"
```

---

### Task 6: MCP 本地模式（自动拉起 plumber）

**Files:**
- Modify: `dromas/mcp/server.py`

**Step 1: 写子进程管理**

模块尾部 `if __name__ == "__main__":` 之前：

```python
import atexit
import shutil
import signal
import socket
import subprocess
import time as _time


def _free_port() -> int:
    with socket.socket() as s:
        s.bind(("127.0.0.1", 0))
        return s.getsockname()[1]


class _LocalApi:
    """Own a plumber subprocess for the local (stdio) MCP mode."""

    def __init__(self) -> None:
        self.proc: subprocess.Popen | None = None
        self.base: str | None = None

    def start(self) -> str:
        global API_URL
        port = _free_port()
        env = {**os.environ, "DROMAS_PORT": str(port)}
        script = subprocess.run(
            ["Rscript", "-e",
             'cat(normalizePath(system.file("api/plumber.R", package="DROMAS")))'],
            capture_output=True, text=True, check=True,
        ).stdout.strip()
        self.proc = subprocess.Popen(
            ["Rscript", script], env=env,
            stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL,
        )
        self.base = f"http://127.0.0.1:{port}"
        # Health-wait: plumber needs a few seconds to load the package.
        import httpx as _httpx
        for _ in range(120):
            if self.proc.poll() is not None:
                raise RuntimeError("plumber subprocess exited during startup")
            try:
                if _client.get(f"{self.base}/api/health",
                               headers=_headers()).status_code == 200:
                    API_URL = self.base
                    return self.base
            except _httpx.HTTPError:
                pass
            _time.sleep(0.5)
        raise RuntimeError("plumber did not become healthy within 60 s")

    def stop(self) -> None:
        if self.proc and self.proc.poll() is None:
            self.proc.terminate()
            try:
                self.proc.wait(timeout=5)
            except subprocess.TimeoutExpired:
                self.proc.kill()


_local_api: _LocalApi | None = None


def _prepare_backend() -> None:
    """Local mode: spawn plumber unless a remote API is configured."""
    global _local_api
    if os.environ.get("DROMAS_API_URL"):
        return
    if not shutil.which("Rscript"):
        raise SystemExit(
            "DROMAS local mode needs Rscript on PATH (install the DROMAS "
            "R package, or set DROMAS_API_URL to use a remote API)"
        )
    _local_api = _LocalApi()
    _local_api.start()
    atexit.register(_local_api.stop)
    signal.signal(signal.SIGTERM, lambda *_: (_local_api.stop(), sys.exit(0)))
```

（`import sys` 补进顶部 imports。）

**Step 2: `__main__` 块改写**

```python
if __name__ == "__main__":
    _prepare_backend()
    transport = os.environ.get("DROMAS_MCP_TRANSPORT", "http")
    if transport == "stdio":
        mcp.run(transport="stdio")
    else:
        mcp.run(
            transport="http",
            host="0.0.0.0",
            port=int(os.environ.get("DROMAS_MCP_PORT", "8001")),
        )
```

**Step 3: 环回豁免配合**：本地拉起的 plumber 走 127.0.0.1，即使配了 key 也放行（Task 5 已保证），无需额外代码。

**Step 4: 本地模式手动验证**

Run（真实双进程端到端，不依赖已起的服务）：
```bash
cd dromas/mcp && DROMAS_DB=$PWD/../../Input/droma.sqlite DROMAS_CTRDB=$PWD/../../Input/ctrdb.sqlite DROMAS_MCP_TRANSPORT=stdio timeout 60 .venv/bin/python -c "
import asyncio, json
from fastmcp import Client
from server import mcp

async def main():
    async with Client(mcp) as c:
        r = await c.call_tool('database_coverage', {})
        print(json.loads(r.content[0].text)['n_projects'] if 'n_projects' in json.loads(r.content[0].text) else json.loads(r.content[0].text))

asyncio.run(main())
"
```
Expected: 打印 coverage JSON（证明 stdio 模式下 plumber 被自动拉起且健康）；进程退出后无残留 Rscript（`pgrep -f plumber.R` 为空）。

**Step 5: 提交**

```bash
git add dromas/mcp/server.py
git commit -m "feat(dromas/mcp): 本地模式自动拉起 plumber 子进程，stdio 零配置"
```

---

### Task 7: smoke test 补本地模式用例 + 计数更新

**Files:**
- Modify: `dromas/mcp/smoke_test.py`

**Step 1: 末尾 print 改计数**

```python
    print("MCP smoke test passed: 15 tools, discovery + browse + pair/batch/advanced/clinical with images")
```

（11 旧 + 4 新 = 15。）

**Step 2: smoke 主流程不变**（它已设 `DROMAS_API_URL` 默认 8787 走远程模式；本地模式由 Task 6 Step 4 的独立脚本覆盖，不塞进同一 smoke 避免端口/R 启动时间抖动）。

**Step 3: 提交**

```bash
git add dromas/mcp/smoke_test.py
git commit -m "test(dromas/mcp): smoke 计数更新至 15 工具"
```

---

### Task 8: deploy 更新（compose + 文档）

**Files:**
- Modify: `dromas/deploy/docker-compose.yml`
- Modify: `dromas/deploy/README.md`

**Step 1: compose 两处**

api.environment 与 mcp.environment 各加（示例值，部署时替换）：

```yaml
      DROMAS_API_KEY: "${DROMAS_API_KEY:-}"
```

（同值透传；空值 = 不启用，行为与现在一致。）

**Step 2: deploy/README.md 补公网部署节**

内容要点（对齐现有 README 风格，简短）：
- 拓扑：TLS 反代（caddy/nginx）→ 同机 8000（web+API 同源）与 8001（MCP）；或反代把 `/mcp` 路径转到 8001，对外单域名。
- 鉴权：导出 `DROMAS_API_KEY`；API 侧 Bearer 校验 + 环回豁免；MCP 侧 Middleware 校验；web 页面经反代注入头或环回访问。
- 本地模式（用户自己机器）：一条 stdio 配置示例（命令 = `dromas/mcp/.venv/bin/python server.py`，env 只需 `DROMAS_DB`/`DROMAS_CTRDB` 与 `DROMAS_MCP_TRANSPORT=stdio`），强调无需手工起 plumber。
- 健康检查端点：`/api/health`。

**Step 3: 提交**

```bash
git add dromas/deploy/docker-compose.yml dromas/deploy/README.md
git commit -m "docs(dromas/deploy): 公网拓扑、API key 配置与本地 stdio 模式说明"
```

---

### Task 9: 两份 README 能力矩阵同步

**Files:**
- Modify: `dromas/README.md`
- Modify: `dromas/mcp/README.md`

**Step 1: `dromas/README.md` 能力矩阵**

- 现有「Drug catalogue」行的 MCP 列由 `—` 改为 `drug_catalog`。
- 新增三行（对齐表格风格）：

| Capability | Web | R | HTTP | MCP |
|---|---|---|---|---|
| Drug response distribution per dataset | Drug Feature tab | `dromas_api_drug_feature()` | `GET /api/drug_feature` | `drug_response_profile` |
| Library overview figures | Browse Data tab | `plotInventory*()` | `GET /api/inventory_plot` | `library_overview` |
| Annotation search | Browse Data tab | `dromas_api_annotations()` | `GET /api/annotations` | `search_annotations` |

- 表格下方 Convention 段补一句：`/api/table_preview` 是测试/调试端点，不对外。

**Step 2: `dromas/mcp/README.md`**

- Tools 表补齐 15 个工具（现有表只列 6 个，已过期）：补 `list_projects`（有）、`database_coverage`、`list_metrics`、`list_tumor_types`、`list_clinical_options`、`cross_dataset_pair`、`batch_screen_advanced` 与 4 个新工具。
- 「Run locally」节改写：本地模式 = 装 R 包 + venv + 一条 stdio 配置（不需要手工起 plumber）；远程模式 = 设 `DROMAS_API_URL`；公网加 `DROMAS_API_KEY`。
- Client configuration 给 stdio 示例：

```json
{
  "mcpServers": {
    "dromas": {
      "command": "/abs/path/dromas/mcp/.venv/bin/python",
      "args": ["server.py"],
      "env": {
        "DROMAS_MCP_TRANSPORT": "stdio",
        "DROMAS_DB": "/abs/path/Input/droma.sqlite",
        "DROMAS_CTRDB": "/abs/path/Input/ctrdb.sqlite"
      }
    }
  }
}
```

**Step 3: 提交**

```bash
git add dromas/README.md dromas/mcp/README.md
git commit -m "docs(dromas): 能力矩阵对齐 15 工具，README 反映双模式"
```

---

### Task 10: 远程模式全量 smoke（含鉴权）

**Files:** 无新文件（验证任务）

**Step 1: 起 API（带 key）+ 跑 smoke**

```bash
cd dromas/Rpackage/DROMAS
R CMD INSTALL . 2>&1 | tail -1
cd ../../../
DROMAS_API_KEY=test123 DROMAS_DB=$PWD/Input/droma.sqlite DROMAS_CTRDB=$PWD/Input/ctrdb.sqlite DROMAS_PORT=8787 nohup Rscript dromas/Rpackage/DROMAS/inst/api/plumber.R > /tmp/dromas-api.log 2>&1 &
sleep 5
cd dromas/mcp
DROMAS_API_URL=http://127.0.0.1:8787 DROMAS_API_KEY=test123 .venv/bin/python smoke_test.py
```
Expected: `MCP smoke test passed: 15 tools ...`

**Step 2: 鉴权负例**

```bash
# 无 key 的 MCP 调 API（模拟外部）: 临时清空 DROMAS_API_KEY 跑 single tool → ToolError 401
DROMAS_API_URL=http://127.0.0.1:8787 .venv/bin/python -c "
from server import list_projects
try:
    list_projects()
    print('FAIL: expected 401')
except Exception as e:
    print('OK:', e)"
```
Expected: `OK: ... 401 ...`（注意：此反例走环回会被豁免——若 200，说明豁免生效，改用 `Host` 头伪造非环回重试，与 Task 5 Step 3 同法）。

**Step 3: 关服务**

```bash
pkill -f 'plumber.R' || true
```

**Step 4: 无验证不提交**（本任务无代码改动；若发现 bug，修复单独提交后重跑）。

---

### Task 11: 全量验证 + 推送

**Step 1: R 测试**

Run: `cd dromas/Rpackage/DROMAS && Rscript -e 'devtools::test()' 2>&1 | tail -5`
Expected: 全部 PASS（plumber.R 只加了 filter，测试不涉鉴权时应全绿；若 CI 有 API 测试需环回豁免覆盖）。

**Step 2: Python 编译**

Run: `cd dromas/mcp && .venv/bin/python -m compileall server.py smoke_test.py`
Expected: 无输出

**Step 3: 本地模式再跑一遍**（Task 6 Step 4 脚本）
Expected: coverage JSON + 无残留进程

**Step 4: 三方推送**

```bash
git push origin main && git push mlab main
```

（biotrainee 不跑 dromas 服务，不推。）

---

## 完成判据

1. `smoke_test.py` 15 工具全过（远程模式）；
2. stdio 本地模式端到端可用（自动拉起 + 退出无残留）；
3. 配 key 时：非环回无 Bearer → 401；环回 → 放行；MCP Middleware 拦截无 key 入站；
4. README 能力矩阵三列无 `—`（分析 + 探索层全部对齐）；
5. AGENTS.md 的四件套链路在新工具上成立（R 函数与 API 端点本就存在，本次补的是壳与矩阵行）。

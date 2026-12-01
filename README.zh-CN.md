<div align="center">

  <img src="droma/docs/assets/droma-logo.png" alt="DROMA" width="112" height="112">

  <h1>DROMA</h1>

  <p><strong>Drug Response Omics association MAp</strong></p>

  <p>面向癌症药物基因组学的统一分析引擎：<br>多组学关联筛选、通路解析与临床响应验证。</p>

  <p>
    <a href="https://droma.webioinfo.top"><strong>网站</strong></a> ·
    <a href="https://droma.webioinfo.top/mcp"><strong>MCP 服务</strong></a> ·
    <a href="https://zenodo.org/records/24709485"><strong>Zenodo 数据</strong></a> ·
    <a href="https://github.com/Webioinfo01/DROMA_DB"><strong>GitHub</strong></a>
  </p>

  <p>
    <a href="https://droma.webioinfo.top"><img src="https://img.shields.io/website?url=https%3A%2F%2Fdroma.webioinfo.top&label=website&style=flat-square" alt="Website status"></a>
    <a href="https://doi.org/10.5281/zenodo.24709485"><img src="https://zenodo.org/badge/DOI/10.5281/zenodo.24709485.svg" alt="DOI"></a>
    <a href="LICENSE"><img src="https://img.shields.io/badge/license-MIT-blue?style=flat-square" alt="MIT License"></a>
    <img src="https://img.shields.io/badge/R-%E2%89%A5%204.3-276DC3?style=flat-square" alt="R >= 4.3">
    <img src="https://img.shields.io/badge/MCP-19%20tools-0EA5E9?style=flat-square" alt="19 MCP tools">
  </p>

  <p><a href="./README.md">English</a> · <strong>简体中文</strong></p>

</div>

---

## 项目概览

DROMA 将药物敏感性与癌细胞系、患者来源细胞、患者来源类器官、患者来源异种移植瘤和临床队列中的分子特征连接起来。用户可以浏览 25 个登记资源，检验药物与分子特征的关联，批量筛选特征，解析通路，并在临床治疗响应数据中考察候选标志物。

项目遵循一条原则：**统计与图形只在一个地方计算**。`droma` R 包是唯一的分析引擎，网页和 MCP 适配器只是同一实现的不同接入层。

## 一个引擎，三个入口

| 入口 | 地址 | 适用场景 |
|---|---|---|
| **R 包** | `library(droma)` | 编程分析、自定义流程和完整函数接口 |
| **网页** | <https://droma.webioinfo.top> | 交互式数据浏览、分析与图形导出 |
| **MCP 服务** | <https://droma.webioinfo.top/mcp> | AI agent 与 MCP 兼容客户端 |

```text
                         ┌────────────────────────────┐
                         │      droma R package       │
                         │  statistics + figures only │
                         └─────────────┬──────────────┘
                                       │
                    ┌──────────────────┴──────────────────┐
                    │                                     │
              direct R calls                        plumber API
                    │                                     │
                    │                     ┌───────────────┴───────────────┐
                    │                     ▼                               ▼
                    │                 Web interface                   MCP adapter
                    │                 browser UI                      AI clients
                    ▼
              R programmers
```

三个入口共享核心分析；R 另提供部分绘图函数。具体覆盖范围见[能力矩阵](droma/README.md#three-interfaces-one-engine)。

| 分析流程 | 可以做什么 |
|---|---|
| 浏览与探索 | 检索数据集、样本注释和药物，比较药物响应分布 |
| 配对分析 | 在单个或多个数据集中，关联药物响应与分子特征或已记录事件 |
| 批量筛选 | 固定药物筛选特征，或固定特征筛选药物，并汇总跨数据集关联 |
| 通路解析 | 分析 GSVA 评分，运行方向性 ORA 或预排序 GSEA |
| 临床验证 | 比较 CTRDB 队列中的响应与非响应患者，并用 ROC 评估区分能力 |

图形支持 PNG、SVG、PDF 导出，同时可下载绘图数据。

## 数据

SQLite 数据库归档在 Zenodo：

**<https://zenodo.org/records/24709485>** · DOI：[10.5281/zenodo.24709485](https://doi.org/10.5281/zenodo.24709485)

| 文件 | 内容 | 大小 |
|---|---|---:|
| [`droma.sqlite`](https://zenodo.org/records/24709485/files/droma.sqlite?download=1) | 统一整理的药物基因组学测量、药物与样本注释、响应标签和 25 个登记资源 | 2.63 GB |
| [`ctrdb.sqlite`](https://zenodo.org/records/24709485/files/ctrdb.sqlite?download=1) | 46 个临床队列的治疗注释表达矩阵 | 466 MB |
| [`pathway.sqlite`](https://zenodo.org/records/24709485/files/pathway.sqlite?download=1) | 12 个表达项目、6 个 MSigDB 2026.1 集合的预计算 GSVA 评分 | 573 MB |

归档还包含数据库结构、校验和、溯源信息和补充资源清单。下载命令与 SHA-256 校验值见 [`Input/README.md`](Input/README.md)。

### 尺度口径

- `*_drug_auc` 是 0–1 的归一化活力 AUC，**数值越低越敏感**。
- `*_drug_ic50_log10` 是 `log10(IC50 / µM)`，**数值越低越敏感**。
- AUC 与 log10 IC50 量纲不同，分开分析，不能混用。
- 表达尺度随来源不同；z-score 矩阵在表名中标注，不能逆转为绝对表达。
- GSVA 评分无量纲。

跨研究比较前请先核对来源记录。

## 快速开始

### 直接使用线上服务

无需安装：

- **网页：** <https://droma.webioinfo.top>
- **MCP：** <https://droma.webioinfo.top/mcp>
- **健康检查：** <https://droma.webioinfo.top/api/health>

在 MCP 客户端中加入公开端点：

```json
{
  "mcpServers": {
    "droma": {
      "url": "https://droma.webioinfo.top/mcp"
    }
  }
}
```

### 本地运行

先克隆仓库，再从仓库根目录运行后续命令：

```bash
git clone https://github.com/Webioinfo01/DROMA_DB.git
cd DROMA_DB
```

需要 R 4.3 及以上版本、Python 3.11 及以上版本，以及安装 R 包所需的 C/C++ 编译器。

1. 按 [`Input/README.md`](Input/README.md) 将三个 SQLite 文件下载到 `Input/`。
2. 安装 R 依赖和 R 包：

   ```bash
   Rscript -e 'install.packages("remotes", repos = "https://cloud.r-project.org"); remotes::install_deps("droma/Rpackage/droma", dependencies = NA, repos = "https://cloud.r-project.org")'
   bash droma/scripts/install-r-package.sh
   ```

3. 安装 API 依赖，准备内置基因集：

   ```bash
   Rscript -e 'install.packages(c("plumber", "pkgload", "jsonlite", "msigdbr"), repos = "https://cloud.r-project.org")'
   Rscript droma/scripts/make-msigdb-gmt.R
   ```

   GMT 文件默认写入 `Input/others/gene/msigdb/`。富集分析和按需计算通路评分所需的可选依赖见[技术 README](droma/README.md#optional-analysis-packages)。

4. 创建 MCP 适配器的 Python 环境：

   ```bash
   python3 -m venv droma/mcp/.venv
   droma/mcp/.venv/bin/pip install -r droma/mcp/requirements.txt
   ```

5. 启动本地服务栈：

   ```bash
   bash droma/scripts/dev-stack.sh start
   ```

默认本地地址：

| 服务 | 地址 |
|---|---|
| 网页 + API | <http://127.0.0.1:8760/> |
| MCP | <http://127.0.0.1:8001/mcp> |
| 服务面板 | <http://127.0.0.1:8010/> |

配置、测试、指标、分析细节与排错见[技术 README](droma/README.md)。

### 在 R 中分析

```r
library(droma)

con <- droma_connect("Input/droma.sqlite")
result <- analyzeDrugOmicPair(
  con, "CCLE", "CACNA1H", "Paclitaxel", metric = "auc"
)
result$data
plotCorrelation(result$pairs$CCLE)
DBI::dbDisconnect(con)
```

## 仓库结构

```text
.
├── Input/
│   └── README.md             # 数据下载与校验说明
├── droma/
│   ├── Rpackage/droma/       # R 引擎、plumber API 与网页资源
│   ├── mcp/                  # MCP 适配器
│   ├── admin/                # 私有服务监控台
│   ├── deploy/               # Docker 与裸机部署
│   ├── docs/                 # 设计文档与函数地图
│   └── scripts/              # 本地服务栈、测试与工具
├── CITATION.cff
├── LICENSE
├── README.md
└── README.zh-CN.md
```

## 文档

| 文档 | 内容 |
|---|---|
| [技术 README](droma/README.md) | 架构、能力矩阵、分析方法、指标、测试与排错 |
| [MCP README](droma/mcp/README.md) | 19 个工具、本地/远程模式与客户端配置 |
| [部署 README](droma/deploy/README.md) | Docker 与公开服务拓扑 |
| [服务器 runbook](droma/deploy/server/README.md) | 实验服务器的 systemd 裸机部署 |
| [管理台 README](droma/admin/README.md) | 私有服务监控台 |
| [数据说明](Input/README.md) | Zenodo 下载、校验和与尺度口径 |

## 引用

引用数据：

> Peng, Yuzhong. (2026). *DROMA database snapshot (2026-12-01): pharmacogenomics, clinical expression and pathway scores* [Data set]. Zenodo. <https://doi.org/10.5281/zenodo.24709485>

引用软件请使用 [`CITATION.cff`](CITATION.cff) 中的元数据。

## 许可

代码采用 [MIT License](LICENSE)。复用的数据集与基因集保留其来源许可；再分发衍生数据前请查看 Zenodo 记录和上游提供方条款。

---

<div align="center">
  Built and maintained by <a href="https://github.com/Webioinfo01">Webioinfo01</a> ·
  <a href="https://droma.webioinfo.top">droma.webioinfo.top</a>
</div>

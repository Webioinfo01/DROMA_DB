<div align="center">

  <img src="droma/docs/assets/droma-logo.png" alt="DROMA" width="112" height="112">

  <h1>DROMA</h1>

  <p><strong>Drug Response Omics association MAp</strong></p>

  <p>One analysis engine for cancer pharmacogenomics, multi-omics association screening,<br>pathway interpretation and clinical response validation.</p>

  <p>
    <a href="https://droma.webioinfo.top"><strong>Website</strong></a> ·
    <a href="https://droma.webioinfo.top/mcp"><strong>MCP service</strong></a> ·
    <a href="https://zenodo.org/records/24709485"><strong>Zenodo data</strong></a> ·
    <a href="https://github.com/Webioinfo01/DROMA_DB"><strong>GitHub</strong></a>
  </p>

  <p>
    <a href="https://droma.webioinfo.top"><img src="https://img.shields.io/website?url=https%3A%2F%2Fdroma.webioinfo.top&label=website&style=flat-square" alt="Website status"></a>
    <a href="https://doi.org/10.5281/zenodo.24709485"><img src="https://zenodo.org/badge/DOI/10.5281/zenodo.24709485.svg" alt="DOI"></a>
    <a href="LICENSE"><img src="https://img.shields.io/badge/license-MIT-blue?style=flat-square" alt="MIT License"></a>
    <img src="https://img.shields.io/badge/R-%E2%89%A5%204.3-276DC3?style=flat-square" alt="R >= 4.3">
    <img src="https://img.shields.io/badge/MCP-19%20tools-0EA5E9?style=flat-square" alt="19 MCP tools">
  </p>

  <p><a href="./README.zh-CN.md">Chinese</a> · <strong>English</strong></p>

</div>

---

## Overview

DROMA connects drug sensitivity with molecular profiles across cancer cell lines, patient-derived cells, patient-derived organoids, patient-derived xenografts and clinical cohorts. Browse 25 registered resources, test drug–feature associations, screen molecular features, interpret pathways and compare biomarkers with clinical treatment response.

The project is built around one rule: **statistics and figures are computed in one place**. The `droma` R package is the only analysis engine; the web interface and the MCP adapter are transport shells around the same implementation.

## One engine, three interfaces

| Interface | Entry point | Best for |
|---|---|---|
| **R package** | `library(droma)` | Programmatic analysis, custom workflows and the full function surface |
| **Web interface** | <https://droma.webioinfo.top> | Interactive data browsing, analysis and figure export |
| **MCP service** | <https://droma.webioinfo.top/mcp> | AI agents and MCP-compatible clients |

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

The three interfaces share the core analyses. R also provides additional plotting functions; see the [capability matrix](droma/README.md#three-interfaces-one-engine) for coverage.

| Workflow | What you can do |
|---|---|
| Browse and explore | Search datasets, sample annotations and drugs; compare response distributions |
| Pair analysis | Relate response to a molecular feature or recorded event within or across datasets |
| Batch screening | Screen features for one drug, or drugs for one feature; pool associations across datasets |
| Pathway interpretation | Analyze GSVA scores and run directional ORA or pre-ranked GSEA |
| Clinical validation | Compare responders and non-responders in CTRDB cohorts and assess ROC discrimination |

Export figures as PNG, SVG or PDF, together with the data used to draw them.

## Data

The SQLite databases are archived on Zenodo:

**<https://zenodo.org/records/24709485>** · DOI: [10.5281/zenodo.24709485](https://doi.org/10.5281/zenodo.24709485)

| File | Contents | Size |
|---|---|---:|
| [`droma.sqlite`](https://zenodo.org/records/24709485/files/droma.sqlite?download=1) | Harmonized pharmacogenomic measurements, drug/sample annotations, response labels and 25 registered resources | 2.63 GB |
| [`ctrdb.sqlite`](https://zenodo.org/records/24709485/files/ctrdb.sqlite?download=1) | Treatment-annotated clinical expression matrices for 46 cohorts | 466 MB |
| [`pathway.sqlite`](https://zenodo.org/records/24709485/files/pathway.sqlite?download=1) | Precomputed GSVA scores for 12 expression projects across six MSigDB 2026.1 collections | 573 MB |

The archive also includes schemas, checksums, provenance and supplementary inventory tables. Download instructions and SHA-256 checksums are in [`Input/README.md`](Input/README.md).

### Scale conventions

- `*_drug_auc` is normalized viability AUC on a 0–1 scale. **Lower = more sensitive.**
- `*_drug_ic50_log10` is `log10(IC50 / µM)`. **Lower = more sensitive.**
- AUC and log10 IC50 have different units and are analyzed separately.
- Expression scales vary by source. Z-score matrices are labelled in their table names and cannot be converted back to absolute expression.
- GSVA scores are dimensionless.

## Quick start

### Use the hosted service

No installation is required:

- **Web:** <https://droma.webioinfo.top>
- **MCP:** <https://droma.webioinfo.top/mcp>
- **Health:** <https://droma.webioinfo.top/api/health>

Add the public MCP endpoint to an MCP-compatible client:

```json
{
  "mcpServers": {
    "droma": {
      "url": "https://droma.webioinfo.top/mcp"
    }
  }
}
```

### Run locally

Clone the repository, then run the following commands from its root:

```bash
git clone https://github.com/Webioinfo01/DROMA_DB.git
cd DROMA_DB
```

Use R 4.3 or newer, Python 3.11 or newer and a C/C++ compiler for the R package.

1. Download the three SQLite files into `Input/` as described in [`Input/README.md`](Input/README.md).
2. Install the R dependencies and the package:

   ```bash
   Rscript -e 'install.packages("remotes", repos = "https://cloud.r-project.org"); remotes::install_deps("droma/Rpackage/droma", dependencies = NA, repos = "https://cloud.r-project.org")'
   bash droma/scripts/install-r-package.sh
   ```

3. Install the API dependencies and prepare the built-in gene sets:

   ```bash
   Rscript -e 'install.packages(c("plumber", "pkgload", "jsonlite", "msigdbr"), repos = "https://cloud.r-project.org")'
   Rscript droma/scripts/make-msigdb-gmt.R
   ```

   This creates GMT collections under `Input/others/gene/msigdb/`. Optional enrichment and on-demand pathway dependencies are listed in the [technical README](droma/README.md#optional-analysis-packages).

4. Create the Python environment for the MCP adapter:

   ```bash
   python3 -m venv droma/mcp/.venv
   droma/mcp/.venv/bin/pip install -r droma/mcp/requirements.txt
   ```

5. Start the local stack:

   ```bash
   bash droma/scripts/dev-stack.sh start
   ```

Default local endpoints:

| Service | URL |
|---|---|
| Web + API | <http://127.0.0.1:8760/> |
| MCP | <http://127.0.0.1:8001/mcp> |
| Service panel | <http://127.0.0.1:8010/> |

See the [technical README](droma/README.md) for configuration, tests, metrics, analysis details and troubleshooting.

### Analyze in R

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

## Repository layout

```text
.
├── Input/
│   └── README.md             # data download and verification guide
├── droma/
│   ├── Rpackage/droma/       # R engine, plumber API and web assets
│   ├── mcp/                  # MCP adapter
│   ├── admin/                # private service-monitoring console
│   ├── deploy/               # Docker and bare-metal deployment
│   ├── docs/                 # design notes and function map
│   └── scripts/              # local stack, tests and utilities
├── CITATION.cff
├── LICENSE
├── README.md
└── README.zh-CN.md
```

## Documentation

| Document | Purpose |
|---|---|
| [Technical README](droma/README.md) | Architecture, capability matrix, analysis methods, metrics, tests and troubleshooting |
| [MCP README](droma/mcp/README.md) | All 19 tools, local/remote modes and client configuration |
| [Deployment README](droma/deploy/README.md) | Docker and public-service topology |
| [Server runbook](droma/deploy/server/README.md) | Bare-metal systemd deployment on the lab server |
| [Admin README](droma/admin/README.md) | Private monitoring console |
| [Data guide](Input/README.md) | Zenodo downloads, checksums and scale conventions |

## Citation

For the dataset:

> Peng, Yuzhong. (2026). *DROMA database snapshot (2026-12-01): pharmacogenomics, clinical expression and pathway scores* [Data set]. Zenodo. <https://doi.org/10.5281/zenodo.24709485>

For the software, use the metadata in [`CITATION.cff`](CITATION.cff).

## License

The code is released under the [MIT License](LICENSE). Reused datasets and gene sets retain their source-specific terms; see the Zenodo record and the upstream providers before redistributing derived data.

---

<div align="center">
  Built and maintained by <a href="https://github.com/Webioinfo01">Webioinfo01</a> ·
  <a href="https://droma.webioinfo.top">droma.webioinfo.top</a>
</div>

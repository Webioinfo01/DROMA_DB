# Three-way parity: capability alignment + MCP dual mode + single-server deployment

Date: 2026-11-23
Status: approved (design finalized, pending implementation)
Scope: shell layer (MCP adapter, API layout, deployment, documentation); the droma compute engine is untouched

## First principles

The essence of the system is answering "drug × omics" association questions. The user workflow has five steps:
orient (what is in the database) → discover (drugs/features/datasets) → explore (what this drug looks like in the database) →
analyze (E/E+/F/F+/G) → inspect (annotations, library-level plots).

Three iron rules:

1. **Single engine**: every number is computed exactly once, in the droma R package. web, MCP, and the R session are three
   shells over the same engine, so the numbers cannot diverge.
2. **The criterion for capability alignment is "the questions users will ask", not endpoint mirroring**. The web dropdown
   cascade endpoints (pair_sides/pair_selection/feature_catalog/clinical_features) have their MCP-side equivalent in
   legal values listed in tool docstrings + list\_\* discovery tools + server-side validation errors, not in mirrored
   endpoints. Every MCP tool is a permanent context cost for the AI session.
3. **R is the complete feature surface**: R users directly get the analysis functions + plot functions (`plot*(x)`
   consuming the analysis return value), which is already the most complete side. The bulk of alignment work is always
   adding to web/MCP, never adding to R.

## Three-layer structure (existing fact, continued by this design)

```
Upper-layer R functions (≈ the role of droma_R)
├─ analyzeDrugOmicPair()      → web Pair tab      / MCP drug_omic_pair
├─ analyzeDrugOmicCross()     → web Cross tab     / MCP cross_dataset_pair
├─ batchScreen()/Advanced()   → web Batch         / MCP batch_screen(_advanced)
├─ analyzeClinicalDrugResponse() → web Clinical   / MCP clinical_validate
├─ plotCorrelation(x)/forest/volcano/roc …  ← consumes the analysis return value directly
└─ Exploration layer: droma_api_drug_catalog / drug_feature(+_plot) /
   inventory_plot / annotations          ← present in web, missing in MCP (filled in by this design)
```

## A. MCP capability alignment (add 4 exploration-layer tools)

All are thin wrappers over existing GET endpoints; the adapter adds no statistics:

| New tool | Endpoint | Returns |
|---|---|---|
| `drug_catalog(query, project, metric, limit, offset, sort)` | `/api/drugs` | Drug name search + per-library counts (the AI side currently has no drug discovery path at all — the most fatal gap) |
| `drug_response_profile(drug, metric, project, tumor_type, data_type)` | `/api/drug_feature` | Per-dataset n_samples/n_measured + distribution plot (datasets view). Does not return the per-sample table (token cost) |
| `library_overview(view, top)` | `/api/inventory_plot` | Five views: matrix/counts/sample_overlap/drug_overlap/moa |
| `search_annotations(kind, query, project, tumor_type, limit, offset)` | `/api/annotations` | Sample/drug annotation queries |

- `drug_response_profile` carries the datasets-view plot of `_plot` (rendered in R; plot and counts come from the same source).
- Analysis tool docstrings get a "see drug_catalog" cross-reference.
- `table_preview` is explicitly a test/debug endpoint, noted in the documentation, and not exposed to MCP.

## B. MCP dual mode

One `server.py`, selecting the mode from environment variables, sharing all tool implementations:

- **Local mode (default, stdio)**: the MCP process automatically spawns a plumber child process (R package already
  installed, `Rscript system.file("api/plumber.R", package="droma")`, random
  port, DB paths from `DROMA_DB`/`DROMA_CTRDB`), which exits with the MCP process.
  The user only needs: the R package installed + a sqlite database + one stdio command configured in the MCP client.
  A dependency health check (`/api/health` polling) confirms the child process is ready.
- **Remote mode (http, server)**: when `DROMA_API_URL` is set, connect directly to the remote API,
  with behavior identical to today.

Mode decision: `DROMA_API_URL` set → remote; otherwise → spawn locally. fastmcp 4.x
switches with one line, `mcp.run(transport=...)`.

## C. Single-server deployment (web + API + MCP)

A single plumber process already serves both web and API (`pr_static`), and docker-compose is already
api+mcp. The optimization converges on three points:

1. **Unified entry**: expose only 8000 externally (web+API from the same origin); MCP goes on 8001 or a reverse-proxy
   subpath `/mcp` (the deployment docs spell out both equivalent options).
2. **Security**: environment variable `DROMA_API_KEY` (same value for API and MCP). On the API side a
   plumber filter validates `Authorization: Bearer` (local loopback exempt); on the MCP side a
   fastmcp Middleware validates and forwards. Mandatory for public deployments.
3. **Deployment docs**: `deploy/README.md` gains the public topology (caddy/nginx TLS termination →
   8000 web+API, 8001 MCP), auth configuration, and health checks.

## D. Documentation sync mechanism (to prevent renewed drift)

The anchor against drift is the README capability matrix: **adding a feature must fill in all three columns at once**. Concretely:

- `droma/README.md` capability matrix is the single authoritative table; add 4 rows, fill the MCP column, delete "—".
- `droma/mcp/README.md` tool table brought up to date (the current table is stale: it lists 6 of the actual 11).
- The rule goes into AGENTS.md (see below): **a new capability = R function + API endpoint + web or
  MCP exposure + README matrix row, in the same commit**; when a feature is added on either the web or the MCP side, the other side
  must be evaluated for sync.

## Implementation order

1. server.py: the 4 new tools + docstring cross-references
2. server.py: local stdio mode (spawn plumber child process + health check)
3. plumber filter + MCP Middleware: API key
4. deploy/README.md: public topology + auth; add DROMA_API_KEY to docker-compose
5. Sync both READMEs; add a "three-way parity" section to AGENTS.md
6. smoke_test.py: add assertions for the 4 new tools (including local-mode end to end)
7. Full verification: compileall + R testthat + local-mode smoke + remote-mode smoke
8. Commit and push (batched, one topic per commit)

## Explicitly out of scope

- Do not mirror web dropdown cascade endpoints into MCP (pair_sides/pair_selection/feature_catalog/clinical_features)
- Do not expose table_preview to MCP
- GSVA/enrichment/priority (v2 debt, unrelated to alignment)
- web UI redesign (this design only guarantees capability equivalence, not interaction changes)

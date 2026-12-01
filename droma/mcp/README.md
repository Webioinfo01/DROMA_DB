# droma MCP server

DROMA (Drug Response Omics association MAp). Stateless MCP adapter in front of
the droma plumber API. It only forwards
requests and formats responses; all statistics and figures are produced by the
`droma` R package.

## Tools

| Tool | Purpose |
|---|---|
| `list_projects()` | projects, dataset type, sample/drug counts, metrics, omics layers, the scale each omics is stored on, and the CTRDB cohorts (tumor type, treatment, R/NR counts, scale) |
| `list_metrics(project)` | the drug sensitivity metrics of one project and their direction |
| `list_tumor_types(project)` | tumor types annotated in one project |
| `list_features(project, feature_type, query, limit)` | gene / protein / event / gene-set id search |
| `list_gene_sets(collection, query, limit)` | collections with set counts, or the sets inside one collection |
| `gene_set_genes(collection, set)` | member genes of one set |
| `save_gene_set(name, genes, description)` | save typed genes as a reusable collection |
| `enrich(collection, method, ora_direction, source, ranking, genes, universe)` | directional ORA lollipops / GSEA running-score plots, from a screen or a pasted ranking |
| `list_clinical_options()` | drugs and tumor types available in the CTRDB clinical layer |
| `database_coverage()` | database-wide counts: deduplicated samples, drugs, response samples, datasets |
| `drug_catalog(query, project, metric, limit, offset, sort)` | drug name search with per-dataset counts |
| `drug_response_profile(drug, metric, project, tumor_type, data_type, view, highlight)` | response distribution across datasets, or within one dataset by tumor type, subtype, gender or age |
| `library_overview(view, top)` | whole-library figures: coverage matrix, counts, sample/drug overlap, MOA, tumor types |
| `search_annotations(kind, query, project, tumor_type, limit, offset, order, order_dir)` | sample or drug annotation lookup |
| `drug_omic_pair(project, drug, feature, metric, feature_type, tumor_type, zscore, surface, include_samples)` | E group: per-dataset estimates and confidence intervals, Fisher-z meta, scatter/forest plots, and optional tested sample rows; event types compare drug response by recorded event status |
| `cross_dataset_pair(drug_projects, omic_projects, drug, feature, ...)` | E+ group: compare datasets, return raw `p` and BH-adjusted `q` for studies used in pooling, and draw grid and forest plots |
| `batch_screen(project, drug, feature_type, metric, p_threshold, ..., use_q)` | F group: screen features or drugs and draw a volcano plot. `features` screens an explicit list. |
| `batch_screen_advanced(drug_projects, omic_projects, ..., use_q)` | F+ group: screen the anchor across dataset pairs and pool per item. Items testable in one dataset appear in `single_hits`. |
| `clinical_validate(drug, feature, tumor_type, normalization)` | G group: CTRDB validation with the AUROC forest, per-cohort violin/box/sample distributions and within-cohort ROC curves with 95% CIs |

## Choosing a tool

Discover names with `list_projects`, `drug_catalog` and `list_features` before
analysing a pair. Use `cross_dataset_pair` for separate drug-response and omics
datasets. `drug_omic_pair.project` accepts one project or a list.

Start a screen with an explicit `features` list or a small `max_features`.
Prefer `use_q=true` when testing many hypotheses. Both screen tools report
`n_returned` and `truncated`: `top_hits` is a preview when `truncated=true`.
Use `top_n=0` for the complete tested table. `batch_screen_advanced` also
reports `n_single_returned` and `single_truncated` for its one-dataset rows.
When a screen produces no rows, `reason` carries the engine's explanation.

On the public server, `batch_screen`, `batch_screen_advanced` and
`cross_dataset_pair` submit to the same FIFO queue as the website. One
screen runs and at most twenty wait. Every source IP has two unfinished
slots and ten new screens per rolling minute, shared across both interfaces;
users on the same NAT share the quota. Only the submitting client can
cancel its task. Identical submissions from that client reuse its active
task. A full queue or quota returns a clear error; do not retry in a loop.

The server's execution budget is 600 s per screen; Advanced yields between
slices, while Single Batch and Cross compute one slice. Native code without
R interrupt checks may overrun until it returns. The adapter also bounds
queueing plus execution by `DROMA_MCP_QUEUE_WAIT` (default 600 s) and cancels
its unfinished task on expiry. Use fewer datasets or `max_features` for an
exploratory run. Direct synchronous screening/enrichment HTTP routes refuse
work while queued screens are active and have a 120 s R execution budget.

For enrichment, pass the screen parameters in `source` so the R engine uses
the full ranking. For clinical validation, discover drugs and tumor types
with `list_clinical_options` and use `clinical_validate`.

`drug_omic_pair` pairs one drug dataset with an omics dataset from another
project through `omic_project`. For an event feature (mutation, fusion) the
engine reads one project's event table, so `omic_project` with several
`project` values is refused; use `cross_dataset_pair` for that comparison.

Tool schemas list closed choices (metrics, feature types, views, formats)
and numeric bounds. Invalid choices fail before an API request. Values the
R API used to clamp or accept silently now fail the same way:
`drug_catalog.limit` above 500, `search_annotations.limit` above 1000,
`min_samples` below 3, `label_top` above 10, more than 20 `labels`.
All tools carry `readOnlyHint=true` except `save_gene_set`, which writes a
collection and is marked destructive: saving again under an existing custom
name replaces it.

## Figures and source data

All eight plotting tools share these optional arguments:

| Argument | Default | Behaviour |
|---|---|---|
| `format` | `"png"` | `"png"`: inline image; `"svg"` / `"pdf"`: embedded file resource with the correct MIME type |
| `include_plots` | `true` | Set `false` to omit image/file content and reduce the MCP response size. The R API may still render figures. |
| `include_plot_data` | `false` | Set `true` to add `plot_data`, keyed by figure name. These are source rows, independent of the `top_n` summary limit. Large plots can return many rows. |

The first content block is a JSON summary. Its `figures` manifest names each
figure and gives its `format`, `mime_type` and `content_index`, the figure's
zero-based position in the tool's content array. Index 0 is the summary, so
the first figure is at index 1. Missing figures are omitted. With
`include_plots=false` the manifest is empty; source data can still be
requested with `include_plot_data=true`.

SVG/PDF resources embed base64 file bytes in `resource.blob`. A client can
decode and save them; rendering or a Save button depends on the client.
Their `droma://figures/...` URIs identify the embedded content, **not download
URLs**. The adapter does not save files or expose a file server.

Cross-dataset `plot_data.grid` contains the same rows as the web CSV:
`dataset`, `sample`, `feature`, `drug` for continuous features; `dataset`,
`sample`, `group`, `drug` for events. The adapter reshapes the API's `pairs`
without recalculating statistics. Other source tables come directly from R.

Examples of tool arguments:

```json
{
  "project": ["CCLE", "GDSC2"],
  "drug": "Paclitaxel",
  "feature": "CACNA1H",
  "format": "svg",
  "include_plot_data": true
}
```

This `drug_omic_pair` call returns vector figures and their source rows.
For a compact `batch_screen` result:

```json
{
  "project": "CCLE",
  "drug": "Paclitaxel",
  "features": ["ABCB1", "CACNA1H", "TP53"],
  "use_q": true,
  "include_plots": false,
  "top_n": 0
}
```

## Metric semantics

`metric` is `"auc"` (default) or `"log10_ic50"`. The database stores IC50
already on the log10 scale (`<project>_drug_ic50_log10`), so no second
transform is applied. **For both metrics, lower values mean greater
sensitivity.** `log10_ic50` also reports censoring flags (`none`, `right`,
`left`, `interp`, `extrapolated_high`, `conflict`); the adapter keeps every
pair by default so a truncated IC50 is never silently treated as measured.

`drug_omic_pair(include_samples=true)` adds the tested sample rows, tumor
annotations where available and IC50 flags. The default response omits the
rows to keep it compact. Its per-dataset Spearman 95% interval is an
approximate Fisher-z interval and is unavailable for n ≤ 3 or perfect rho;
event results use the `effsize` Cliff's delta interval. P-values are unadjusted.

## Figure surface

Both batch tools use raw p-values by default. Set `use_q=true` to apply
`p_threshold` to BH-adjusted q-values and use q for the volcano axis. Pass
`source.use_q=true` to `enrich` to use the same cutoff for ORA.

Figures returned by the tools are rendered by the R package on a white
background (`surface: "light"`, the default). `drug_omic_pair` and
`batch_screen` also accept `surface: "dark"`, which renders the figure in the
front page card's visual language (transparent background, light green
palette, density contours for a continuous pair, beeswarm + half violin for
an event pair). The figure carries no title in this mode; the tool's text
block already names the drug and feature. The numbers are identical either
way.

`drug_omic_pair` also accepts `surface: "card"`: the same card layout as
`"dark"` with dark marks for the white card on the warm band (blue points,
coral density). `batch_screen` does not: a volcano has no card layout.

## Two modes

The server picks its backend from the environment:

| Mode | Trigger | Behaviour |
|---|---|---|
| **Local** (default) | `DROMA_API_URL` unset | The server starts the plumber API itself on a loopback port and stops it on exit. In a checkout it runs that checkout's `inst/api/plumber.R`, which loads the source tree; elsewhere the droma R package must be installed. Nothing else to launch. |
| **Remote** | `DROMA_API_URL` set | The server talks to an existing API (your server, or a colleague's). |

Both modes expose the same 19 tools.

## Run locally

```bash
# One-time setup
cd droma/mcp
python3 -m venv .venv
.venv/bin/pip install -r requirements.txt
```

Local mode — the MCP server starts the API by itself:

```bash
DROMA_DB=$PWD/../../Input/droma.sqlite \
DROMA_CTRDB=$PWD/../../Input/ctrdb.sqlite \
DROMA_MCP_TRANSPORT=stdio \
.venv/bin/python server.py
```

Remote mode — point it at a running API:

```bash
DROMA_API_URL=http://127.0.0.1:8000 .venv/bin/python server.py
```

The MCP endpoint in remote mode is `http://127.0.0.1:8001/mcp` (streamable
HTTP). Set `DROMA_MCP_TRANSPORT=stdio` for stdio-based clients.

## Client configuration

Local (stdio, no service to start):

```json
{
  "mcpServers": {
    "droma": {
      "command": "/abs/path/droma/mcp/.venv/bin/python",
      "args": ["/abs/path/droma/mcp/server.py"],
      "env": {
        "DROMA_MCP_TRANSPORT": "stdio",
        "DROMA_DB": "/abs/path/Input/droma.sqlite",
        "DROMA_CTRDB": "/abs/path/Input/ctrdb.sqlite"
      }
    }
  }
}
```

Remote (HTTP):

```json
{
  "mcpServers": {
    "droma": {
      "url": "http://127.0.0.1:8001/mcp"
    }
  }
}
```

## Authentication

Set `DROMA_API_KEY` to require a shared secret. The server then sends
`Authorization: Bearer <key>` to the API and rejects inbound calls that
carry no valid key (stdio clients are unaffected — they have no network
surface). See `../deploy/README.md` for the public deployment topology.

## Test

```bash
# protocol and output contracts (no API or database needed)
.venv/bin/python -m pytest test_server.py -q

# remote mode (needs a running API)
DROMA_API_URL=http://127.0.0.1:8000 .venv/bin/python smoke_test.py

# local mode (spawns its own API from the checkout, or from the installed
# package when there is no checkout next to the adapter)
DROMA_DB=... DROMA_CTRDB=... .venv/bin/python local_smoke_test.py
```

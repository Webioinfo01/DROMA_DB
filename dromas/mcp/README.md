# DROMAS MCP server

Stateless MCP adapter in front of the DROMAS plumber API. It only forwards
requests and formats responses; all statistics and figures are produced by the
`DROMAS` R package.

## Tools

| Tool | Purpose |
|---|---|
| `list_projects()` | projects, dataset type, sample/drug counts, metrics, omics layers |
| `database_coverage()` | database-wide counts: deduplicated samples, drugs, response samples, datasets |
| `list_features(project, feature_type, query, limit)` | gene / protein / drug id search |
| `drug_omic_pair(project, drug, feature, metric, feature_type, tumor_type, zscore)` | E group: Spearman per dataset + Fisher-z meta + scatter & forest plots |
| `batch_screen(project, drug, feature_type, metric, p_threshold, effect_threshold, max_features, top_n)` | F group: genome-wide screen + volcano plot |
| `clinical_validate(drug, feature, tumor_type, normalization)` | G group: CTRDB cohort validation + ROC & box plots |

## Metric semantics

`metric` is `"auc"` (default) or `"log10_ic50"`. The database stores IC50
already on the log10 scale (`<project>_drug_ic50_log10`), so no second
transform is applied. **For both metrics, lower values mean greater
sensitivity.** `log10_ic50` also reports censoring flags (`none`, `right`,
`left`, `interp`, `extrapolated_high`, `conflict`); the adapter keeps every
pair by default so a truncated IC50 is never silently treated as measured.

## Run locally

```bash
# 1) API (from the repository root)
DROMAS_DB=$PWD/Input/droma.sqlite \
DROMAS_CTRDB=$PWD/Input/ctrdb.sqlite \
DROMAS_PORT=8000 \
Rscript dromas/Rpackage/DROMAS/inst/api/plumber.R

# 2) MCP adapter
cd dromas/mcp
python3 -m venv .venv
.venv/bin/pip install -r requirements.txt
DROMAS_API_URL=http://127.0.0.1:8000 .venv/bin/python server.py
```

The MCP endpoint is `http://127.0.0.1:8001/mcp` (streamable HTTP). Set
`DROMAS_MCP_TRANSPORT=stdio` for stdio-based clients.

## Client configuration

```json
{
  "mcpServers": {
    "dromas": {
      "url": "http://127.0.0.1:8001/mcp"
    }
  }
}
```

## Test

```bash
DROMAS_API_URL=http://127.0.0.1:8000 .venv/bin/python smoke_test.py
```

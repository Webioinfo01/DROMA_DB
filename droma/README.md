# droma module

DROMA (Drug Response Omics association MAp) — single-package drug–omic
analysis stack: one engine, three interfaces.

```
              ┌──────────────────────────────────────────────────┐
              │      droma R package = the only engine           │
              │   analyzeDrugOmicPair · batchScreen(Advanced)    │
              │   analyzeClinicalDrugResponse · plot*()          │
              │   every statistic and every figure is computed   │
              │   here, exactly once                             │
              └────────────────────┬─────────────────────────────┘
        direct library call        │        droma_api_* wrappers
              │                    │        + plumber routes
              ▼                    ▼
      ┌──────────────┐    ┌─────────────────┐
      │ R programmer │    │  plumber API    │
      │ library(     │    │  GET/POST JSON  │
      │   droma)     │    └───┬─────────┬───┘
      │ full surface,│        │         │
      │ no shell     │        ▼         ▼
      │ needed       │  ┌──────────┐  ┌──────────────────────┐
      └──────────────┘  │ web page │  │ MCP adapter (fastmcp)│
                        │ browser  │  │ 19 tools, pure       │
                        │ human    │  │ forwarding, AI agent │
                        └──────────┘  └──────────────────────┘
```

The R package is the only place where statistics and figures are computed. The
API, the browser page and the MCP adapter are transport shells, so a number
shown in the web UI and the same number returned to an MCP client cannot
diverge. Each interface is tuned for its audience:

| Audience | Entry point | Experience |
|---|---|---|
| R user | `library(droma)` | talks to the engine directly; full feature surface, programmable |
| Browser user | `http://<host>:8000` | all 20 capabilities as interactive pages, zero install |
| AI user, own machine | one stdio MCP config | local mode: the MCP server spawns plumber itself, stops it on exit |
| AI user, remote | `https://<host>/mcp` + Bearer key | your server computes; the agent only asks |

## Three interfaces, one engine

Each interface is tuned for its audience but exposes the same capability set,
so nothing is web-only or MCP-only:

| Capability | Web (interactive) | R (programmers) | HTTP | MCP (AI clients) |
|---|---|---|---|---|
| Inventory: projects, metrics, feature types | Data browser tab | `droma_api_projects()` / `droma_api_metrics()` | `GET /api/projects`, `/api/metrics` | `list_projects`, `list_metrics` |
| Dataset display name (the three CMP projects read `CMP (Broad)` / `CMP (Sanger)` / `CMP (PDO)`; the id stays the wire format, and either spelling works as input) | every dataset name in a table, a dropdown or a figure | `droma_project_label()` / `droma_project_labels()` | `project_label` in `GET /api/projects` | `label` in `list_projects` |
| Stored scale of every omics table (log2(TPM+1) / z-score / 0-1 fraction / log2 ratio / microarray), CTRDB cohort tally included | Dataset inventory "Omics data" column, written as `mRNA expression (z-score)` | `droma_feature_scale("LICOB_mRNA_zscore")` | `feature_scales` in `GET /api/projects` | `feature_scales` in `list_projects` |
| CTRDB cohorts listed beside the model datasets (tumor type, treatment, samples, R/NR counts, per-cohort scale like `log2(CPM+1)`) | Dataset inventory "Clinical cohorts (CTRDB)" section, one row per cohort | `droma_ctrdb_cohort_info(con, ctrdb)` | `cohorts` in `GET /api/projects` | `cohorts` in `list_projects` |
| Gene-set collections (built-in MSigDB, pasted genes, uploaded or pasted GMT) | Gene set picker + Add dialog (Paste genes / Upload GMT / Paste GMT) + Manage | `droma_geneset_collections()` / `droma_geneset_create()` | `GET/POST/DELETE /api/genesets` | `list_gene_sets`, `gene_set_genes`, `save_gene_set` |
| Pathway scores as a feature type (GSVA) | Feature type "Pathway score (GSVA)" + collection select | `droma_gsva_scores()` | `feature_type="pathway"` on pair/cross/batch endpoints | `gene_set_collection` on the analysis tools |
| Enrichment: ORA (both / resistance / sensitivity) + pre-ranked GSEA on screen results, in the manuscript's Fig. 4c/4d style | "Gene set enrichment" block in Batch results; ORA is a directional lollipop (coral resistance / cobalt sensitivity, a stem under every dot, 10 sets per direction); GSEA is a mountain plot (running ES of the 3 most significant sets per direction + hit barcode + ranked statistic + a bar per FDR < 0.05 set, numbered to the legend); PNG / SVG / PDF / CSV figure export | `droma_enrich(ora_direction = )` + `plotEnrichGsea(view = "mountain" \| "lollipop", sets = , per_direction = )` / `plotEnrichOra(max_sets = )` | `POST /api/enrich` (`ora_direction=`, `format=`) | `enrich` (`ora_direction=`) |
| Search genes / drugs / features | suggestion dropdowns | `droma_api_features()` | `GET /api/features` | `list_features` |
| Drug catalogue (search, browse all, metric-scoped) | Drug pickers | `droma_api_drug_catalog()` | `GET /api/drugs` (`metric=` scopes it) | `drug_catalog` |
| Tumor types per project | Tumor type dropdown | `droma_api_tumor_types()` | `GET /api/tumor_types` | `list_tumor_types` |
| Model type facet (cell line / organoid / xenograft / culture) | Model type dropdown | `projects.dataset_type` | `GET /api/projects` | `list_projects` |
| Clinical drugs & tumor types (CTRDB) | Clinical tab dropdowns | `droma_api_clinical_options()` | `GET /api/clinical_options` | `list_clinical_options` |
| E: one drug x one feature, per-study intervals, paired samples and figures | Pair analysis: association summary, sample table and separate CSV downloads | `analyzeDrugOmicPair()` / `analyzeDrugEventPair()`: `data` and `pairs[[project]]$sample_data`; `plotCorrelation()` / `createForestPlot()` | `POST /api/pair`: `data` and `pairs[project].sample_data` | `drug_omic_pair`; `include_samples=true` adds the sample rows |
| E+: cross-dataset pairing (every drug dataset x every omics dataset) | Cross-dataset tab | `analyzeDrugOmicCross()` | `POST /api/cross` | `cross_dataset_pair` |
| Event features in Cross and both Batch screens (drug response by recorded event status, in either screen direction) | Cross-dataset tab and both Batch screens take `Gene mutations` / `Site mutations` / `Fusions` as the feature type | `analyzeDrugOmicCross()`, `batchScreen()`, `batchScreenAdvanced()`, `batchFindSignificantFeatures()` with `feature_type="mutation_gene"` | `feature_type="mutation_gene"\|"mutation_site"\|"fusion"` on `POST /api/cross`, `/api/batch`, `/api/batch_advanced` | the same `feature_type` on `cross_dataset_pair`, `batch_screen`, `batch_screen_advanced` |
| F: genome-wide screen + volcano figure in the manuscript's screen-panel style (Fig. 4a/b: cobalt sensitivity / coral resistance / warm neutral, black-rimmed labelled hits, hit counts and the p cut inside the panel) | Batch screen tab | `batchFindSignificantFeatures()` + `plotMetaVolcano()` | `POST /api/batch` | `batch_screen` |
| F: screen one drug across all features, or one feature across all drugs | Batch screen direction switch | `batchScreen()` | `POST /api/batch` (`direction=`) | `batch_screen` (`direction=`) |
| F: screen the anchor across many dataset pairs, pooled per item | Batch screen Advanced tab shows one pooled table; items only one dataset could test are counted in the status line and kept in the response (own test, group sizes) | `batchScreenAdvanced()` + `droma_meta_concon_many()` / `droma_meta_condis()` | `POST /api/batch_advanced` (`data` pooled, `single` one-study rows) | `batch_screen_advanced` (`top_hits`, `single_hits`) |
| Pool overlapping combinations once, or pool every analysed combination | Cross-dataset and Advanced: "Pool each response dataset once" checkbox under Dataset selection, default on | `analyzeDrugOmicCross(dedup=)`, `batchScreenAdvanced(con, list(..., dedup=FALSE))`; `overlap` is reported either way and `dedup` is echoed in the result | `dedup=true\|false` on `POST /api/cross`, `/api/batch_advanced` and task submissions; results and exports preserve it | `cross_dataset_pair(dedup=)`, `batch_screen_advanced(dedup=)`; both summaries carry `dedup` |
| F: screen an explicit feature list (search, paste, checked names) | Feature limit → Choose… dialog | `batchScreen(features=)` / `batchFindSignificantFeatures(features=)` | `POST /api/batch`, `/api/batch_advanced` (`features=`) | `batch_screen(features=)` |
| F: choose which hits the volcano labels (≤20) and follow them into the CSV | Batch result → plot settings beside the figure | `plotMetaVolcano(labels=, label_top=)` | `POST /api/batch`, `POST /api/batch_advanced`, `GET /api/tasks/<id>/result` (`label_top=`, `labels=`) | `batch_screen(labels=)`, `batch_screen_advanced(labels=)` |
| Filter study and screen results by raw p-value or adjusted q-value | Cross and both Batch result tables have a p/q cutoff. Both Batch forms and volcano settings use the selected value for hits, the plot and ORA. | `analyzeDrugOmicCross()` returns study-level `p` and `q`. `batchScreen()`, `getSignificantFeatures()`, `plotMetaVolcano()` and `droma_enrich()` accept `use_q`. | `POST /api/cross` returns both values. Batch endpoints and task results accept `use_q`. ORA reads `source.use_q`. | `cross_dataset_pair` returns both values. `batch_screen` and `batch_screen_advanced` accept `use_q`. `enrich` reads `source.use_q`. |
| F: read the whole screen, not a preview: the search, the sort and the CSV cover every tested row | Batch result table; `Show` picks All tested / Hits / Up hits / Down hits | — (the screen table is already complete; `top_n = 0` returns it whole) | `POST /api/batch`, `/api/batch_advanced`, `GET /api/tasks/<id>/result` (`top_n=0`) | `batch_screen(top_n=0)`, `batch_screen_advanced(top_n=0)` |
| F: see which genes each enrichment test took in | The table's `Show` views hold them: GSEA reads All tested, ORA reads Hits (Up hits or Down hits for one side), and each card names the rows it reads | `droma_enrich()` ranking and hit rule | `POST /api/enrich` (`source`) | `enrich` (`source`) |
| Check a pasted feature list against the datasets | Choose… dialog marks unknown names | `droma_api_feature_match()` | `POST /api/feature_match` | — (the batch tools return `feature_match` with unmatched names) |
| Shared screen queue: FIFO, queue position, cancellation, per-source quotas and execution deadlines | Both Batch tabs (`Stop screening`) and Cross (`Stop comparing`); queue position and progress | Analysis functions remain synchronous; scheduling belongs to the API | `POST /api/tasks` (`batch`, `advanced`, `cross`; 429 for full queue/quota), `GET /api/tasks/<id>` (`queue_position`), owner-only cancel; result endpoint retunes/exports saved Batch tables | `batch_screen`, `batch_screen_advanced`, `cross_dataset_pair` use the same queue; request budget includes queueing and execution |
| G: CTRDB clinical validation with an AUROC forest, manuscript-style response distributions and within-cohort ROC curves (95% CIs match the forest; score directions are selected within each cohort) | Clinical validation: Effect sizes / Cohorts / ROC switch, with PNG/SVG/PDF and source-data downloads | `analyzeClinicalDrugResponse()` + `plotClinicalAucForest()` / `plotClinicalCohorts()` / `plotClinicalDrugResponseRoc()` | `POST /api/clinical` (`plots` and `plot_data`: `forest`, `cohorts`, `roc`) | `clinical_validate` (the same three figures) |
| Two-group panel of one merged clinical comparison (all cohorts pooled by response; Fig. 3d drawing, the merged groups' own Cliff's delta on the bracket) | — (the page shows the per-cohort panels, where the two cohorts' different platforms are not pooled; the merged panel is an R-only view) | `plotGroupComparison()` | — | — |
| Drug response distribution per dataset, by tumour type (median-ordered, one tumour type highlighted), by gender (violin + box + swarm, effect size on a bracket), by age (scatter with a fitted line and its band); the figure and the sample table filter independently | Drug Feature tab: the view switch plus a Highlight select beside the Dataset select | `droma_api_drug_feature()` + `plotDrugFeatureDatasets()` / `plotDrugFeatureGroups(highlight=)` | `GET /api/drug_feature`, `GET /api/drug_feature_plot?view=&highlight=` | `drug_response_profile` |
| Library overview figures (coverage, counts, sample/drug exact intersections, MOA lollipop, tumor types; CTRDB expression is catalogued separately in the clinical database) | Browse Data tab; full-width Drug overlap / MOA switch in Drugs | `plotInventory*()` / `plotSampleOverlap()` / `plotDrugOverlap()` / `plotDrugMoa()` / `plotInventoryTumorTypes()` | `GET /api/inventory_plot` | `library_overview` (same figures and data scope) |
| Sample / drug annotation lookup (CTRDB rows included: search the cohort, the drug or the response) | Browse Data tab, Datasets / Samples / Drugs views | `droma_api_annotations()` | `GET /api/annotations` | `search_annotations` |
| Sort, search and filter any table; stable annotation order | Every result table: click a header to cycle ascending / descending / default, search the rows, and filter by the dimensions the table carries; Browse Data keeps its server-side search and filters and gains sortable columns | `droma_api_annotations(order=, order_dir=)` for the annotation tables; the analysis tables are ordered in the browser | `GET /api/annotations?order=&order_dir=` | `search_annotations(order=, order_dir=)` |
| Figure / table downloads (PNG, SVG, PDF + the data behind the figure) | every figure and result table has a download bar | `droma_to_base64()`, `droma_plot_data()` | `format=` on plot endpoints, `plot_data` in the response | all 8 plotting tools: `format="png"\|"svg"\|"pdf"` (inline PNG / embedded SVG/PDF resource), `include_plot_data=true` for source rows, `include_plots=false` for text only; named `figures` manifest; `truncated` / `single_truncated` say when a screen's rows are a preview |

Conventions shared by all three: drug metrics are `auc` (default) and
`log10_ic50`, both **lower = more sensitive**; every analysis returns
`{data, meta, plots}` where `plots` are base64 PNGs rendered by the R package.
Pathway scores need mRNA on its measured scale: HKUPDO and LICOB store
expression as z-scores, so they have no pathway feature and no pathway pair.
The same payload carries `plot_data`: the table each figure was drawn from,
so a downloaded CSV and the picture on screen cannot disagree. The
cross-dataset scatter grid is the one exception on the wire: its points
already travel in `pairs`, so the response does not repeat them in
`plot_data` and the web rebuilds the grid's CSV from that single copy.

Single-pair results report unadjusted p-values and 95% intervals per dataset.
The Spearman interval is a Fisher-z approximation; it is unavailable for
three or fewer complete pairs or a perfect correlation. Event comparisons
report the Cliff's delta interval from `effsize`, plus group medians and
quartiles. The sample table holds the values actually tested, with tumor
annotations where available and stored IC50 flags. Continuous-pair exclusions
count incomplete values among matched samples after the tumor filter; event
exclusions count samples absent from the event table. MCP leaves sample rows
out of its default summary to limit output size; set `include_samples=true`
to return the same rows.

`min_samples` (default 3: the floor Spearman needs for a pair, and the
minimum per event group) is accepted by the pair,
cross, batch and advanced-batch surfaces, so a user can demand better-powered
combinations than "three samples". The web exposes it in every analysis form
and MCP as an argument; a combination below the threshold is reported as
skipped rather than silently analysed. On the advanced batch screen it also
covers the pooled table: 10 genes requested means 10 pooled rows.

Figures carry a `surface`: `light` (default, white background) for the
analysis pages, `dark` for dark-mode clients and `card` for the front page
card. The two card surfaces are not recoloured analysis charts: they are the
card's own visual language — a transparent background, no panel border, no
ticks, large type, density contours for a continuous pair and the card's
beeswarm + half-violin + mini-box for an event pair, with no in-figure title
because the card supplies its own. `dark` draws that layout in the plate's
light green palette; `card` draws it in dark marks (blue points, coral
density) for the white card on the warm band. The numbers behind a figure are
identical either way. The web front page requests `surface: "card"`, and the
MCP `drug_omic_pair` tool exposes `light` / `dark` / `card` while
`batch_screen` exposes `light` / `dark` (a volcano has no card layout).

`GET /api/table_preview` is a test/debug endpoint and is deliberately not
exposed to any user interface.

The web interface is served from `inst/web/` and uses the discovery endpoints
to populate selectors and dataset counts. For programmers,
`?droma_connect` and the other function help pages show the arguments. For AI clients, each
MCP tool docstring lists valid values and the discovery tools return them with
counts; the tool schemas also carry those choices as enums and the numeric
bounds, so a client validates an argument before the call reaches the API.

## Analysis form layout

Pair analysis offers **Single comparison** (`#pair`) and **Advanced**
(`#cross`). Single comparison puts drug response and omics side by side,
with filters below. Advanced searches for drugs and features across its own
selected datasets. Each mode has its own model and tumor type selections.

Model type narrows both dataset pickers using `projects.dataset_type`.
Tumor type filters the matched samples through `sample_anno.TumorType`; only
types with at least three matched samples are listed.

The omics dataset picker also carries an **Auto** entry: the dataset with the
most matched samples for the current response dataset and metric. The two
sides are otherwise independent — the response dataset, metric and feature
type lists always offer everything the model allows, so pinning a cohort whose
sample ids exist nowhere else (a PDO study) cannot lock the response side to
itself. Auto is a choice, never a silent fallback: when the pinned dataset
stops matching the resolved combination, the picker is emptied with a
*Choose an omics dataset* placeholder and the status line names the dataset
that stopped matching, so the reader picks from what the dropdown offers.

Drug and feature fields search as you type. An empty field names the catalogue
size instead of showing an arbitrary first page, and a query that fills the
result cap says how many matches are shown.

A result is never cleared just because the form changed. The panel keeps it on
screen, dimmed, with a line naming the inputs that moved (`Minimum samples
3 → 5`), and the run button becomes **Update results** until the form and the
result agree again. Its tables and downloads still work. A run still in flight
when the form changes is stopped and discarded, since its answer would describe
a form that no longer exists.

**Event features** (`mutation_gene`, `mutation_site`, `fusion`) use a group
comparison instead of a correlation. Event tables store only observed events,
so "not profiled" cannot be told apart from "assayed with no event". The
comparison therefore uses three groups:

- **Recorded**: the sample has a row for the requested gene/site/fusion;
- **Not recorded**: the sample appears in the same event table with other
  events, none for the requested feature;
- **Not profiled (excluded)**: the sample never appears in the event table.

Only the first two groups enter the Wilcoxon test; the effect size is Cliff's
delta (negative = event group has lower response, i.e. more sensitive for
AUC/IC50 where high means resistant). The result reports the three counts per
dataset. The same rules apply to `analyzeDrugEventPair()` and `POST /api/pair`.
Cross and both Batch screens take the event types too, in either direction
(fix a drug and screen every gene with a record, or fix an event and screen
every drug); a row there reports `n_event` / `n_no_event` / `n_excluded`.
Sample matching is harmonized on those surfaces, so an event list can be
paired with another family's response table. This matches the reference
`DROMA_R::pairDiscreteFeatures()`.

An Advanced screen keeps both kinds of tested item. Two or more studies are
pooled with the random-effects model; each study's variance is the
tie-corrected null variance of its rank-sum statistic, which keeps the pooled
test at its nominal level for small and unbalanced groups and stays finite
when a group is completely separated. An item that only one dataset could
test (after the overlap rule) is not ranked against pooled estimates: it is
kept in a second table with that dataset's own Cliff's delta, Wilcoxon p-value
and group sizes, so a sparse site screen does not silently lose half its
results. Both tables share one BH correction over every tested item.

Batch screen offers **Single dataset** (`#batch`) and **Advanced**
(`#batch_advanced`). Both pick a drug-response dataset and an omics dataset,
and both switch the screen direction: fix a drug and screen every feature, or
fix a feature and screen every drug. Single dataset runs one pair; Advanced
runs every combination of the selected datasets and reports the pairs it had
to skip.

Advanced asks for the dataset sets first too: the metric and feature type
decide which datasets can take part, the chips narrow that set, and the anchor
is then searched inside the selection. Changing the metric or feature type
keeps the selected datasets that survive instead of resetting the selection.
A feature type is a different vocabulary, though (a gene, a site, a fusion
pair), so changing it clears the feature anchor instead of carrying an
unrelated name over; the Cross and Advanced run lines then ask for a feature
before the run can start.

Advanced and Cross keep the anchor the reader wrote, as the single screen
does: when the selected datasets do not measure it, the field says so and
offers a value they do measure instead of swapping it silently. The
combination count follows the tumor filter — a combination whose matched
samples fall below the minimum-sample threshold is not counted as runnable,
and the pair inventory carries the matched samples per tumor type so the count
does not need a screen to know it.

Single dataset asks for the two datasets first, then the anchor. The drug or
feature search is scoped to those datasets, so every suggestion can actually be
screened. When the typed anchor is not measured there, the field keeps the
value, says so, and offers a few drugs or features the dataset does provide; it
is never silently replaced. The result line echoes the combination that ran:
anchor, response dataset and metric, omics dataset and feature type. The screen
also lists every feature type it can resolve for the chosen drug dataset,
including matrices borrowed from another project, and offers the omics dataset
with the most matched samples first. Datasets with no screenable omics are not
offered.

Advanced pools one study per shared response-sample set by default. When
two omics datasets are paired with the same response dataset, the shared
cell lines carry the same response values; counting both as independent
studies would inflate the pooled evidence. For each item the engine keeps
the study with the most matched samples among the overlapping ones, marks the
per-dataset rows that entered the pool with `studies$used`, and lists the
pairs in `overlap`. The Cross-dataset tab applies the same rule to its pooled
`meta`; its scatter grid still shows every combination. The **Pool each
response dataset once** checkbox under Dataset selection (both tabs) turns
the rule off: every analysed combination then enters the pool, `overlap` is
still reported so the reader sees which pairs shared samples, and the result
says that the pooled CI and p-value are nominal. The same switch is the
`dedup` argument of `analyzeDrugOmicCross()`, the `dedup` field of the
`batchScreenAdvanced()` params, the `dedup` parameter of `POST /api/cross` and
`/api/batch_advanced`, and of the `cross_dataset_pair` and
`batch_screen_advanced` MCP tools; every result echoes the value it used.

Pair results open at the plots. Advanced shows the forest plot first when
available, with a control to switch to scatterplots. Combination results and
skip reasons open in separate tables. Every result table uses the same table
component: sortable headers, a keyword search, the filters that table can
express (model type, direction, tumor type, significance) and a matched count.
Tables that page show 10 rows (10, 20 or 50 on demand). A header click sorts
ascending, then descending, then back to the table's own default. The search
and filters run before the sort and the page count, and the CSV is the table
on screen: filtered and sorted, not one page. A batch screen answers with every
tested row, so its search covers the whole screen; the table pages through the
rows in the browser.

The rows a batch table holds can be switched without re-running the screen:
the `Show` selector lists All tested, Hits (the rows the volcano colours),
Up hits and Down hits, and the up/down views sort by effect size, strongest
first. The enrichment block sits above the table; each card names the rows
its test reads (GSEA: All tested, ORA: Hits or one side of them) instead of
opening a second copy of them. A retune of
the figure's cuts redraws the figure and the table; the enrichment block keeps
its collection, its side and a result that already ran, and a result made
under other cuts says which. Advanced shows one pooled table; an item that
only one dataset combination could test is counted in the status line and is
not ranked against the pooled estimates.

Cross adjusts the p-values across the studies that entered its pooled estimate
using Benjamini–Hochberg. Batch adjusts across the tested items in the screen.
Both table values are available for filtering and CSV export, and the
significance filters move in 0.01 increments and accept typed cutoffs such as
0.005.

The screen form only decides what is tested (feature limit, minimum samples).
The significance and effect cutoffs belong to the figure, where they can be
retuned without running the screen again. Plot settings start at p ≤ 0.05 and
|effect| ≥ 0.2 and use p by default; selecting q updates the vertical axis,
cutoff, hit counts and automatic labels together. Single dataset redraws from
the API screen cache, and Advanced redraws from the pooled table the task
kept. `Labels per side` annotates 0–10 extreme hits per direction (at most
20); naming genes instead
of the automatic tails replaces them, matched case-insensitively against the
screened table, and a name the screen did not test is reported rather than
silently dropped. What the figure annotates travels into its CSV as
`labelled`, with `p_value`, `q_value` and the plotted `log_p` or `log_q`. ORA
uses the same significance and effect cutoffs. GSEA ranks all tested features
by `sign(effect) * -log10(p)`.

## Layout

```
droma_database/droma/
├── Rpackage/droma/         # the R package (R/, tests/, inst/api, inst/web)
├── mcp/                    # fastmcp adapter (server.py, smoke_test.py)
├── deploy/                 # Dockerfile.api, Dockerfile.mcp, docker-compose.yml
└── docs/                   # function map, design notes
```

Databases stay in the repository's `Input/` directory. The frozen paper
snapshot and its MANIFEST live in `Input/snapshots/`; service code holds no
database copies. Tests use temporary databases for cache isolation and do not
require the archived snapshot.

### Local source and service checkpoint

On the development Mac, the full repository is at
`~/Desktop/Project/phd/droma/droma_database`. Make changes and commits there.
`~/Desktop/Project/phd/dromas` is a sparse worktree at a fixed commit, keeping
the R package, MCP adapter, scripts and service documentation. Its
`Input/{droma,ctrdb,pathway}.sqlite` files link to the main repository; built-in
GMT files link there too. Its Python environment, custom gene sets and logs
are local. The pinned commit and dependency versions are recorded in
`scratch/checkpoint.json` and `scratch/checkpoint-requirements.txt`.

The checkpoint shares live data. Source edits in the main repository do not
change its code, but database updates require stopping and restarting it and
must remain compatible with that code. The worktree also uses the system R
dependencies; their versions are recorded, not isolated.

The checkpoint uses the usual local endpoints: web/API `:8760`, MCP `:8001`
and panel `:8010`. Start or stop it from its root with
`bash dromas/scripts/dev-stack.sh start` or `stop`. The checkpoint still uses
the old package name and `DROMAS_*` settings until it is explicitly updated.
For a separate development stack, run from the full repository:

```bash
DROMA_PORT=8761 DROMA_MCP_PORT=8002 DROMA_PANEL_PORT=8011 \
  bash droma/scripts/dev-stack.sh start
# Use the same port variables with `stop` or `status`.
```

Update the checkpoint only after the main repository's changes are committed
and verified: stop its services, check out the chosen commit explicitly,
refresh its dependency record and restart it. A normal main-branch commit or
pull leaves the checkpoint at its existing commit.

### Migrating from DROMAS

Load the package with `library(droma)`, change `dromas_*` function calls to
`droma_*`, and change `DROMAS_*` environment variables to `DROMA_*`. Update
source and MCP paths from `dromas/` to `droma/`. The health response now uses
`droma_version`; HTTP routes and MCP tool names remain the same. Existing
scripts and deployment configurations using the old names must be updated.

## Database write/read handshake

The service opens SQLite with `immutable=1`, which deliberately ignores
`-wal` files. If you update the database with a normal (WAL-writing)
connection, run a checkpoint before the API can see the changes:

```bash
sqlite3 Input/droma.sqlite "PRAGMA wal_checkpoint(TRUNCATE);"
```

No other process may hold the database open while this runs. Forgetting the
checkpoint is the reason a change can look "lost" to the API while it is
already visible in an interactive SQLite client.

## Service topology

Both interfaces can be served from one host; the only difference is which
port a client talks to. Public deployments put a TLS reverse proxy
(caddy/nginx) in front and require `DROMA_API_KEY`
(see `deploy/README.md`):

```
                    ┌─────────────────────── host ────────────────────────┐
 browser user  ───▶ │ :8000  plumber — web UI + /api/*   (one R process)  │
 AI agent (MCP) ──▶ │ :8001  fastmcp :/mcp ──▶ api:8000 over loopback     │
                    │                        │                             │
                    │                        ▼  read-only                  │
                    │              droma.sqlite + ctrdb.sqlite            │
                    └─────────────────────────────────────────────────────┘
```

The MCP adapter runs in two modes with identical tools (details in
`mcp/README.md`): **remote** — `DROMA_API_URL` points at a running API,
the mode shown above; **local** — `DROMA_API_URL` unset, the MCP server
starts plumber itself on a random loopback port and stops it on exit, so a
user needs only the R package, the databases and one stdio config line.

## Quick start

```bash
# 0) R package
#    Started from this checkout, the API loads the source tree itself
#    (pkgload), so no install is needed to run or change it. A deployment
#    that ships the package installs this way:
droma/scripts/install-r-package.sh

# 1) API + web page
DROMA_DB=$PWD/Input/droma.sqlite \
DROMA_CTRDB=$PWD/Input/ctrdb.sqlite \
DROMA_PORT=8000 \
Rscript droma/Rpackage/droma/inst/api/plumber.R
# open http://127.0.0.1:8000/

# 2) MCP adapter
cd droma/mcp
python3 -m venv .venv && .venv/bin/pip install -r requirements.txt
DROMA_API_URL=http://127.0.0.1:8000 .venv/bin/python server.py
# MCP endpoint: http://127.0.0.1:8001/mcp

# 3) Tests (from the repository root)
Rscript droma/scripts/test-r.R
cd droma/mcp && DROMA_API_URL=http://127.0.0.1:8000 .venv/bin/python smoke_test.py
```

The API resolves the package in two ways. Started from a checkout it loads
that tree with `pkgload::load_all()`, so the code and the web assets are the
files on disk and an installed copy cannot shadow them. Started from an
installed package (the container, or a released MCP adapter) it uses
`library(droma)` and refuses to start when the install is older than the
checkout, naming the missing functions and the install command. The MCP local
mode follows the same rule: it runs the checkout's `inst/api/plumber.R` when
the adapter sits next to one.

R code is loaded once, at startup; the web assets are read from disk on every
request. After changing R, restart the API, or the page will show the new
controls while the old engine answers them.

Docker: see `deploy/README.md` (`docker compose up -d --build`).

### Seeing a web or code change immediately

The page is served with per-asset content hashes (`site.js?v=<hash>`) and
`Cache-Control: no-store`, so a reload always runs against the current
files — there is no version string to bump by hand after editing a page.

What to do depends on how the API was started:

| Change | Started from a checkout | Started from an installed package |
|---|---|---|
| `site.js`, `site.css`, `index.html` | reload the page | `droma/scripts/install-r-package.sh`, then restart |
| R package code (`R/*.R`, API endpoints) | restart the API | `droma/scripts/install-r-package.sh`, then restart |

`DROMA_WEB_DIR` still overrides the static directory when set. The installed
copy is what the containers run; they hold no checkout.

### R tests during development

Run the relevant files while editing, then run the related regression tests
once before committing. The runner loads the package once per invocation and
returns a nonzero exit status if tests fail or the filter matches no files.
It works from any directory; the examples below start at the repository root.
A shell started without `LANG` runs R in the C locale, where a Greek delta in a
figure label reaches a test as `<U+03b4>`; the runner pins a UTF-8 locale
before loading the package, as the API does at boot, and says so in a
`test-r: LC_CTYPE set to …` line. The package sources themselves carry no
literal non-ASCII character outside a comment, so a figure is right either way.

A full run is about two minutes, and the time is spread over the files: no
single test is more than a tenth of it, and the few heavy files (pathway,
spearman-wiring, scale, cross-progress) are heavy because they compare a
vectorised hot path against the reference computation value for value, on the
real database. That is what makes them worth running before a release and
not after every edit; the filter is the faster path, not a smaller suite.

```bash
# Plot changes: include the affected plot and API tests as needed.
Rscript droma/scripts/test-r.R '^(plot|clinical-plots|cross-grid)$'

# Matrix loading or task execution.
Rscript droma/scripts/test-r.R '^(load|load-sliced|matrix-cache|tasks|cross-progress)$'

# All regular tests; local database integration tests still run when available.
Rscript droma/scripts/test-r.R

# Full-scale checks, including one-row reads of the full expression table
# and the complete advanced screen. Use for loading/screening changes or releases.
DROMA_SLOW_TESTS=1 Rscript droma/scripts/test-r.R
```

The regular loader tests exercise single-row batches, incomplete final batches,
cancellation and caching on a small temporary SQLite table. A real CCLE table
also checks realistic batch sizes. Task lifecycle tests screen 150 real shared
genes; a separate small-block case checks yielding and the final partial block.
`DROMA_SLOW_TESTS=1` additionally runs task/synchronous parity without a feature
limit and tiny batches over the full CCLE table. These changes affect test
workloads only; the analysis engine uses the same defaults.

### Logs

The API writes one line per API call and one for every failed request to
stderr: method, path with query, status and duration. A failed call also
carries the serialized error body, so the R reason behind a 400 is in the
log. Static files are not logged, so a page load does not bury the calls that
do work.

Local runs redirect both services (`>> scratch/logs/api.log 2>&1`):

```bash
tail -f scratch/logs/api.log    # R API: the lines above, plus R's warnings
tail -f scratch/logs/mcp.log    # MCP adapter: one INFO line per HTTP request
```

Every MCP tool call becomes an API call, so the API log is where a failing
tool shows its cause.

### Service panel

`python3 droma/scripts/panel.py` serves a status page for both services at
http://127.0.0.1:8010/ (standard library only). It shows up/down, PID,
uptime, the API's health fields and the tail of both logs, refreshed every
two seconds. It is its own process and probes each side separately, so one
service being down never hides the other's status. Health probes stay out of
the request log.

The deployed server has a separate authenticated [administrator console](admin/README.md)
at <https://droma.webioinfo.top/admin/>. It monitors real MCP calls, HTTPS,
systemd services, resources, usage history and logs. Its credentials and state
stay outside the repository; the local development panel remains independent.

## Drug sensitivity metrics

| metric | table | scale | direction |
|---|---|---|---|
| `auc` (default) | `<project>_drug_auc` | 0–1 | lower = more sensitive |
| `log10_ic50` | `<project>_drug_ic50_log10` | log10(µM) | lower = more sensitive |

IC50 is **already stored on the log10 scale**; the loading layer never applies
a second log. `log10_ic50` loads also expose the censoring flag from
`<project>_drug_ic50_censor` (`none`, `right`, `left`, `interp`,
`extrapolated_high`, `conflict`). About 43% of cell-line IC50 pairs are
boundary values, so `censor_filter = "measured"` is available when only
measured / interpolated values should contribute.

Coverage on the current database: `auc` in 17 projects, `log10_ic50` in 9
(UMPDO1/2/3 are IC50-only).

## Analysis surface (v1)

| Group | Function | API | MCP |
|---|---|---|---|
| E | `analyzeDrugOmicPair()` | `POST /api/pair` | `drug_omic_pair` |
| F | `batchFindSignificantFeatures()`, `batchScreen()` | `POST /api/batch` | `batch_screen` |
| F | `batchScreenAdvanced()` | `POST /api/batch_advanced` | `batch_screen_advanced` |
| G | `analyzeClinicalDrugResponse()`, `batchFindClinicalSigResponse()` | `POST /api/clinical` | `clinical_validate` |

A task is one long screen run by the API process in slices: it answers the
submit at once, yields to the event loop between slices, and is served on
`/api/tasks`. R analysis functions remain synchronous. HTTP scripts can use
the task API; the legacy synchronous screen endpoints refuse work while
the queue is active and have a 120 s R execution budget. Another request waits for the longest
slice, not for the screen: a block of statistics is about 0.3 s even on a
loaded machine. The exceptions are the pieces that cannot be cut — a cold
read of the widest table, and the final pooling with its figure — which are
a few seconds each, and which the progress line names while they run. Stop
keeps the dataset combinations that were computed and says how many were
not, so a partial screen cannot be mistaken for a whole one; the response's
`cancelled` and `n_pending` carry it.

One screen runs at a time; the others **queue in the order they arrived**.
A submit always answers at once with the task's id, whether the screen
started or has others ahead of it; the status carries `queue_position` (1 =
next in line, 0 = running or over), and the next in line starts by itself
when the slot frees, so nobody has to keep asking again. A submit that
matches that client's queued or running screen joins it. The queue holds
`DROMA_TASK_QUEUE_MAX` waiters (20); past that the submit is refused with
429 at once rather than made to wait for a turn it may not reach. A screen
running longer than `DROMA_TASK_MAX_SECONDS` (600) since it took the slot is
stopped like a user stop, keeping what it computed. The web page and the
MCP adapter both use the queue. A source IP may have two unfinished screens
and start ten per rolling minute across both interfaces. Users sharing an
IP share these quotas. Cancellation is restricted to the submitting client.
The adapter bounds total queueing plus execution by `DROMA_MCP_QUEUE_WAIT`
(600 s) and cancels unfinished work on expiry. Advanced yields between
slices; Single Batch and Cross run as one slice. Deadlines use R interrupts
and slice boundaries, so non-interruptible native code may overrun until it
returns. Restart clears the in-memory queue and retained results.

Every analysis endpoint returns data plus base64 PNG figures:

- E: scatter (expression vs response) + forest plot (per-dataset effects and pooled estimate)
- F: volcano plot
- G: ROC curve + response box plot

## Golden anchors

On `Input/snapshots/droma_v1.0.0.sqlite` + the current `Input/ctrdb.sqlite`
(`metric = "auc"`):

| Check | Value |
|---|---|
| CACNA1H × Paclitaxel, CCLE | rho 0.1063, p 0.0216, n 467 |
| CACNA1H × Paclitaxel, GDSC2 | rho −0.0079, p 0.829, n 750 |
| Clinical, GSE194040 | Cliff's delta −0.354, p 0.00197, n 179 |
| Clinical, breast cohorts pooled (meta) | delta −0.260, p 0.000142, k 2 |
| Clinical ROC AUC (meta / merged) | 0.627 / 0.682 |
| CCLE Paclitaxel screen | 18,879 features, 8,149 at p < 0.05 |

The preclinical rows reproduce the manuscript exactly. The clinical rows are
the current package's numbers: the 2026-11-26 `log2(CPM+1)` rebuild moved the
RNA-seq cohort (GSE163882), and therefore the pooled estimates; GSE194040 is
microarray and did not move. The manuscript's pre-CPM pooled values were
delta −0.242, p 0.0273 and merged ROC 0.669. The manuscript's preclinical
`−0.333 / 29 datasets` came from a different (priority-table) pipeline on an
older snapshot and is not asserted; see the MANIFEST notes.

## CMP expression projects

CMP is not one matrix and not one project. It is three ordinary projects that
follow the same `<project>_<type>` convention as everything else:

| project | table | samples | model type |
|---|---|---:|---|
| `cmp_broad` | `cmp_broad_mRNA` | 1,203 | Broad-sequenced cell lines |
| `cmp_sanger` | `cmp_sanger_mRNA` | 440 | Sanger-sequenced cell lines |
| `cmp_pdo` | `cmp_pdo_mRNA` + `cmp_pdo_drug_ic50_log10` | 255 | Sanger HCMI organoids |

The ids stay snake_case because they are also the table prefixes, but they are
never what a reader sees: the three datasets read `CMP (Broad)`,
`CMP (Sanger)` and `CMP (PDO)` on the web, in the API, in the MCP adapter and
in the paper's figures. `droma_project_label()` is the one place that label
is written down, `droma_project_labels()` returns the whole map, and either
spelling works as API input (`"cmp_broad"` or `"CMP (Broad)"`).

`cmp_model_anno` (1,898 rows) keeps the full per-model annotation: sequencing
source, model type, RRID/CVCL, CCLE/COSMIC/Broad ids and the droma alignment
columns. `droma_cmp_subsets()` is deprecated; pick the project directly.

`cmp_broad` / `cmp_sanger` carry no drug response of their own — they appear
as omics sources that pair with any response dataset through harmonized
sample matching. `cmp_pdo` carries the published 21-organoid x 8-drug IC50
panel (EGFR-RAS-MAPK inhibitors, no censoring flags), so it is both an omics
source and a response dataset with `log10_ic50`.

## v1 scope

Included: data browsing, metric selection, E/F/G analyses, figures, web UI,
MCP, shared FIFO screen queue, Docker deployment, regression tests.

Deferred to v2: integrated priority funnel, raw dose–viability curves,
authentication, interactive (client-side) charts.

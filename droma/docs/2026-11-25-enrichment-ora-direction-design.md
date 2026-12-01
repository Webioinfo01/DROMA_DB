# Enrichment Enhancement: ORA Direction Filtering and Plot Export

Date: 2026-11-25
Status: Implemented (2026-11-25)
Scope: Add an ORA direction dimension on top of the enrichment layer from
`2026-11-22-enrichment-pathway-design.md`, and make enrichment plots consistent
with the site-wide figure cards (theme, colour scale, downloads). The four
surfaces — engine, API, web, MCP — are kept in sync via the AGENTS four-step
chain; the statistical definition is implemented exactly once, in the R package.

## 1. Goals

1. ORA can be filtered by effect direction: enrich only the up-regulated
   (positive) or only the down-regulated (negative) hit genes, or emit both
   directions together.
2. Enrichment plots match the figure cards of Pair / Cross / Batch / Drug
   Feature: same theme, same colour logic, same set of download buttons
   (PNG / SVG / PDF / Data CSV).
3. The enrichment plot's CSV matches the plot (the rows drawn in the figure),
   while the results table's CSV remains the full table.
4. The three shells report the same numbers: web, MCP, and R all go through
   `POST /api/enrich` and `droma_enrich()`.

## 2. Current state (code facts)

| Layer | Current state | Problem |
|---|---|---|
| Engine | ORA in `droma_enrich()` uses `getSignificantFeatures()` to take hits from both directions | Cannot enrich only up- or only down-regulated hits |
| Hit definition | screen sources use p-values; list sources without `genes` fall back to q-values (the `is_significant` branch in `R/enrich.R`) | The two paths use inconsistent definitions; the `is_significant` column is never produced |
| Plots | `plotEnrichGsea()` / `plotEnrichOra()` use `theme_minimal()` with a red-blue diverging colour scale | Inconsistent with the site-wide `.droma_theme()` and site palette |
| API | `/api/enrich` emits PNG only, with no `format` and no `plot_data` | No SVG/PDF; the plot's CSV can only be substituted by the full table |
| Web | enrich results are inserted directly as `<img>` | No figure download buttons; inconsistent with other figure cards |
| MCP | `enrich` has no direction parameter | The three surfaces are missing one dimension |

The direction semantics must be pinned down: "up/down" here means the **effect
sign**, not differential expression.
`batchFindSignificantFeatures()` already writes
`direction = ifelse(rho < 0, "negative", "positive")`:

- **positive / Up**: the higher the feature value, the higher the response
  value. Both AUC and log10 IC50 mean "high = resistant", so Up = associated
  with resistance.
- **negative / Down**: the higher the feature value, the lower the response =
  associated with sensitivity.
- Single-library Spearman ρ and Advanced pooled ρ are synonymous; GSEA needs no
  direction filtering, since the sign of NES is itself the result.

## 3. Statistical definition

1. Direction = `sign(effect_size)`. `effect == 0` enters neither side;
   `effect_threshold` still filters first by absolute value.
2. **The background universe does not shrink with direction**: it is always
   every feature actually tested in that screening run (or the universe
   supplied by the paste source). Only the hit set shrinks, not the background;
   otherwise the Up / Down FDRs would not be comparable.
3. **FDR is BH-adjusted within each direction separately**. The two directions
   are two independent hypothesis families and users read them separately;
   `meta.ora.p_adjust_scope = "within_direction"` states this explicitly, and
   the page adds a footnote.
4. With `both`, if a direction has < 3 hits: skip that direction
   (`directions_skipped`) rather than failing the whole request; a
   single-direction request with < 3 hits returns 400 as usual (the UI disables
   that option).
5. Enrichment appears only for screens with `direction = features`; drug
   direction and pathway direction still do not appear, maintaining the
   existing behaviour.

## 4. Engine changes (`R/enrich.R`)

### 4.1 `droma_enrich()` gains `ora_direction`

```r
droma_enrich(
  ranking = NULL, genes = NULL, universe = NULL,
  collection,
  method = c("both", "ora", "gsea"),
  ora_direction = c("both", "positive", "negative"),   # new
  p_threshold = 0.05, effect_threshold = 0,
  use_q = FALSE                                          # new, list sources only
)
```

Rules:

- `ranking` non-empty: the hit set is always derived by
  `getSignificantFeatures(ranking, p_threshold, effect_threshold, use_q,
  n_samples_min = NULL)`.
  - This is a definition fix: the ranking has already passed the screen's
    `min_samples` QC, so it is not filtered a second time; p/q is explicitly
    selectable, defaults to p, and matches batch's `n_significant` exactly.
  - Remove the non-existent `ranking$is_significant` branch.
- `genes` given explicitly: `genes` takes precedence; in this case
  `ora_direction` must be `"both"`, otherwise error with
  `"ora_direction applies only when a ranking is available"`.
- The screen source now passes only `ranking`, no longer `genes`, avoiding two
  sources of truth.
- `both`: run positive / negative separately, `rbind`, add a `direction`
  column; BH per direction.
- `positive` / `negative`: run only that branch.
- The returned `meta$ora` gains `direction`, `n_genes_positive`,
  `n_genes_negative`, `p_adjust_scope`, `directions_skipped`.

`droma_enrich_ora()` remains a single-list primitive; an optional
`direction = NULL` is added only for labelling (writes `data$direction` and
`meta$direction`), with statistics unchanged.

### 4.2 Plots

```r
plotEnrichOra(x, max_sets = 20L)
plotEnrichGsea(x, max_sets = 20L)
```

- Use `.droma_theme()` uniformly instead of `theme_minimal()`.
- Colour changes from "red-blue diverging mapping of FDR" to a
  **sequential colour scale of `-log10(FDR)`**: low = `grey78`, high =
  `.droma_surface()$accent` (#B23A48, the site accent colour). FDR is not a
  signed quantity, so the original diverging scale was a misuse.
- ORA two directions:
  `facet_wrap(~direction, nrow = 1, scales = "free_y", drop = TRUE)`,
  with facet titles `Up (positive effect)` / `Down (negative effect)`;
  a single direction draws no facet.
- GSEA: x = NES, dashed line at 0; the caption reads
  "positive NES = enriched at the resistant end".
- `max_sets` becomes **top 20 per direction**; y-axis labels are cleaned: `_`
  to spaces, truncated with `…` beyond 42 characters (the table keeps the
  original set id).
- subtitle: `HALLMARK · 50 sets · 18,879 ranked features`.
- Empty results still return a `theme_void()` placeholder plot.

## 5. API (`R/api-enrich.R`)

### 5.1 Request

```json
{
  "collection": "h.all.v2026.1.Hs",
  "method": "ora",
  "ora_direction": "positive",
  "format": "svg",
  "source": { "kind": "screen", "drug_project": "CCLE", "...": "..." }
}
```

- `ora_direction`: `both` (default) / `positive` / `negative`; illegal values
  return 400.
- `format`: reuses `.droma_param_format()`, `png/svg/pdf`.
- screen source handling: `ranking = screen$ranking; genes = NULL`.

### 5.2 Response

```json
{
  "data": {
    "ora": [
      {"direction": "positive", "set": "HALLMARK_...", "n_overlap": 12},
      {"direction": "negative", "set": "HALLMARK_...", "n_overlap": 9}
    ]
  },
  "meta": {
    "ora": {
      "direction": "both",
      "n_genes_positive": 862,
      "n_genes_negative": 632,
      "p_adjust_scope": "within_direction",
      "directions_skipped": []
    }
  },
  "plots": {"ora": "<base64 svg>"},
  "plot_data": {"ora": [/* rows drawn in the plot, ≤20 rows/direction */]}
}
```

- `plot_data` uses the existing `droma_plot_data(plot)`: the figure card's Data
  (CSV) = the rows drawn in the plot; the CSV of the results table below = the
  full table.
- Plot dimensions: GSEA `7×5`; ORA single direction `7×5`, both directions
  `9.5×5.5`.
- Format validation and base64 encoding reuse existing functions; no new
  formats.

### 5.3 Batch response gains two counts

`/api/batch` and `/api/batch_advanced` add:

```r
n_significant_positive = sum(sig$effect_size > 0, na.rm = TRUE),
n_significant_negative = sum(sig$effect_size < 0, na.rm = TRUE)
```

so the ORA card can display "862 up / 632 down" and disable meaningless
options; same definition as the ORA hit counts (both use
`getSignificantFeatures()`).

## 6. Web UX (`site.js` / `site.css` / `index.html`)

### 6.1 ORA card

```
┌ ORA ──────────────────────────────────────────────────────┐
│ Uses the 1,494 features that passed this screen's         │
│ thresholds.                                               │
│ Genes  (•) Both 862↑ 632↓   ( ) Up   ( ) Down             │
│        Up = higher feature → higher response (resistance) │
│ [ Run ORA ]                                               │
└───────────────────────────────────────────────────────────┘
```

- Three-way radio (`data-ora-direction`), defaulting to Both; counts come from
  the batch response.
- Directions with `< 3` hits are disabled and greyed out; if the current
  selection becomes disabled, it falls back to Both automatically.
- The explanatory text appears only once; the radio `title` carries the same
  explanation.
- Backward compatible with the old API: when counts are missing, hide the
  counts and keep the Both radio, without erroring.

### 6.2 Result area

- Render via `figures({ [method]: b64 }, captions, options)` instead of a bare
  `<img>`:

```js
const body = {
  collection: select.value, method, ora_direction,
  source: enrichSource(payload)
};
const res = await post("/api/enrich", body);
result.insertAdjacentHTML("beforeend", figures(
  { [method]: res.plots[method] },
  { [method]: caption },
  {
    name: `DROMA_${method}`,
    file: format => post("/api/enrich", { ...body, format }).then(r => r.plots),
    data: res.plot_data
  }
));
```

This automatically provides the four buttons **PNG / SVG / PDF / Data (CSV)**,
with styling, disabled states, and error messages all reusing
`figureActions` / `downloadFigure`, consistent with the rest of the site.

- The table gains a `Direction` column (`positive → Up`, `negative → Down`),
  sorted by direction + FDR; `pagedDetails`' CSV remains the full table.
- ORA rows also get `Inspect →` (previously only GSEA had it): jumps to pathway
  Pair, reusing `openPathwayInPair`.
- Status text: `38 gene sets tested (21 up · 17 down).`

### 6.3 Styles

`site.css` gains `.enrich-direction` (a segmented radio, reusing `.button`'s
border and focus ring), wrapping without clipping at 390 px; the figure card
itself gets no new styles and relies entirely on the existing `.figures` rules.

## 7. MCP (`mcp/server.py`)

`enrich` gains a parameter:

```python
ora_direction: str = "both"   # "both" | "positive" | "negative"
```

- The docstring states clearly: applies only to screen / ranking sources;
  `positive` = Up = resistant end; when pasting `genes`, only `both` is
  accepted.
- The response summary carries `meta` and `data.ora` (including the `direction`
  column) as-is; no new tool needed.
- No new image format parameter: MCP keeps returning PNG; format export is a
  web download action.

## 8. Logic issues fixed along the way

1. **Unified hit definition**: when a ranking is available, no longer fall back
   to q-values, but use `getSignificantFeatures()`; `use_q` is exposed
   explicitly for list sources. This is the only place that changes existing
   numbers (only affecting calls that "come from a list and pass no genes"),
   locked by tests.
2. **The screen source no longer passes both `genes` and `ranking`**:
   eliminating the hazard of the two sources diverging after threshold changes.
3. **Unified vocabulary**: `positive/negative` in R, mapped to Up/Down in the
   UI; no third set of terms.
4. **Zero effect values**: explicitly enter neither side, covered by tests.
5. **FDR scope**: different FDR values for `both` versus a single direction are
   by design; written into meta and the page footnote so users do not think
   it's a calculation error.

## 9. Boundaries and errors

| Scenario | Behaviour |
|---|---|
| Illegal `ora_direction` | 400, listing the legal values |
| Pasted `genes` + direction other than both | 400, explaining it applies only to ranking |
| A direction with < 3 hits under `both` | Skip that direction, recorded in `directions_skipped` |
| Single direction with < 3 hits | 400 (already disabled in the UI) |
| `effect_size == 0` | Enters neither side |
| `method = "gsea"` + `ora_direction` | Ignored, does not affect GSEA |
| `format` not png/svg/pdf | 400, reusing `.droma_param_format()` |
| No set passes the size filter in a direction | That facet is not drawn; the subtitle records the reason |

## 10. Tests and acceptance

| Layer | Cases |
|---|---|
| `test-enrich.R` | positive/negative split; universe unchanged; within-direction BH (the single-direction column of both == running it alone); <3 hits skipped; explicit genes + direction errors; `effect = 0` enters neither side; p-value definition fix (p=0.04/q=0.2 should be selected under p_threshold=0.05) |
| `test-enrich-api.R` | `format=svg` returns SVG; illegal `ora_direction` 400; `data.ora$direction` present; screen source counts match `/api/batch`'s `n_significant_positive/negative`; `plot_data` row count = plot cap |
| `mcp/smoke_test.py` | list ranking + `ora_direction="positive"` returns only positive; illegal value errors |
| Web manual checklist | three-state toggle, disabled state, two-direction facets, four download buttons, table Direction column, Inspect jump |
| Docs | `README.md` enrichment row gets all three columns for "ORA direction / plot export"; `2026-11-22-enrichment-pathway-design.md` gets a dated addendum |

Acceptance:

1. Batch results → select Down → Run ORA in ≤ 2 clicks.
2. The plot can be downloaded as PNG / SVG / PDF / CSV, with the CSV = the rows
   in the plot.
3. MCP gives the same numbers for the same parameters.
4. `R CMD check` + testthat + MCP smoke all green.

## 11. Implementation split

1. **Commit one (engine + API)**: direction split and definition fix in
   `R/enrich.R`; `ora_direction` / `format` / `plot_data` in
   `R/api-enrich.R`; the two batch counts; corresponding tests.
2. **Commit two (shells)**: direction control and figure export in `site.js`;
   `site.css`; the MCP `enrich` parameter; README matrix; design-doc addendum;
   smoke.

Both steps are pushed to origin in the same session; do not push step one
without landing step two, to avoid a half-finished capability.

## 12. Risks and trade-offs

| Risk | Handling |
|---|---|
| Within-direction BH differs from pooled BH | Meta and page footnote state the scope; no pooled definition offered |
| Up/Down misread as differential expression | Fixed explanatory sentence on the card + plot caption + MCP docstring |
| Direction filtering shrinks the hit set and lowers power | UI shows per-direction counts, disables < 3; universe does not shrink |
| Existing q-value definition for list sources is changed | Only affects calls that "have a ranking and no genes"; locked by tests and written into the addendum |
| Export recomputes enrichment | Ranking LRU cache hit; enrichment itself is millisecond-scale |
| Truncated long set names lose information | Only the plot axis is truncated; the table and CSV keep the original id |

## 13. Changed files

| File | Change |
|---|---|
| `R/enrich.R` | `ora_direction`, `use_q`, unified hit definition, plot theme and signed single-panel plot |
| `R/api-enrich.R` | `ora_direction`, `format`, `plot_data`, screen source de-duplication |
| `R/api.R` | the two direction counts for batch / batch_advanced |
| `inst/web/site.js` | ORA direction control, counts, figure card and downloads, Direction column |
| `inst/web/site.css` | `.enrich-direction` |
| `mcp/server.py` | `enrich(ora_direction=)` and docstring |
| `README.md` | enrichment capability matrix row |
| `docs/2026-11-22-enrichment-pathway-design.md` | dated addendum |
| `tests/testthat/test-enrich.R`, `test-enrich-api.R` | new cases |
| `mcp/smoke_test.py` | direction parameter smoke |

## 14. Implementation addendum (2026-11-25)

- The direction explanation for ORA two-direction output goes into the plot
  caption; long set names are truncated on the axis, while the table and CSV
  keep the original id.
- `meta.ora$n_genes` = the number of hits actually participating in ORA for
  this request: up + down for `both`, the direction's hit count for a single
  direction; `n_genes_positive` / `n_genes_negative` are also provided.
- clusterProfiler keeps zero-overlap sets when `pvalueCutoff = 1`; these are
  now uniformly removed (`n_overlap > 0`), otherwise the direction-split table
  would be polluted by the opposite side's zero rows.
- Advanced batch results are also wired into the enrichment block:
  `source.kind = "advanced"` goes through `batchScreenAdvanced()`, using the
  same direction and plot set as the single library.
- The cache keys in `matrix-cache.R` and the enrichment ranking cache changed
  to `rlang::hash()`. Previously the feature list was concatenated directly
  into the key, and with 1,500 features this exceeded R's 10,000-byte variable
  name limit, causing the API to return
  `variable names are limited to 10000 bytes` (reproduced and fixed in this
  work).
- `use_q` is exposed explicitly only for list sources; screen sources keep the
  filter page's p-value definition, ensuring ORA hit counts match the batch
  results' `n_significant`.

## 15. 2026-11-26 plot revision: signed single panel

- ORA two directions no longer use `facet_wrap`: a single panel, x = signed
  gene ratio (down is negative and falls to the left of 0; up is positive and
  falls to the right). When the same set is significant in both directions,
  both rows are kept, with a dashed line separating the two direction blocks.
  `plot_data` gains `signed_ratio`; `ratio` remains the original value.
- GSEA rows are ordered by descending NES, with the red block on top and the
  blue block below; point colour follows the sign of NES.
- Both plots use Up red `#B23A48` and Down blue `#2C6E9B` (from
  `.droma_surface("light")`'s `up` / `down`); `-log10 FDR` is now encoded by
  point alpha and no longer occupies the colour scale. Single-direction ORA
  keeps its corresponding colour but draws no legend.
- The subtitle splits collection and counts into two lines to avoid clipping on
  a 7-inch canvas; the ORA two-direction plot size changes to 7×7.

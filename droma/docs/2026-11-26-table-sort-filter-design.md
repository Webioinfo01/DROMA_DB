# Site-wide tables: sorting, search, filtering

Date: 2026-11-26
Status: Implemented (2026-11-26)
Scope: the table rendering layer in `site.js`, plus a small number of endpoints that need
work from the engine (`/api/annotations` sorting, full rows for the BATCH tables)

## 1. Goals

1. Every result table can be sorted by column.
2. Every table can be searched: type a keyword to narrow down to the rows you care about.
3. Common dimensions can be filtered: direction, model type, tumor type, significance threshold.
4. Sort / filter semantics are consistent site-wide: one component, one set of sort rules, one CSV behavior.
5. Interaction happens inside the browser, with no recomputation of statistics: the R package's statistics and plotting implementations are not touched.

## 2. Current state (code facts)

| Table | Location | Row source | Current sort | Search | Filter |
|---|---|---|---|---|---|
| Over-representation / GSEA | `site.js:1146` `pagedDetails` | Full (`pvalueCutoff=1`, `qvalueCutoff=1`) | ORA: direction blocks (positive→negative), p ascending within a block; GSEA: p ascending | None | None |
| Dataset list | `site.js:1307` `pagedDetails` | Full (`/api/projects`) | Order returned by the projects call | None | None |
| Samples / Drugs annotation tables | `site.js:5047` `renderBrowseTable` | **Server-side pagination** (`/api/annotations`, limit≤1000) | SQLite natural order (no `ORDER BY`) | Present (`q`, server-side) | Present (dataset, tumor type, server-side) |
| Batch screen results | `site.js:3144` `pagedDetails` | **Truncated to 25 rows** (`top_n: 25`) | p ascending (`R/batch.R:127`) | None | None |
| Advanced batch results | `site.js:3569` `pagedDetails` | **Truncated to 100 rows** (`top_n: 100`) | p ascending (`R/meta.R:280`) | None | None |
| Advanced batch dataset list / skipped combinations | `site.js:3582` / `3588` | Full | — | None | None |
| Drug feature sample values | `site.js:4686` `pagedTable` | Full (single dataset) | — | None | None |
| Drug feature dataset summary | `site.js:4645` `tableBlock` | Full | — | None | None |
| Pair analysis results | `site.js:2507` `tableBlock` | Full | — | None | None |
| Clinical validation results / sample accounting | `site.js:4225` / `4206` `tableBlock` | Full | — | None | None |

Key facts:

- `table()` (`site.js:270`) only renders an HTML string; column definitions are `{key, label, digits, format, wide}`.
- `pagedTable()` (`site.js:2019`) slices pages inside the browser, `PAGE_SIZES = [10, 20, 50]`;
  the CSV export contains **all rows of that table**, not the current page.
- `tableBlock()` (`site.js:421`) is `table()` + CSV download, with no pagination.
- `renderBrowseTable()` (`site.js:5047`) is a separate implementation: server-side pagination + page-number
  jumps + server-side filters (the form lives in `.browse-filters` in `index.html`).
- The SQL in `droma_api_annotations()` (`R/browse.R:360`) has **no `ORDER BY`**;
  the row order for counting and pagination depends on SQLite natural order.
- `sample_anno` has 12,639 rows and `drug_anno` 58,365 rows (the `DrugName|ProjectID` unique key
  has 2 duplicate rows).

**Two definitional issues that must be settled first:**

1. **ORA's ordering is not a global p ascending.** `.droma_enrich_ora_directions()`
   (`R/enrich.R:308`) `rbind`s the positive-direction and negative-direction results,
   with p ascending inside each block (measured). So "sort by p ascending" is not a ready-made
   default order; sorting across directions breaks up the direction blocks. The first row
   the user sees, FDR=1.00, is the start of the negative block, not the globally most
   significant row.
2. **Both Batch tables are truncated.** The regular version returns only 25 rows and the advanced
   version only 100 rows (`site.js:3085`, `site.js:3483`). Searching those 25 rows in the
   browser means "not found" is the same as "not in the top 25".

## 3. Design

### 3.1 One table component

Add `inst/web/tables.js`, exporting a single `dataTable()` that wraps the existing
`table()` / `pagedTable()` / `tableBlock()`. The three implementations merge into one:

```
dataTable({
  rows, columns, label,
  sort: {key, dir},            // default sort column
  filters: [...],              // filter declarations
  search: {key, placeholder},  // search box
  pageSize, filename, rowAction,
  server: {fetch, total}       // optional: server-side pagination mode
})
```

Component responsibilities:

- Render the toolbar (search box + filter controls + match count).
- Click a header to sort: first click ascending, second descending, third back to the default order.
- Filter → sort → paginate, in that fixed order. Changing a filter or sort returns to page one.
- Show `N / total rows` at the bottom; when a filter yields 0 rows, show a message instead of an empty table.
- CSV export covers **all rows after filtering + sorting** (not the current page). This follows the
  existing `pagedTable` behavior: the table in the file is the table on screen.

### 3.2 Sort rules

- Numeric columns sort by value, not by the displayed string (`0.1` vs `0.05` would come out wrong in string order).
- Text columns sort as case-insensitive strings.
- Empty values always sort last.
- Stable sort: equal keys keep their original relative order.
- Default order = the `sort.key` the table declares. If a table declares none, arrival order is kept.
- Headers carry `aria-sort`, so sort state is visible to screen readers.

### 3.3 Filters

Each table declares its own filters; the component only renders and evaluates them:

| Filter | Form | Used in |
|---|---|---|
| Keyword | Text box | All tables |
| Enum | `<select>` | Direction (Up/Down/All), Model type, Dataset, Tumor type, Status |
| Threshold | Text box (numeric) | FDR ≤ x, p ≤ x |

The columns keyword matching applies to are declared per table. Search is substring matching (case-insensitive), not prefix.

### 3.4 Configuration per table

```
Over-representation (ORA)
  Default order    direction blocks (Up first, Down after), FDR ascending within a block
  Search           Gene set, Genes
  Filter           Direction (All/Up/Down), FDR ≤

GSEA
  Default order    FDR ascending
  Search           Gene set, Leading edge
  Filter           FDR ≤

Batch screen / Advanced batch
  Default order    p-value ascending
  Search           Feature / Drug
  Filter           Direction, p-value ≤

Advanced batch dataset list
  Default order    keep arrival order
  Search           both dataset names
  Filter           none

Drug feature sample values
  Default order    response value ascending (low = more sensitive)
  Search           Sample
  Filter           Tumor type, Model type, Gender, Measured only

Dataset list (model datasets / clinical cohorts)
  Default order    keep arrival order
  Search           Dataset / Cohort name
  Filter           Model type / Tumor type

Samples / Drugs annotation tables
  Default order    server-side sort, see 3.5
  Search           present (q)
  Filter           present (dataset, tumor type)

Pair analysis / Clinical validation
  Default order    keep arrival order
  Search           Cohort / dataset name
  Filter           Tumor type
```

### 3.5 Server-side sorting (Samples / Drugs annotation tables only)

These two tables hold 58,365 rows; the browser never has the full set, so sorting must be server-side.

- `droma_api_annotations()` (`R/browse.R:360`) gains an `order` parameter:
  `"sample_id" | "tumor_type" | "age" | "drug_name" | "moa" | "targets"`,
  plus `"asc" | "desc"`. The SQL concatenates `ORDER BY` with column names taken from a whitelist;
  arbitrary strings are not accepted (injection prevention).
- Default sort: `sample_anno` by `SampleID, ProjectID`;
  `drug_anno` by `DrugName, ProjectID`. This also gives pagination a stable order,
  fixing the current dependence on SQLite natural order.
- The existing `q` search and `project` / `tumor_type` filters are unchanged.
- The `/api/annotations` route (`inst/api/plumber.R:212`) passes the new parameters through.
- MCP `search_annotations` (`droma/mcp/server.py:765`) gains `order` /
  `order_dir`, with the legal values listed in the docstring.

### 3.6 Search scope for Batch

Both Batch tables return only 25 / 100 rows. Searching in the browser is fake search.

Option: **make the BATCH tables return everything and search in the browser**.

- Drop `top_n: 25` at `site.js:3085` and `top_n: 100` at `site.js:3483`
  so the whole `res$data` comes back and the component paginates it.
- Cost: `res$data` for a regular batch can run to tens of thousands of rows; sending all of it back
  to the browser would slow the page down.

After weighing this, we chose to **keep the truncation but state the search scope clearly**:

- Keep `top_n` (the page says "Showing the 25 lowest p-values",
  `site.js:3100` already says so).
- The search box searches only within those 25 rows, and the text next to it says "search within the N displayed rows".
- When the row the user wants is not in the top 25, they can use the CSV download (the figure card's Data (CSV) is complete)
  or adjust `top_n`.

This leaves the engine untouched and does not pretend the search covers everything. **If full search is wanted later,**
it needs a separate change: add a `q` parameter to `/api/batch`, filter on
`res$data` in `R/batch.R`, and give `top_n` an "all" value. This is recorded as a
README TODO and is out of scope here.

### 3.7 CSV semantics

- CSV exports all rows after filtering + sorting, consistent with the screen.
- The existing `pagedTable` CSV is already the full table; the change only adds the effect of filtering and sorting.
- `renderBrowseTable`'s CSV pulls every page through server-side pagination (`site.js:5255`)
  and stays as is; but it must carry the current `order`, otherwise the row order in the file will not match the screen.

### 3.8 Styles

`site.css` gains:

- `.table-toolbar`: the toolbar, flex layout, search box + filter controls + match count.
- `.table-sort`: sortable-header marker (arrow appears on hover, stays visible once sorted).
- `.table-empty`: message shown when a filter matches nothing.
- Reuse the existing `--accent` / `--line` / `--tint` variables; introduce no new colors.
- On narrow screens (≤720px) the toolbar wraps and the filter controls take a full row.

## 4. Three-way parity

| Capability | Web | R | HTTP | MCP |
|---|---|---|---|---|
| In-table sort / search / filter | `dataTable()` component | `droma_api_annotations(order=)` for programmatic sorting; the other tables already come back sorted from R | `GET /api/annotations?order=` | `search_annotations(order=)` |
| Server-side sorting for the annotation tables | header click → parameter | new `droma_api_annotations()` parameter | same as left | new `search_annotations` parameter |

Criterion: the questions users ask are "is my gene among these 25 rows" and "sort it by effect size".
Sorting and filtering are **ways of reading the same batch of data** and produce no new statistics, so
**no new MCP tool is needed**; parameters are only added to the existing `search_annotations`.

Sorting for the other tables does not go into MCP: MCP already returns the whole table sorted,
and the AI client can sort it itself.

## 5. Boundaries and errors

| Scenario | Behavior |
|---|---|
| Invalid `order` value | 400, listing the legal values |
| Invalid `order_dir` value | 400 |
| 0 rows after filtering | show a message and a "Clear filters" button; do not show empty headers |
| Search returns nothing | same as above |
| Empty values in a numeric column | sort last and take no part in numeric comparison |
| Keyword contains regex characters | matched as a literal substring, not as a regex |
| Sort column for `droma_api_annotations` contains special characters | mapped through a whitelist; user input is never concatenated |

## 6. Tests and acceptance

| Layer | Cases |
|---|---|
| `test-browse.R` | `order="sample_id"` ascending gives ordered results; `order_dir="desc"` reverses them; an invalid `order` errors and lists the legal values; the default order is stable (two runs of the same query give the same row order) |
| `test-web.R` | `droma_stamp_asset_versions` applies to the new `tables.js` as well |
| Manual in browser | three-state header click on every table (asc / desc / default); row count changes after filtering; changing a filter returns to page one; CSV row count equals the filtered row count; ORA's default order is still direction blocks |

## 7. Out of scope

- No full search for the Batch tables (see 3.6).
- No filters on the miscellaneous tables (listing pages with a single table; filtering adds no second dimension).
- No changes to the R package's statistics and plotting implementations.
- No multi-column sorting (one column at a time).
- Table state is not written into the URL (the page-size choice also resets on every visit today; keep it consistent).

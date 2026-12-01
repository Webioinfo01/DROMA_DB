# Enrichment / GSEA and the pathway layer (GSVA)

Date: 2026-11-22
Status: awaiting review (design draft)
Scope: the droma engine gains two capability layers; the three shells (plumber API /
web / MCP) are kept in step along the four-step chain in AGENTS. Gene set sources
support built-in MSigDB, user-uploaded GMT, and hand-entered genes.

## 1. Goals

1. Any analysis result that produces a "gene list or gene ranking" can continue
   into enrichment / GSEA in one step, with no copy-paste and no re-selecting of
   parameters.
2. Pathway scores are a feature type that directly reuses the existing Pair /
   Cross / Batch / Batch Advanced flows, with no new analysis panel.
3. Gene sets have three sources behind one registration and validation path:
   built-in MSigDB (`Input/others/gene/msigdb/`), user-uploaded `.gmt`, and
   hand-entered genes.
4. Three-way parity: numbers are computed only once in the R package; web and
   MCP are shells.

## 2. First principles

- **A ranking and a gene list are two truncations of the same thing.** Significant
  genes = the top segment of a ranking plus a threshold. So ORA and GSEA share one
  entry point, and differ only in which rows are taken.
- **A pathway score is just a continuous feature.** GSVA outputs "set × sample",
  the same shape as the mRNA matrix. It should go through the existing table
  parsing, sample matching, Spearman, and pooling, rather than a separate set of
  statistics.
- **Gene sets are data, not code.** Built-in collections are read-only; user
  collections are user data — they land on disk, never in git, never in the
  package.
- **Enrichment holds only when the screened unit is a gene.** Neither drug-direction
  screens (unit = drug) nor pathway screens (unit = gene set) expose an enrichment
  entry point.

## 3. Current state (code facts)

- `site.js` batch results stop at a volcano plot plus one results table; `top_n` 25
  (single library) / 100 (Advanced) is only a display cap — the ranking itself is
  full.
- Advanced batch is already pooled: `batchScreenAdvanced()` goes through
  `droma_meta_concon_many()`, one row per feature (pooled rho / p / q /
  n_datasets / n_total / I²), with skipped combinations going into `skipped`.
- All four analyses (pair / cross / batch / batch_advanced) have `min_samples`
  (default 3); web has an input box and the MCP tools have a parameter.
- The web results table `pagedDetails(rows, columns, label, pageSize = 10, filename,
  rowAction)`: ships its own CSV download; `rowAction` is one action button per row,
  and Advanced batch's "Inspect →" (`openAdvancedHitInCross`) already implements
  "jump to another panel with context and start it automatically". The figure side
  is the same: `showCrossPlots(…, options.figure)` supports `dataRequest` / `file`
  lazy fetching and SVG/CSV download (`plot_data: false` means it is not carried
  in the response by default).
- Omics resolution seams: `droma_resolve_omics_table()` → `droma_matrix_table()` →
  `droma_load_matrix()`; the feature type enumeration lives in
  `.droma_screenable_feature_types()` / `.droma_available_feature_types()`
  (CMP branch already merged, `196b262`).
- The existing GMTs are generated from `msigdbr` by `droma/scripts/make-msigdb-gmt.R`
  (official format, checked set by set: KEGG legacy 186/186, GO BP 7538/7538):
  `h.all.v2025.1` / `h.all.v2026.1` (50 sets each, 48K),
  `c2.cp.kegg_legacy.v2026.1` (186, 128K), `c2.cp.reactome.v2026.1`
  (1,839, 880K), `c5.go.bp` (7,538, 5.1M), `c5.go.cc` (1,080),
  `c5.go.mf` (1,872).
- Reference implementation: `runGO()` / `runKEGG()` use `clusterProfiler`; GSVA uses
  `GSVA::gsva()`, designed around `DromaSet` objects and needing a rewrite for
  connection mode.
- `DESCRIPTION` currently has no `clusterProfiler` / `GSVA` dependency.

## 4. Gene set registry

### 4.1 Directory and discovery

| Source | Directory | Write access |
|---|---|---|
| Built-in | `$DROMA_MSIGDB_DIR`, defaults to `<repo>/Input/others/gene/msigdb`, falling back to `system.file("extdata/msigdb", package = "droma")` | read-only |
| User | `$DROMA_GENESETS_DIR`, defaults to `<MSIGDB_DIR>/custom` | writable |

- One `.gmt` = one collection. id = the file name minus `.gmt` (e.g.
  `h.all.v2026.1.Hs`).
- A user collection id must not collide with a built-in one; conflicts are
  rejected at creation.
- Default collection: the newest Hallmark on disk (currently `h.all.v2026.1.Hs`).
- The list endpoint returns `n_sets`, `n_genes`, `source`, `version`.

### 4.2 Format

**GMT (upload)**: UTF-8 text, one set per line:

```
SET_NAME<TAB>description<TAB>GENE1<TAB>GENE2...
```

At least 3 fields; blank lines ignored; duplicate set names, too few fields, and
empty gene lists all raise an error with a line number; 20 MB cap.

**Hand entry (two UI modes)**:

1. Single set: a `Name` input plus a gene text box (newline / comma / space /
   semicolon separated).
2. Multiple sets: paste GMT-format text directly, going through the same parser.

Validation rules are shared: set names limited to `[A-Za-z0-9_.:-]`; gene symbols
uppercased; duplicates removed; an empty list for a single set is rejected; error
messages carry the mode and the line number.

### 4.3 Creation, deletion, and persistence

- `POST /api/genesets` creates: atomic write to a temp file then rename; returns a
  parse summary.
- `DELETE /api/genesets` may only delete user collections; deleting a built-in
  returns 400.
- The user collection directory is not written to the database and not committed
  to git; Docker deployments mount a volume.
- Write operations require `DROMA_API_KEY` (consistent with the existing auth).

## 5. Enrichment / GSEA engine

### 5.1 Entry conditions

| Result source | Enrichment entry | Rationale |
|---|---|---|
| Batch screen, `direction = features` | appears | the ranking unit is a gene |
| Batch Advanced, same | appears | already pooled, one gene per row |
| Batch, `direction = drugs` | does not appear | the ranking unit is a drug |
| Any pathway screen | does not appear | the ranking unit is a gene set |
| Pair / Cross / Clinical | does not appear | single-point results, no ranking |
| External gene list | appears (paste) | the ORA card offers "paste gene list" |

### 5.2 Statistical conventions

- **GSEA**: ranking = `sign(effect_size) × -log10(p_value)`, with ties broken by
  `-|effect_size|`. For single-library batch, `effect_size` is Spearman ρ; for
  Advanced batch it is the pooled rho (the `droma_meta_concon_many` convention,
  same source as cross's meta), and the ranking uses it directly. Under
  `direction = features`, a positive NES means the set is enriched at the
  "high expression → resistance" end. Non-finite values are dropped; fewer than 10
  genes is an error.
- **ORA**: genes = the genes passing the threshold in this screen (the same
  convention as "significant" in the results table); universe = all genes actually
  tested and passing QC in that screen (not the whole genome, not user-typed). The
  paste entry has no screen background, so the universe falls back to all genes in
  the collection, and the meta records `universe_source = "collection"`.

The two source shapes of `POST /api/enrich`:

```json
{"source": {"kind": "screen", "direction": "features",
            "drug_project": "CCLE", "omics_project": "CCLE",
            "drug": "Paclitaxel", "metric": "auc",
            "feature_type": "mRNA", "p_threshold": 0.05,
            "effect_threshold": 0.2, "min_samples": 3},
 "collection": "h.all.v2026.1.Hs", "method": "both"}
```

```json
{"source": {"kind": "list",
            "ranking": [{"feature_id": "VIM", "effect_size": 0.41, "p_value": 1e-9}],
            "genes": ["VIM", "CDH2"], "universe": ["VIM", "CDH2", "FN1"]},
 "collection": "h.all.v2026.1.Hs", "method": "ora"}
```
- Implementation: `clusterProfiler::GSEA()` / `clusterProfiler::enricher()`, with
  `TERM2GENE` coming from the registered GMT, not depending on `org.Hs.eg.db` or
  online KEGG.
- Default parameters: `minGSSize = 5`, `maxGSSize = 500`, `pAdjustMethod = "BH"`.

### 5.3 Return value and figures

- The analysis function returns `{data, meta, plots}`: `data$gsea` (set, NES, p, FDR,
  size, leading_edge), `data$ora` (set, gene ratio, p, FDR, overlap).
- `meta` records the ranking convention, universe size, collection version, and
  collection file sha.
- Figures are drawn with ggplot inside the package: an NES lollipop for GSEA, a
  dotplot for ORA. `enrichplot` is not introduced.

### 5.4 Data sources and caching

- `POST /api/enrich` supports two sources:
  - `screen`: the screening parameters are sent back and the server recomputes the
    ranking with the same engine; an in-process LRU caches the last 2 rankings
    (`feature_id / effect_size / p_value`). This keeps web from depending on a table
    truncated by `top_n`. The cache key includes every parameter that affects the
    ranking: direction, drug/feature, drug_project(s), omic_project(s), feature_type,
    metric, `min_samples`, `max_features`, tumor_type.
  - `list`: a ranking array or gene array plus universe supplied directly, for the
    paste entry and MCP.
- Enrichment itself is millisecond-scale; the cache only avoids recomputation and
  does not change the statistical conventions.

## 6. Pathway layer (GSVA)

### 6.1 Engine

```r
droma_gsva_scores(con, project, collection,
                   method = "gsva", kcdf = "Gaussian",
                   min_size = 5L, max_size = 500L)
```

- Input: that project's mRNA matrix (read by `droma_load_matrix()`, original scale).
  z-score datasets (HKUPDO, LICOB) do not participate: GSVA's kernel density depends
  on the within-sample expression distribution, which z-scoring has already erased;
  `droma_projects_with_pathway()`, the four analysis endpoints, and the MCP docs
  consistently reject them.
- Gene matching: GMT symbols and the matrix `feature_id` are uppercased and
  intersected; after matching, sets smaller than `min_size` are dropped, and `meta`
  records `n_sets_used` / `n_sets_dropped`.
- Output: a `sets × samples` numeric matrix plus meta (collection id, version, sha,
  scale, drop statistics, computation time).
- Cache: in-process LRU, key = db + project + collection id + sha + method + kcdf +
  min/max; capacity `DROMA_GSVA_CACHE_SIZE` (default 6). Only the matrix is cached;
  nothing is written to disk.
- Parallelism: `GSVA::gsva()` is serial by default; sets do not depend on each other,
  so parallelize across sets, with worker count `min(8, cores, retained sets)`,
  overridable via `DROMA_GSVA_WORKERS` (`1` forces serial). Measured (mac 10 cores,
  CCLE × HALLMARK): serial 120.6 s, 4 workers 38.0 s, 8 workers 22.3 s, and the
  maximum score difference between 8 workers and serial is 0; more than 8 was not
  tested. Restricting to the genes within the sets is not viable: the maximum score
  difference is 0.35, because the kernel density needs the whole-gene background.
- **NA convention (`use = "na.rm"`)**: GSVA defaults to `everything`, so a single
  missing expression value in a set makes that set's scores NA across all samples —
  10 KEGG sets each in cmp_sanger and cmp_pdo are blank rows for this reason. With
  `na.rm`, values are dropped gene by gene and the pathway keeps its score: the NA
  scores in the two tables drop from 4,400 / 2,550 to 0, with every other cell
  bit-for-bit unchanged; for a dataset without missing data (CCLE) the two
  conventions are exactly identical. `droma_gsva_scores()` and the precomputation
  script `Input/scripts/make_pathway_sqlite.R` use the same value — changing one
  requires changing the other.
- **No parallelism when missing values are present**: under `na.rm`, forking by block
  degrades. Measured `cmp_pdo × GO MF`: serial 32 s, 4 workers unfinished after
  20 minutes; `cmp_sanger × GO MF` 4 workers 351 s (serial about 56 s). The build
  script forces serial for datasets with missing values.
- **A gene with no value in the entire row does not count as tested**: it does not
  count toward set size, and a set below `minSize` is dropped. `na.rm` only removes
  missing values within a single sample; when a gene has no value in any sample, the
  set is still retained because "enough genes matched", and ends up an all-NA row.
  `GOMF_MRNA_CDS_BINDING` is that case: 2 of its 5 genes (MIR31, MIR485) are blank
  across all rows in cmp_broad. Counting only genes with values drops that set, and
  the other 1,821 rows are bit-for-bit unchanged.

### 6.2 Wiring into existing analyses

- New parameters: `feature_type = "pathway"` + `gene_set_collection = "<id>"`.
  Pair / Cross / Batch / Batch Advanced all support them.
- Seam: `droma_resolve_omics_table()` and `droma_matrix_table()` return a classed
  virtual table object for pathway (`droma_pathway_table`, fields project /
  collection), and `droma_load_matrix()` gains one branch that consumes it. Callers
  do not perceive the difference.
- `.droma_available_feature_types()` stays unchanged (it only reflects physical
  database tables); pathway capability is appended by the API layer in `pair_sides` /
  `feature_catalog` / `features` when "that project has an mRNA table".
- `n_matched` for pathway equals that of mRNA in the same project (the scores are
  computed from the same set of samples).
- Pair's `zscore` option applies to pathway scores too (continuous values, z-scored
  per sample).
- pathway and event types are mutually exclusive: event screens do not accept
  pathway, and vice versa.

### 6.3 Explicitly out of scope

- **Clinical pathway**: each CTRDB cohort has its own matrix, requiring a separate
  loader and missing-data handling; not in v1, and the clinical panel in web shows
  no pathway option.
- Scoring the union of multiple collections.
- Persisting GSVA scores to disk as a cache.
- Automatic MSigDB updates.

## 7. API

| Endpoint | Method | Description |
|---|---|---|
| `/api/genesets` | GET | list collections; `?collection=` lists sets; `&set=` returns member genes |
| `/api/genesets` | POST | create a user collection: `{mode: "gmt"\|"single"\|"multi", name?, genes?, gmt?, description?}` |
| `/api/genesets` | DELETE | `?collection=` deletes a user collection |
| `/api/enrich` | POST | `{source, collection, method: "gsea"\|"ora"\|"both"}`; source shape see 5.4 |
| `/api/pair` `/api/cross` `/api/batch` `/api/batch_advanced` | POST | adds `feature_type="pathway"`, `gene_set_collection` |
| `/api/pair_sides` `/api/feature_catalog` `/api/features` | GET | projects with mRNA get a pathway row and the collection list appended |

- Write endpoints keep the Bearer key; GET read-only endpoints keep the existing auth.
- Errors are uniformly `{status:"error", message}`, and the message says which
  parameter / which collection / which line is missing.

## 8. Web UX

### 8.1 Gene set picker (one component, reused in four places: the pathway forms of
Pair / Cross / Batch / Batch Advanced, plus the enrichment block)

```
Gene set collection   [ HALLMARK · 50 sets          ▾ ]   [＋ Add…]
                      ┌───────────────────────────────────┐
                      │ Built-in                          │
                      │   HALLMARK      · 50 sets         │
                      │   REACTOME      · 1,839 sets      │
                      │   GO BP         · 7,538 sets      │
                      │   KEGG legacy   · 186 sets        │
                      │ Custom                            │
                      │   MY_SIGNATURE  [custom]      ✕   │
                      └───────────────────────────────────┘
```

- The current collection's `n_sets` is shown right in the dropdown label, so you do
  not have to open it to learn the scale.
- Custom group first, built-in after; built-ins offer no delete.
- After a new collection is saved it is selected automatically and the downstream set
  list refreshes, without re-entering the form.

### 8.2 Add panel (expands inline, no modal)

```
┌ Add gene sets ─────────────────────────────────────────────┐
│  ( Upload GMT )   ( Type genes )                           │
│                                                            │
│  Upload:   [ Choose file ]   *.gmt                         │
│            → 12 sets · 1,204 genes                         │
│                                                            │
│  Type:     Name   [ MY_SIGNATURE                ]          │
│            Genes  [ CD44 VIM CDH1 …             ]          │
│                   newline / comma / space separated        │
│            [ ] Multiple sets (paste GMT format)            │
│                                                            │
│  [ Save ]   status: line 7: empty gene set "FOO"           │
└────────────────────────────────────────────────────────────┘
```

- Upload uses `FileReader` to read text and then POSTs JSON: it shares the same
  backend validation path as paste and needs no multipart parsing.
- A parse summary (set count, gene count) is shown before saving; after saving, one
  summary line stays in the status area.
- A validation failure shows the line number and the reason, does not close the
  panel, and does not clear what has already been entered.
- Deletion requires a second confirmation (inline confirm, not the browser
  `confirm()`).

### 8.3 Enrichment continuation block (appears only in batch results)

```
┌ Results ───────────────────────────────────────────────────┐
│ Paclitaxel × mRNA expression · CCLE                        │
│ 312 of 1,024 features met both thresholds.                 │
│  ┌────────────────────┐  Volcano                            │
│  └────────────────────┘                                    │
│  ┌ ⤷ What do these hits tell us? ─────────────────────────┐│
│  │ Collection [HALLMARK · 50 sets ▾] [＋ Add…]            ││
│  │ ┌──────────────────────────┐ ┌────────────────────────┐ ││
│  │ │ GSEA  all ranked   [Run] │ │ ORA  312 hits      [Run]│ ││
│  │ └──────────────────────────┘ └────────────────────────┘ ││
│  │ ▸ Enrichment results                                    ││
│  └─────────────────────────────────────────────────────────┘│
│  ▸ Batch screen results                            1,024   │
└─────────────────────────────────────────────────────────────┘
```

- No parameter in the block needs re-selection: dataset, drug, metric, thresholds,
  min_samples, and universe all come from the screen that produced this result.
- The ORA card carries a "paste gene list" link for external lists; after pasting,
  the universe falls back to all genes in the collection and is marked in meta.
- Results expand in place: NES lollipop / ORA dotplot plus a table; figures follow
  the download conventions of `showCrossPlots(…, options.figure)` (SVG/CSV, lazy
  fetching). The table uses `pagedDetails(…, rowAction)`: each row's "Inspect →"
  jumps to pathway Pair, reusing the `openAdvancedHitInCross` pattern already in
  Advanced batch (fill the form with context and start it automatically); expanding
  a row shows the leading-edge / member genes. With drug context, that action
  preselects the drug, dataset, collection, and set.
- When the screen direction is drugs or feature_type is pathway, the whole block is
  not rendered.

### 8.4 Pathway feature type

```
Feature type  [ Pathway score (Hallmark)   ▾ ]
                mRNA expression
                …
                Gene fusions
                ──────────────────────
                Pathway score (Hallmark)     ← only when mRNA exists
Gene set      [ HALLMARK · 50 sets     ▾ ] [＋ Add…]
Feature       [ Search gene sets (EMT, apoptosis…) ]
```

- The option appears only when "that omics project has an mRNA table", following
  "everything listed can be computed". The pathway enumeration is added at the API
  layer and does not go into `.droma_screenable_feature_types()` (that is the
  physical table enumeration).
- The picker appears in the omics group of the four forms `data-pair-mode-panel`
  (single / cross) and `data-batch-mode-panel` (single / advanced), coupled with
  `pair-ftype` / `cross-ftype` / `batch-ftype` / `batch-adv-ftype`: switching to
  pathway turns the Feature field into a Gene set search.
- The first time GSVA is used for a project, the status area shows
  `Computing pathway scores for CCLE (first use of this dataset)…`; afterwards
  selections return immediately.
- Event-type screens (mutation/fusion) show no pathway option.

## 9. MCP

| Tool | Description |
|---|---|
| `list_gene_sets(collection=None, query=None)` | list collections; given a collection, list set names and sizes |
| `gene_set_genes(collection, set)` | member genes |
| `save_gene_set(name, genes, description=None)` | a single hand-entered set; equivalent to web's Type genes |
| `enrich(collection, method, source…)` | accepts screen parameters or a direct ranking / genes |

- Extend `drug_omic_pair` / `cross_dataset_pair` / `batch_screen` /
  `batch_screen_advanced`: add `feature_type="pathway"` and
  `gene_set_collection`, with docstrings listing the legal values and "the error
  raised when the collection file does not exist".
- **No delete tool.** Deletion is destructive and MCP has no confirmation mechanism;
  deletion is done only in web. Record this in the parity document.
- File upload has no MCP counterpart; `save_gene_set` covers the same capability
  with text.

## 10. Configuration and deployment

| Variable | Default | Purpose |
|---|---|---|
| `DROMA_MSIGDB_DIR` | `Input/others/gene/msigdb` → `system.file` | built-in collection directory |
| `DROMA_GENESETS_DIR` | `<MSIGDB_DIR>/custom` | user collection directory |
| `DROMA_GSVA_CACHE_SIZE` | `6` | number of cached GSVA matrices |
| `DROMA_GSVA_WORKERS` | `min(8, cores, sets)` | GSVA parallel worker count; `1` = serial |

- Dockerfile: copy `Input/others/gene/msigdb` into the image at build time (or mount
  a volume), and mount a volume for the user collection directory.
- Built-in collections are regenerated from `msigdbr` with
`droma/scripts/make-msigdb-gmt.R` (official format, the script self-checks
  set-by-set equality); upgrading the MSigDB version goes through the same script.
- Licensing: MSigDB is CC BY 4.0 and requires attribution; the `KEGG_LEGACY` /
  `KEGG_MEDICUS` subsets carry additional terms. Add a paragraph to each of
  `droma/README.md` and `deploy/README.md`.

## 11. Tests

| Layer | Content |
|---|---|
| Unit | GMT parsing (blank lines, duplicate sets, too few fields, line numbers); the three hand-entry modes; set name collisions; size cap; LRU hits |
| Unit | GSVA shape and meta (`skip_if_not_installed("GSVA")`); match/drop statistics |
| Unit | GSEA direction (a constructed set at the top of the ranking → positive NES); ORA universe; error when too few hits |
| API | `/api/genesets` CRUD (temp directory); `/api/enrich`'s screen source matches batch results from the same source and values (including min_samples); pathway pair equals manual GSVA + Spearman |
| MCP | smoke covers the four new tools and the pathway parameters |
| Web | manual checklist: upload, hand entry, delete, pathway first-computation status, continuation block hide conditions |

## 12. Implementation order

1. **Commit one**: `R/genesets.R` + `R/enrich.R` + `/api/genesets*` +
   `/api/enrich` + web enrichment block and gene set picker (used only inside the
   enrichment block) + the four MCP tools + README matrix row.
2. **Commit two**: `R/pathway.R` (GSVA + virtual table) + resolver branch +
   parameters on the four analysis endpoints + web pathway option + MCP docstring +
   tests.
3. **Commit three**: deployment env, license notes, docs wrap-up.

Each step is independently revertible; each step walks R function, endpoint, shell,
and README matrix per AGENTS.

## 13. Risks and trade-offs

| Risk | Handling |
|---|---|
| GSVA is slow on first computation (seconds to minutes) | in-process cache + status text; nothing other than other requests is blocked |
| Running GSVA directly on 7,538 GO BP sets is very slow | Hallmark is the default; GO BP is positioned as an enrichment and GSEA collection and is not made the GSVA default |
| The ranking convention is debatable | fixed at `sign(ρ) × -log10(p)`, recorded in meta and in the results footnote |
| plumber is single-process and serial | the cache is naturally consistent; no concurrency lock needed |
| Gene aliases and case | uppercase uniformly, do not guess aliases; warn when the match count is below the threshold |
| Users upload invalid files | validation before parsing + line-numbered errors + nothing written to disk |

## 14. Acceptance criteria

1. Batch result to GSEA result in ≤ 2 clicks, with zero text input along the way.
2. Pathway pair's ρ matches "manual `droma_gsva_scores()` + Spearman".
3. An uploaded GMT appears in the picker within 5 seconds and can be used by any
   analysis.
4. The three shells produce the same numbers; MCP smoke is all green.
5. The new README capability matrix row has all three columns filled.

## 13. 2026-11-24 addendum: add dialog rework

The "inline expansion" of 8.2 was in fact implemented as a `<dialog>`, and four
problems surfaced in use; this change is shell-only (`index.html` / `site.js` /
`site.css`), with the engine and API untouched:

- **Three inputs become three separate tabs**: Paste genes / Upload GMT / Paste GMT.
  Previously the "More than one set" checkbox was stacked inside Type genes, all of
  them shared one status line after switching, and the hidden set name was still
  read by the upload branch. Now each tab has its own draft, preview, and error slot.
- **Save affects only the entry that initiated it**: previously, saving switched all
  four analysis forms to the new collection while the enrichment block's dropdown did
  not refresh. Now `data-collection-context` marks the entry, and after saving only
  that entry selects it and fires `change` for revalidation; deletion works the same,
  and the other entries keep their selection.
- **Management moved out of the add dialog**: the `Manage` button sits next to the
  collection dropdown, appears when custom collections exist, and switches the dialog
  to the manage view.
- **Layout**: the file input becomes a custom button plus file name, the set name is
  editable (prefilled with a legal form when the file name contains spaces); the
  textarea adopts the site form styling; the GMT example may wrap, and the Save
  button is no longer clipped at 390 px; the button is disabled during saving to
  prevent double submission.

The local preview (`parseGmtPreview`) replicates the rules and line numbers of
`droma_parse_gmt()`; final validation still happens on the server.

## 14. 2026-11-25 addendum: ORA direction screening and figure export

The detailed design is in `2026-11-25-enrichment-ora-direction-design.md`; this
section only records how it connects to the principles in this document.

- **Direction is the sign of the effect, not differential expression.** `positive` =
  higher feature value means higher response (high AUC / log10 IC50 = resistant end),
  `negative` = sensitive end. GSEA sets no direction; the sign of NES is the result.
- **The background universe does not shrink.** Splitting by direction only shrinks
  the hit set; each direction gets its own BH,
  `meta.ora.p_adjust_scope = "within_direction"`, and both figures and tables note
  this.
- **One hit convention.** The screen source now sends only the ranking, and the
  engine derives hits with `getSignificantFeatures()` (p value by default, `use_q`
  optional), so the two rule sets — screen using p, list using q — are gone.
- **Figures match the rest of the site.** `plotEnrichGsea()` / `plotEnrichOra()`
  switch to `.droma_theme()`. `/api/enrich` supports `format` (png/svg/pdf) and
  `plot_data`, and web uses `figures()` to produce PNG / SVG / PDF / CSV buttons.
- **2026-11-26 figure revision.** ORA's two directions are no longer faceted: a
  single panel uses a signed gene ratio on the x axis (down negative / left, up
  positive / right); GSEA point colour follows the NES sign. Both figures use Up red
  `#B23A48` and Down blue `#2C6E9B` uniformly, with `-log10 FDR` encoded as opacity.
- **MCP** `enrich(ora_direction=)` takes the same values as the API; pasted `genes`
  carry no sign, so only `both` is accepted.

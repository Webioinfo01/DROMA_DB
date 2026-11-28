# Drug Feature figures aligned with SP1 Implementation Plan

> **For Claude:** REQUIRED SUB-SKILL: Use superpowers:executing-plans to implement this plan task-by-task.

**Goal:** Make the four Drug Feature figures (`plotDrugFeatureDatasets` / `plotDrugFeatureGroups`) look and behave like Supplementary Figure 1 a–d of the manuscript, add a user-chosen tumour-type highlight for the by-tumour-type and by-age views, and expose the same figures through the API, the web page and MCP.

**Architecture:** All statistics and drawing stay in the R engine (`R/drugfeature.R`). The API wrapper (`R/browse.R`) and the plumber route (`inst/api/plumber.R`) gain one optional `highlight` parameter. The web shell (`inst/web/site.js`, `index.html`, `site.css`) gains one select that offers the tumour types present in the chosen dataset. MCP (`mcp/server.py`) gains `view` / `highlight` arguments and starts returning the figure it already promises in its type signature. No change to the `age` analysis semantics beyond replacing quantile bins with the manuscript's scatter.

**Tech Stack:** R 4.5, ggplot2, ggbeeswarm (to be added to `Imports`), patchwork, plumber, vanilla JS, Python FastMCP.

---

## Design decisions (agreed with the author)

1. **Palette.** Shared tokens lifted from `article/scripts/sp1_drugfeature_agy.R` and `fig03_pair_agy.R`, defined once in `R/plot.R` as `.dromas_paper()` so later Fig. 3–5 work reuses them:
   `frame #8A827C`, `grid #EDE6E0`, `ref #CEC5BC`, `teal_dark #269990 / teal #3DB5AC`, `amber_dark #C98910 / amber #F6C245`, `coral_dark #D94B5A / coral #EE5D6C`, `cobalt #3272B8`, `cobalt_dark #204F85`, `lilac_dark #7E62AD / lilac #B79BE0`, `slate #5A544E`, `neutral_fill #D9D2CB`, `neutral #9A8F8A`.
2. **By dataset (SP1a).** Boxes coloured by model type with the Fig. 2 dataset-type palette (already in `.dromas_dataset_type_colors()`), jittered points underneath, AUC = 1 reference line when the metric is AUC, ordered by measured n, warm theme.
3. **By tumour type (SP1b).** Boxes ordered by **median** (most sensitive at the top for a lower-is-more-sensitive metric). Default: every box one neutral teal. With `highlight = "<tumour type>"`: that box coral, the others pale grey. Kruskal–Wallis p in a corner annotation. Detection-limit bounds are **dropped** from the box and from n, as the manuscript does, and the subtitle says how many.
4. **By gender (SP1c).** Violin + narrow box + beeswarm, Female coral / Male cobalt, Wilcoxon p and Cliff's δ on a bracket above the groups, n on the x labels, AUC = 1 reference line.
5. **By age (SP1d).** **Scatter** of age × response with OLS fit and 95% CI ribbon, Spearman r and p annotated inside the panel, AUC = 1 reference line. The `bins` argument is kept in the signature for backward compatibility but no longer changes the figure. Default: all points teal. With `highlight`: points of that tumour type coral, the rest pale grey, plus a two-level legend.
6. **Highlight is one tumour type** (single select), offered only for `tumor_type` and `age`. The list of choices is the tumour types actually present in that dataset with measured values (≥ 1). An unknown value is a 400 from the API, not a silent no-op.
7. **The figure and the sample table stay independent.** The tumour-type filter in the form filters the table (and still narrows the data the API returns, exactly as today). The highlight select is a figure control, placed in the figure toolbar next to the Dataset select, and does not touch the table.
8. **Surfaces.** Only the default light surface is restyled. There is no `surface` argument on these two functions, so nothing else moves.
9. **Statistics that change:** age moves from Kruskal–Wallis on quantile bins to Spearman on the raw pairs; by-tumour-type drops detection-limit bounds from the box and from n. Both are disclosed in the subtitle. Everything else (which samples are plotted, min_group = 5, small-group hiding) is unchanged.

---

## Task 1: Paper design tokens in the engine

**Files:**
- Modify: `dromas/Rpackage/DROMAS/R/plot.R` (after `.dromas_system_colors()` in `inventory.R` is *not* the right home; put it next to `.dromas_surface()` at `plot.R:~92`)
- Test: `dromas/Rpackage/DROMAS/tests/testthat/test-plot.R`

**Step 1: Write the failing test**

```r
test_that("paper palette is one named vector with the manuscript tokens", {
  pal <- DROMAS:::.dromas_paper()
  expect_type(pal, "character")
  expect_true(all(c("frame", "grid", "ref", "teal", "coral", "cobalt",
                    "neutral", "neutral_fill") %in% names(pal)))
  # no duplicates: every token must be a distinct role
  expect_equal(length(unique(unname(pal))), length(pal))
})
```

**Step 2: Run it to make sure it fails**

Run: `cd dromas/Rpackage/DROMAS && Rscript -e 'library(testthat); pkgload::load_all(".", quiet=TRUE); test_file("tests/testthat/test-plot.R")'`
Expected: FAIL `could not find function ".dromas_paper"`.

**Step 3: Write minimal implementation**

```r
#' Manuscript palette shared by the library overview and drug feature
#' figures (Supplementary Fig. 1, Figs. 2-5).
#'
#' One named vector so a later figure cannot drift to its own teal. The
#' `_dark` entries outline and fit; the plain entries fill.
#' @return A named character vector.
#' @noRd
.dromas_paper <- function() {
  c(frame = "#8A827C", grid = "#EDE6E0", ref = "#CEC5BC",
    ink = "#222222",
    teal_dark = "#269990", teal = "#3DB5AC",
    amber_dark = "#C98910", amber = "#F6C245",
    coral_dark = "#D94B5A", coral = "#EE5D6C",
    cobalt_dark = "#204F85", cobalt = "#3272B8",
    lilac_dark = "#7E62AD", lilac = "#B79BE0",
    slate = "#5A544E",
    neutral = "#9A8F8A", neutral_fill = "#D9D2CB")
}

#' The manuscript's theme_bw: warm frame and grid, horizontal grid only.
#' @noRd
.dromas_paper_theme <- function(base_size = 11) {
  pal <- .dromas_paper()
  ggplot2::theme_bw(base_size = base_size) +
    ggplot2::theme(
      panel.border = ggplot2::element_rect(colour = pal$frame, fill = NA,
                                           linewidth = 0.4),
      panel.grid.major = ggplot2::element_line(colour = pal$grid, linewidth = 0.25),
      panel.grid.minor = ggplot2::element_blank(),
      axis.ticks = ggplot2::element_line(colour = "black", linewidth = 0.3),
      axis.text = ggplot2::element_text(colour = "black"),
      plot.title = ggplot2::element_text(face = "bold", size = 12),
      plot.subtitle = ggplot2::element_text(size = 9, colour = "grey30"),
      plot.caption = ggplot2::element_text(size = 8.5, colour = "grey30", hjust = 0)
    )
}
```

**Step 4: Run test to verify it passes** — Expected: PASS.

**Step 5: Commit**

```bash
git add dromas/Rpackage/DROMAS/R/plot.R dromas/Rpackage/DROMAS/tests/testthat/test-plot.R
git commit -m "feat(dromas): paper palette and theme tokens shared by SP1 and Fig. 2-5 figures"
git push origin main
```

---

## Task 2: By-dataset figure in the manuscript style (SP1a)

**Files:**
- Modify: `dromas/Rpackage/DROMAS/R/drugfeature.R:21-82`
- Test: `dromas/Rpackage/DROMAS/tests/testthat/test-drugfeature.R`

**Step 1: Write the failing test**

```r
test_that("dataset view uses the Fig. 2 type palette and a warm theme", {
  skip_if_no_db()
  con <- dromas_connect(dromas_test_db()); on.exit(dromas_disconnect(con))
  feature <- dromas_api_drug_feature(con, "Paclitaxel", metric = "auc")
  p <- plotDrugFeatureDatasets(feature)
  built <- ggplot2::ggplot_build(p)
  fills <- built$data[[1]]$fill
  expect_true(all(fills %in% unname(.dromas_dataset_type_colors())))
  expect_equal(p$theme$panel.border$colour, "#8A827C")
})
```

**Step 2: Run → FAIL** (`fill` is `grey20`-ish default / border is black).

**Step 3: Implement** — replace the body of `plotDrugFeatureDatasets()`:

```r
plotDrugFeatureDatasets <- function(feature) {
  df <- .dromas_feature_values(feature)
  info <- feature$datasets[[1]]$metric_info
  pal <- .dromas_paper()
  direction_note <- if (identical(info$direction, "lower_is_more_sensitive")) {
    "lower = more sensitive"
  } else "higher = more sensitive"

  n <- aggregate(value ~ project, df, FUN = function(x) sum(is.finite(x)))
  counts <- stats::setNames(n$value, n$project)
  order <- names(sort(counts, decreasing = TRUE))
  df$project <- factor(df$project, levels = rev(order))
  axis_labels <- stats::setNames(
    paste0(order, " (n = ", format(counts[order], big.mark = ","), ")"), order)
  df$dataset_type <- factor(df$dataset_type,
                            levels = names(.dromas_dataset_type_colors()))

  bound <- df$censor %in% .dromas_bound_flags
  subtitle <- paste0("Stored ", info$name, " (", info$unit, "), ", direction_note)
  if (any(bound)) {
    subtitle <- paste0(subtitle, "; ", format(sum(bound), big.mark = ","),
                       " detection-limit bounds shown as triangles")
  }

  layers <- list(
    ggplot2::geom_point(ggplot2::aes(colour = .data$dataset_type),
                        position = ggplot2::position_jitter(width = 0.16, height = 0, seed = 1L),
                        size = 0.9, alpha = 0.30, shape = 16),
    ggplot2::geom_boxplot(ggplot2::aes(fill = .data$dataset_type,
                                       colour = .data$dataset_type),
                          outlier.shape = NA, alpha = 0.62, width = 0.58,
                          linewidth = 0.32)
  )
  plot <- ggplot2::ggplot(df, ggplot2::aes(.data$project, .data$value)) +
    ggplot2::scale_fill_manual(values = .dromas_dataset_type_colors(), name = NULL, drop = FALSE) +
    ggplot2::scale_colour_manual(values = .dromas_paper_type_dark(), name = NULL, drop = FALSE) +
    layers +
    ggplot2::scale_x_discrete(labels = axis_labels) +
    ggplot2::coord_flip() +
    ggplot2::labs(x = NULL, y = info$name,
                  title = paste0(feature$drug, " response by dataset"), subtitle = subtitle) +
    .dromas_paper_theme() +
    ggplot2::theme(legend.position = "top",
                   panel.grid.major.y = ggplot2::element_blank())
  if (identical(info$direction, "lower_is_more_sensitive") &&
      all(range(df$value, na.rm = TRUE) >= 0) && max(df$value, na.rm = TRUE) <= 1) {
    plot <- plot + ggplot2::geom_hline(yintercept = 1, linetype = "dashed",
                                       colour = pal$ref, linewidth = 0.3)
  }
  plot
}
```

Also add the helper `.dromas_paper_type_dark()` in `drugfeature.R`:

```r
#' Outline colours for the by-dataset boxes: a darker step of each type's hue.
#' @noRd
.dromas_paper_type_dark <- function() {
  pal <- .dromas_paper()
  c(CellLine = pal$teal_dark, PDC = pal$cobalt_dark, PDO = pal$amber_dark,
    PDX = pal$lilac_dark, Clinical = pal$coral_dark)
}
```

**Step 4: Run → PASS.** **Step 5: Commit** `feat(dromas): by-dataset figure in SP1a style`.

---

## Task 3: By-tumour-type figure, median order, highlight (SP1b)

**Files:**
- Modify: `dromas/Rpackage/DROMAS/R/drugfeature.R` (`plotDrugFeatureGroups` + new `.dromas_feature_group_plot()`)
- Test: `tests/testthat/test-drugfeature.R`

**Step 1: Failing tests**

```r
test_that("tumour-type view orders by median and highlights one type", {
  skip_if_no_db()
  con <- dromas_connect(dromas_test_db()); on.exit(dromas_disconnect(con))
  feature <- dromas_api_drug_feature(con, "Bortezomib", metric = "log10_ic50",
                                     projects = "CTRP2")
  p <- plotDrugFeatureGroups(feature, "CTRP2", "tumor_type")
  # bounds are not measurements: they leave the box and the count
  expect_false(any(.dromas_bound_flags %in% p$data$censor))
  # levels run from the largest median (top after flip) to the smallest
  med <- tapply(p$data$value, p$data$group, median)
  expect_true(all(diff(as.numeric(med[levels(p$data$group)])) <= 1e-12))
  # no highlight: one fill for every box
  built <- ggplot2::ggplot_build(p)
  box <- built$data[[which(vapply(built$data, function(d) "fill" %in% names(d) && "lower" %in% names(d), logical(1)))]][1]]
  expect_equal(length(unique(box$fill)), 1L)

  hi <- plotDrugFeatureGroups(feature, "CTRP2", "tumor_type",
                              highlight = levels(p$data$group)[[1]])
  hb <- ggplot2::ggplot_build(hi)
  hbox <- hb$data[[which(vapply(hb$data, function(d) "fill" %in% names(d) && "lower" %in% names(d), logical(1)))]][1]]
  expect_equal(sum(hbox$fill == "#EE5D6C"), 1L)
  expect_error(plotDrugFeatureGroups(feature, "CTRP2", "tumor_type", highlight = "NotATumour"),
               "highlight")
})
```

**Step 2: Run → FAIL.** **Step 3: Implement** (full body, replaces lines 84–182):

```r
plotDrugFeatureGroups <- function(feature, project, group_by, bins = 4L,
                                  min_group = 5L, highlight = NULL) {
  df <- .dromas_feature_values(feature)
  df <- df[df$project == project & is.finite(df$value), , drop = FALSE]
  if (nrow(df) == 0L) stop("No measured values for ", feature$drug, " in ", project, call. = FALSE)
  group_by <- match.arg(group_by, c("tumor_type", "subtype", "gender", "age"))
  info <- feature$datasets[[1]]$metric_info
  pal <- .dromas_paper()

  if (!is.null(highlight)) {
    highlight <- as.character(highlight)[[1]]
    if (!group_by %in% c("tumor_type", "age")) {
      stop("'highlight' applies to the tumor_type and age views only", call. = FALSE)
    }
    present <- unique(df$tumor_type[nzchar(df$tumor_type)])
    if (!nzchar(highlight) || !highlight %in% present) {
      stop("'highlight' must be a tumor type present in ", project, call. = FALSE)
    }
  }

  if (identical(group_by, "age")) return(.dromas_feature_age_plot(df, feature, info, highlight))

  df$group <- df[[group_by]]
  df <- df[nzchar(df$group), , drop = FALSE]
  if (nrow(df) == 0L) stop("No annotated values for grouping by ", group_by, call. = FALSE)
  x_label <- switch(group_by, tumor_type = "Tumor type", subtype = "Subtype", gender = "Gender")

  bound <- df$censor %in% .dromas_bound_flags
  n_bound <- sum(bound)
  df <- df[!bound, , drop = FALSE]          # a bound is not a measurement
  sizes <- table(df$group)
  keep <- names(sizes)[sizes >= min_group]
  dropped <- setdiff(names(sizes), keep)
  df <- df[df$group %in% keep, , drop = FALSE]
  if (nrow(df) < min_group) stop("Every group has fewer than ", min_group, " values", call. = FALSE)

  if (identical(group_by, "tumor_type")) {
    # most sensitive on top for a lower-is-more-sensitive metric
    dec <- identical(info$direction, "lower_is_more_sensitive")
    med <- tapply(df$value, df$group, stats::median)
    lv <- names(sort(med, decreasing = dec))
  } else {
    lv <- keep
  }
  df$group <- factor(df$group, levels = lv)
  df$hi <- identicalHighlight(df$group, highlight)   # see helper below
  ...
}
```

(Then the ggplot body, KW annotation, n labels, the `nlevels > 8 → coord_flip` rule and the subtitle assembly follow the manuscript panel b; the complete code is in the executing agent's brief.)

**Step 4: Run → PASS.** **Step 5: Commit** `feat(dromas): by-tumour-type figure in SP1b style with user highlight`.

---

## Task 4: By-gender figure, violin + box + beeswarm (SP1c)

**Files:** `R/drugfeature.R`, `DESCRIPTION` (add `ggbeeswarm` to Imports), `tests/testthat/test-drugfeature.R`

**Step 1: Failing test**

```r
test_that("gender view draws a violin, a box and a beeswarm with Cliff's delta", {
  skip_if_no_db()
  con <- dromas_connect(dromas_test_db()); on.exit(dromas_disconnect(con))
  feature <- dromas_api_drug_feature(con, "Trametinib", metric = "auc",
                                     projects = "GDSC2", tumor_type = "lung cancer")
  p <- plotDrugFeatureGroups(feature, "GDSC2", "gender")
  geoms <- vapply(p$layers, function(l) as.character(l$geom)[[1]], character(1))
  expect_true("GeomViolin" %in% geoms); expect_true("GeomBoxplot" %in% geoms)
  expect_true(any(grepl("Quasirandom", geoms)))
  expect_match(p$labels$subtitle, "Cliff")
})
```

**Step 2: Run → FAIL.** **Step 3: Implement** the three layers + bracket annotation + `Female = coral / Male = cobalt`, both fills and outlines; the two-group bracket is drawn only when `nlevels(group) == 2`. **Step 4: PASS.** **Step 5: Commit** `feat(dromas): by-gender figure in SP1c style`.

---

## Task 5: By-age scatter (SP1d)

**Files:** `R/drugfeature.R`, `tests/testthat/test-drugfeature.R`

**Step 1: Failing test**

```r
test_that("age view is a scatter with a fit ribbon and an optional highlight", {
  skip_if_no_db()
  con <- dromas_connect(dromas_test_db()); on.exit(dromas_disconnect(con))
  feature <- dromas_api_drug_feature(con, "Cytarabine", metric = "auc",
                                     projects = "GDSC2", tumor_type = "all")
  p <- plotDrugFeatureGroups(feature, "GDSC2", "age")
  geoms <- vapply(p$layers, function(l) as.character(l$geom)[[1]], character(1))
  expect_true("GeomPoint" %in% geoms && "GeomRibbon" %in% geoms && "GeomLine" %in% geoms)
  expect_match(p$labels$x, "age", ignore.case = TRUE)
  expect_match(p$plot_env$annotation, "Spearman")   # the corner text
  expect_true(all(is.finite(p$data$age)))

  hi <- plotDrugFeatureGroups(feature, "GDSC2", "age",
                              highlight = "haematopoietic/lymphoid cancer")
  expect_true(any(hi$data$hi))
  expect_false(all(hi$data$hi))
})
```

**Step 2: Run → FAIL.** **Step 3: Implement** `.dromas_feature_age_plot()`:

```r
.dromas_feature_age_plot <- function(df, feature, info, highlight = NULL) {
  pal <- .dromas_paper()
  df <- df[is.finite(df$age), , drop = FALSE]
  if (nrow(df) < 4L) stop("Too few annotated ages to plot (", nrow(df), " values)", call. = FALSE)
  df$hi <- !is.null(highlight) && identicalHighlight(df$tumor_type, highlight)
  ct <- suppressWarnings(stats::cor.test(df$age, df$value, method = "spearman", exact = FALSE))
  fit <- .dromas_fit_ribbon(df$age, df$value)
  annotation <- sprintf("Spearman r = %s, %s (n = %d)", fmt_num(ct$estimate), fmt_p(ct$p.value), nrow(df))
  n_bound <- sum(df$censor %in% .dromas_bound_flags)
  ...
}
```

Points: `shape 21`, white stroke, fill = coral when `hi`, else `neutral_fill` when a highlight is active, else teal. Legend only when a highlight is active. The ribbon colour is slate (not the highlight colour) because the fit is for **all** points. AUC = 1 reference line when the metric is AUC. **Step 4: PASS.** **Step 5: Commit** `feat(dromas): by-age view as SP1d scatter with optional tumour-type highlight`.

---

## Task 6: API, plumber route, web UI

**Files:**
- Modify: `dromas/Rpackage/DROMAS/R/browse.R` (`dromas_api_drug_feature_plot`, ~line 672)
- Modify: `dromas/Rpackage/DROMAS/inst/api/plumber.R:228-239`
- Modify: `dromas/Rpackage/DROMAS/inst/web/index.html:224-237`
- Modify: `dromas/Rpackage/DROMAS/inst/web/site.js:5568-5710`
- Modify: `dromas/Rpackage/DROMAS/inst/web/site.css:1136-1195`
- Test: `tests/testthat/test-browse.R` (or the file that holds the endpoint tests)

**Step 1: Failing test**

```r
test_that("drug feature plot endpoint passes highlight through", {
  skip_if_no_db()
  con <- dromas_connect(dromas_test_db()); on.exit(dromas_disconnect(con))
  feature <- dromas_api_drug_feature(con, "Cytarabine", metric = "auc", projects = "GDSC2")
  r <- dromas_api_drug_feature_plot(con, "Cytarabine", metric = "auc", project = "GDSC2",
                                    view = "age", highlight = "haematopoietic/lymphoid cancer")
  expect_identical(r$highlight, "haematopoietic/lymphoid cancer")
  expect_type(r$highlight_options, "character")
  expect_true("haematopoietic/lymphoid cancer" %in% r$highlight_options)
  expect_error(dromas_api_drug_feature_plot(con, "Cytarabine", metric = "auc", project = "GDSC2",
                                            view = "age", highlight = "Nope"), "highlight")
})
```

**Step 2: Run → FAIL.** **Step 3: Implement**

- `browse.R`: add `highlight = NULL` to the signature; call `plotDrugFeatureGroups(..., highlight = highlight)`; return `highlight` and `highlight_options = sort(unique(values$tumor_type[nzchar & is.finite(value)]))` for the chosen project; width 9 → keep, height: `age` 5.5, `tumor_type` `max(5.5, 0.42 * n_groups + 2)`.
- `plumber.R`: add `highlight = NULL` to the route signature and pass it through. (plumber turns `?highlight=` absent → `NULL`, present → string.)
- `index.html`: inside `.df-plot-switch-row`, after the Dataset select:
  ```html
  <div class="df-plot-project" id="df-highlight-wrap" hidden>
    <label for="df-highlight">Highlight tumour type</label>
    <select id="df-highlight"><option value="">None</option></select>
  </div>
  ```
- `site.js`: a `dfResult.highlight` field; `syncDfHighlight()` fills the select from `dataset.values` (tumour types with ≥ 1 finite value, sorted) when `view ∈ {tumor_type, age}`, hides otherwise; `change` → set `dfResult.highlight`, `loadDfPlot()`; include `highlight` in the request `params` and in the cache key; caption text per view.
- `site.css`: nothing new needed — `.df-plot-project` already styles the wrapper; drop the `hidden` on wrap only for the two views.
- Reset `dfResult.highlight = null` when the query changes or the Dataset select changes (the option list is per dataset).

**Step 4: Run → PASS.** Render in the browser at `http://127.0.0.1:8760/#drugfeature` (the dev API auto-restarts on R save). **Step 5: Commit** `feat(web): tumour-type highlight select for the by-tumour-type and by-age drug response figures`.

---

## Task 7: MCP parity

**Files:** Modify `dromas/mcp/server.py:686-740`

**Step 1: Manual failing check**

```bash
cd dromas && .venv/bin/python -c 'import ast,sys; t=ast.parse(open("mcp/server.py").read()); f=[n for n in t.body if isinstance(n,ast.FunctionDef) and n.name=="drug_response_profile"][0]; print([a.arg for a in f.args.args])'
```
Expected: `['drug','metric','project','tumor_type','data_type']` — no `view`/`highlight`.

**Step 2: Implement**

```python
@mcp.tool
def drug_response_profile(
    drug: str,
    metric: str = "auc",
    project: str | None = None,
    tumor_type: str = "all",
    data_type: str = "all",
    view: str = "datasets",
    highlight: str | None = None,
) -> list[TextContent | ImageContent]:
    """Show how one drug's response is distributed across datasets, or
    grouped inside one dataset.

    Args:
        drug: ...
        view: "datasets" (across datasets, default), "tumor_type", "gender"
            or "age" (scatter of donor age against response). The grouped
            views need exactly one `project`.
        highlight: optional tumor type to highlight in the "tumor_type" and
            "age" views; one value from the tumor types measured in that
            dataset. None = no highlight.
    """
```
Call `/api/drug_feature_plot` with `view` / `project` / `highlight`; keep the existing summary text; append `_image(data["plot"])`. **Step 3:** `python -m compileall mcp/server.py` and the ast check above shows the new args. **Step 4: Commit** `feat(mcp): drug_response_profile returns the figure and takes view/highlight`.

---

## Task 8: README matrix row + final verification

**Files:** Modify `dromas/README.md:74`

Replace the row with:

```
| Drug response distribution per dataset, by tumour type (median-ordered, optional tumour-type highlight), by gender (violin + box + beeswarm), by age (scatter with fit); the figure and the sample table filter independently | Drug Feature tab (view switch + Highlight select) | `plotDrugFeatureDatasets()` / `plotDrugFeatureGroups(highlight=)` | `GET /api/drug_feature_plot?view=&highlight=` | `drug_response_profile(view=, highlight=)` |
```

Then run the full engine test file and push. Expected: all green apart from the four pre-existing boxplot NA warnings in `test-inventory.R`.

---

## Out of scope (recorded so they are not lost)

- Restyling Fig. 3–5 engine figures (`plotCorrelation`, `plotEventComparison`, `createForestPlot`, …) — next, reusing `.dromas_paper()`.
- Multi-select highlight.
- Filling `sample_anno.MolecularSubtype` for haematological samples from `cmp_model_anno.cancer_type` — a data-build change, separate commit.
- The `<U+2013>` mojibake in the live counts subtitle (plumber locale) — a shell fix, separate commit.

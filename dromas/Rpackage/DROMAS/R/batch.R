# R/batch.R — F group: genome-wide screening for one drug
#
# For a single project we compute one Spearman correlation per feature against
# the drug response vector, then derive p-values from the correlation's
# t statistic. Using `cor()` instead of a per-gene `cor.test()` loop keeps a
# 18k-gene screen around one second; the two agree to numerical precision.

#' Batch screen one drug against every feature of one project
#'
#' @param con A read-only connection created by [dromas_connect()].
#' @param project Project name (one project per call).
#' @param drug Drug name.
#' @param feature_type Omics type, e.g. `"mRNA"`, `"mutation_gene"`,
#'   `"mutation_site"` or `"fusion"`.
#' @param metric `"auc"` (default) or `"log10_ic50"`.
#' @param min_samples Minimum complete pairs per feature. For events this is
#'   the minimum number of samples in each group (at least three).
#' @param p_threshold Significance cutoff used by [getSignificantFeatures()].
#' @param use_q Apply `p_threshold` to the adjusted `q_value` column.
#' @param effect_threshold Minimum absolute effect size used by
#'   [getSignificantFeatures()].
#' @param adjust_method Multiple-testing correction passed to
#'   [stats::p.adjust()].
#' @param max_features Optional cap on the number of features screened (useful
#'   for quick API calls and tests).
#' @param features Optional character vector of exact feature ids to screen
#'   instead of every row. Names are matched case-insensitively against the
#'   table (`"tp53"` finds `"TP53"`); ids no row matches are reported in
#'   `feature_match`. Mutually exclusive with `max_features`.
#' @param censor_filter `"all"` or `"measured"` (IC50 only).
#' @return A list with `feature_type`, `drug`, `metric`, `metric_info`,
#'   `project`, `omics_project` (the project that supplied the feature
#'   matrix, which can differ when a project borrows another project's
#'   omics table), `data` (all screened features with `feature_id`,
#'   `effect_size`, `p_value`, `q_value`, `n_samples`, `direction`),
#'   `significant` (filtered table), `feature_match` (when `features` was
#'   given: requested, matched and unmatched names) and `plots` (filled by
#'   the plotting layer).
#' @export
batchFindSignificantFeatures <- function(con, project, drug,
                                         feature_type = "mRNA",
                                         metric = "auc", min_samples = 3L,
                                         p_threshold = 0.05,
                                         effect_threshold = 0,
                                         adjust_method = "BH",
                                         max_features = NULL,
                                         censor_filter = c("all", "measured"),
                                         geneset_collection = NULL,
                                         features = NULL, use_q = FALSE) {
  censor_filter <- match.arg(censor_filter)
  if (length(project) != 1L) {
    stop("batchFindSignificantFeatures() screens one project per call",
         call. = FALSE)
  }
  if (!is.null(features) && !is.null(max_features)) {
    stop("'features' and 'max_features' are mutually exclusive",
         call. = FALSE)
  }
  if (feature_type %in% .dromas_event_types) {
    res <- batchScreen(
      con, "features", project, project, drug = drug, feature_type = feature_type,
      metric = metric, min_samples = min_samples, p_threshold = p_threshold,
      effect_threshold = effect_threshold, adjust_method = adjust_method,
      max_features = max_features, censor_filter = censor_filter,
      features = features, use_q = use_q
    )
    res$project <- project
    return(c(res, list(plots = NULL)))
  }
  if (identical(feature_type, "pathway")) {
    geneset_collection <- .dromas_geneset_default_if_null(geneset_collection)
  }
  info <- dromas_metric_info(metric)
  drug_table <- dromas_resolve_table(con, project, type = "drug",
                                     metric = metric)
  drug_all <- dromas_load_drug(con, project, drug, metric = metric,
                               censor_filter = censor_filter)

  omics <- dromas_resolve_omics_table(
    con, project, feature_type, samples = names(drug_all),
    geneset_collection = geneset_collection
  )
  matched <- dromas_match_samples(con, omics$table, drug_table)

  feature_match <- NULL
  if (!is.null(features)) {
    feature_match <- .dromas_match_feature_ids(con, omics$table, features)
    if (!length(feature_match$matched)) {
      stop("None of the requested features were found in ", omics$table,
           call. = FALSE)
    }
  }
  mat <- .dromas_load_matrix_cached(
    con, omics$table,
    features = if (is.null(feature_match)) NULL else feature_match$matched,
    samples = matched$a
  )
  if (is.null(feature_match) && !is.null(max_features)) {
    mat <- mat[utils::head(rownames(mat), max_features), , drop = FALSE]
  }
  y <- drug_all[matched$b]
  names(y) <- matched$b

  keep_samples <- is.finite(y)
  mat <- mat[, keep_samples, drop = FALSE]
  y <- y[keep_samples]

  if (ncol(mat) < min_samples) {
    stop("Only ", ncol(mat), " samples with drug response for ", project,
         " / ", drug, " (min_samples = ", min_samples, ")", call. = FALSE)
  }

  # rho and the per-row tie flag in one pass (see spearman-rows.R)
  stats_ <- .dromas_spearman_rows(mat, y)
  rho <- stats_$rho

  # y has been filtered to finite values, so the paired count per feature is
  # simply its number of non-missing expression values
  n <- stats_$n

  ok <- is.finite(rho) & n >= min_samples & n > 2
  rho <- rho[ok]
  n <- n[ok]
  tied <- stats_$tied[ok]
  feature_ids <- rownames(mat)[ok]

  # The same p-value the pair page reports: exact when the paired ranks are
  # tie-free, the t approximation otherwise (see cor.test()).
  p <- .dromas_spearman_p(rho, n, tied)

  data <- data.frame(
    feature_id = feature_ids,
    effect_size = rho,
    p_value = p,
    q_value = stats::p.adjust(p, method = adjust_method),
    n_samples = as.integer(n),
    direction = ifelse(rho < 0, "negative", "positive"),
    stringsAsFactors = FALSE
  )
  data <- data[order(data$p_value), , drop = FALSE]
  rownames(data) <- NULL

  list(
    project = project,
    omics_project = omics$project,
    feature_type = feature_type,
    drug = drug,
    metric = metric,
    metric_info = info,
    data = data,
    significant = getSignificantFeatures(
      data, p_threshold = p_threshold, effect_threshold = effect_threshold,
      use_q = use_q
    ),
    feature_match = feature_match,
    plots = NULL
  )
}

#' Filter a screening table
#'
#' @param data A data.frame returned in `$data` by
#'   [batchFindSignificantFeatures()], or the result list itself.
#' @param p_threshold Significance cutoff (`NULL` disables).
#' @param effect_threshold Minimum absolute effect size (`NULL` disables).
#' @param use_q Apply `p_threshold` to the adjusted `q_value` column.
#' @param n_samples_min Minimum number of paired samples.
#' @return The filtered data.frame.
#' @export
getSignificantFeatures <- function(data, p_threshold = 0.05,
                                   effect_threshold = 0,
                                   use_q = FALSE,
                                   n_samples_min = 3L) {
  if (is.list(data) && !is.data.frame(data)) {
    data <- data$data
  }
  if (is.null(data) || nrow(data) == 0L) {
    return(data)
  }
  keep <- rep(TRUE, nrow(data))
  if (!is.null(p_threshold)) {
    column <- if (isTRUE(use_q)) "q_value" else "p_value"
    if (isTRUE(use_q) && !column %in% names(data)) {
      stop("use_q = TRUE needs a q_value column", call. = FALSE)
    }
    keep <- keep & !is.na(data[[column]]) & data[[column]] <= p_threshold
  }
  if (!is.null(effect_threshold)) {
    keep <- keep & !is.na(data$effect_size) &
      abs(data$effect_size) >= effect_threshold
  }
  # The sample floor applies to a table with one row per dataset pair, where
  # `n_samples` is that pair's count. A pooled table (advanced batch) has no
  # such column: its floor is the `min_samples` every combination already met,
  # and `n_total` sums the datasets, so comparing it with 3 would pass any row.
  if (!is.null(n_samples_min) && "n_samples" %in% names(data)) {
    keep <- keep & !is.na(data$n_samples) & data$n_samples >= n_samples_min
  }
  out <- data[keep, , drop = FALSE]
  rownames(out) <- NULL
  out
}

#' Intersect significant features across screens
#'
#' @param screens A list of data.frames (or results of
#'   [batchFindSignificantFeatures()]).
#' @param by `"direction"` keeps only features whose effect sign is identical
#'   across screens; `"any"` keeps any shared feature.
#' @return A data.frame with `feature_id`, one `effect_size_*` column per
#'   screen, `mean_effect_size`, `n_screens` and `direction`.
#' @export
getIntersectSignificantFeatures <- function(screens, by = c("direction", "any")) {
  by <- match.arg(by)
  tables <- lapply(screens, function(x) {
    if (is.list(x) && !is.data.frame(x)) x$data else x
  })
  if (length(tables) == 0L) {
    return(data.frame())
  }

  shared <- Reduce(intersect, lapply(tables, `[[`, "feature_id"))
  if (length(shared) == 0L) {
    return(data.frame(
      feature_id = character(0), mean_effect_size = numeric(0),
      n_screens = integer(0), direction = character(0)
    ))
  }

  effects <- lapply(seq_along(tables), function(i) {
    tables[[i]]$effect_size[match(shared, tables[[i]]$feature_id)]
  })
  names(effects) <- paste0("effect_size_", seq_along(tables))
  effects_df <- as.data.frame(effects, stringsAsFactors = FALSE)
  effects_df$feature_id <- shared

  if (identical(by, "direction")) {
    same <- apply(effects_df[seq_along(tables)], 1, function(x) {
      all(x > 0) || all(x < 0)
    })
    effects_df <- effects_df[same, , drop = FALSE]
  }
  if (nrow(effects_df) == 0L) {
    return(effects_df)
  }

  effects_df$mean_effect_size <- rowMeans(as.matrix(effects_df[seq_along(tables)]))
  effects_df$n_screens <- length(tables)
  effects_df$direction <- ifelse(effects_df$mean_effect_size < 0,
                                 "negative", "positive")
  effects_df <- effects_df[, c("feature_id", names(effects),
                               "mean_effect_size", "n_screens", "direction")]
  rownames(effects_df) <- NULL
  effects_df
}

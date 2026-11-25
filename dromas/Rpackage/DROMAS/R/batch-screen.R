# R/batch-screen.R — directional and cross-dataset batch screens
#
# batchFindSignificantFeatures() screens one drug against every feature of a
# single matrix. This layer reuses the same correlation and significance code
# for the opposite direction (one feature against every drug) and for every
# combination of the selected response and omics datasets.

#' First feature ids of a table
#'
#' @param con A read-only connection created by [dromas_connect()].
#' @param table Table name.
#' @param limit Maximum number of ids.
#' @return Character vector of feature ids in table order.
#' @noRd
.dromas_first_feature_ids <- function(con, table, limit) {
  parsed <- dromas_pathway_parse(table)
  if (!is.null(parsed)) {
    if (is.null(limit)) return(NULL)
    scores <- dromas_gsva_scores(con, parsed$project, parsed$collection)$scores
    ids <- rownames(scores)
    return(if (is.finite(limit)) utils::head(ids, as.integer(limit)) else ids)
  }
  if (is.null(limit)) return(NULL)
  sql <- sprintf("SELECT feature_id FROM %s",
                 as.character(DBI::dbQuoteIdentifier(con, table)))
  if (is.finite(limit)) sql <- paste0(sql, " LIMIT ?")
  as.character(DBI::dbGetQuery(con, sql,
                               params = if (is.finite(limit)) list(as.integer(limit)) else NULL)$feature_id)
}

#' The table whose rows a screen reads
#'
#' @param con A read-only connection created by [dromas_connect()].
#' @param project Project name.
#' @param direction `"features"` (screen omics rows) or `"drugs"` (screen
#'   drug rows).
#' @param feature_type,metric Omics type / drug metric.
#' @return A table name accepted by [dromas_load_matrix()].
#' @noRd
.dromas_screen_table <- function(con, project, direction, feature_type,
                                 metric = "auc", geneset_collection = NULL) {
  if (identical(direction, "features")) {
    dromas_matrix_table(con, project, feature_type,
                        geneset_collection = geneset_collection)
  } else {
    dromas_resolve_table(con, project, type = "drug", metric = metric)
  }
}

#' Screen one anchor against every row of the other matrix
#'
#' @param con A read-only connection created by [dromas_connect()].
#' @param direction `"features"` fixes a drug and screens omics features;
#'   `"drugs"` fixes a feature and screens drugs.
#' @param drug_project,omics_project Response and omics project names.
#' @param drug Drug name for `direction = "features"`.
#' @param feature Feature id for `direction = "drugs"`.
#' @param features Optional character vector of exact ids to screen on the
#'   screened side: feature ids for `direction = "features"`, drug names for
#'   `direction = "drugs"`. Matching is case-insensitive; ids the table does
#'   not measure are reported in `feature_match`. Mutually exclusive with
#'   `max_features`.
#' @inheritParams batchFindSignificantFeatures
#' @return A result list as [batchFindSignificantFeatures()], with the anchor
#'   and the two dataset names attached.
#' @export
batchScreen <- function(con, direction = c("features", "drugs"),
                        drug_project, omics_project, drug = NULL,
                        feature = NULL, feature_type = "mRNA", metric = "auc",
                        min_samples = 3L, p_threshold = 0.05,
                        effect_threshold = 0, adjust_method = "BH",
                        max_features = NULL, censor_filter = "all",
                        geneset_collection = NULL, features = NULL) {
  direction <- match.arg(direction)
  if (!is.null(features) && !is.null(max_features)) {
    stop("'features' and 'max_features' are mutually exclusive",
         call. = FALSE)
  }
  info <- dromas_metric_info(metric)
  drug_table <- dromas_resolve_table(con, drug_project, type = "drug",
                                     metric = metric)
  resolved <- dromas_resolve_omics_table(
    con, omics_project, feature_type,
    samples = .dromas_sample_columns(con, drug_table),
    geneset_collection = geneset_collection
  )
  omics_table <- resolved$table
  matched <- dromas_match_samples(con, omics_table, drug_table)

  n <- nrow(matched)
  if (n < min_samples) {
    stop("Only ", n, " matched samples for ", drug_project, " / ", omics_project,
         " (min_samples = ", min_samples, ")", call. = FALSE)
  }

  # Load the full matrix of the side being screened; the anchor is a single
  # vector. Both sides are restricted to the matched sample columns.
  feature_match <- NULL
  if (identical(direction, "features")) {
    if (is.null(drug)) {
      stop("'drug' is required for a feature screen", call. = FALSE)
    }
    anchor <- dromas_load_drug(con, drug_project, drug, metric = metric,
                               censor_filter = censor_filter,
                               samples = matched$b)
    screen_features <- .dromas_first_feature_ids(con, omics_table, max_features)
    if (!is.null(features)) {
      feature_match <- .dromas_match_feature_ids(con, omics_table, features)
      if (!length(feature_match$matched)) {
        stop("None of the requested features were found in ", omics_table,
             call. = FALSE)
      }
      screen_features <- feature_match$matched
    }
    screen <- .dromas_load_matrix_cached(con, omics_table, samples = matched$a,
                                         features = screen_features)
  } else {
    if (is.null(feature)) {
      stop("'feature' is required for a drug screen", call. = FALSE)
    }
    anchor_mat <- dromas_load_matrix(con, omics_table, features = feature,
                                     samples = matched$a)
    anchor <- as.numeric(anchor_mat[1, ])
    names(anchor) <- colnames(anchor_mat)
    screen_features <- .dromas_first_feature_ids(con, drug_table, max_features)
    if (!is.null(features)) {
      feature_match <- .dromas_match_feature_ids(con, drug_table, features)
      if (!length(feature_match$matched)) {
        stop("None of the requested drugs were found in ", drug_table,
             call. = FALSE)
      }
      screen_features <- feature_match$matched
    }
    screen <- .dromas_load_matrix_cached(con, drug_table, samples = matched$b,
                                         features = screen_features)
  }

  keep <- is.finite(anchor) & !is.na(anchor)
  screen <- screen[, keep, drop = FALSE]
  anchor <- anchor[keep]
  if (length(anchor) < min_samples) {
    stop("Only ", length(anchor), " complete pairs (min_samples = ",
         min_samples, ")", call. = FALSE)
  }
  # rho and the per-row tie flag in one pass (see spearman-rows.R)
  stats_ <- .dromas_spearman_rows(screen, anchor)
  rho <- stats_$rho
  n <- stats_$n
  ok <- is.finite(rho) & n >= min_samples & n > 2
  rho <- rho[ok]
  n <- n[ok]
  tied <- stats_$tied[ok]
  feature_ids <- rownames(screen)[ok]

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
    direction = direction,
    drug_project = drug_project,
    omics_project = resolved$project,
    feature_type = feature_type,
    metric = metric,
    metric_info = info,
    drug = drug,
    feature = feature,
    data = data,
    significant = getSignificantFeatures(
      data, p_threshold = p_threshold, effect_threshold = effect_threshold
    ),
    feature_match = feature_match
  )
}

#' Screen every selected response dataset against every selected omics dataset
#'
#' The combinations are analysed together with the engine behind
#' [analyzeDrugOmicCross()]: one vectorised correlation per combination gives
#' the per-dataset statistics of every screened row, which are then pooled
#' per row with [dromas_meta_concon_many()]. The result therefore has one row
#' per screened feature, not one per feature and dataset pair, and its pooled
#' numbers are the ones the pair page shows for that feature.
#' Combinations that cannot be analysed are collected in `skipped`.
#'
#' @param con A read-only connection created by [dromas_connect()].
#' @param params A list with `direction`, `drug_projects`, `omic_projects`,
#'   the anchor (`drug` or `feature`), the screening settings, and either
#'   `features` (explicit ids to pool, matched case-insensitively per dataset;
#'   mutually exclusive with `max_features`) or `max_features`.
#' @return A list with one row per screened feature in `data` (pooled
#'   `effect_size`, `p_value`, `q_value`, `n_datasets`, `i2`, ...),
#'   per-combination statistics in `studies`, one row per analysed dataset
#'   pair in `summary`, and `skipped`.
#' @export
batchScreenAdvanced <- function(con, params) {
  plan <- .dromas_advanced_plan(con, params)
  setup <- .dromas_cross_load(plan$cross)
  .dromas_advanced_assemble(
    setup, .dromas_cross_stats(
      setup, Filter(function(c) is.null(c$problem), setup$combos)
    ),
    adjust_method = plan$adjust_method, feature_type = plan$feature_type,
    metric = plan$metric, feature_match = plan$feature_match,
    feature_skipped = plan$feature_skipped
  )
}

#' The arguments of an advanced screen, and its cross plan
#'
#' Resolves the parameters the way [batchScreenAdvanced()] always did and
#' makes the cross plan (which combinations, which columns each table is
#' read with). Reading the values is left to [.dromas_cross_load()], so that
#' a task can do it in batches (R/tasks.R).
#' @return A list with `cross` (the plan), `adjust_method`, `feature_type`
#'   and `metric`.
#' @noRd
.dromas_advanced_plan <- function(con, params) {
  direction <- .dromas_param_chr(params, "direction",
                                 .dromas_param_chr(params, "mode", "features"))
  drug_projects <- unique(as.character(.dromas_param(params, "drug_projects")))
  omic_projects <- unique(as.character(.dromas_param(params, "omic_projects")))
  if (!length(drug_projects) || !length(omic_projects)) {
    stop("At least one response and one omics dataset are required",
         call. = FALSE)
  }
  adjust_method <- .dromas_param_chr(params, "adjust_method", "BH")
  max_features <- .dromas_param_int(params, "max_features", NULL)
  min_samples <- .dromas_param_num(params, "min_samples", 3L)
  feature_type <- .dromas_param_chr(params, "feature_type", "mRNA")
  metric <- .dromas_param_chr(params, "metric", "auc")
  censor_filter <- .dromas_param_chr(params, "censor_filter", "all")
  tumor_type <- .dromas_param_chr(params, "tumor_type", "all")
  geneset_collection <- .dromas_param_chr(params, "geneset_collection", NULL)
  if (identical(feature_type, "pathway")) {
    geneset_collection <- .dromas_geneset_default_if_null(geneset_collection)
  }

  if (identical(direction, "features")) {
    anchor <- .dromas_param_chr(params, "drug")
    if (is.null(anchor)) stop("'drug' is required for a feature screen",
                              call. = FALSE)
  } else {
    anchor <- .dromas_param_chr(params, "feature")
    if (is.null(anchor)) stop("'feature' is required for a drug screen",
                              call. = FALSE)
  }

  # An explicit list screens exactly those ids; `max_features` keeps the first
  # rows the screened tables share. The tables list their features in
  # different orders, so "first N of each" would pool the union of N-sized
  # sets (10 and 10 can give 11); only ids are read to find the shared set.
  # NULL loads every row.
  features <- .dromas_param(params, "features", NULL)
  if (!is.null(features)) {
    features <- unique(trimws(as.character(unlist(features, use.names = FALSE))))
    features <- features[!is.na(features) & nzchar(features)]
    if (!length(features)) features <- NULL
  }
  if (!is.null(features) && !is.null(max_features)) {
    stop("'features' and 'max_features' are mutually exclusive",
         call. = FALSE)
  }
  unit <- if (identical(direction, "features")) "features" else "drugs"
  feature_ids <- NULL
  feature_match <- NULL
  feature_skipped <- .dromas_skipped_frame()
  if (!is.null(features)) {
    screen_projects <- if (identical(direction, "features")) omic_projects else drug_projects
    matches <- stats::setNames(lapply(screen_projects, function(p) {
      table <- .dromas_screen_table(con, p, direction, feature_type, metric,
                                    geneset_collection)
      .dromas_match_feature_ids(con, table, features)
    }), screen_projects)
    feature_ids <- lapply(matches, `[[`, "matched")
    measured_any <- unique(unlist(feature_ids, use.names = FALSE))
    counts <- vapply(feature_ids, length, integer(1))
    feature_match <- list(
      requested = features,
      matched = measured_any,
      unmatched = features[!tolower(features) %in% tolower(measured_any)],
      datasets = data.frame(project = screen_projects, n_matched = counts,
                            stringsAsFactors = FALSE)
    )
    # A dataset that measures none of the requested ids has nothing to screen.
    # Report it in `skipped` and leave it out of the combinations instead of
    # letting an empty matrix fail the whole run.
    empty <- screen_projects[counts == 0L]
    if (length(empty)) {
      for (p in empty) {
        anchors <- if (identical(direction, "features")) drug_projects else omic_projects
        for (a in anchors) {
          feature_skipped <- rbind(feature_skipped, data.frame(
            drug_project = if (identical(direction, "features")) a else p,
            omics_project = if (identical(direction, "features")) p else a,
            n_matched = 0L,
            reason = paste0("None of the requested ", unit,
                            " are measured in this dataset"),
            stringsAsFactors = FALSE
          ))
        }
      }
      if (identical(direction, "features")) {
        omic_projects <- setdiff(omic_projects, empty)
      } else {
        drug_projects <- setdiff(drug_projects, empty)
      }
      feature_ids[empty] <- NULL
    }
    if (!length(drug_projects) || !length(omic_projects)) {
      stop("None of the requested ", unit,
           " are measured in the selected datasets", call. = FALSE)
    }
  } else if (!is.null(max_features)) {
    screen_projects <- if (identical(direction, "features")) omic_projects else drug_projects
    tables <- lapply(screen_projects, function(p) {
      .dromas_screen_table(con, p, direction, feature_type, metric,
                           geneset_collection)
    })
    shared <- Reduce(intersect, lapply(
      tables, function(table) .dromas_first_feature_ids(con, table, limit = Inf)
    ))
    shared <- head(shared[!is.na(shared)], max_features)
    feature_ids <- stats::setNames(rep(list(shared), length(screen_projects)),
                                   screen_projects)
  }
  list(
    cross = .dromas_cross_plan(
      con, direction, drug_projects, omic_projects, anchor,
      feature_type, metric, censor_filter, tumor_type, min_samples,
      features = feature_ids, geneset_collection = geneset_collection
    ),
    adjust_method = adjust_method, feature_type = feature_type, metric = metric,
    feature_match = feature_match, feature_skipped = feature_skipped
  )
}

#' Pool the statistics of an advanced screen
#'
#' @param stats Per-combination statistics, as [.dromas_cross_stats()]
#'   returns. When they are a part of the screen (a stopped task), the
#'   response says so in `cancelled` and `n_pending`.
#' @inheritParams batchScreenAdvanced
#' @return The response of [batchScreenAdvanced()].
#' @noRd
.dromas_advanced_assemble <- function(setup, stats, adjust_method = "BH",
                                      feature_type = "mRNA", metric = "auc",
                                      feature_match = NULL,
                                      feature_skipped = NULL) {
  direction <- setup$direction
  skipped <- .dromas_skipped_frame()
  if (!is.null(feature_skipped) && nrow(feature_skipped)) {
    skipped <- rbind(feature_skipped, skipped)
  }
  for (combo in setup$combos) {
    if (!is.null(combo$problem)) {
      skipped <- rbind(skipped, data.frame(
        drug_project = combo$drug_project, omics_project = combo$omic_project,
        n_matched = as.integer(combo$n_matched), reason = combo$problem,
        stringsAsFactors = FALSE
      ))
    }
  }
  rownames(skipped) <- NULL

  stopped <- isTRUE(attr(stats, "cancelled"))
  if (stopped) {
    # the combinations that were not computed are reported as skipped, so
    # that the counts of the response add up
    pending <- attr(stats, "pending")
    for (key in pending) {
      combo <- Filter(function(c) identical(c$key, key), setup$combos)[[1]]
      skipped <- rbind(skipped, data.frame(
        drug_project = combo$drug_project, omics_project = combo$omic_project,
        n_matched = as.integer(combo$n_matched), reason = "Stopped before this combination was computed",
        stringsAsFactors = FALSE
      ))
    }
    attr(stats, "cancelled") <- NULL
  }

  summary <- .dromas_advanced_summary(stats)
  if (!nrow(stats)) {
    data <- .dromas_advanced_empty()
  } else {
    data <- dromas_meta_concon_many(stats)
    # with several combinations, a feature seen in only one has no pooled
    # estimate to compare with the others (its p is a single-dataset p); it
    # is dropped rather than ranked against true pooled rows
    if (nrow(summary) >= 2L) data <- data[data$n_datasets >= 2L, , drop = FALSE]
    if (nrow(data)) {
      data$q_value <- stats::p.adjust(data$p_value, method = adjust_method)
      # total complete pairs behind the pooled estimate, summed over datasets
      totals <- tapply(stats$n, stats$feature_id, sum)
      data$n_total <- as.integer(totals[data$feature_id])
      data <- data[, c("feature_id", "effect_size", "p_value", "q_value",
                       "n_datasets", "n_total", "ci_lower", "ci_upper",
                       "pi_lower", "pi_upper", "tau2", "i2", "method",
                       "direction")]
    } else {
      data <- .dromas_advanced_empty()
    }
  }
  rownames(data) <- NULL
  out <- list(direction = direction, data = data, studies = stats,
              summary = summary, skipped = skipped,
              feature_type = feature_type, metric = metric,
              metric_info = dromas_metric_info(metric),
              feature_match = feature_match)
  if (stopped) {
    out$cancelled <- TRUE
    out$n_pending <- length(pending)
  }
  out
}

#' Per-combination row counts for the summary table
#' @noRd
.dromas_advanced_summary <- function(stats) {
  if (!nrow(stats)) {
    return(data.frame(
      study = character(0), drug_project = character(0),
      omics_project = character(0), n_features = integer(0),
      n_significant = integer(0), stringsAsFactors = FALSE
    ))
  }
  rows <- lapply(unique(stats$study), function(key) {
    s <- stats[stats$study == key, , drop = FALSE]
    data.frame(
      study = key, drug_project = s$drug_project[[1]],
      omics_project = s$omics_project[[1]], n_features = nrow(s),
      n_significant = sum(s$p <= 0.05), stringsAsFactors = FALSE
    )
  })
  do.call(rbind, rows)
}

#' Empty advanced result with the full column set
#' @noRd
.dromas_advanced_empty <- function() {
  data.frame(
    feature_id = character(0), effect_size = numeric(0), p_value = numeric(0),
    q_value = numeric(0), n_datasets = integer(0), n_total = integer(0),
    ci_lower = numeric(0), ci_upper = numeric(0), pi_lower = numeric(0),
    pi_upper = numeric(0), tau2 = numeric(0), i2 = numeric(0),
    method = character(0), direction = character(0), stringsAsFactors = FALSE
  )
}

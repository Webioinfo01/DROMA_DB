# R/batch-screen.R — directional and cross-dataset batch screens
#
# batchFindSignificantFeatures() screens one drug against every feature of a
# single matrix. This layer reuses the same correlation and significance code
# for the opposite direction (one feature against every drug) and for every
# combination of the selected response and omics datasets.

#' First feature ids of a table
#'
#' @param con A read-only connection created by [droma_connect()].
#' @param table Table name.
#' @param limit Maximum number of ids.
#' @return Character vector of feature ids in table order.
#' @noRd
.droma_first_feature_ids <- function(con, table, limit) {
  parsed <- droma_pathway_parse(table)
  if (!is.null(parsed)) {
    if (is.null(limit)) return(NULL)
    scores <- droma_gsva_scores(con, parsed$project, parsed$collection)$scores
    ids <- rownames(scores)
    return(if (is.finite(limit)) utils::head(ids, as.integer(limit)) else ids)
  }
  if (is.null(limit)) return(NULL)
  source <- DBI::dbQuoteIdentifier(con, table)
  sql <- if (identical(.droma_table_layout(con, table), "sparse")) {
    col <- DBI::dbQuoteIdentifier(con, .droma_event_column(con, table))
    paste0("SELECT ", col, " AS feature_id FROM ", source,
           " WHERE ", col, " IS NOT NULL AND ", col, " != ''",
           " GROUP BY ", col, " ORDER BY COUNT(DISTINCT samples) DESC, feature_id")
  } else paste0("SELECT feature_id FROM ", source)
  if (is.finite(limit)) sql <- paste0(sql, " LIMIT ?")
  as.character(DBI::dbGetQuery(con, sql,
                               params = if (is.finite(limit)) list(as.integer(limit)) else NULL)$feature_id)
}

#' The table whose rows a screen reads
#'
#' @param con A read-only connection created by [droma_connect()].
#' @param project Project name.
#' @param direction `"features"` (screen omics rows) or `"drugs"` (screen
#'   drug rows).
#' @param feature_type,metric Omics type / drug metric.
#' @return A matrix or event table name.
#' @noRd
.droma_screen_table <- function(con, project, direction, feature_type,
                                 metric = "auc", geneset_collection = NULL) {
  if (identical(direction, "features")) {
    if (feature_type %in% .droma_event_types) {
      return(.droma_event_table_direct(con, project, feature_type))
    }
    droma_matrix_table(con, project, feature_type,
                        geneset_collection = geneset_collection)
  } else {
    droma_resolve_table(con, project, type = "drug", metric = metric)
  }
}

#' Screen one anchor against the drugs or features of a dataset pair
#'
#' Event screens use the Wilcoxon rank-sum test and Cliff's delta. Each group
#' needs `min_samples` finite response values. Matching uses harmonized sample
#' identifiers and only includes samples present in the event table.
#'
#' @param con A read-only connection created by [droma_connect()].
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
                        geneset_collection = NULL, features = NULL,
                        use_q = FALSE) {
  direction <- match.arg(direction)
  if (!is.null(features) && !is.null(max_features)) {
    stop("'features' and 'max_features' are mutually exclusive",
         call. = FALSE)
  }
  if (feature_type %in% .droma_event_types) {
    return(.droma_batch_event(
      con, direction, drug_project, omics_project, drug, feature, feature_type,
      metric, min_samples, p_threshold, effect_threshold, adjust_method,
      max_features, censor_filter, features, use_q
    ))
  }
  info <- droma_metric_info(metric)
  drug_table <- droma_resolve_table(con, drug_project, type = "drug",
                                     metric = metric)
  resolved <- droma_resolve_omics_table(
    con, omics_project, feature_type,
    samples = .droma_sample_columns(con, drug_table),
    geneset_collection = geneset_collection
  )
  omics_table <- resolved$table
  matched <- droma_match_samples(con, omics_table, drug_table)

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
    anchor <- droma_load_drug(con, drug_project, drug, metric = metric,
                               censor_filter = censor_filter,
                               samples = matched$b)
    screen_features <- .droma_first_feature_ids(con, omics_table, max_features)
    if (!is.null(features)) {
      feature_match <- .droma_match_feature_ids(con, omics_table, features)
      if (!length(feature_match$matched)) {
        stop("None of the requested features were found in ", omics_table,
             call. = FALSE)
      }
      screen_features <- feature_match$matched
    }
    screen <- .droma_load_matrix_cached(con, omics_table, samples = matched$a,
                                         features = screen_features)
  } else {
    if (is.null(feature)) {
      stop("'feature' is required for a drug screen", call. = FALSE)
    }
    anchor_mat <- droma_load_matrix(con, omics_table, features = feature,
                                     samples = matched$a)
    anchor <- as.numeric(anchor_mat[1, ])
    names(anchor) <- colnames(anchor_mat)
    screen_features <- .droma_first_feature_ids(con, drug_table, max_features)
    if (!is.null(features)) {
      feature_match <- .droma_match_feature_ids(con, drug_table, features)
      if (!length(feature_match$matched)) {
        stop("None of the requested drugs were found in ", drug_table,
             call. = FALSE)
      }
      screen_features <- feature_match$matched
    }
    screen <- .droma_load_matrix_cached(con, drug_table, samples = matched$b,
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
  stats_ <- .droma_spearman_rows(screen, anchor)
  rho <- stats_$rho
  n <- stats_$n
  ok <- is.finite(rho) & n >= min_samples & n > 2
  rho <- rho[ok]
  n <- n[ok]
  tied <- stats_$tied[ok]
  feature_ids <- rownames(screen)[ok]

  # The same p-value the pair page reports: exact when the paired ranks are
  # tie-free, the t approximation otherwise (see cor.test()).
  p <- .droma_spearman_p(rho, n, tied)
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
      data, p_threshold = p_threshold, effect_threshold = effect_threshold,
      use_q = use_q
    ),
    feature_match = feature_match
  )
}

#' Screen every selected response dataset against every selected omics dataset
#'
#' The combinations use the same engine as [analyzeDrugOmicCross()].
#' Continuous features pool Spearman correlations and event features pool
#' Cliff's deltas. The result has one pooled row per tested item.
#' Combinations that cannot be analysed are collected in `skipped`.
#'
#' @param con A read-only connection created by [droma_connect()].
#' @param params A list with `direction`, `drug_projects`, `omic_projects`,
#'   the anchor (`drug` or `feature`), the screening settings, and either
#'   `features` (explicit ids to pool, matched case-insensitively per dataset;
#'   mutually exclusive with `max_features`) or `max_features`. `dedup`
#'   (default `TRUE`) excludes combinations sharing samples with a retained
#'   combination of the same response dataset, preferring the most matched
#'   samples. Disjoint combinations can both be retained. `FALSE` pools every
#'   eligible combination; when response values are reused, the pooled CI and
#'   p-value are nominal.
#' @return A list with one row per screened feature in `data` (pooled
#'   `effect_size`, `p_value`, `q_value`, `n_datasets`, `i2`, ...),
#'   one row per item that only one dataset could test in `single` (that
#'   study's own effect and test, with `study`, `n_samples` and, for events,
#'   `n_event` / `n_no_event` / `n_excluded`), per-combination statistics in
#'   `studies` (with `used` marking the rows that entered the pool), one row
#'   per analysed dataset pair in `summary`, `skipped`, `overlap` (pairs of
#'   combinations that shared response samples; with `dedup = TRUE` at most one
#'   of each pair entered the pool) and `dedup`. `q_value` in `data` and
#'   `single` comes from one BH correction over both, so an item's q does not
#'   move between the two views.
#' @export
batchScreenAdvanced <- function(con, params) {
  plan <- .droma_advanced_plan(con, params)
  setup <- .droma_cross_load(plan$cross)
  .droma_advanced_assemble(
    setup, .droma_cross_stats(
      setup, Filter(function(c) is.null(c$problem), setup$combos)
    ),
    adjust_method = plan$adjust_method, feature_type = plan$feature_type,
    metric = plan$metric, feature_match = plan$feature_match,
    feature_skipped = plan$feature_skipped, dedup = plan$dedup
  )
}

#' The arguments of an advanced screen, and its cross plan
#'
#' Resolves the parameters the way [batchScreenAdvanced()] always did and
#' makes the cross plan (which combinations, which columns each table is
#' read with). Reading the values is left to [.droma_cross_load()], so that
#' a task can do it in batches (R/tasks.R).
#' @return A list with `cross` (the plan), `adjust_method`, `feature_type`,
#'   `metric` and `dedup`.
#' @noRd
.droma_advanced_plan <- function(con, params) {
  direction <- .droma_param_chr(params, "direction",
                                 .droma_param_chr(params, "mode", "features"))
  drug_projects <- unique(as.character(.droma_param(params, "drug_projects")))
  omic_projects <- unique(as.character(.droma_param(params, "omic_projects")))
  if (!length(drug_projects) || !length(omic_projects)) {
    stop("At least one response and one omics dataset are required",
         call. = FALSE)
  }
  adjust_method <- .droma_param_chr(params, "adjust_method", "BH")
  dedup <- .droma_param_lgl(params, "dedup", TRUE)
  max_features <- .droma_param_int(params, "max_features", NULL)
  min_samples <- .droma_param_num(params, "min_samples", 3L)
  feature_type <- .droma_param_chr(params, "feature_type", "mRNA")
  event <- feature_type %in% .droma_event_types
  metric <- .droma_param_chr(params, "metric", "auc")
  censor_filter <- .droma_param_chr(params, "censor_filter", "all")
  tumor_type <- .droma_param(params, "tumor_type", "all")
  geneset_collection <- .droma_param_chr(params, "geneset_collection", NULL)
  if (identical(feature_type, "pathway")) {
    geneset_collection <- .droma_geneset_default_if_null(geneset_collection)
  }

  if (identical(direction, "features")) {
    anchor <- .droma_param_chr(params, "drug")
    if (is.null(anchor)) stop("'drug' is required for a feature screen",
                              call. = FALSE)
  } else {
    anchor <- .droma_param_chr(params, "feature")
    if (is.null(anchor)) stop("'feature' is required for a drug screen",
                              call. = FALSE)
  }

  # An explicit list screens exactly those ids; `max_features` keeps the first
  # rows the screened tables share. The tables list their features in
  # different orders, so "first N of each" would pool the union of N-sized
  # sets (10 and 10 can give 11); only ids are read to find the shared set.
  # NULL loads every row.
  features <- .droma_param(params, "features", NULL)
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
  feature_skipped <- .droma_skipped_frame()
  if (!is.null(features)) {
    screen_projects <- if (identical(direction, "features")) omic_projects else drug_projects
    matches <- stats::setNames(lapply(screen_projects, function(p) {
      table <- .droma_screen_table(con, p, direction, feature_type, metric,
                                    geneset_collection)
      .droma_match_feature_ids(con, table, features)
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
      .droma_screen_table(con, p, direction, feature_type, metric,
                           geneset_collection)
    })
    ids <- lapply(tables, function(table) .droma_first_feature_ids(con, table, limit = Inf))
    shared <- Reduce(intersect, if (event) lapply(ids, tolower) else ids)
    shared <- head(shared[!is.na(shared)], max_features)
    selected <- if (event) lapply(ids, function(x) x[match(shared, tolower(x))]) else
      rep(list(shared), length(screen_projects))
    feature_ids <- stats::setNames(selected, screen_projects)
  }
  list(
    cross = .droma_cross_plan(
      con, direction, drug_projects, omic_projects, anchor,
      feature_type, metric, censor_filter, tumor_type, min_samples,
      features = feature_ids, geneset_collection = geneset_collection
    ),
    adjust_method = adjust_method, feature_type = feature_type, metric = metric,
    feature_match = feature_match, feature_skipped = feature_skipped,
    dedup = dedup
  )
}

#' Mark the study rows an advanced screen may pool together
#'
#' Two combinations can pair the same response observation twice: CCLE mRNA
#' and GDSC mRNA are both matched to CCLE drug response, so the shared cell
#' lines carry the same AUC in both studies. Pooling both as independent
#' studies counts those samples twice and makes the pooled p-value
#' anti-conservative. For each screened item this keeps a maximal set of
#' studies with disjoint sample sets, preferring the study with the most
#' matched samples; a study that overlaps a kept one is marked unused rather
#' than deleted, so `studies` still shows what ran and `overlap` says which
#' pairs shared samples.
#'
#' @param combos The planned combinations, each with `key`, `sample_ids` and
#'   `n_matched`.
#' @param stats Per-combination statistics, one row per study and item.
#' @param by_response Group overlap by response project and prefer the most
#'   complete pairs for each screened item.
#' @return A list with `used` (logical, one per row of `stats`) and `overlap`
#'   (pairs of studies that share samples).
#' @noRd
.droma_advanced_independent <- function(combos, stats, by_response = FALSE) {
  used <- rep(TRUE, nrow(stats))
  empty <- data.frame(study_a = character(0), study_b = character(0),
                      n_shared = integer(0), stringsAsFactors = FALSE)
  if (!nrow(stats) || length(combos) < 2L) {
    return(list(used = used, overlap = empty))
  }
  project_field <- if (by_response) "drug_project" else "anchor_project"
  if (by_response) {
    combos <- Filter(function(combo) combo$key %in% stats$study, combos)
  }
  if (!length(combos)) return(list(used = used, overlap = empty))
  keys <- vapply(combos, function(k) k$key, character(1))
  anchor <- vapply(combos, function(k) {
    project <- k[[project_field]]
    if (is.null(project)) "" else as.character(project)
  }, character(1))
  sets <- lapply(combos, function(k) {
    ids <- k$sample_ids
    if (is.null(ids)) character(0) else as.character(ids)
  })
  n_matched <- vapply(combos, function(k) {
    n <- k$n_matched
    if (is.null(n) || !length(n) || is.na(n)) 0L else as.integer(n)
  }, integer(1))

  # Pairs that share at least one sample. A screen has tens of combinations,
  # so the pairwise scan is cheap; an empty result means the ordinary
  # independent-study pooling is already correct.
  overlap <- matrix(FALSE, length(combos), length(combos))
  pairs <- list()
  for (i in seq_along(combos)) {
    for (j in seq_len(i - 1L)) {
      # Only combinations of the same anchor project reuse one response
      # vector. Two different response datasets measured the same cell line
      # separately; those are distinct studies, even when the cell lines are
      # shared, so they stay in the pool.
      if (!identical(anchor[[i]], anchor[[j]])) next
      shared <- length(intersect(sets[[i]], sets[[j]]))
      if (shared > 0L) {
        overlap[i, j] <- overlap[j, i] <- TRUE
        pairs[[length(pairs) + 1L]] <- data.frame(
          study_a = keys[[j]], study_b = keys[[i]], n_shared = shared,
          stringsAsFactors = FALSE
        )
      }
    }
  }
  if (!length(pairs)) {
    return(list(used = used, overlap = empty))
  }
  overlap_table <- do.call(rbind, pairs)
  overlap_table <- overlap_table[order(-overlap_table$n_shared,
                                       overlap_table$study_a,
                                       overlap_table$study_b), , drop = FALSE]
  rownames(overlap_table) <- NULL

  # One decision per distinct set of candidate studies: most items are
  # measured in the same datasets, so this loop is short.
  study_idx <- match(stats$study, keys)
  groups <- split(seq_len(nrow(stats)), stats$feature_id)
  decisions <- new.env(parent = emptyenv())
  for (rows in groups) {
    idx <- study_idx[rows]
    valid <- !is.na(idx)
    candidates <- idx[valid]
    if (!length(candidates)) next
    n <- if (by_response) stats$n[rows][valid] else n_matched[candidates]
    candidates <- unique(candidates[order(-n, keys[candidates])])
    decision_key <- paste(candidates, collapse = ",")
    keep <- decisions[[decision_key]]
    if (is.null(keep)) {
      keep <- integer(0)
      for (candidate in candidates) {
        if (!any(overlap[candidate, keep])) keep <- c(keep, candidate)
      }
      decisions[[decision_key]] <- keep
    }
    used[rows] <- is.na(idx) | idx %in% keep
  }
  list(used = used, overlap = overlap_table)
}

#' Pool the statistics of an advanced screen
#'
#' @param stats Per-combination statistics, as [.droma_cross_stats()]
#'   returns. When they are a part of the screen (a stopped task), the
#'   response says so in `cancelled` and `n_pending`.
#' @inheritParams batchScreenAdvanced
#' @return The response of [batchScreenAdvanced()].
#' @noRd
.droma_advanced_assemble <- function(setup, stats, adjust_method = "BH",
                                      feature_type = "mRNA", metric = "auc",
                                      feature_match = NULL,
                                      feature_skipped = NULL,
                                      dedup = TRUE) {
  direction <- setup$direction
  event <- feature_type %in% .droma_event_types
  skipped <- .droma_skipped_frame()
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

  if (event) {
    ids <- tolower(stats$feature_id)
    stats$feature_id <- stats$feature_id[match(ids, ids)]
    study_keys <- unique(stats$study)
    pending_keys <- if (stopped) pending else character(0)
    for (combo in setup$combos) {
      if (is.null(combo$problem) && !combo$key %in% c(study_keys, pending_keys)) {
        skipped <- rbind(skipped, data.frame(
          drug_project = combo$drug_project, omics_project = combo$omic_project,
          n_matched = combo$n_matched,
          reason = "No item had enough samples in both groups and varying drug response"
        ))
      }
    }
  }

  summary <- .droma_advanced_summary(stats)
  independent <- .droma_advanced_independent(setup$combos, stats, by_response = event)
  # With dedup off every analysed study enters the pool. `overlap` is still
  # reported so a caller can say that response samples were counted in more
  # than one study.
  if (!dedup) independent$used <- rep(TRUE, length(independent$used))
  single <- .droma_advanced_empty()
  single$study <- character(0)
  single$n_samples <- integer(0)
  if (!nrow(stats)) {
    data <- .droma_advanced_empty()
  } else {
    used <- which(independent$used)
    if (event) {
      used <- used[.droma_condis_pool_rows(stats[used, , drop = FALSE])]
      independent$used <- seq_len(nrow(stats)) %in% used
    }
    stats_used <- stats[used, , drop = FALSE]
    all <- if (event) .droma_meta_condis_many(stats_used) else droma_meta_concon_many(stats_used)
    if (nrow(all)) {
      # total complete pairs behind the estimate, summed over the studies that
      # were actually pooled (a single-study row reports its own n)
      totals <- tapply(stats_used$n, stats_used$feature_id, sum)
      all$n_total <- as.integer(totals[all$feature_id])
      # One BH pass over every tested item. The pooled and single-dataset
      # views are slices of the same table, so a row's q does not change when
      # the reader switches views or turns a page.
      all$q_value <- stats::p.adjust(all$p_value, method = adjust_method)
      all <- all[, c("feature_id", "effect_size", "p_value", "q_value",
                     "n_datasets", "n_total", "ci_lower", "ci_upper",
                     "pi_lower", "pi_upper", "tau2", "i2", "method",
                     "direction")]
      # The number of studies that survived the overlap rule decides how the
      # item is reported: two or more are pooled, one keeps its own test.
      # Dropping the one-study items hid most of a mutation-site screen (2,705
      # of 4,812 testable sites) with nothing on the page saying so.
      data <- all[all$n_datasets > 1L, , drop = FALSE]
      single <- all[all$n_datasets == 1L, , drop = FALSE]
      one <- match(single$feature_id, stats_used$feature_id)
      single$study <- stats_used$study[one]
      single$n_samples <- as.integer(stats_used$n[one])
      if (event) {
        single$n_event <- stats_used$n1[one]
        single$n_no_event <- stats_used$n2[one]
        single$n_excluded <- stats_used$excluded[one]
      }
    } else {
      data <- .droma_advanced_empty()
    }
  }
  rownames(data) <- NULL
  rownames(single) <- NULL
  out <- list(direction = direction, data = data, single = single,
              studies = cbind(stats, used = independent$used),
              summary = summary, skipped = skipped,
              overlap = independent$overlap, dedup = dedup,
              feature_type = feature_type, metric = metric,
              metric_info = droma_metric_info(metric),
              feature_match = feature_match)
  if (stopped) {
    out$cancelled <- TRUE
    out$n_pending <- length(pending)
  }
  out
}

#' Per-combination row counts for the summary table
#' @noRd
.droma_advanced_summary <- function(stats) {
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
.droma_advanced_empty <- function() {
  data.frame(
    feature_id = character(0), effect_size = numeric(0), p_value = numeric(0),
    q_value = numeric(0), n_datasets = integer(0), n_total = integer(0),
    ci_lower = numeric(0), ci_upper = numeric(0), pi_lower = numeric(0),
    pi_upper = numeric(0), tau2 = numeric(0), i2 = numeric(0),
    method = character(0), direction = character(0), stringsAsFactors = FALSE
  )
}

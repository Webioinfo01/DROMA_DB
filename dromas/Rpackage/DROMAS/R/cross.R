# R/cross.R — E+ group: drug x omic dataset cross pairing
#
# The advanced pair workflow: every combination of the selected drug-response
# datasets and omics datasets is analysed with the same statistics as
# analyzeDrugOmicPair() (Spearman per combination, Fisher-z pooling across
# combinations). Combinations with too few matched samples are collected in
# a `skipped` table instead of aborting the run.
#
# The work is split in two so the advanced batch screen can share it:
#   .dromas_cross_setup()  loads what does not depend on the feature (drug
#                          vectors, omics matrices, the sample matching of
#                          every combination) once;
#   .dromas_cross_stats()  computes the per-combination Spearman statistics
#                          for one or many features with one vectorised cor()
#                          per combination.
# One feature therefore costs the same whether it reaches the statistics
# through analyzeDrugOmicCross() or through the batch screen, and a screen
# over 18k features costs one cor() per combination, not one query per
# feature.


#' Analyse every drug-dataset x omic-dataset combination
#'
#' @param con A read-only connection created by [dromas_connect()].
#' @param drug_projects,omic_projects Character vectors of project names. Both
#'   accept `"auto"`: drug side then uses every project with the requested
#'   metric, omic side every project with the requested feature type.
#' @inheritParams analyzeDrugOmicPair
#' @return A list with `feature`, `drug`, `feature_type`, `metric`,
#'   `n_combinations`, `data` (one row per analysed combination),
#'   `meta` (pooled effect across combinations), `skipped` (combinations with
#'   too few matched samples and the reason) and `plots` (filled by the API
#'   layer).
#' @export
analyzeDrugOmicCross <- function(con, drug_projects = "auto",
                                 omic_projects = "auto", feature, drug,
                                 feature_type = "mRNA", metric = "auc",
                                 zscore = TRUE, min_samples = 3L,
                                 censor_filter = c("all", "measured"),
                                 tumor_type = "all") {
  censor_filter <- match.arg(censor_filter)
  if (length(drug) != 1L || length(feature) != 1L) {
    stop("analyzeDrugOmicCross() analyses one drug and one feature at a time",
         call. = FALSE)
  }

  if (identical(drug_projects, "auto")) {
    drug_projects <- dromas_projects_with_metric(con, metric)
  }
  if (identical(omic_projects, "auto")) {
    omic_projects <- dromas_projects_with_feature_type(con, feature_type)
  }
  drug_projects <- unique(as.character(drug_projects))
  omic_projects <- unique(as.character(omic_projects))
  if (!length(drug_projects) || !length(omic_projects)) {
    stop("analyzeDrugOmicCross() needs at least one drug and one omic project",
         call. = FALSE)
  }

  setup <- .dromas_cross_setup(
    con, drug_projects, omic_projects, drug, feature_type, metric,
    censor_filter, tumor_type, min_samples, features = feature
  )

  rows <- list()
  pairs <- list()
  skipped <- .dromas_skipped_frame()
  for (combo in setup$combos) {
    reason <- combo$problem
    stat <- NULL
    if (is.null(reason)) {
      stat <- .dromas_cross_one(setup, combo)
      if (is.null(stat)) reason <- "One measurement is constant across samples"
    }
    if (!is.null(reason)) {
      skipped <- rbind(skipped, data.frame(
        drug_project = combo$drug_project, omic_project = combo$omic_project,
        n_matched = as.integer(combo$n_matched), reason = reason,
        stringsAsFactors = FALSE
      ))
      next
    }
    # The per-combination values behind the scatter panel. The pair workflow
    # z-scores the expression before it draws; Spearman is rank-based, so the
    # z-score moves the plotted axis but not rho.
    omics <- setup$omic_sources[[combo$omic_project]]
    response <- setup$drug_sources[[combo$drug_project]]
    values <- .dromas_pair_values(
      omics$values, response$values, data.frame(a = combo$a, b = combo$b)
    )
    if (isTRUE(zscore)) {
      s <- stats::sd(values$expression)
      values$expression <- if (is.finite(s) && s > 0) {
        (values$expression - mean(values$expression)) / s
      } else rep(0, length(values$expression))
    }
    pairs[[combo$key]] <- list(
      project = combo$drug_project, dataset_type = combo$dataset_type,
      table = combo$table, omics_project = combo$omic_project,
      effect = stat$effect, p_value = stat$p, n_samples = stat$n,
      expression = values$expression, drug = values$drug,
      samples = values$samples, censor = values$censor, drug_metric = metric
    )
    rows[[combo$key]] <- data.frame(
      study = combo$key, dataset_type = combo$dataset_type,
      effect = stat$effect, p = stat$p, n = stat$n,
      stringsAsFactors = FALSE
    )
  }

  data <- if (length(rows)) do.call(rbind, rows) else data.frame(
    study = character(0), dataset_type = character(0),
    effect = numeric(0), p = numeric(0), n = integer(0),
    stringsAsFactors = FALSE
  )

  list(
    feature = feature,
    drug = drug,
    feature_type = feature_type,
    metric = metric,
    metric_info = dromas_metric_info(metric),
    n_combinations = nrow(data),
    data = data,
    pairs = pairs,
    meta = dromas_meta_concon(data),
    skipped = skipped,
    plots = NULL
  )
}

#' Empty skipped-combinations table
#' @noRd
.dromas_skipped_frame <- function() {
  data.frame(
    drug_project = character(0), omic_project = character(0),
    n_matched = integer(0), reason = character(0), stringsAsFactors = FALSE
  )
}

#' Load the drug vector of every response dataset
#' @noRd
.dromas_cross_drug_sources <- function(con, drug_projects, drug, metric,
                                       censor_filter) {
  stats::setNames(lapply(drug_projects, function(project) {
    tryCatch({
      table <- dromas_resolve_table(con, project, metric = metric)
      list(columns = .dromas_sample_columns(con, table),
           dataset_type = dromas_project_info(con, project)$dataset_type[[1]],
           values = dromas_load_drug(con, project, drug, metric = metric,
                                     censor_filter = censor_filter))
    }, error = identity)
  }), drug_projects)
}

#' Load the omics matrix of every omics dataset
#'
#' @param features Feature ids to keep; `NULL` loads every row. A single-id
#'   cross run reads one row, a batch screen passes `NULL` once and slices
#'   every feature out of memory.
#' @noRd
.dromas_cross_omic_sources <- function(con, omic_projects, feature_type,
                                       features = NULL) {
  stats::setNames(lapply(omic_projects, function(project) {
    tryCatch({
      table <- dromas_matrix_table(con, project, feature_type)
      list(project = project, table = table,
           values = dromas_load_matrix(con, table, features = features))
    }, error = identity)
  }), omic_projects)
}

#' Resolve the sample matching of every drug x omics combination
#'
#' Nothing here depends on the feature, so a batch screen pays it once. A
#' combination that cannot be analysed keeps `problem` and drops its
#' matched columns.
#' @noRd
.dromas_cross_matched <- function(con, drug_sources, omic_sources,
                                  tumor_type, min_samples) {
  aliases <- dromas_sample_aliases(con)
  combos <- expand.grid(
    drug_project = names(drug_sources),
    omic_project = names(omic_sources),
    stringsAsFactors = FALSE
  )
  lapply(seq_len(nrow(combos)), function(i) {
    dp <- combos$drug_project[[i]]
    op <- combos$omic_project[[i]]
    key <- paste(dp, op, sep = " \u00d7 ")
    response <- drug_sources[[dp]]
    omics <- omic_sources[[op]]
    problem <- NULL
    n_matched <- NA_integer_
    matched <- NULL
    if (inherits(response, "error")) {
      problem <- conditionMessage(response)
    } else if (inherits(omics, "error")) {
      problem <- conditionMessage(omics)
    } else {
      matched <- .dromas_match_sample_columns(
        colnames(omics$values), response$columns, aliases
      )
      matched <- .dromas_filter_pair_samples(con, dp, matched, tumor_type)
      n_matched <- nrow(matched)
      if (n_matched < min_samples) {
        problem <- paste0("Only ", n_matched, " matched samples")
        matched <- NULL
      }
    }
    list(key = key, drug_project = dp, omic_project = op,
         dataset_type = if (inherits(response, "error")) NULL else response$dataset_type,
         table = if (inherits(omics, "error")) NULL else omics$table,
         n_matched = n_matched,
         a = if (is.null(matched)) NULL else matched$a,
         b = if (is.null(matched)) NULL else matched$b,
         problem = problem)
  })
}

#' Everything a cross run needs before any feature is tested
#'
#' @param features Feature ids to load from the omics matrices; `NULL`
#'   loads every row (the batch screen), a single id loads one row (the
#'   pair workflow).
#' @return A list with the drug and omics sources, the resolved combinations
#'   and the run's settings.
#' @noRd
.dromas_cross_setup <- function(con, drug_projects, omic_projects, drug,
                                feature_type, metric, censor_filter,
                                tumor_type, min_samples, features = NULL) {
  drug_sources <- .dromas_cross_drug_sources(
    con, drug_projects, drug, metric, censor_filter
  )
  omic_sources <- .dromas_cross_omic_sources(
    con, omic_projects, feature_type, features
  )
  list(drug = drug, metric = metric, drug_sources = drug_sources,
       omic_sources = omic_sources,
       combos = .dromas_cross_matched(con, drug_sources, omic_sources,
                                      tumor_type, min_samples),
       min_samples = min_samples)
}

#' Complete pairs per feature for one combination
#'
#' Restricts the combination's omics sub-matrix and drug vector to the
#' samples with a finite drug value, then counts, per feature, the rows that
#' also have a finite omics value. Non-finite omics values are set to NA so
#' `cor(use = "pairwise.complete.obs")` skips exactly those pairs.
#' @return A list with `sub` (features x samples, NA where missing),
#'   `drug_values` and `n` (complete pairs per feature).
#' @noRd
.dromas_combo_pairs <- function(setup, combo) {
  response <- setup$drug_sources[[combo$drug_project]]
  omics <- setup$omic_sources[[combo$omic_project]]
  drug_values <- response$values[combo$b]
  sub <- omics$values[, combo$a, drop = FALSE]
  keep <- is.finite(drug_values)
  sub <- sub[, keep, drop = FALSE]
  drug_values <- drug_values[keep]
  sub[!is.finite(sub)] <- NA
  list(sub = sub, drug_values = drug_values, n = rowSums(!is.na(sub)))
}

#' Spearman statistics of every loaded feature against the anchor
#'
#' One `cor()` call per combination computes the whole feature axis at once,
#' the vectorised route batchFindSignificantFeatures() takes; the p-value is
#' the t approximation on n - 2 degrees of freedom, which is what
#' `cor.test(method = "spearman")` reports. A feature is dropped from a
#' combination when it has fewer than `min_samples` complete pairs, a
#' constant vector there (no correlation), or when the drug vector itself
#' is constant across the kept samples.
#'
#' @param setup A setup from [.dromas_cross_setup()].
#' @param combos The combinations to test; defaults to every combination of
#'   the setup that could be matched.
#' @return A data.frame with one row per testable (combination, feature):
#'   `study`, `drug_project`, `omics_project`, `dataset_type`, `feature_id`,
#'   `effect`, `p`, `n`.
#' @noRd
.dromas_cross_stats <- function(setup, combos = NULL) {
  if (is.null(combos)) combos <- setup$combos
  rows <- Filter(Negate(is.null), lapply(combos, .dromas_cross_combo_stats, setup))
  if (length(rows)) {
    do.call(rbind, rows)
  } else {
    data.frame(
      study = character(0), drug_project = character(0),
      omics_project = character(0), dataset_type = character(0),
      feature_id = character(0), effect = numeric(0), p = numeric(0),
      n = integer(0), stringsAsFactors = FALSE
    )
  }
}

#' Whether any tested vector has tied ranks
#'
#' cor.test() falls back to the t approximation as soon as either vector has
#' ties, per test. Here the drug vector is shared but is paired with a
#' different sample subset per feature (missing omics values), so both sides
#' are checked per feature, on that feature's complete pairs: ties in the
#' expression values, or ties in the drug values among the paired samples.
#' @param sub Features x samples, NA where missing.
#' @param drug_values The drug vector, one value per column of `sub`, all
#'   finite.
#' @return A logical vector, one per row of `sub`.
#' @noRd
.dromas_any_ties <- function(sub, drug_values) {
  vapply(seq_len(nrow(sub)), function(i) {
    present <- !is.na(sub[i, ])
    anyDuplicated(sub[i, present]) > 0L ||
      anyDuplicated(drug_values[present]) > 0L
  }, logical(1))
}

#' Spearman statistics of every feature in one combination
#'
#' Returns `NULL` when the combination has a `problem`, or when nothing in
#' it can be tested (a constant drug vector, or no feature with enough
#' complete pairs or a varying vector).
#' @noRd
.dromas_cross_combo_stats <- function(setup, combo) {
  if (!is.null(combo$problem)) return(NULL)
  pairs <- .dromas_combo_pairs(setup, combo)
  # the drug vector must vary; the pair workflow skips a constant one
  if (length(unique(pairs$drug_values)) < 2L) return(NULL)
  ok <- pairs$n >= setup$min_samples & pairs$n > 2
  if (!any(ok)) return(NULL)
  sub <- pairs$sub[ok, , drop = FALSE]
  n <- pairs$n[ok]
  rho <- suppressWarnings(stats::cor(
    t(sub), pairs$drug_values, method = "spearman",
    use = "pairwise.complete.obs"
  ))
  rho <- as.numeric(rho)
  # rho is NA for a constant feature; the pair workflow rejects a constant
  # vector, so drop the NA rows here too
  ok <- is.finite(rho)
  if (!any(ok)) return(NULL)
  sub <- sub[ok, , drop = FALSE]
  n <- n[ok]
  rho <- rho[ok]
  data.frame(
    study = combo$key,
    drug_project = combo$drug_project,
    omics_project = combo$omic_project,
    dataset_type = combo$dataset_type,
    feature_id = rownames(sub),
    effect = rho,
    p = .dromas_spearman_p(rho, n, .dromas_any_ties(sub, pairs$drug_values)),
    n = as.integer(n),
    stringsAsFactors = FALSE
  )
}

#' The single-feature statistics of one combination, as a one-row list
#' @noRd
.dromas_cross_one <- function(setup, combo) {
  stat <- .dromas_cross_combo_stats(setup, combo)
  if (is.null(stat) || !nrow(stat)) return(NULL)
  lapply(stat[1, ], function(column) column[[1]])
}

#' Projects that store the requested drug metric
#'
#' @param con A read-only DROMAS connection.
#' @param metric `"auc"` or `"log10_ic50"`.
#' @return A character vector of project names.
#' @export
dromas_projects_with_metric <- function(con, metric) {
  suffix <- dromas_metric_info(metric)$table_suffix
  tables <- .dromas_table_names(con)
  drug_tables <- tables[endsWith(tables, suffix)]
  substr(drug_tables, 1L, nchar(drug_tables) - nchar(suffix))
}

#' Projects that store the requested omics feature type
#'
#' @param con A read-only DROMAS connection.
#' @param feature_type Omics feature type, e.g. `"mRNA"`.
#' @return A character vector of project names.
#' @export
dromas_projects_with_feature_type <- function(con, feature_type) {
  info <- tryCatch(dromas_project_info(con), error = function(e) NULL)
  if (is.null(info)) return(character(0))
  info$project_name[
    vapply(info$project_name, function(p) {
      feature_type %in% .dromas_available_feature_types(con, p)
    }, logical(1))
  ]
}

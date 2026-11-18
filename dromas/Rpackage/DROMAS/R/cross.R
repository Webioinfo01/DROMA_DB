# R/cross.R — E+ group: drug x omic dataset cross pairing
#
# The advanced pair workflow: every combination of the selected drug-response
# datasets and omics datasets is analysed with the same statistics as
# analyzeDrugOmicPair() (Spearman per combination, Fisher-z pooling across
# combinations). Combinations with too few matched samples are collected in a
# `skipped` table instead of aborting the run.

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

  combos <- expand.grid(
    drug_project = drug_projects,
    omic_project = omic_projects,
    stringsAsFactors = FALSE
  )

  aliases <- dromas_sample_aliases(con)
  drug_sources <- stats::setNames(lapply(drug_projects, function(project) {
    tryCatch({
      table <- dromas_resolve_table(con, project, metric = metric)
      list(columns = .dromas_sample_columns(con, table),
           dataset_type = dromas_project_info(con, project)$dataset_type[[1]],
           values = dromas_load_drug(con, project, drug, metric = metric,
                                     censor_filter = censor_filter))
    }, error = identity)
  }), drug_projects)
  omic_sources <- stats::setNames(lapply(omic_projects, function(project) {
    tryCatch({
      table <- dromas_matrix_table(con, project, feature_type)
      list(project = project, table = table,
           values = dromas_load_matrix(con, table, features = feature))
    }, error = identity)
  }), omic_projects)

  rows <- list()
  pairs <- list()
  skipped <- data.frame(
    drug_project = character(0), omic_project = character(0),
    n_matched = integer(0), reason = character(0),
    stringsAsFactors = FALSE
  )

  for (i in seq_len(nrow(combos))) {
    dp <- combos$drug_project[[i]]
    op <- combos$omic_project[[i]]
    key <- paste(dp, op, sep = " \u00d7 ")
    n_matched <- NA_integer_
    res <- tryCatch({
      response <- drug_sources[[dp]]
      omics <- omic_sources[[op]]
      if (inherits(response, "error")) stop(response)
      if (inherits(omics, "error")) stop(omics)

      matched <- .dromas_match_sample_columns(
        colnames(omics$values), response$columns, aliases
      )
      matched <- .dromas_filter_pair_samples(con, dp, matched, tumor_type)
      n_matched <- nrow(matched)
      if (n_matched < min_samples) {
        stop("Only ", n_matched, " matched samples", call. = FALSE)
      }
      values <- .dromas_pair_values(omics$values, response$values, matched)
      n <- length(values$samples)
      if (n < min_samples) stop("Only ", n, " complete pairs", call. = FALSE)
      if (!.dromas_pair_varies(values)) {
        stop("One measurement is constant across samples", call. = FALSE)
      }
      .dromas_pair_result(values, dp, response$dataset_type, omics, metric, zscore)
    }, error = identity)
    if (inherits(res, "error")) {
      skipped <- rbind(skipped, data.frame(
        drug_project = dp, omic_project = op,
        n_matched = as.integer(n_matched),
        reason = conditionMessage(res),
        stringsAsFactors = FALSE
      ))
      next
    }
    rows[[key]] <- data.frame(
      study = key, dataset_type = res$dataset_type,
      effect = res$effect, p = res$p_value, n = res$n_samples,
      stringsAsFactors = FALSE
    )
    pairs[[key]] <- res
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
      toupper(p) != "CMP" && feature_type %in% .dromas_available_feature_types(con, p)
    }, logical(1))
  ]
}

# R/clinical.R — G group: CTRDB clinical validation
#
# The clinical layer has no AUC / IC50 choice: response is a binary label
# ("Response" / "Non_response") recorded in `sample_anno`. Each CTRDB cohort
# ("PatientID") is one expression table in `ctrdb.sqlite`; cohorts are pooled
# with Cliff's delta (response vs non-response) and the same inverse-variance
# meta-analysis used by the reference implementation.

#' CTRDB cohorts profiled for a drug
#'
#' @param con A read-only DROMAS connection.
#' @param drug Drug name, matched exactly (case-insensitively) against
#'   `CliUsedDrug`. A partial name is not a match.
#' @param tumor_type `"all"` or a character vector of tumor types.
#' @param data_type `"all"` or a character vector of data types.
#' @return A data.frame of `sample_anno` rows restricted to `ProjectID =
#'   "CTRDB"` and the requested drug.
#' @export
dromas_clinical_samples <- function(con, drug, tumor_type = "all",
                                    data_type = "all") {
  drug <- as.character(drug)
  if (!length(drug) || !nzchar(trimws(drug[[1]]))) {
    stop("'drug' must be a non-empty string", call. = FALSE)
  }
  drug <- trimws(drug[[1]])
  anno <- DBI::dbGetQuery(
    con,
    paste0(
      "SELECT SampleID, PatientID, Response, TumorType, DataType, CliUsedDrug ",
      "FROM sample_anno WHERE ProjectID = 'CTRDB' ",
      "AND CliUsedDrug IS NOT NULL ",
      "AND lower(CliUsedDrug) = lower(?)"
    ),
    params = list(drug)
  )
  if (nrow(anno) == 0L) {
    stop("No CTRDB samples found for drug: ", drug, call. = FALSE)
  }
  if (!identical(tumor_type, "all") && length(tumor_type) > 0L) {
    anno <- anno[!is.na(anno$TumorType) &
                   tolower(anno$TumorType) %in% tolower(tumor_type), ,
                 drop = FALSE]
  }
  if (!identical(data_type, "all") && length(data_type) > 0L) {
    anno <- anno[!is.na(anno$DataType) &
                   anno$DataType %in% data_type, , drop = FALSE]
  }
  if (nrow(anno) == 0L) {
    stop("No CTRDB samples found for drug ", drug,
         " with the requested tumor/data type filters", call. = FALSE)
  }
  anno
}

#' Load one feature for one CTRDB cohort
#'
#' @param ctrdb A read-only connection to `ctrdb.sqlite`.
#' @param patient_id Cohort id (uses the table name with `-` replaced by `_`).
#' @param features Feature ids to read.
#' @param auto_log Apply `log2(x + 1)` when values look non-log-transformed
#'   (max > 50 or median > 20 and no negative values), matching the reference
#'   behavior.
#' @return Numeric matrix (features x samples).
#' @export
dromas_load_patient_expression <- function(ctrdb, patient_id, features,
                                           auto_log = TRUE) {
  table <- gsub("-", "_", patient_id, fixed = TRUE)
  exists <- DBI::dbGetQuery(
    ctrdb,
    "SELECT name FROM sqlite_master WHERE type = 'table' AND name = ?",
    params = list(table)
  )
  if (nrow(exists) == 0L) {
    stop("CTRDB table not found for cohort: ", patient_id, call. = FALSE)
  }
  placeholders <- paste(rep("?", length(features)), collapse = ", ")
  df <- DBI::dbGetQuery(
    ctrdb,
    sprintf("SELECT * FROM %s WHERE feature_id IN (%s)",
            as.character(DBI::dbQuoteIdentifier(ctrdb, table)), placeholders),
    params = as.list(features)
  )
  if (nrow(df) == 0L) {
    return(matrix(numeric(0), nrow = 0L, ncol = 0L))
  }
  mat <- .dromas_matrix_from_df(df, "feature_id")

  if (isTRUE(auto_log) && length(mat) > 0L) {
    finite <- mat[is.finite(mat)]
    if (length(finite) > 0L && min(finite) >= 0 &&
        (max(finite) > 50 || stats::median(finite) > 20)) {
      mat <- log2(mat + 1)
    }
  }
  mat
}

#' Empirical ROC for a continuous score against a binary response
#'
#' @param no_values Scores of the negative class (non-response).
#' @param yes_values Scores of the positive class (response).
#' @param positive_direction `"auto"`, `"high"` or `"low"`.
#' @return A list with `fpr`, `tpr` and `auc`.
#' @export
dromas_roc <- function(no_values, yes_values,
                       positive_direction = c("auto", "high", "low")) {
  positive_direction <- match.arg(positive_direction)
  no_values <- as.numeric(no_values)
  yes_values <- as.numeric(yes_values)
  no_values <- no_values[is.finite(no_values)]
  yes_values <- yes_values[is.finite(yes_values)]
  if (length(no_values) < 1L || length(yes_values) < 1L) {
    return(list(fpr = numeric(0), tpr = numeric(0), auc = NA_real_))
  }

  score <- c(no_values, yes_values)
  label <- c(rep(0L, length(no_values)), rep(1L, length(yes_values)))
  if (identical(positive_direction, "auto")) {
    if (stats::median(yes_values) < stats::median(no_values)) score <- -score
  } else if (identical(positive_direction, "low")) {
    score <- -score
  }

  ord <- order(score, decreasing = TRUE)
  y <- label[ord]
  n_pos <- sum(y == 1L)
  n_neg <- sum(y == 0L)
  tpr <- c(0, cumsum(y == 1L) / n_pos)
  fpr <- c(0, cumsum(y == 0L) / n_neg)
  ord_f <- order(fpr, tpr)
  rf <- fpr[ord_f]
  rt <- tpr[ord_f]
  auc <- sum(diff(rf) * (utils::head(rt, -1L) + utils::tail(rt, -1L)) / 2)
  list(fpr = fpr, tpr = tpr, auc = auc)
}

#' Assemble per-cohort response groups for one or more features
#' @noRd
.dromas_clinical_groups <- function(con, ctrdb, drug, features,
                                    tumor_type, data_type, normalization) {
  anno <- dromas_clinical_samples(con, drug, tumor_type, data_type)
  cohorts <- split(anno, anno$PatientID)

  out <- list()
  for (pid in names(cohorts)) {
    cohort <- cohorts[[pid]]
    expr <- tryCatch(
      dromas_load_patient_expression(ctrdb, pid, features),
      error = function(e) NULL
    )
    if (is.null(expr) || nrow(expr) == 0L) next

    samples <- intersect(cohort$SampleID, colnames(expr))
    if (length(samples) < 4L) next
    cohort <- cohort[match(samples, cohort$SampleID), , drop = FALSE]

    response <- cohort$Response
    ok <- !is.na(response) & response %in% c("Response", "Non_response")
    if (sum(ok & response == "Response") < 2L ||
        sum(ok & response == "Non_response") < 2L) {
      next
    }

    values <- expr[, cohort$SampleID[ok], drop = FALSE]
    if (identical(normalization, "zscore")) {
      values <- t(scale(t(values)))
      values[is.nan(values)] <- 0
    }
    out[[pid]] <- list(
      values = values,
      response = response[ok],
      samples = cohort$SampleID[ok],
      tumor_type = cohort$TumorType[1]
    )
  }
  out
}

#' Clinical validation of a drug x feature association in CTRDB
#'
#' @param con A read-only DROMAS connection.
#' @param ctrdb A read-only connection to `ctrdb.sqlite`.
#' @param drug Drug name.
#' @param feature Feature id (usually a gene symbol).
#' @param tumor_type `"all"` or tumor type filter.
#' @param data_type `"all"` or data type filter.
#' @param normalization `"none"` (default) or `"zscore"`; applied per cohort
#'   before pooling.
#' @return A list with `feature`, `drug`, `data` (one row per cohort),
#'   `meta` (pooled Cliff's delta), `roc_auc`, `roc` (merged ROC coordinates),
#'   `merged` (pooled values used for the ROC) and `plots` (filled by the
#'   plotting layer).
#' @export
analyzeClinicalDrugResponse <- function(con, ctrdb, drug, feature,
                                        tumor_type = "all",
                                        data_type = "all",
                                        normalization = c("none", "zscore")) {
  normalization <- match.arg(normalization)
  groups <- .dromas_clinical_groups(
    con, ctrdb, drug, feature, tumor_type, data_type, normalization
  )
  if (length(groups) == 0L) {
    stop("No valid CTRDB cohort data for ", feature, " x ", drug,
         call. = FALSE)
  }

  stats <- lapply(names(groups), function(pid) {
    g <- groups[[pid]]
    values <- as.numeric(g$values[1, ])
    yes <- values[g$response == "Response"]
    no <- values[g$response == "Non_response"]
    delta <- tryCatch(
      suppressWarnings(effsize::cliff.delta(yes, no)$estimate),
      error = function(e) NA_real_
    )
    p <- tryCatch(
      suppressWarnings(stats::wilcox.test(yes, no)$p.value),
      error = function(e) NA_real_
    )
    data.frame(
      cohort = pid,
      effect_size = delta,
      p_value = p,
      n_response = length(yes),
      n_non_response = length(no),
      n_samples = length(yes) + length(no),
      tumor_type = g$tumor_type,
      stringsAsFactors = FALSE
    )
  })
  stats <- do.call(rbind, stats)
  rownames(stats) <- NULL

  meta <- dromas_meta_condis(data.frame(
    study = stats$cohort,
    effect = stats$effect_size,
    p = stats$p_value,
    n1 = stats$n_response,
    n2 = stats$n_non_response,
    stringsAsFactors = FALSE
  ))

  yes <- unlist(lapply(groups, function(g) {
    as.numeric(g$values[1, g$response == "Response"])
  }), use.names = FALSE)
  no <- unlist(lapply(groups, function(g) {
    as.numeric(g$values[1, g$response == "Non_response"])
  }), use.names = FALSE)
  roc <- dromas_roc(no, yes)

  list(
    feature = feature,
    drug = drug,
    normalization = normalization,
    data = stats,
    meta = meta,
    roc_auc = roc$auc,
    roc = roc,
    merged = list(response = yes, non_response = no),
    plots = NULL
  )
}

#' Screen many features against one drug in CTRDB
#'
#' @param con A read-only DROMAS connection.
#' @param ctrdb A read-only connection to `ctrdb.sqlite`.
#' @param features Character vector of feature ids.
#' @param drug Drug name.
#' @param tumor_type `"all"` or tumor type filter.
#' @param data_type `"all"` or data type filter.
#' @param normalization `"none"` or `"zscore"`.
#' @param adjust_method Multiple-testing correction.
#' @return A data.frame with `feature_id`, `effect_size`, `p_value`,
#'   `n_cohorts`, `direction` and `q_value`, sorted by p-value.
#' @export
batchFindClinicalSigResponse <- function(con, ctrdb, features, drug,
                                         tumor_type = "all",
                                         data_type = "all",
                                         normalization = c("none", "zscore"),
                                         adjust_method = "BH") {
  normalization <- match.arg(normalization)
  if (length(features) == 0L) {
    stop("features must be a non-empty character vector", call. = FALSE)
  }

  groups <- .dromas_clinical_groups(
    con, ctrdb, drug, features, tumor_type, data_type, normalization
  )
  if (length(groups) == 0L) {
    stop("No valid CTRDB cohort data for ", drug, call. = FALSE)
  }

  rows <- lapply(features, function(feature) {
    per_cohort <- lapply(names(groups), function(pid) {
      g <- groups[[pid]]
      if (!feature %in% rownames(g$values)) return(NULL)
      values <- as.numeric(g$values[feature, ])
      yes <- values[g$response == "Response"]
      no <- values[g$response == "Non_response"]
      if (length(yes) < 2L || length(no) < 2L) return(NULL)
      delta <- tryCatch(
        suppressWarnings(effsize::cliff.delta(yes, no)$estimate),
        error = function(e) NA_real_
      )
      p <- tryCatch(
        suppressWarnings(stats::wilcox.test(yes, no)$p.value),
        error = function(e) NA_real_
      )
      data.frame(cohort = pid, effect_size = delta, p_value = p,
                 n1 = length(yes), n2 = length(no), stringsAsFactors = FALSE)
    })
    per_cohort <- per_cohort[!vapply(per_cohort, is.null, logical(1))]
    if (length(per_cohort) == 0L) {
      return(data.frame(
        feature_id = feature, effect_size = NA_real_, p_value = NA_real_,
        n_cohorts = 0L, direction = NA_character_, stringsAsFactors = FALSE
      ))
    }
    per_cohort <- do.call(rbind, per_cohort)
    meta <- dromas_meta_condis(per_cohort)
    data.frame(
      feature_id = feature,
      effect_size = meta$effect_size,
      p_value = meta$p_value,
      n_cohorts = meta$n_datasets,
      direction = meta$direction,
      stringsAsFactors = FALSE
    )
  })

  out <- do.call(rbind, rows)
  out$q_value <- stats::p.adjust(out$p_value, method = adjust_method)
  out <- out[order(out$p_value), c("feature_id", "effect_size", "p_value",
                                   "n_cohorts", "direction", "q_value")]
  rownames(out) <- NULL
  out
}

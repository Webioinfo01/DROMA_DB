# R/clinical.R — G group: CTRDB clinical validation
#
# The clinical layer has no AUC / IC50 choice: response is a binary label
# ("Response" / "Non_response") recorded in `sample_anno`. Each CTRDB cohort
# ("PatientID") is one expression table in `ctrdb.sqlite`; cohorts are pooled
# with Cliff's delta (response vs non-response) and the same random-effects
# model as the event screens (REML tau2 on the tie-corrected rank variance).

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

#' CTRDB cohort manifest
#'
#' One row per expression table in `ctrdb.sqlite`: the platform, the scale
#' the source used, the rule that was applied to bring it to a documented
#' log2 scale, and the rule the loader applies now.
#'
#' The manifest ships with the package (`inst/extdata/ctrdb-cohorts.csv`)
#' instead of living only in the database: it records a decision about the
#' data, taken after inspecting every table's value range, and it should be
#' reviewable in a diff when a cohort is added.
#'
#' The file is log2 by construction (`Input/scripts/ctrdb_log2.py`), so
#' `log2_rule` is `identity` for every cohort and the read-time transform in
#' [dromas_load_patient_expression()] is a no-op. The other two columns are
#' provenance for what was done to the source, and cannot be recovered from
#' the values:
#'
#' - `source_scale`: what the source used (`counts`, `linear`, `mas5`,
#'   `log2`, `constant`);
#' - `applied_rule`: the rule that was applied to it -- `identity` for the
#'   28 tables that were already log2 (and the unusable constant table,
#'   copied as stored), `log2cpm1`
#'   (`log2(x / colsum(x) * 1e6 + 1)`) for the 15 RNA-seq count tables,
#'   `log2p1` (`log2(x + 1)`) for the one linear-intensity table, and
#'   `log2clamp1` (`log2(pmax(x, 1))`) for MAS5 signal that carries
#'   negatives.
#'
#' `log2clamp1` is the one lossy rule: every value below 1 collapses to 0
#' (GSE9782: 15,583 cells). `log2cpm1` is reversible only with the
#' per-sample library size, which the converted table no longer carries; the
#' untouched counts survive in the backup
#' `Input/others/backup/ctrdb_raw.sqlite`.
#'
#' @param ctrdb Optional connection to `ctrdb.sqlite`. When supplied the
#'   manifest is annotated with `present` (the table exists) and
#'   `n_expression` (its number of sample columns).
#' @return A data.frame with `cohort`, `table_name`, `platform`,
#'   `source_scale`, `applied_rule`, `log2_rule`, `usable` and `note`, plus
#'   `present` and `n_expression` when `ctrdb` is given.
#' @export
dromas_ctrdb_cohorts <- function(ctrdb = NULL) {
  path <- system.file("extdata", "ctrdb-cohorts.csv", package = "DROMAS")
  if (!nzchar(path)) {
    stop("CTRDB cohort manifest not found: inst/extdata/ctrdb-cohorts.csv",
         call. = FALSE)
  }
  manifest <- utils::read.csv(path, stringsAsFactors = FALSE)
  manifest$usable <- as.logical(manifest$usable)
  if (is.null(ctrdb)) {
    return(manifest)
  }
  tables <- DBI::dbListTables(ctrdb)
  manifest$present <- manifest$table_name %in% tables
  manifest$n_expression <- vapply(
    manifest$table_name,
    function(table) {
      if (!table %in% tables) return(NA_integer_)
      length(DBI::dbGetQuery(
        ctrdb,
        sprintf("SELECT * FROM %s LIMIT 0",
                as.character(DBI::dbQuoteIdentifier(ctrdb, table)))
      ))
    },
    integer(1)
  )
  manifest
}

#' Per-cohort facts for the CTRDB cohorts
#'
#' One row per expression cohort in `ctrdb.sqlite`: what the cohort is
#' (tumor type, treatment), what the file holds (samples, scale) and how many
#' response records it carries. These are the dataset-level facts the web
#' inventory lists next to the model datasets and that Table 2 prints per
#' cohort.
#'
#' `samples` counts the expression columns, `labelled` the `sample_anno`
#' records for the cohort, `matched` the labelled ones whose `SampleID` is a
#' column of the expression table. The three can differ: a cohort that
#' arrived as several CTR batches is imported with one batch's samples, so
#' the other batches keep their response record but have no expression. The
#' response split (`responders` / `non_responders`) counts matched rows only.
#'
#' `scale` names the measure the way `log2(TPM+1)` does, so both databases
#' speak one vocabulary; it is derived from the manifest's `source_scale` and
#' `applied_rule`, and a pair outside that vocabulary is an error rather than
#' a guess.
#'
#' @param con A read-only connection to `droma.sqlite`; the response labels
#'   live in its `sample_anno`.
#' @param ctrdb A read-only connection to `ctrdb.sqlite`.
#' @return A data.frame with `cohort`, `table_name`, `tumor_type`, `drugs`,
#'   `n_drugs`, `samples`, `labelled`, `matched`, `responders`,
#'   `non_responders`, `source_scale`, `applied_rule`, `scale`, `usable` and
#'   `note`.
#' @export
dromas_ctrdb_cohort_info <- function(con, ctrdb) {
  manifest <- dromas_ctrdb_cohorts(ctrdb)
  anno <- DBI::dbGetQuery(
    con,
    paste0("SELECT PatientID, SampleID, Response, TumorType, CliUsedDrug ",
           "FROM sample_anno WHERE ProjectID = 'CTRDB'")
  )
  scale <- .dromas_ctrdb_scale_label(manifest$source_scale, manifest$applied_rule)
  rows <- lapply(seq_len(nrow(manifest)), function(i) {
    m <- manifest[i, , drop = FALSE]
    keep <- anno[anno$PatientID == m$cohort, , drop = FALSE]
    columns <- setdiff(DBI::dbListFields(ctrdb, m$table_name), "feature_id")
    matched <- keep[keep$SampleID %in% columns, , drop = FALSE]
    tumors <- sort(unique(keep$TumorType[!is.na(keep$TumorType) & nzchar(keep$TumorType)]))
    drugs <- sort(unique(keep$CliUsedDrug[!is.na(keep$CliUsedDrug) & nzchar(keep$CliUsedDrug)]))
    data.frame(
      cohort = m$cohort,
      table_name = m$table_name,
      tumor_type = paste(tumors, collapse = "; "),
      drugs = paste(drugs, collapse = ", "),
      n_drugs = length(drugs),
      samples = length(columns),
      labelled = nrow(keep),
      matched = nrow(matched),
      responders = sum(matched$Response == "Response", na.rm = TRUE),
      non_responders = sum(matched$Response == "Non_response", na.rm = TRUE),
      source_scale = m$source_scale,
      applied_rule = m$applied_rule,
      scale = scale[[i]],
      usable = m$usable,
      note = ifelse(is.na(m$note), "", m$note),
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, rows)
}

#' Display label for a CTRDB cohort's stored scale
#'
#' Maps the manifest's (`source_scale`, `applied_rule`) pair to the label the
#' two databases share, written as "what is stored, as a formula". A pair
#' outside the vocabulary is an error, never a guess.
#' @noRd
.dromas_ctrdb_scale_label <- function(source_scale, applied_rule) {
  key <- paste(source_scale, applied_rule, sep = "/")
  labels <- c(
    "log2/identity" = "log2 microarray",
    "counts/log2cpm1" = "log2(CPM+1)",
    # legacy: before 2026-11-26 the count tables were stored as
    # log2(count+1); kept so an old manifest is labelled, not guessed
    "counts/log2p1" = "log2(count+1)",
    "linear/log2p1" = "log2(intensity+1)",
    "mas5/log2clamp1" = "log2(max(MAS5,1))",
    "constant/identity" = "constant"
  )
  out <- unname(labels[key])
  if (anyNA(out)) {
    stop("CTRDB scale not in the vocabulary: ",
         paste(unique(key[is.na(out)]), collapse = ", "), call. = FALSE)
  }
  out
}

#' Look up one cohort in the manifest
#' @noRd
.dromas_ctrdb_cohort <- function(patient_id) {
  manifest <- dromas_ctrdb_cohorts()
  key <- gsub("-", "_", as.character(patient_id)[[1]], fixed = TRUE)
  row <- match(key, manifest$table_name)
  if (is.na(row)) {
    stop("Cohort is not in the CTRDB manifest: ", patient_id,
         " (add it to inst/extdata/ctrdb-cohorts.csv)", call. = FALSE)
  }
  if (!manifest$usable[[row]]) {
    stop("Cohort ", patient_id, " holds no usable signal: ",
         manifest$note[[row]], call. = FALSE)
  }
  manifest[row, , drop = FALSE]
}

#' Apply one manifest log2 rule
#'
#' `log2cpm1` is deliberately absent: it needs the library size of the whole
#' table, and the loader may be asked for a few features only. The file is
#' built on that scale once (`Input/scripts/ctrdb_log2.py`) and the loader's
#' rule is `identity`.
#' @noRd
.dromas_apply_log2 <- function(values, rule) {
  switch(
    rule,
    identity = values,
    log2p1 = log2(pmax(values, 0) + 1),
    log2clamp1 = log2(pmax(values, 1)),
    stop("Unknown log2 rule in the CTRDB manifest: ", rule, call. = FALSE)
  )
}

#' Load one feature for one CTRDB cohort, on the log2 scale
#'
#' Reads the rows for `features` and returns a feature-by-sample matrix. The
#' file is log2 by construction, so no per-feature scale guess is needed;
#' the cohorts still differ by platform, which is why cross-cohort evidence
#' is a per-cohort statistic rather than a pooled matrix. `log_transform`
#' applies the cohort's `log2_rule` from [dromas_ctrdb_cohorts()], which is
#' `identity` for every cohort today; it is kept so a rebuilt file that is
#' not yet converted cannot be read untransformed by mistake.
#'
#' @param ctrdb A read-only connection to `ctrdb.sqlite`.
#' @param patient_id Cohort id (uses the table name with `-` replaced by `_`).
#' @param features Feature ids to read; `NULL` reads every row.
#' @param log_transform Apply the cohort's `log2_rule` (the default). `FALSE`
#'   returns the stored values whatever they are, which is only meaningful
#'   when you already know the file's scale.
#' @return Numeric matrix (features x samples).
#' @export
dromas_load_patient_expression <- function(ctrdb, patient_id, features,
                                           log_transform = TRUE) {
  cohort <- .dromas_ctrdb_cohort(patient_id)
  table <- cohort$table_name[[1]]
  exists <- DBI::dbGetQuery(
    ctrdb,
    "SELECT name FROM sqlite_master WHERE type = 'table' AND name = ?",
    params = list(table)
  )
  if (nrow(exists) == 0L) {
    stop("CTRDB table not found for cohort: ", patient_id, call. = FALSE)
  }
  if (is.null(features)) {
    df <- DBI::dbGetQuery(
      ctrdb,
      sprintf("SELECT * FROM %s",
              as.character(DBI::dbQuoteIdentifier(ctrdb, table)))
    )
  } else {
    placeholders <- paste(rep("?", length(features)), collapse = ", ")
    df <- DBI::dbGetQuery(
      ctrdb,
      sprintf("SELECT * FROM %s WHERE feature_id IN (%s)",
              as.character(DBI::dbQuoteIdentifier(ctrdb, table)), placeholders),
      params = as.list(features)
    )
  }
  if (nrow(df) == 0L) {
    return(matrix(numeric(0), nrow = 0L, ncol = 0L))
  }
  mat <- .dromas_matrix_from_df(df, "feature_id")
  if (isTRUE(log_transform)) {
    mat <- .dromas_apply_log2(mat, cohort$log2_rule[[1]])
  }
  mat
}

#' Read one CTRDB cohort as a log2 matrix
#'
#' The clinical counterpart of [dromas_load_matrix()]: every cohort comes back
#' on the same log2 scale, so the 46 cohorts can be previewed and compared side
#' by side the way the cell-line mRNA tables are.
#'
#' @param ctrdb A read-only connection to `ctrdb.sqlite`.
#' @param cohort Cohort id as in `dromas_ctrdb_cohorts()$cohort`, e.g.
#'   `"GSE194040"` or `"E-MEXP-433"`.
#' @param features Feature ids to read; `NULL` reads every row.
#' @return Numeric matrix (features x samples).
#' @export
dromas_ctrdb_matrix <- function(ctrdb, cohort, features = NULL) {
  dromas_load_patient_expression(ctrdb, cohort, features)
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
#'
#' Also records a sample ledger: which labelled cohorts were excluded outright
#' and which entered the analysis with only part of their labelled samples, so
#' the cohort count cannot silently overstate the evidence.
#' @noRd
.dromas_clinical_groups <- function(con, ctrdb, drug, features,
                                    tumor_type, data_type, normalization) {
  anno <- dromas_clinical_samples(con, drug, tumor_type, data_type)
  cohorts <- split(anno, anno$PatientID)

  out <- list()
  ledger <- list()
  for (pid in names(cohorts)) {
    cohort <- cohorts[[pid]]
    labelled <- nrow(cohort)
    expr <- tryCatch(
      dromas_load_patient_expression(ctrdb, pid, features),
      error = function(e) NULL
    )
    if (is.null(expr)) {
      ledger[[pid]] <- list(cohort = pid, status = "excluded",
                             reason = "no usable expression table",
                             n_labelled = labelled, n_matched = 0L)
      next
    }
    if (nrow(expr) == 0L) {
      ledger[[pid]] <- list(cohort = pid, status = "excluded",
                             reason = "feature absent from cohort",
                             n_labelled = labelled, n_matched = 0L)
      next
    }

    samples <- intersect(cohort$SampleID, colnames(expr))
    if (length(samples) < 4L) {
      ledger[[pid]] <- list(
        cohort = pid, status = "excluded",
        reason = sprintf("expression covers only %d of %d labelled samples",
                         length(samples), labelled),
        n_labelled = labelled, n_matched = length(samples)
      )
      next
    }
    cohort <- cohort[match(samples, cohort$SampleID), , drop = FALSE]

    response <- cohort$Response
    ok <- !is.na(response) & response %in% c("Response", "Non_response")
    if (sum(ok & response == "Response") < 2L ||
        sum(ok & response == "Non_response") < 2L) {
      ledger[[pid]] <- list(
        cohort = pid, status = "excluded",
        reason = sprintf("response groups too small (R=%d, NR=%d)",
                         sum(ok & response == "Response"),
                         sum(ok & response == "Non_response")),
        n_labelled = labelled, n_matched = length(samples)
      )
      next
    }

    values <- expr[, cohort$SampleID[ok], drop = FALSE]
    if (identical(normalization, "zscore")) {
      values <- t(scale(t(values)))
      values[is.nan(values)] <- 0
    }
    if (length(samples) < labelled) {
      ledger[[pid]] <- list(
        cohort = pid, status = "partial",
        reason = sprintf("expression covers %d of %d labelled samples",
                         length(samples), labelled),
        n_labelled = labelled, n_matched = length(samples)
      )
    }
    out[[pid]] <- list(
      values = values,
      response = response[ok],
      samples = cohort$SampleID[ok],
      tumor_type = cohort$TumorType[1]
    )
  }
  attr(out, "ledger") <- ledger
  out
}

#' Extract the sample ledger
#'
#' One row per labelled cohort that is not fully represented in the analysis:
#' `status` is "excluded" (the cohort contributed nothing) or "partial" (it
#' entered with only the samples the imported expression covers).
#' @noRd
.dromas_clinical_ledger <- function(groups) {
  ledger <- attr(groups, "ledger")
  if (is.null(ledger) || length(ledger) == 0L) {
    return(NULL)
  }
  do.call(rbind, lapply(ledger, function(s) {
    data.frame(cohort = s$cohort, status = s$status, reason = s$reason,
               n_labelled = s$n_labelled, n_matched = s$n_matched,
               stringsAsFactors = FALSE)
  }))
}

#' Per-cohort AUC and Hanley-McNeil SE for one feature's response groups
#' @noRd
.dromas_clinical_auc <- function(g) {
  values <- as.numeric(g$values[1, ])
  yes <- values[g$response == "Response"]
  no <- values[g$response == "Non_response"]
  roc <- dromas_roc(no, yes)
  data.frame(
    study = NA_character_,
    auc = roc$auc,
    n1 = length(yes),
    n0 = length(no),
    stringsAsFactors = FALSE
  )
}

#' Clinical validation of a drug x feature association in CTRDB
#'
#' Each cohort contributes a Cliff's delta (response vs non-response) and a ROC
#' AUC (expression classifying responders). Cohorts are pooled twice: deltas via
#' [dromas_meta_condis()] and AUCs via [dromas_meta_auc()]. The pooled AUC is
#' the headline discrimination number: pooling raw expression values across
#' cohorts would partly measure which cohort a sample came from (cohort response
#' rates range from 14% to 87%), which is why the raw-pooling AUC is kept only
#' as `merged_roc_auc` for continuity checks.
#'
#' @param con A read-only DROMAS connection.
#' @param ctrdb A read-only connection to `ctrdb.sqlite`.
#' @param drug Drug name.
#' @param feature Feature id (usually a gene symbol).
#' @param tumor_type `"all"` or tumor type filter.
#' @param data_type `"all"` or data type filter.
#' @param normalization `"none"` (default) or `"zscore"`; applied per cohort
#'   before pooling.
#' @return A list with `feature`, `drug`, `data` (one row per cohort, including
#'   `auc`), `meta` (pooled Cliff's delta), `auc_meta` (pooled AUC),
#'   `roc_auc` (the pooled AUC), `merged_roc_auc` (AUC of the raw pooled
#'   values; confounded by cohort), `roc` (merged ROC coordinates),
#'   `sample_ledger` (labelled cohorts that are excluded or only partially
#'   represented, and why), `cohort_values` (sample-level rows used by the
#'   per-cohort panels), `merged`
#'   (pooled values used for the ROC) and `plots` (filled by the plotting
#'   layer).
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
    roc <- dromas_roc(no, yes)
    data.frame(
      cohort = pid,
      effect_size = delta,
      p_value = p,
      n_response = length(yes),
      n_non_response = length(no),
      n_samples = length(yes) + length(no),
      auc = roc$auc,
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

  auc_meta <- dromas_meta_auc(data.frame(
    study = stats$cohort,
    auc = stats$auc,
    n1 = stats$n_response,
    n0 = stats$n_non_response,
    stringsAsFactors = FALSE
  ))

  cohort_values <- do.call(rbind, lapply(names(groups), function(pid) {
    g <- groups[[pid]]
    data.frame(
      cohort = pid,
      sample = g$samples,
      response = g$response,
      value = as.numeric(g$values[1, ]),
      stringsAsFactors = FALSE
    )
  }))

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
    auc_meta = auc_meta,
    roc_auc = auc_meta$effect_size,
    merged_roc_auc = roc$auc,
    roc = roc,
    sample_ledger = .dromas_clinical_ledger(groups),
    cohort_values = cohort_values,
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
      roc <- dromas_roc(no, yes)
      data.frame(cohort = pid, effect_size = delta, p_value = p,
                 auc = roc$auc,
                 n1 = length(yes), n2 = length(no), stringsAsFactors = FALSE)
    })
    per_cohort <- per_cohort[!vapply(per_cohort, is.null, logical(1))]
    if (length(per_cohort) == 0L) {
      return(data.frame(
        feature_id = feature, effect_size = NA_real_, p_value = NA_real_,
        auc = NA_real_,
        n_cohorts = 0L, direction = NA_character_, stringsAsFactors = FALSE
      ))
    }
    per_cohort <- do.call(rbind, per_cohort)
    meta <- dromas_meta_condis(per_cohort)
    auc_meta <- dromas_meta_auc(data.frame(
      study = per_cohort$cohort,
      auc = per_cohort$auc,
      n1 = per_cohort$n1,
      n0 = per_cohort$n2,
      stringsAsFactors = FALSE
    ))
    data.frame(
      feature_id = feature,
      effect_size = meta$effect_size,
      p_value = meta$p_value,
      auc = auc_meta$effect_size,
      n_cohorts = meta$n_datasets,
      direction = meta$direction,
      stringsAsFactors = FALSE
    )
  })

  out <- do.call(rbind, rows)
  out$q_value <- stats::p.adjust(out$p_value, method = adjust_method)
  out <- out[order(out$p_value), c("feature_id", "effect_size", "p_value",
                                   "auc", "n_cohorts", "direction", "q_value")]
  rownames(out) <- NULL
  out
}

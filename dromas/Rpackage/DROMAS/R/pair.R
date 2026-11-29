# R/pair.R — E group: single drug x single feature association
#
# Workflow for one project:
#   drug vector (metric chosen by the user)
#     -> omics table resolved within or across projects by sample overlap
#     -> harmonized 1:1 sample matching (never a raw column-name join)
#     -> optional z-score of the omics values
#     -> Spearman correlation
# Multiple projects are analysed independently and pooled on Fisher's z.

#' Per-project sample annotation used for tumor-type filtering
#' @noRd
.dromas_project_anno <- function(con, project) {
  DBI::dbGetQuery(
    con,
    paste0("SELECT SampleID, HarmonizedIdentifier, TumorType ",
           "FROM sample_anno WHERE ProjectID = ?"),
    params = list(.dromas_project_id(project))
  )
}

#' Keep only samples whose annotated tumor type is requested
#' @noRd
.dromas_filter_tumor_type <- function(con, project, samples, tumor_type) {
  if (is.null(tumor_type) || length(tumor_type) == 0L ||
      identical(tumor_type, "all")) {
    return(samples)
  }
  anno <- .dromas_project_anno(con, project)
  .dromas_tumor_samples(anno, samples, tumor_type)
}

.dromas_tumor_samples <- function(anno, samples, tumor_type) {
  harmonized <- anno$HarmonizedIdentifier[match(samples, anno$SampleID)]
  harmonized[is.na(harmonized)] <- samples[is.na(harmonized)]

  keep <- anno$TumorType %in% tumor_type
  keep_ids <- unique(c(
    anno$HarmonizedIdentifier[keep],
    anno$SampleID[keep]
  ))
  keep_ids <- keep_ids[!is.na(keep_ids) & nzchar(keep_ids)]
  samples[harmonized %in% keep_ids]
}

.dromas_filter_pair_samples <- function(con, project, matched, tumor_type) {
  keep <- .dromas_filter_tumor_type(con, project, matched$b, tumor_type)
  matched[matched$b %in% keep, , drop = FALSE]
}

.dromas_pair_values <- function(expr, drug_all, matched) {
  x <- stats::setNames(as.numeric(expr[1, matched$a]), matched$a)
  y <- drug_all[matched$b]
  keep <- is.finite(x) & is.finite(y)
  censor <- attr(drug_all, "censor")
  list(expression = x[keep], drug = y[keep], samples = matched$a[keep],
       drug_samples = matched$b[keep], censor = censor[matched$b[keep]])
}

.dromas_pair_varies <- function(values) {
  length(unique(values$expression)) > 1L && length(unique(values$drug)) > 1L
}

.dromas_spearman_ci <- function(r, n) {
  if (!is.finite(r) || abs(r) >= 1 || !is.finite(n) || n <= 3) {
    return(c(NA_real_, NA_real_))
  }
  tanh(atanh(r) + c(-1, 1) * stats::qnorm(0.975) / sqrt(n - 3))
}

.dromas_sample_tumors <- function(con, project, samples) {
  anno <- .dromas_project_anno(con, project)
  anno$TumorType[match(samples, anno$SampleID)]
}

.dromas_pair_result <- function(values, project, dataset_type, omics,
                                 metric, zscore, tumors, n_matched) {
  x <- values$expression
  y <- values$drug
  if (isTRUE(zscore)) {
    s <- stats::sd(x)
    x <- if (is.finite(s) && s > 0) (x - mean(x)) / s else rep(0, length(x))
  }
  test <- suppressWarnings(stats::cor.test(x, y, method = "spearman"))
  ci <- .dromas_spearman_ci(unname(test$estimate), length(x))
  samples <- data.frame(
    sample = values$samples, drug_sample = values$drug_samples,
    tumor_type = tumors, feature = unname(x), drug = unname(y),
    censor = if (is.null(values$censor)) rep(NA_character_, length(x)) else
      unname(values$censor), stringsAsFactors = FALSE
  )
  list(project = project, dataset_type = dataset_type, table = omics$table,
        omics_project = omics$project, effect = unname(test$estimate),
        p_value = test$p.value, n_samples = length(x), expression = x, drug = y,
        samples = values$samples, censor = values$censor, drug_metric = metric,
        ci_lower = ci[[1]], ci_upper = ci[[2]], sample_data = samples,
        n_matched = n_matched, n_incomplete = n_matched - length(x))
}

#' Analyse one drug x feature pair in one project
#' @noRd
.dromas_pair_one <- function(con, project, feature, drug, feature_type,
                             metric, zscore, min_samples, censor_filter,
                             tumor_type, omic_project = NULL,
                             geneset_collection = NULL) {
  drug_table <- dromas_resolve_table(con, project, type = "drug",
                                     metric = metric)
  drug_all <- dromas_load_drug(con, project, drug, metric = metric,
                               censor_filter = censor_filter)

  omics <- if (is.null(omic_project)) {
    dromas_resolve_omics_table(
      con, project, feature_type, samples = names(drug_all),
      geneset_collection = geneset_collection
    )
  } else {
    list(
      table = dromas_matrix_table(con, omic_project, feature_type,
                                  geneset_collection = geneset_collection),
      project = omic_project
    )
  }
  matched <- dromas_match_samples(con, omics$table, drug_table)
  if (nrow(matched) < min_samples) {
    stop("Only ", nrow(matched), " matched samples for ", project,
         " / ", feature_type, " / ", drug,
         " (min_samples = ", min_samples, ")", call. = FALSE)
  }
  matched <- .dromas_filter_pair_samples(con, project, matched, tumor_type)
  if (nrow(matched) < min_samples) {
    stop("Only ", nrow(matched), " matched samples after tumor filtering",
         " (min_samples = ", min_samples, ")", call. = FALSE)
  }

  expr <- dromas_load_matrix(con, omics$table, features = feature, samples = matched$a)
  values <- .dromas_pair_values(expr, drug_all, matched)
  n <- length(values$samples)
  if (n < min_samples) {
    stop("Only ", n, " complete pairs for ", project, " / ", feature,
         " / ", drug, " (min_samples = ", min_samples, ")", call. = FALSE)
  }

  project_info <- dromas_project_info(con, project)
  .dromas_pair_result(values, project, project_info$dataset_type[[1]],
                       omics, metric, zscore,
                       .dromas_sample_tumors(con, project, values$drug_samples),
                       nrow(matched))
}

#' Analyse a drug x omics-feature association across projects
#'
#' @param con A read-only connection created by [dromas_connect()].
#' @param project One or more project names.
#' @param feature Feature id (gene, protein, ...).
#' @param drug Drug name.
#' @param feature_type Omics feature type, e.g. `"mRNA"`, `"cnv"`, `"meth"`,
#'   `"proteinms"`. Use [analyzeDrugEventPair()] for event features.
#' @param metric `"auc"` (default) or `"log10_ic50"`.
#' @param zscore Z-score the omics values within each project before testing
#'   (default `TRUE`, matching the reference implementation).
#' @param min_samples Minimum complete pairs per project.
#' @param censor_filter `"all"` or `"measured"` (IC50 only).
#' @param tumor_type `"all"` or a character vector of tumor types; filtering is
#'   done through `sample_anno`.
#' @param omic_project Optional project that provides the omics matrix. When
#'   `NULL` (default) the omics table is resolved within `project` and falls
#'   back to the best sample-overlap table in the database. When supplied,
#'   only the chosen project's table is used. Across projects, samples are
#'   matched through harmonized identifiers.
#' @return A list with `feature`, `drug`, `feature_type`, `metric`,
#'   `metric_info`, `data` (one row per project), `pairs` (per-project paired
#'   values), `merged` (pooled scatter data, only when `zscore = TRUE`),
#'   `meta` (pooled effect) and `plots` (filled by the plotting layer). Each
#'   `data` row has an approximate Fisher-z 95% interval for Spearman rho;
#'   the interval is unavailable for n <= 3 or a perfect correlation. Each
#'   `pairs` element includes `sample_data`, `n_matched` and `n_incomplete`;
#'   these counts refer to matched samples after tumor filtering.
#' @export
analyzeDrugOmicPair <- function(con, project, feature, drug,
                                feature_type = "mRNA", metric = "auc",
                                zscore = TRUE, min_samples = 3L,
                                censor_filter = c("all", "measured"),
                                tumor_type = "all",
                                omic_project = NULL,
                                geneset_collection = NULL) {
  censor_filter <- match.arg(censor_filter)
  info <- dromas_metric_info(metric)
  if (length(drug) != 1L || length(feature) != 1L) {
    stop("analyzeDrugOmicPair() analyses one drug and one feature at a time",
         call. = FALSE)
  }
  if (!is.null(omic_project) && length(omic_project) != 1L) {
    stop("'omic_project' must be a single project name or NULL",
         call. = FALSE)
  }

  results <- lapply(project, function(p) {
    .dromas_pair_one(
      con, p, feature, drug, feature_type, metric, zscore,
      min_samples, censor_filter, tumor_type, omic_project,
      geneset_collection = geneset_collection
    )
  })
  names(results) <- project

  stats <- do.call(rbind, lapply(results, function(r) {
    data.frame(
      study = r$project,
      omics_project = r$omics_project,
      dataset_type = r$dataset_type,
      effect = r$effect,
      ci_lower = r$ci_lower,
      ci_upper = r$ci_upper,
      p = r$p_value,
      n = r$n_samples,
      stringsAsFactors = FALSE
    )
  }))

  merged <- NULL
  if (isTRUE(zscore) && length(results) > 1L) {
    mx <- unlist(lapply(results, `[[`, "expression"), use.names = FALSE)
    my <- unlist(lapply(results, `[[`, "drug"), use.names = FALSE)
    keep <- is.finite(mx) & is.finite(my)
    mt <- suppressWarnings(stats::cor.test(mx[keep], my[keep],
                                           method = "spearman"))
    merged <- list(
      effect_size = unname(mt$estimate),
      p_value = mt$p.value,
      n_samples = sum(keep)
    )
  }

  list(
    feature = feature,
    drug = drug,
    feature_type = feature_type,
    feature_transform = if (isTRUE(zscore)) "z-score" else "none",
    metric = metric,
    metric_info = info,
    data = stats,
    pairs = results,
    merged = merged,
    meta = dromas_meta_concon(stats),
    plots = NULL
  )
}

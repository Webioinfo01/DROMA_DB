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
    params = list(project)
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

#' Analyse one drug x feature pair in one project
#' @noRd
.dromas_pair_one <- function(con, project, feature, drug, feature_type,
                             metric, zscore, min_samples, censor_filter,
                             tumor_type) {
  drug_table <- dromas_resolve_table(con, project, type = "drug",
                                     metric = metric)
  drug_all <- dromas_load_drug(con, project, drug, metric = metric,
                               censor_filter = censor_filter)

  omics <- dromas_resolve_omics_table(
    con, project, feature_type, samples = names(drug_all)
  )
  matched <- dromas_match_samples(con, omics$table, drug_table)
  if (nrow(matched) < min_samples) {
    stop("Only ", nrow(matched), " matched samples for ", project,
         " / ", feature_type, " / ", drug,
         " (min_samples = ", min_samples, ")", call. = FALSE)
  }
  matched <- matched[
    matched$b %in% .dromas_filter_tumor_type(
      con, project, matched$b, tumor_type
    ), , drop = FALSE
  ]

  expr <- dromas_load_matrix(con, omics$table, features = feature,
                             samples = matched$a)
  if (nrow(expr) == 0L) {
    stop("Feature not found in ", omics$table, ": ", feature,
         call. = FALSE)
  }

  x <- as.numeric(expr[1, matched$a])
  names(x) <- matched$a
  y <- drug_all[matched$b]
  names(y) <- matched$b
  cens <- attr(drug_all, "censor")
  cens <- if (is.null(cens)) NULL else cens[matched$b]

  keep <- is.finite(x) & is.finite(y)
  x <- x[keep]
  y <- y[keep]
  if (!is.null(cens)) cens <- cens[keep]
  n <- length(x)
  if (n < min_samples) {
    stop("Only ", n, " complete pairs for ", project, " / ", feature,
         " / ", drug, " (min_samples = ", min_samples, ")", call. = FALSE)
  }

  if (isTRUE(zscore)) {
    s <- stats::sd(x)
    x <- if (is.finite(s) && s > 0) (x - mean(x)) / s else rep(0, n)
  }

  test <- suppressWarnings(stats::cor.test(x, y, method = "spearman"))

  project_info <- dromas_project_info(con, project)
  list(
    project = project,
    dataset_type = project_info$dataset_type[[1]],
    table = omics$table,
    omics_project = omics$project,
    effect = unname(test$estimate),
    p_value = test$p.value,
    n_samples = n,
    expression = x,
    drug = y,
    samples = matched$a[keep],
    censor = cens,
    drug_metric = metric
  )
}

#' Analyse a drug x omics-feature association across projects
#'
#' @param con A read-only connection created by [dromas_connect()].
#' @param project One or more project names.
#' @param feature Feature id (gene, protein, ...).
#' @param drug Drug name.
#' @param feature_type Omics feature type, e.g. `"mRNA"`, `"cnv"`, `"meth"`,
#'   `"mutation_gene"`, `"proteinms"`.
#' @param metric `"auc"` (default) or `"log10_ic50"`.
#' @param zscore Z-score the omics values within each project before testing
#'   (default `TRUE`, matching the reference implementation).
#' @param min_samples Minimum complete pairs per project.
#' @param censor_filter `"all"` or `"measured"` (IC50 only).
#' @param tumor_type `"all"` or a character vector of tumor types; filtering is
#'   done through `sample_anno`.
#' @return A list with `feature`, `drug`, `feature_type`, `metric`,
#'   `metric_info`, `data` (one row per project), `pairs` (per-project paired
#'   values), `merged` (pooled scatter data, only when `zscore = TRUE`),
#'   `meta` (pooled effect) and `plots` (filled by the plotting layer).
#' @export
analyzeDrugOmicPair <- function(con, project, feature, drug,
                                feature_type = "mRNA", metric = "auc",
                                zscore = TRUE, min_samples = 3L,
                                censor_filter = c("all", "measured"),
                                tumor_type = "all") {
  censor_filter <- match.arg(censor_filter)
  info <- dromas_metric_info(metric)
  if (length(drug) != 1L || length(feature) != 1L) {
    stop("analyzeDrugOmicPair() analyses one drug and one feature at a time",
         call. = FALSE)
  }

  results <- lapply(project, function(p) {
    .dromas_pair_one(
      con, p, feature, drug, feature_type, metric, zscore,
      min_samples, censor_filter, tumor_type
    )
  })
  names(results) <- project

  stats <- do.call(rbind, lapply(results, function(r) {
    data.frame(
      study = r$project,
      dataset_type = r$dataset_type,
      effect = r$effect,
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
    metric = metric,
    metric_info = info,
    data = stats,
    pairs = results,
    merged = merged,
    meta = dromas_meta_concon(stats),
    plots = NULL
  )
}

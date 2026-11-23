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
  if (is.null(limit)) return(NULL)
  sql <- sprintf("SELECT feature_id FROM %s LIMIT ?",
                 as.character(DBI::dbQuoteIdentifier(con, table)))
  as.character(DBI::dbGetQuery(con, sql, params = list(as.integer(limit)))$feature_id)
}

#' Screen one anchor against every row of the other matrix
#'
#' @param con A read-only connection created by [dromas_connect()].
#' @param direction `"features"` fixes a drug and screens omics features;
#'   `"drugs"` fixes a feature and screens drugs.
#' @param drug_project,omics_project Response and omics project names.
#' @param drug Drug name for `direction = "features"`.
#' @param feature Feature id for `direction = "drugs"`.
#' @inheritParams batchFindSignificantFeatures
#' @return A result list as [batchFindSignificantFeatures()], with the anchor
#'   and the two dataset names attached.
#' @export
batchScreen <- function(con, direction = c("features", "drugs"),
                        drug_project, omics_project, drug = NULL,
                        feature = NULL, feature_type = "mRNA", metric = "auc",
                        min_samples = 3L, p_threshold = 0.05,
                        effect_threshold = 0, adjust_method = "BH",
                        max_features = NULL, censor_filter = "all") {
  direction <- match.arg(direction)
  info <- dromas_metric_info(metric)
  drug_table <- dromas_resolve_table(con, drug_project, type = "drug",
                                     metric = metric)
  resolved <- dromas_resolve_omics_table(
    con, omics_project, feature_type,
    samples = .dromas_sample_columns(con, drug_table)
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
  if (identical(direction, "features")) {
    if (is.null(drug)) {
      stop("'drug' is required for a feature screen", call. = FALSE)
    }
    anchor <- dromas_load_drug(con, drug_project, drug, metric = metric,
                               censor_filter = censor_filter,
                               samples = matched$b)
    screen <- dromas_load_matrix(con, omics_table, samples = matched$a,
                                  features = .dromas_first_feature_ids(
                                    con, omics_table, max_features))
  } else {
    if (is.null(feature)) {
      stop("'feature' is required for a drug screen", call. = FALSE)
    }
    anchor_mat <- dromas_load_matrix(con, omics_table, features = feature,
                                     samples = matched$a)
    anchor <- as.numeric(anchor_mat[1, ])
    names(anchor) <- colnames(anchor_mat)
    screen <- dromas_load_matrix(con, drug_table, samples = matched$b,
                                  features = .dromas_first_feature_ids(
                                    con, drug_table, max_features))
  }

  keep <- is.finite(anchor) & !is.na(anchor)
  screen <- screen[, keep, drop = FALSE]
  anchor <- anchor[keep]
  if (length(anchor) < min_samples) {
    stop("Only ", length(anchor), " complete pairs (min_samples = ",
         min_samples, ")", call. = FALSE)
  }
  rho <- suppressWarnings(stats::cor(
    t(screen), anchor, method = "spearman", use = "pairwise.complete.obs"
  ))
  rho <- as.numeric(rho)
  n <- rowSums(!is.na(screen))
  ok <- is.finite(rho) & n >= min_samples & n > 2
  rho <- rho[ok]
  n <- n[ok]
  feature_ids <- rownames(screen)[ok]
  screen <- screen[ok, , drop = FALSE]

  # The same p-value the pair page reports: exact when the paired ranks are
  # tie-free, the t approximation otherwise (see cor.test()).
  p <- .dromas_spearman_p(rho, n, .dromas_any_ties(screen, anchor))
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
    )
  )
}

#' Screen every selected response dataset against every selected omics dataset
#'
#' Each combination calls [batchScreen()] and keeps its own results. Pairs that
#' cannot be analysed are collected in `skipped`, as in
#' [analyzeDrugOmicCross()].
#'
#' @param con A read-only connection created by [dromas_connect()].
#' @param params A list with `direction`, `drug_projects`, `omic_projects`,
#'   the anchor (`drug` or `feature`), and the screening settings.
#' @return A list with one row per screened feature in `data`, one row per
#'   dataset pair in `summary`, and `skipped`.
#' @export
batchScreenAdvanced <- function(con, params) {
  direction <- .dromas_param_chr(params, "direction",
                                 .dromas_param_chr(params, "mode", "features"))
  drug_projects <- unique(as.character(.dromas_param(params, "drug_projects")))
  omic_projects <- unique(as.character(.dromas_param(params, "omic_projects")))
  if (!length(drug_projects) || !length(omic_projects)) {
    stop("At least one response and one omics dataset are required",
         call. = FALSE)
  }
  p_threshold <- .dromas_param_num(params, "p_threshold", 0.05)
  effect_threshold <- .dromas_param_num(params, "effect_threshold", 0)
  max_features <- .dromas_param_int(params, "max_features", NULL)

  rows <- list()
  summaries <- list()
  skipped <- data.frame(
    drug_project = character(0), omics_project = character(0),
    n_features = integer(0), n_significant = integer(0), reason = character(0),
    stringsAsFactors = FALSE
  )
  for (dp in drug_projects) {
    for (op in omic_projects) {
      res <- tryCatch(batchScreen(
        con, direction = direction, drug_project = dp, omics_project = op,
        drug = .dromas_param_chr(params, "drug"),
        feature = .dromas_param_chr(params, "feature"),
        feature_type = .dromas_param_chr(params, "feature_type", "mRNA"),
        metric = .dromas_param_chr(params, "metric", "auc"),
        min_samples = .dromas_param_num(params, "min_samples", 3L),
        p_threshold = p_threshold, effect_threshold = effect_threshold,
        adjust_method = .dromas_param_chr(params, "adjust_method", "BH"),
        max_features = max_features,
        censor_filter = .dromas_param_chr(params, "censor_filter", "all")
      ), error = identity)
      if (inherits(res, "error")) {
        skipped <- rbind(skipped, data.frame(
          drug_project = dp, omics_project = op, n_features = NA_integer_,
          n_significant = NA_integer_, reason = conditionMessage(res),
          stringsAsFactors = FALSE
        ))
        next
      }
      summarized <- res$data
      summarized$drug_project <- dp
      summarized$omics_project <- op
      rows[[paste(dp, op, sep = " / ")]] <- summarized
      summaries[[paste(dp, op, sep = " / ")]] <- data.frame(
        drug_project = dp, omics_project = op,
        n_features = nrow(res$data), n_significant = nrow(res$significant),
        stringsAsFactors = FALSE
      )
    }
  }
  data <- if (length(rows)) {
    combined <- do.call(rbind, rows)
    combined[order(combined$p_value), , drop = FALSE]
  } else data.frame(
    drug_project = character(0), omics_project = character(0),
    feature_id = character(0), effect_size = numeric(0), p_value = numeric(0),
    q_value = numeric(0), n_samples = integer(0), direction = character(0),
    stringsAsFactors = FALSE
  )
  rownames(data) <- NULL
  summary <- if (length(summaries)) do.call(rbind, summaries) else data.frame(
    drug_project = character(0), omics_project = character(0),
    n_features = integer(0), n_significant = integer(0), stringsAsFactors = FALSE
  )
  metric <- .dromas_param_chr(params, "metric", "auc")
  list(direction = direction, data = data, summary = summary,
       skipped = skipped,
       feature_type = .dromas_param_chr(params, "feature_type", "mRNA"),
       metric = metric, metric_info = dromas_metric_info(metric))
}

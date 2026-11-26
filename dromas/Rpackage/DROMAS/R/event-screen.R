# Event screens share Cross's sample matching, table loads and block cursor.
# The effect always compares drug response in the recorded group against the
# no-record group, whichever side supplies the screened rows.

.dromas_batch_event <- function(con, direction, drug_project, omics_project,
                                drug, feature, feature_type, metric, min_samples,
                                p_threshold, effect_threshold, adjust_method,
                                max_features, censor_filter, features, use_q) {
  anchor <- if (direction == "features") drug else feature
  if (is.null(anchor)) {
    if (direction == "features") stop("'drug' is required for a feature screen", call. = FALSE)
    stop("'feature' is required for a drug screen", call. = FALSE)
  }
  drug_project <- .dromas_project_id(drug_project)
  drug_table <- dromas_resolve_table(con, drug_project, metric = metric)
  event_table <- dromas_event_table(con, omics_project, feature_type,
                                    samples = .dromas_sample_columns(con, drug_table))
  omics_project <- dromas_table_project(con, event_table)
  table <- if (direction == "features") event_table else drug_table
  feature_match <- NULL
  selected <- .dromas_first_feature_ids(con, table, max_features)
  if (!is.null(features)) {
    feature_match <- .dromas_match_feature_ids(con, table, features)
    selected <- feature_match$matched
    if (!length(selected)) stop("None of the requested IDs were found in ", table, call. = FALSE)
  }
  setup <- .dromas_cross_setup(
    con, direction, drug_project, omics_project, anchor, feature_type, metric,
    censor_filter, min_samples = min_samples, features = selected
  )
  combo <- setup$combos[[1]]
  if (!is.null(combo$problem)) stop(combo$problem, call. = FALSE)
  stats <- .dromas_cross_stats(setup)
  reason <- NULL
  if (!nrow(stats)) {
    # Say why nothing was testable. In a drug screen the anchor is one event,
    # so its two group sizes are known and the reader can act on them; in a
    # feature screen every row has its own split, so only the rule is stated.
    if (identical(direction, "drugs") && !is.null(feature)) {
      recorded <- as.logical(
        setup$anchor_sources[[combo$anchor_project]]$values[combo[["b"]]]
      )
      n_event <- sum(recorded, na.rm = TRUE)
      n_no_event <- sum(!recorded, na.rm = TRUE)
      reason <- if (min(n_event, n_no_event) < min_samples) {
        sprintf("Only %d recorded and %d no-record samples (min_samples = %d per group)",
                n_event, n_no_event, as.integer(min_samples))
      } else {
        "No drug had enough measured values in both groups with varying response"
      }
    } else {
      reason <- sprintf(
        "No feature had at least %d recorded and %d no-record samples with varying drug response",
        as.integer(min_samples), as.integer(min_samples)
      )
    }
  }
  data <- data.frame(
    feature_id = stats$feature_id, effect_size = stats$effect, p_value = stats$p,
    q_value = stats::p.adjust(stats$p, method = adjust_method), n_samples = stats$n,
    n_event = if (nrow(stats)) stats$n1 else integer(0),
    n_no_event = if (nrow(stats)) stats$n2 else integer(0),
    n_excluded = if (nrow(stats)) stats$excluded else integer(0),
    direction = ifelse(stats$effect < 0, "negative", "positive"),
    stringsAsFactors = FALSE
  )
  data <- data[order(data$p_value), , drop = FALSE]
  rownames(data) <- NULL
  list(direction = direction, drug_project = drug_project, omics_project = omics_project,
       drug = drug, feature = feature, feature_type = feature_type, metric = metric,
       metric_info = dromas_metric_info(metric), data = data,
       significant = getSignificantFeatures(data, p_threshold, effect_threshold,
                                            use_q = use_q),
       feature_match = feature_match, reason = reason)
}

.dromas_event_screen_prepare <- function(setup, combo, block_rows) {
  anchor <- setup$anchor_sources[[combo$anchor_project]]$values[combo[["b"]]]
  screen <- setup$screen_sources[[combo$screen_project]]$values[, combo[["a"]], drop = FALSE]
  prep <- list(event = TRUE, min_samples = setup$min_samples)
  if (identical(setup$direction, "features")) {
    keep <- is.finite(anchor)
    values <- anchor[keep]
    if (length(values) < 2 * setup$min_samples || length(unique(values)) < 2L) return(NULL)
    prep$ranks <- rank(values)
    counts <- tabulate(match(values, unique(values)))
    prep$ties <- sum(as.double(counts)^3 - counts)
    screen <- screen[, keep, drop = FALSE]
    # every row is compared over the same matched samples, so the samples the
    # event table never profiled are one number per combination
    drug_all <- setup$anchor_sources[[combo$anchor_project]]$values
    profiled <- names(drug_all)[is.finite(drug_all)]
    profiled <- .dromas_filter_tumor_type(setup$con, combo$drug_project,
                                          profiled, setup$tumor_type)
    prep$available <- length(profiled)
  } else {
    prep$recorded <- as.logical(anchor)
    if (min(sum(prep$recorded), sum(!prep$recorded)) < setup$min_samples) return(NULL)
    block_rows <- min(block_rows, max(1L, floor(300000 / ncol(screen))))
    # each drug is measured over its own sample set, so its own count of
    # measurements is what the excluded group needs
    measured <- .dromas_drug_measured_counts(
      setup$con, setup$screen_sources[[combo$screen_project]]$table
    )
    prep$measured <- unname(measured[rownames(screen)])
  }
  rows <- seq_len(nrow(screen))
  prep$screen <- screen
  prep$blocks <- split(rows, ceiling(rows / block_rows))
  prep
}

.dromas_event_block_stats <- function(combo, prep, rows) {
  block <- prep$screen[rows, , drop = FALSE]
  if (is.null(prep$recorded)) {
    n1 <- as.integer(Matrix::rowSums(block))
    n2 <- ncol(block) - n1
    rank_sum <- as.numeric(block %*% prep$ranks)
    ties <- rep(prep$ties, length(n1))
  } else {
    stats <- .Call(dromas_row_event_ranks, block, prep$recorded, as.integer(prep$min_samples))
    n1 <- stats$n1
    n2 <- stats$n2
    rank_sum <- stats$rank_sum
    ties <- stats$ties
  }
  n <- n1 + n2
  keep <- which(n1 >= prep$min_samples & n2 >= prep$min_samples & ties < n^3 - n)
  if (!length(keep)) return(NULL)
  n1 <- n1[keep]
  n2 <- n2[keep]
  n <- n[keep]
  ties <- ties[keep]
  excluded <- if (is.null(prep$recorded)) prep$available - n else {
    measured <- prep$measured[rows][keep]
    ifelse(is.finite(measured), measured, 0) - n
  }
  pairs <- as.double(n1) * n2
  u <- rank_sum[keep] - n1 * (n1 + 1) / 2
  # Wilcoxon rank sum with average ties and the two-sided continuity
  # correction. Use the exact null distribution for small untied groups.
  z <- u - pairs / 2
  sd <- sqrt(pairs / 12 * (n + 1 - ties / (n * (n - 1))))
  p <- 2 * stats::pnorm(-abs((z - sign(z) * 0.5) / sd))
  exact <- ties == 0 & n1 < 50L & n2 < 50L
  p[exact] <- pmin(1, 2 * stats::pwilcox(pmin(u, pairs - u)[exact], n1[exact], n2[exact]))

  data.frame(
    study = combo$key, drug_project = combo$drug_project,
    omics_project = combo$omic_project, dataset_type = combo$dataset_type,
    feature_id = rownames(block)[keep], effect = 2 * u / pairs - 1,
    p = p, n = n, n1 = n1, n2 = n2, excluded = excluded, ties = ties,
    stringsAsFactors = FALSE
  )
}

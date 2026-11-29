# R/events.R — discrete event features (mutation_gene, mutation_site, fusion)
#
# Event tables store one row per observed event (a mutated gene, a fusion).
# They never record "assayed but no event", so a sample outside the table is
# unknown, not negative:
#
#   group 1 (event)      sample has a row for the requested feature
#   group 0 (no record)  sample has rows in the same table, none for the feature
#   excluded             sample never appears in the table
#
# This mirrors the reference implementation: present samples and "all profiled
# samples" (distinct samples of the event table) define yes/no, everyone else
# is dropped (ref/DROMA_R pairDiscreteFeatures).

.dromas_event_types <- c("mutation_gene", "mutation_site", "fusion")

.dromas_event_column <- function(con, table) {
  fields <- DBI::dbListFields(con, table)
  col <- intersect(c("features", "feature_id"), fields)
  if (!length(col)) stop("Event feature column not found in ", table, call. = FALSE)
  col[[1]]
}

# Cross and Advanced take explicitly selected omics sources.
.dromas_event_table_direct <- function(con, project, feature_type) {
  tables <- .dromas_feature_type_tables(con, project, feature_type)
  if (length(tables) && identical(.dromas_table_layout(con, tables[[1]]), "sparse")) {
    return(tables[[1]])
  }
  stop("No event table for ", project, " / ", feature_type, call. = FALSE)
}

#' Samples of an event table
#'
#' @param con A read-only DROMAS connection.
#' @param table Event table name (`*_mutation_gene`, `*_mutation_site`,
#'   `*_fusion`).
#' @return Character vector of distinct sample ids.
#' @export
dromas_event_samples <- function(con, table) {
  # The DISTINCT scan over a 780k-row event list is expensive and repeats for
  # every drug project in pair_sides(). Cache per (connection, table); the
  # database is read-only for the lifetime of a connection.
  key <- paste(.dromas_connection_key(con), table, sep = "::")
  cached <- .dromas_event_samples_cache[[key]]
  if (!is.null(cached)) return(cached)
  out <- as.character(DBI::dbGetQuery(
    con,
    paste0("SELECT DISTINCT samples FROM ",
           as.character(DBI::dbQuoteIdentifier(con, table)),
           " WHERE samples IS NOT NULL AND samples != ''"),
    orderBy = "ORDER BY samples"
  )$samples)
  .dromas_event_samples_cache[[key]] <- out
  out
}

.dromas_event_samples_cache <- new.env(parent = emptyenv())

#' Samples with a recorded event for one feature
#'
#' @inheritParams dromas_event_samples
#' @param feature Feature id (gene, gene + protein change, or fusion pair).
#' @return Character vector of sample ids carrying the event.
#' @export
dromas_event_feature_samples <- function(con, table, feature) {
  col <- DBI::dbQuoteIdentifier(con, .dromas_event_column(con, table))
  as.character(DBI::dbGetQuery(
    con,
    paste0("SELECT DISTINCT samples FROM ",
           as.character(DBI::dbQuoteIdentifier(con, table)),
           " WHERE ", col, " = ?"),
    params = list(feature)
  )$samples)
}

# Only profiled samples are columns. A missing entry in one of those columns
# means there is no record for that feature. Pattern matrices coalesce duplicate
# events and store only the coordinates where an event was recorded.
.dromas_load_event_matrix <- function(con, table, features, samples) {
  key <- .dromas_matrix_cache_key(con, table, features, "events", samples)
  if (.dromas_matrix_cache_enabled()) {
    hit <- .dromas_matrix_cache_get(key, samples)
    if (!is.null(hit)) return(hit)
  }
  col <- DBI::dbQuoteIdentifier(con, .dromas_event_column(con, table))
  source <- DBI::dbQuoteIdentifier(con, table)
  quote_values <- function(values) paste(DBI::dbQuoteString(con, values), collapse = ", ")
  where <- if (is.null(features)) {
    paste0("samples IN (", quote_values(samples), ")")
  } else {
    # An explicit feature can be absent from the projected samples. Keep its
    # id so Cross can distinguish a zero count from an unknown feature.
    paste0(col, " COLLATE NOCASE IN (", quote_values(features), ")")
  }
  rows <- DBI::dbGetQuery(con, paste0(
    "SELECT ", col, " AS feature_id, samples FROM ", source, " WHERE ", where
  ))
  feature_ids <- unique(rows$feature_id)
  feature_ids <- feature_ids[!is.na(feature_ids) & nzchar(feature_ids)]
  if (!is.null(features) && length(features)) {
    feature_ids <- .dromas_match_ids(feature_ids, features)$matched
    if (!length(feature_ids)) stop("Feature not found in ", table, ": ",
                                   paste(utils::head(features, 5L), collapse = ", "), call. = FALSE)
  }
  # One row per identifier: the library stores a gene under more than one
  # spelling (C1ORF220 and C1orf220), and two rows for one feature would be
  # pooled as two independent studies of the same samples. Duplicate
  # coordinates collapse to a recorded event, never to a count of two.
  feature_ids <- feature_ids[!duplicated(tolower(feature_ids))]
  i <- match(tolower(rows$feature_id), tolower(feature_ids))
  j <- match(rows$samples, samples)
  keep <- !is.na(i) & !is.na(j)
  out <- Matrix::sparseMatrix(i = i[keep], j = j[keep],
                              dims = c(length(feature_ids), length(samples)),
                              dimnames = list(feature_ids, samples),
                              use.last.ij = TRUE)
  if (.dromas_matrix_cache_enabled()) .dromas_matrix_cache_put(key, out)
  out
}

#' Resolve the event table of a project and feature type
#'
#' Tries `<project>_<feature_type>` first, then falls back to the event table
#' with the largest harmonized sample overlap across projects (GDSC1/GDSC2
#' share the `GDSC` event tables).
#'
#' @param con A read-only DROMAS connection.
#' @param project Project name.
#' @param feature_type One of `"mutation_gene"`, `"mutation_site"`,
#'   `"fusion"`.
#' @param samples Optional drug-side sample names; the fallback picks the
#'   table overlapping them best.
#' @return The table name; errors for wide or missing types.
#' @export
dromas_event_table <- function(con, project, feature_type, samples = NULL) {
  project <- .dromas_project_id(project)
  types <- .dromas_event_types
  if (!feature_type %in% types) {
    stop("dromas_event_table() handles event types (",
         paste(types, collapse = ", "), "), not '", feature_type, "'",
         call. = FALSE)
  }
  direct <- paste0(project, "_", feature_type)
  if (.dromas_table_exists(con, direct) &&
      identical(.dromas_table_layout(con, direct), "sparse")) {
    return(direct)
  }

  # Fall back across projects. Event tables carry their samples as row values
  # in the project family's own naming (GDSC_* tables use GDSC names), so the
  # fallback must score direct name overlap first; harmonized-alias overlap
  # can prefer a bigger foreign table (CCLE) whose names do not line up.
  tables <- .dromas_table_names(con)
  candidates <- tables[grepl(paste0("_", feature_type, "$"), tables)]
  candidates <- candidates[vapply(candidates, function(tbl) {
    identical(.dromas_table_layout(con, tbl), "sparse")
  }, logical(1))]
  if (length(candidates)) {
    # prefer the drug project's own family (GDSC2 -> GDSC_*): those tables
    # name samples exactly like the drug table. A bigger foreign table (CCLE)
    # can win on raw name overlap, but its names diverge for ~60 lines.
    stem <- function(p) sub("[0-9]+$", "", p)
    family <- candidates[vapply(candidates, function(tbl) {
      identical(stem(dromas_table_project(con, tbl)), stem(project))
    }, logical(1))]
    pool <- if (length(family)) family else candidates
    if (is.null(samples) || !length(samples)) {
      sizes <- vapply(pool, function(tbl) {
        length(dromas_event_samples(con, tbl))
      }, integer(1))
      best <- max(sizes)
      if (length(family)) {
        return(sort(pool[sizes == best])[[1]])
      }
    } else {
      overlaps <- vapply(pool, function(tbl) {
        length(intersect(samples, dromas_event_samples(con, tbl)))
      }, integer(1))
      best <- max(overlaps)
      # a foreign family must cover at least half the drug samples, otherwise
      # the comparison would silently profile only a small subset
      share <- best / length(samples)
      if (best >= 3L && (length(family) || share >= 0.5)) {
        return(sort(pool[overlaps == best])[[1]])
      }
    }
  }

  long <- .dromas_long_table_feature_types(con, project)
  stop("No event table ", direct, " for project ", project,
       "; event feature types: ",
       if (!length(long)) "(none)" else paste(long, collapse = ", "),
       call. = FALSE)
}

#' Two-group drug response comparison for one event feature
#'
#' Splits samples with a drug response value into event / no-record groups
#' (see above) and tests the groups with Wilcoxon rank sum; the effect size is
#' Cliff's delta (positive = event group has higher response values).
#'
#' @param con A read-only DROMAS connection.
#' @param project Drug response project name.
#' @param drug,feature Drug name and event feature id.
#' @param feature_type Event feature type.
#' @param metric `"auc"` or `"log10_ic50"`.
#' @param min_samples Minimum samples in each group.
#' @param censor_filter `"all"` or `"measured"` (IC50 only).
#' @param tumor_type `"all"` or tumor type values, matched through
#'   `sample_anno` of `project`.
#' @param event_project Optional project providing the event table; samples are
#'   matched through harmonized identifiers.
#' @return A list with `feature`, `drug`, `feature_type`, `metric`,
#'   `metric_info`, `data` (one row per project), `pairs` (per-project groups
#'   and test), `meta` (pooled Cliff's delta) and `plots` (NULL here; the
#'   plotting layer fills them). The `data` rows include Cliff's delta 95%
#'   intervals and group medians and quartiles; each `pairs` element includes
#'   the tested `sample_data` and the number not profiled.
#' @export
analyzeDrugEventPair <- function(con, project, feature, drug,
                                 feature_type = "mutation_gene",
                                 metric = "auc", min_samples = 3L,
                                 censor_filter = c("all", "measured"),
                                 tumor_type = "all",
                                 event_project = NULL) {
  censor_filter <- match.arg(censor_filter)
  info <- dromas_metric_info(metric)
  if (length(drug) != 1L || length(feature) != 1L) {
    stop("analyzeDrugEventPair() analyses one drug and one event at a time",
         call. = FALSE)
  }
  if (!is.null(event_project) && length(event_project) != 1L) {
    stop("'event_project' must be a single project name", call. = FALSE)
  }

  results <- lapply(project, function(p) {
    .dromas_event_one(con, p, feature, drug, feature_type, metric,
                      min_samples, censor_filter, tumor_type, event_project)
  })
  names(results) <- project

  stats <- do.call(rbind, lapply(results, function(r) {
    data.frame(
      study = r$project,
      event_project = r$event_project,
      dataset_type = r$dataset_type,
      effect = r$effect,
      ci_lower = r$ci_lower,
      ci_upper = r$ci_upper,
      p = r$p_value,
      n1 = r$n_event,
      n2 = r$n_no_event,
      n = r$n_event + r$n_no_event,
      n_event = r$n_event,
      n_no_event = r$n_no_event,
      n_excluded = r$n_excluded,
      median_event = stats::median(r$event_values),
      q1_event = unname(stats::quantile(r$event_values, 0.25)),
      q3_event = unname(stats::quantile(r$event_values, 0.75)),
      median_no_event = stats::median(r$no_values),
      q1_no_event = unname(stats::quantile(r$no_values, 0.25)),
      q3_no_event = unname(stats::quantile(r$no_values, 0.75)),
      ties = r$ties,
      stringsAsFactors = FALSE
    )
  }))

  list(
    feature = feature,
    drug = drug,
    feature_type = feature_type,
    metric = metric,
    metric_info = info,
    data = stats,
    pairs = results,
    merged = NULL,
    meta = dromas_meta_condis(stats),
    plots = NULL
  )
}

#' Per-project event comparison
#' @noRd
.dromas_event_one <- function(con, project, feature, drug, feature_type,
                              metric, min_samples, censor_filter,
                              tumor_type, event_project) {
  drug_all <- dromas_load_drug(con, project, drug, metric = metric,
                               censor_filter = censor_filter)
  drug_samples <- names(drug_all)[is.finite(drug_all)]

  # event side: sample-level membership. Event tables name samples exactly as
  # the sibling drug table of the project family, so plain name membership
  # reproduces the reference grouping. When the caller picked an explicit
  # event project, honour it; otherwise resolve on direct-name overlap.
  event_table <- if (!is.null(event_project)) {
    dromas_event_table(con, event_project, feature_type)
  } else {
    dromas_event_table(con, project, feature_type, samples = drug_samples)
  }
  event_samples <- dromas_event_samples(con, event_table)
  present <- dromas_event_feature_samples(con, event_table, feature)

  values <- drug_all[drug_samples]
  names(values) <- drug_samples
  event_values <- values[drug_samples %in% present]
  no_values <- values[drug_samples %in% event_samples &
                        !drug_samples %in% present]
  excluded <- length(drug_samples) - length(event_values) - length(no_values)

  # tumor filter applies to the drug table's own sample names
  if (!is.null(tumor_type) && length(tumor_type) > 0L &&
      !identical(tumor_type, "all")) {
    keep <- .dromas_filter_tumor_type(con, project, drug_samples, tumor_type)
    event_values <- event_values[names(event_values) %in% keep]
    no_values <- no_values[names(no_values) %in% keep]
    drug_samples <- drug_samples[drug_samples %in% keep]
    excluded <- length(drug_samples) - length(event_values) - length(no_values)
  }

  if (length(event_values) < min_samples || length(no_values) < min_samples) {
    stop("Only ", length(event_values), " event and ", length(no_values),
         " no-record samples for ", project, " / ", feature_type, " / ",
         feature, " / ", drug, " (min_samples = ", min_samples, ")",
         call. = FALSE)
  }

  test <- suppressWarnings(stats::wilcox.test(event_values, no_values))
  delta <- suppressWarnings(effsize::cliff.delta(event_values, no_values))
  counts <- table(c(event_values, no_values))
  samples <- c(names(event_values), names(no_values))
  censor <- attr(drug_all, "censor")
  sample_data <- data.frame(
    sample = samples,
    tumor_type = .dromas_sample_tumors(con, project, samples),
    event_status = c(rep("Recorded", length(event_values)),
                     rep("Not recorded", length(no_values))),
    drug = unname(c(event_values, no_values)),
    censor = if (is.null(censor)) rep(NA_character_, length(samples)) else
      unname(censor[samples]), stringsAsFactors = FALSE
  )

  project_info <- dromas_project_info(con, project)
  list(
    project = project,
    event_project = if (is.null(event_project)) project else event_project,
    dataset_type = project_info$dataset_type[[1]],
    table = event_table,
    feature_type = feature_type,
    effect = unname(delta$estimate),
    ci_lower = unname(delta$conf.int[[1]]),
    ci_upper = unname(delta$conf.int[[2]]),
    p_value = test$p.value,
    n_event = length(event_values),
    n_no_event = length(no_values),
    n_excluded = excluded,
    ties = sum(counts^3 - counts),
    event_values = unname(event_values),
    no_values = unname(no_values),
    sample_data = sample_data,
    drug = drug, feature = feature, metric = metric,
    censor = attr(drug_all, "censor")
  )
}

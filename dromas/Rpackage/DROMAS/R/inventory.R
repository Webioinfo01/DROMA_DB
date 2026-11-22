# R/inventory.R — whole-library shape figures for the Browse Data views
#
# These functions answer "what does the library look like" from the same
# loaders the analysis layer uses, so a filled square in the coverage matrix
# is a feature type the batch screen can actually screen. Every function
# returns a ggplot object; the API layer converts to base64 PNG.

#' Project x feature-type coverage matrix
#'
#' One row per project (grouped by dataset type), one column per feature
#' type, three states: screenable matrix, sparse event table, not collected.
#' Sparse tables are counted as present because the event analysis can use
#' them; only the screen API cannot.
#'
#' @param con A read-only connection created by [dromas_connect()].
#' @return A ggplot object.
#' @export
plotInventoryMatrix <- function(con) {
  projects <- dromas_project_info(con)
  if (nrow(projects) == 0L) {
    stop("No projects found", call. = FALSE)
  }

  screenable <- lapply(projects$project_name, function(p) {
    tryCatch(.dromas_screenable_feature_types(con, p),
             error = function(e) character(0))
  })
  sparse <- lapply(projects$project_name, function(p) {
    tryCatch(.dromas_long_table_feature_types(con, p),
             error = function(e) character(0))
  })

  types <- unique(unlist(c(screenable, sparse), use.names = FALSE))
  types <- sort(types[types != "drug"])
  if (!length(types)) {
    stop("No feature types found", call. = FALSE)
  }

  cells <- do.call(rbind, lapply(seq_len(nrow(projects)), function(i) {
    data.frame(
      project = projects$project_name[[i]],
      dataset_type = projects$dataset_type[[i]],
      feature_type = types,
      state = vapply(types, function(t) {
        if (t %in% screenable[[i]]) "screenable"
        else if (t %in% sparse[[i]]) "sparse"
        else "none"
      }, character(1)),
      stringsAsFactors = FALSE
    )
  }))

  # Rows: dataset-type groups ordered by the library's hierarchy, then project
  # alphabetical inside a group. Columns: feature types ordered by how many
  # projects carry them, most common first.
  type_order <- names(sort(table(cells$feature_type[cells$state != "none"]),
                           decreasing = TRUE))
  type_order <- union(type_order, types)
  group_order <- intersect(c("CellLine", "PDC", "PDO", "PDX", "Clinical"),
                           unique(cells$dataset_type))
  group_order <- union(group_order, sort(unique(cells$dataset_type)))
  cells$dataset_type <- factor(cells$dataset_type, levels = group_order)
  cells <- cells[order(cells$dataset_type, cells$project), , drop = FALSE]
  cells$project <- factor(cells$project, levels = rev(unique(cells$project)))
  cells$feature_type <- factor(cells$feature_type, levels = type_order)

  palette <- c(screenable = "#235e4b", sparse = "#a9c7ae", none = "#f0f4f1")
  labels <- c(screenable = "Screenable matrix", sparse = "Sparse events",
              none = "Not collected")

  ggplot2::ggplot(cells,
                  ggplot2::aes(.data$feature_type, .data$project,
                               fill = .data$state)) +
    ggplot2::geom_tile(colour = "#ffffff", linewidth = 0.6) +
    ggplot2::scale_fill_manual(values = palette, labels = labels,
                               name = NULL, drop = FALSE) +
    ggplot2::scale_x_discrete(expand = ggplot2::expansion(mult = 0.02),
                              position = "top") +
    ggplot2::labs(x = NULL, y = NULL) +
    .dromas_theme() +
    ggplot2::theme(
      axis.text.x = ggplot2::element_text(angle = 45, hjust = 0,
                                          vjust = 1, size = 9),
      panel.grid.major = ggplot2::element_blank(),
      panel.border = ggplot2::element_blank(),
      legend.position = "top",
      legend.key.size = ggplot2::unit(0.9, "cm") * 0.22
    )
}

#' Per-dataset model and drug counts, log axis
#'
#' A grouped horizontal bar chart on a log x-axis. NCI60 holds 54,773
#' compound names against CCLE's 24 drugs; a linear axis (or the reference
#' app's broken-axis trick) would hide every other bar, so the axis is
#' logarithmic and the NCI60 caveat travels with the figure as a subtitle.
#'
#' @param con A read-only connection created by [dromas_connect()].
#' @return A ggplot object.
#' @export
plotInventoryCounts <- function(con) {
  projects <- dromas_project_info(con)
  if (nrow(projects) == 0L) {
    stop("No projects found", call. = FALSE)
  }
  nci <- sum(projects$drug_count[projects$project_name == "NCI60"],
             na.rm = TRUE)
  subtitle <- paste0(
    "Counts are per dataset (models and drug names held by that dataset); ",
    "NCI60 lists ", format(nci, big.mark = ","), " compound names, not a ",
    "curated panel."
  )

  df <- data.frame(
    project = rep(projects$project_name, 2),
    dataset_type = rep(projects$dataset_type, 2),
    count = c(projects$sample_count, projects$drug_count),
    what = rep(c("Models", "Drug names"), each = nrow(projects)),
    stringsAsFactors = FALSE
  )
  df <- df[is.finite(df$count) & df$count > 0, , drop = FALSE]
  if (nrow(df) == 0L) {
    stop("No positive counts to plot", call. = FALSE)
  }

  # order rows by total models + drugs so adjacent bars share a visual scale
  totals <- tapply(df$count, df$project, sum)
  df$project <- factor(df$project,
                       levels = names(sort(totals, decreasing = TRUE)))

  ggplot2::ggplot(df, ggplot2::aes(.data$count, .data$project,
                                   fill = .data$what)) +
    ggplot2::geom_col(position = ggplot2::position_dodge2(reverse = TRUE),
                      width = 0.72, colour = "white", linewidth = 0.3) +
    ggplot2::scale_x_continuous(trans = "log10",
                                labels = function(x) format(x, big.mark = ",",
                                                            trim = TRUE)) +
    ggplot2::scale_fill_manual(values = c("Models" = "#235e4b",
                                          "Drug names" = "#c78266"),
                               name = NULL) +
    ggplot2::labs(x = "Count (log scale)", y = NULL,
                  title = "Models and drug names per dataset",
                  subtitle = subtitle) +
    .dromas_theme() +
    ggplot2::theme(legend.position = "top",
                   panel.grid.major.y = ggplot2::element_blank())
}

#' Sample overlap between datasets (self-drawn UpSet)
#'
#' Identity is the Cellosaurus ID (`sample_anno.HarmonizedIdentifier`),
#' falling back to `SampleID`, matching [dromas_api_coverage()]. Only the
#' `top` largest intersections are drawn; with 20+ datasets the full UpSet
#' is unreadable and the long tail is singletons.
#'
#' @param con A read-only connection created by [dromas_connect()].
#' @param top Number of intersections to show.
#' @return A ggplot object.
#' @export
plotSampleOverlap <- function(con, top = 15L) {
  membership <- .dromas_sample_membership(con)
  .dromas_upset(membership, top = top,
                title = "Sample overlap across datasets",
                unit = "samples",
                identity = "Sample identity is the Cellosaurus ID, falling back to the sample ID.")
}

#' Drug overlap between datasets (self-drawn UpSet)
#'
#' Counts distinct drug names per dataset from the response tables. By
#' default only drugs measured by at least `min_projects` datasets enter:
#' 95.9% of the 56,489 names exist in NCI60 only, and plotting them would
#' collapse the panel into one unreadable bar.
#'
#' @param con A read-only connection created by [dromas_connect()].
#' @param top Number of intersections to show.
#' @param min_projects Only drugs measured by at least this many datasets
#'   are counted.
#' @return A ggplot object.
#' @export
plotDrugOverlap <- function(con, top = 15L, min_projects = 2L) {
  stats <- .dromas_drug_overlap_stats(con, min_projects = min_projects)
  plot <- .dromas_upset(stats$membership, top = top,
                        title = "Drug overlap across datasets",
                        unit = "drugs",
                        identity = "Drug identity is the harmonized drug name.")
  plot + ggplot2::labs(subtitle = stats$subtitle)
}

#' Mechanism-of-action coverage bar chart
#'
#' Top-N MOA categories by drug count. The reference app plots this without
#' disclosure; here the coverage (annotated rows over all drug annotation
#' rows) is part of the subtitle because only 3.4% of rows carry an MOA.
#'
#' @param con A read-only connection created by [dromas_connect()].
#' @param top Number of categories to show.
#' @return A ggplot object.
#' @export
plotDrugMoa <- function(con, top = 15L) {
  anno <- DBI::dbGetQuery(con, "SELECT DrugName, MOA FROM drug_anno")
  # drug_anno is row-level (one row per drug x project). Collapse to one row
  # per distinct drug name; a name counts as annotated when any project row
  # carries an MOA (the same drug can be annotated in one source, not another)
  has_moa <- !is.na(anno$MOA) & nzchar(trimws(anno$MOA)) &
    trimws(anno$MOA) != "0"
  annotated <- anno[has_moa, , drop = FALSE]
  annotated <- annotated[!duplicated(annotated$DrugName), , drop = FALSE]
  total <- length(unique(anno$DrugName))
  anno <- annotated

  # composite entries such as "EGFR inhibitor|PI3K inhibitor" are split so a
  # drug can count towards each of its mechanisms (reference: DROMA_R
  # generateDrugMOAPlot)
  parts <- strsplit(anno$MOA, "[;,|]")
  entries <- data.frame(
    drug = rep(anno$DrugName, vapply(parts, length, integer(1))),
    moa = trimws(unlist(parts, use.names = FALSE)),
    stringsAsFactors = FALSE
  )
  entries <- entries[nzchar(entries$moa) & entries$moa != "0", , drop = FALSE]
  counts <- aggregate(drug ~ moa, entries,
                      FUN = function(x) length(unique(x)))
  counts <- counts[order(-counts$drug), , drop = FALSE]
  counts <- utils::head(counts, max(1L, as.integer(top)))

  coverage <- if (total > 0L) {
    paste0(format(nrow(anno), big.mark = ","), " of ",
           format(total, big.mark = ","), " drug names (",
           round(100 * nrow(anno) / total, 1), "%)")
  } else {
    "no annotations"
  }

  counts$moa <- factor(counts$moa, levels = rev(counts$moa))
  ggplot2::ggplot(counts, ggplot2::aes(.data$drug, .data$moa)) +
    ggplot2::geom_col(fill = "#235e4b", width = 0.68) +
    ggplot2::geom_text(ggplot2::aes(label = .data$drug),
                       hjust = -0.25, size = 3.2, colour = "grey25") +
    ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = c(0, 0.14))) +
    ggplot2::labs(x = "Drugs", y = NULL,
                  title = "Mechanism of action",
                  subtitle = paste0("MOA available for ", coverage,
                                   "; panel covers annotated drugs only")) +
    .dromas_theme() +
    ggplot2::theme(panel.grid.major.y = ggplot2::element_blank())
}

# ---- shared internals ------------------------------------------------------

#' Project membership per identity, for overlap plots
#' @noRd
.dromas_sample_membership <- function(con) {
  anno <- DBI::dbGetQuery(
    con,
    "SELECT SampleID, ProjectID, HarmonizedIdentifier FROM sample_anno"
  )
  identity <- trimws(anno$HarmonizedIdentifier)
  empty <- is.na(identity) | !nzchar(identity)
  identity[empty] <- anno$SampleID[empty]

  membership <- split(anno$ProjectID, identity)
  lapply(membership, function(p) sort(unique(p)))
}

#' Distinct-drug-name membership per project plus the disclosure subtitle
#' @noRd
.dromas_drug_overlap_stats <- function(con, min_projects = 2L) {
  tables <- grep("_(drug_auc|drug_ic50_log10)$", .dromas_table_names(con),
                 value = TRUE)
  if (!length(tables)) {
    stop("No drug response tables found", call. = FALSE)
  }
  # long form (drug, project) first, then invert to drug -> projects so the
  # UpSet helper sees the same identity -> set-membership shape as samples.
  # Deduplicate to distinct (drug, project): a project with both AUC and
  # IC50 tables lists its drugs twice, and counting those occurrences would
  # let single-dataset drugs pass the min_projects filter.
  pairs <- do.call(rbind, lapply(tables, function(table) {
    project <- sub("_(drug_auc|drug_ic50_log10)$", "", table)
    ids <- DBI::dbGetQuery(
      con,
      sprintf("SELECT DISTINCT feature_id FROM %s",
              as.character(DBI::dbQuoteIdentifier(con, table)))
    )$feature_id
    data.frame(drug = ids, project = project,
               stringsAsFactors = FALSE)
  }))
  pairs <- unique(pairs[nzchar(pairs$drug), , drop = FALSE])
  n_total <- length(unique(pairs$drug))

  kept <- pairs
  if (min_projects > 1L) {
    freq <- table(pairs$drug)
    shared <- names(freq)[freq >= min_projects]
    kept <- pairs[pairs$drug %in% shared, , drop = FALSE]
  }
  membership <- lapply(split(kept$project, kept$drug),
                       function(p) sort(unique(p)))
  membership <- membership[vapply(membership, length, integer(1)) > 0L]
  n_kept <- length(membership)
  subtitle <- paste0(
    format(n_kept, big.mark = ","), " of ", format(n_total, big.mark = ","),
    " drug names are measured by at least ", min_projects, " datasets; ",
    "single-dataset names are excluded (most are NCI60 compounds)"
  )
  list(membership = membership, subtitle = subtitle, n_total = n_total,
       n_kept = n_kept)
}

#' Self-drawn UpSet: intersection bars + set-membership dots
#'
#' Avoids the UpSetR dependency and keeps the house theme. Only the `top`
#' largest intersections are laid out; the set axis is trimmed to the sets
#' that actually appear in those intersections. Intersections of a single
#' set (ordinary per-dataset counts, not overlaps) are dropped.
#' @param unit Label for the counted items ("samples" or "drugs").
#' @param identity Note describing how items are identified across datasets.
#' @noRd
.dromas_upset <- function(membership, top = 15L, title = NULL, unit = "items",
                          identity = NULL) {
  if (length(membership) < 2L) {
    stop("Need at least two identities to plot overlap", call. = FALSE)
  }
  combos <- table(vapply(membership, function(x) paste(x, collapse = ";"),
                         character(1)))
  # singleton rows (one dataset, nothing to overlap) are not intersections;
  # a plain logical mask avoids the named-which() pitfall
  n_sets <- vapply(strsplit(names(combos), ";", fixed = TRUE),
                   length, integer(1))
  combos <- combos[n_sets > 1L]
  if (!length(combos)) {
    stop("No identity appears in more than one dataset", call. = FALSE)
  }
  combos <- sort(combos, decreasing = TRUE)
  combos <- utils::head(combos, max(1L, as.integer(top)))

  sets <- unique(unlist(strsplit(names(combos), ";"), use.names = FALSE))
  set_order <- sets[order(-vapply(sets, function(s) {
    sum(grepl(paste0("(^|;)", s, "(;|$)"), names(combos)))
  }, integer(1)))]

  bars <- data.frame(
    combo = factor(rep(seq_along(combos), 1L), levels = seq_along(combos)),
    count = as.integer(combos),
    label = names(combos),
    stringsAsFactors = FALSE
  )
  dots <- do.call(rbind, lapply(seq_along(combos), function(i) {
    members <- strsplit(names(combos)[[i]], ";")[[1]]
    data.frame(combo = i, set = set_order,
               present = set_order %in% members,
               stringsAsFactors = FALSE)
  }))
  dots$set <- factor(dots$set, levels = rev(set_order))
  dots$combo <- factor(dots$combo, levels = seq_along(combos))

  n_shared <- length(membership)
  upper <- ggplot2::ggplot(bars, ggplot2::aes(.data$combo, .data$count)) +
    ggplot2::geom_col(fill = "#235e4b", width = 0.62) +
    ggplot2::geom_text(ggplot2::aes(label = .data$count),
                       vjust = -0.35, size = 3.1, colour = "grey25") +
    ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0, 0.16))) +
    ggplot2::labs(title = title, x = NULL, y = NULL) +
    .dromas_theme(compact = TRUE) +
    ggplot2::theme(axis.text.x = ggplot2::element_blank(),
                   axis.ticks.x = ggplot2::element_blank(),
                   panel.grid.major.x = ggplot2::element_blank())
  lower <- ggplot2::ggplot(dots, ggplot2::aes(.data$combo, .data$set)) +
    ggplot2::geom_point(data = dots[dots$present, , drop = FALSE],
                        size = 2.6, colour = "#235e4b") +
    ggplot2::geom_line(data = dots[dots$present, , drop = FALSE],
                       ggplot2::aes(group = .data$combo),
                       colour = "#235e4b", linewidth = 0.8) +
    ggplot2::geom_point(data = dots[!dots$present, , drop = FALSE],
                        size = 2.2, colour = "#c9d8ce") +
    ggplot2::labs(x = NULL, y = NULL) +
    .dromas_theme(compact = TRUE) +
    ggplot2::theme(axis.text.x = ggplot2::element_blank(),
                   axis.ticks = ggplot2::element_blank(),
                   panel.grid = ggplot2::element_blank(),
                   panel.border = ggplot2::element_blank())
  patchwork::wrap_plots(list(upper, lower), ncol = 1, heights = c(1.5, 1)) +
    patchwork::plot_annotation(caption = paste0(
      "Top ", length(combos), " intersections of ", unit, ". ", identity
    ))
}

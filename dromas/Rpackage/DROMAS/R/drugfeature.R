# R/drugfeature.R — response distribution figures for the Drug Feature page
#
# One figure per query, four views: across datasets, or grouped by an
# annotation variable inside one dataset. Values keep their stored scale —
# no cross-dataset z-scoring, so a cross-dataset panel compares shapes and
# the footnote says so.

# Detection-limit flags: a value pinned to a boundary is not a measurement.
# `conflict` is a per-pair aggregate with no measurable curve on either side.
.dromas_bound_flags <- c("left", "right", "conflict")

#' Response distribution of one drug across datasets
#'
#' One box per dataset that measures the drug, points for the underlying
#' samples, measured sample count on the dataset label. Boxes are coloured by
#' dataset type so a reader can see panel composition without a legend lookup.
#'
#' @param feature A result of [dromas_api_drug_feature()] with one metric.
#' @return A ggplot object.
#' @export
plotDrugFeatureDatasets <- function(feature) {
  df <- .dromas_feature_values(feature)
  info <- feature$datasets[[1]]$metric_info
  direction_note <- if (identical(info$direction, "lower_is_more_sensitive")) {
    "lower = more sensitive"
  } else {
    "higher = more sensitive"
  }

  n <- aggregate(value ~ project, df,
                 FUN = function(x) sum(is.finite(x)))
  counts <- stats::setNames(n$value, n$project)

  order <- names(sort(counts, decreasing = TRUE))
  df$project <- factor(df$project, levels = rev(order))
  # The sample count belongs on the dataset label, not inside the panel at
  # y = 0: log10 IC50 runs negative, so 0 is an arbitrary line there, and a
  # label drawn at it collides with the boxes.
  axis_labels <- stats::setNames(
    paste0(order, " (n = ", format(counts[order], big.mark = ","), ")"),
    order
  )

  bound <- df$censor %in% .dromas_bound_flags
  subtitle <- paste0("Stored ", info$name, " (", info$unit, "), ",
                     direction_note)
  if (any(bound)) {
    subtitle <- paste0(
      subtitle, "; ",
      format(sum(bound), big.mark = ","), " of ",
      format(sum(is.finite(df$value)), big.mark = ","),
      " values are detection-limit bounds (triangles)"
    )
  }

  plot <- ggplot2::ggplot(df, ggplot2::aes(.data$project, .data$value,
                                           fill = .data$dataset_type)) +
    ggplot2::geom_boxplot(outlier.shape = NA, alpha = 0.55, width = 0.6,
                          colour = "grey30", linewidth = 0.35) +
    # Jitter moves points along the dataset axis only. Leaving the default
    # height in place also jitters the value axis, which shifts a measured
    # AUC away from the value the table reports.
    .dromas_feature_points(df, bound) +
    ggplot2::scale_x_discrete(labels = axis_labels) +
    ggplot2::coord_flip() +
    ggplot2::scale_fill_manual(
      # One palette for every figure that colours by dataset type; the old
      # four-green ramp made PDC/PDO/PDX indistinguishable and disagreed
      # with the coverage matrix.
      values = .dromas_dataset_type_colors(),
      name = NULL, drop = FALSE
    ) +
    ggplot2::labs(
      x = NULL, y = info$name,
      title = paste0(feature$drug, " response by dataset"),
      subtitle = subtitle
    ) +
    .dromas_theme() +
    ggplot2::theme(legend.position = "top",
                   panel.grid.major.y = ggplot2::element_blank())
  plot
}

#' Grouped response comparison inside one dataset
#'
#' Box + jitter by a categorical annotation (tumor type, gender) or by
#' quantile bins of a continuous one (age), with the Kruskal-Wallis p-value
#' in the subtitle. Groups with fewer than `min_group` values collapse out;
#' more than eight groups flip the axes so the labels stay readable.
#'
#' @param feature A result of [dromas_api_drug_feature()] with one metric.
#' @param project One project name from the feature result.
#' @param group_by One of `tumor_type`, `subtype`, `gender`, `age`.
#' @param bins Quantile bins for `group_by = "age"`.
#' @param min_group Minimum measured values for a group to be plotted.
#' @return A ggplot object.
#' @export
plotDrugFeatureGroups <- function(feature, project, group_by,
                                  bins = 4L, min_group = 5L) {
  df <- .dromas_feature_values(feature)
  df <- df[df$project == project & is.finite(df$value), , drop = FALSE]
  if (nrow(df) == 0L) {
    stop("No measured values for ", feature$drug, " in ", project,
         call. = FALSE)
  }
  group_by <- match.arg(group_by,
                        c("tumor_type", "subtype", "gender", "age"))
  info <- feature$datasets[[1]]$metric_info

  if (identical(group_by, "age")) {
    age <- df$age
    if (sum(is.finite(age)) < min_group * bins) {
      stop("Too few annotated ages to bin (", sum(is.finite(age)),
           " values)", call. = FALSE)
    }
    breaks <- unique(stats::quantile(age, probs = seq(0, 1, length.out = bins + 1),
                                     na.rm = TRUE))
    df$group <- cut(age, breaks = breaks, include.lowest = TRUE,
                    dig.lab = 3)
    x_label <- "Age (quantile bins)"
  } else {
    df$group <- df[[group_by]]
    df <- df[nzchar(df$group), , drop = FALSE]
    x_label <- switch(group_by, tumor_type = "Tumor type", subtype = "Subtype",
                      gender = "Gender")
  }
  if (nrow(df) == 0L) {
    stop("No annotated values for grouping by ", group_by, call. = FALSE)
  }

  sizes <- table(df$group)
  keep <- names(sizes)[sizes >= min_group]
  dropped <- setdiff(names(sizes), keep)
  df <- df[df$group %in% keep, , drop = FALSE]
  if (nrow(df) < min_group) {
    stop("Every group has fewer than ", min_group, " values", call. = FALSE)
  }
  df$group <- factor(df$group, levels = keep)

  bound <- df$censor %in% .dromas_bound_flags
  p_value <- tryCatch(
    stats::kruskal.test(value ~ group, data = df)$p.value,
    error = function(e) NA_real_
  )
  subtitle <- paste0("Kruskal-Wallis p = ",
                     if (is.finite(p_value)) format.pval(p_value, digits = 3)
                     else "n/a",
                     if (length(dropped)) paste0("; ", length(dropped),
                                                 " small group(s) hidden (n < ",
                                                 min_group, ")")
                     else "")
  if (any(bound)) {
    subtitle <- paste0(subtitle, "; ",
                       format(sum(bound), big.mark = ","),
                       " detection-limit bound(s) shown as triangles")
  }
  n_note <- paste0("n = ", format(nrow(df), big.mark = ","))

  plot <- ggplot2::ggplot(df, ggplot2::aes(.data$group, .data$value)) +
    ggplot2::geom_boxplot(outlier.shape = NA, alpha = 0.55, width = 0.5,
                          fill = "#235e4b", colour = "grey30",
                          linewidth = 0.35) +
    .dromas_feature_points(df, bound) +
    ggplot2::labs(x = x_label, y = info$name,
                  title = paste0(feature$drug, " in ", project,
                                 " by ", tolower(x_label)),
                  # Plain ASCII separator: a UTF-8 middle dot is escaped to
                  # "<U+00B7>" by the PNG device under a C locale.
                  subtitle = paste(n_note, subtitle, sep = " | ")) +
    .dromas_theme()

  if (nlevels(df$group) > 8L) {
    # Sixteen tumour types on a vertical axis cannot be read in a 356 px
    # column; flipping gives each label a full row.
    plot <- plot + ggplot2::coord_flip()
  } else {
    plot <- plot + ggplot2::theme(
      axis.text.x = ggplot2::element_text(angle = 30, hjust = 1,
                                          vjust = 1, size = 9))
  }
  plot
}

#' Sample points for a drug feature panel
#'
#' Measured values stay circles; detection-limit bounds are triangles, so a
#' box drawn from pinned values never passes for a measured distribution.
#' Jitter applies to the categorical axis only.
#' @noRd
.dromas_feature_points <- function(df, bound) {
  jitter <- ggplot2::position_jitter(width = 0.12, height = 0)
  if (!any(bound)) {
    return(ggplot2::geom_point(size = 0.9, alpha = 0.35, colour = "grey25",
                               position = jitter))
  }
  list(
    ggplot2::geom_point(
      data = df[!bound, , drop = FALSE], size = 0.9, alpha = 0.35,
      colour = "grey25", position = jitter
    ),
    ggplot2::geom_point(
      data = df[bound, , drop = FALSE], shape = 17, size = 1.1, alpha = 0.6,
      colour = "grey15", position = jitter
    )
  )
}

#' Long-form measured values from a drug feature result
#' @noRd
.dromas_feature_values <- function(feature) {
  if (is.null(feature$datasets) || !length(feature$datasets)) {
    stop("Drug feature result has no datasets", call. = FALSE)
  }
  do.call(rbind, lapply(feature$datasets, function(d) {
    values <- d$values
    data.frame(
      project = d$project,
      dataset_type = d$dataset_type,
      value = as.numeric(vapply(values, function(row) row$value,
                                numeric(1))),
      tumor_type = vapply(values, function(row) row$tumor_type %||% "",
                          character(1)),
      subtype = vapply(values, function(row) row$subtype %||% "",
                       character(1)),
      gender = vapply(values, function(row) row$gender %||% "",
                      character(1)),
      age = as.numeric(vapply(values, function(row) row$age %||% NA,
                              numeric(1))),
      censor = vapply(values, function(row) row$censor %||% "",
                      character(1)),
      stringsAsFactors = FALSE
    )
  }))
}

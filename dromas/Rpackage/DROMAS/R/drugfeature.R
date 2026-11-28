# R/drugfeature.R — response distribution figures for the Drug Feature page
#
# One figure per query, four views: across datasets, or grouped by an
# annotation variable inside one dataset. Values keep their stored scale —
# no cross-dataset z-scoring, so a cross-dataset panel compares shapes and
# the footnote says so.
#
# The four views follow the manuscript's Supplementary Figure 1 a-d
# (article/scripts/sp1_drugfeature_agy.R): boxes on the stored scale, the
# warm paper theme, and a tumour type the reader highlights in the
# by-tumour-type and by-age views.

# Detection-limit flags: a value pinned to a boundary is not a measurement.
# `conflict` is a per-pair aggregate with no measurable curve on either side.
.dromas_bound_flags <- c("left", "right", "conflict")

#' Text drawn inside a figure
#'
#' The annotation a panel carries (a correlation, a test and an effect
#' size) lives in the layer that draws it. Reading it back keeps the
#' numbers a reader sees and the numbers a test checks the same.
#'
#' @param plot A ggplot object.
#' @return A character vector of the labels drawn in the figure.
#' @noRd
.dromas_layer_labels <- function(plot) {
  unlist(lapply(plot$layers, function(layer) {
    if (!is.null(layer$aes_params$label)) as.character(layer$aes_params$label)
  }), use.names = FALSE) %||% character(0)
}

#' Mark the rows a highlight selects
#'
#' @param values A character vector of tumour types.
#' @param highlight The tumour type to mark, or `NULL` for no highlight.
#' @return A logical vector, all `FALSE` when there is no highlight.
#' @noRd
.dromas_highlighted <- function(values, highlight) {
  if (is.null(highlight) || !nzchar(highlight)) {
    return(rep(FALSE, length(values)))
  }
  !is.na(values) & tolower(values) == tolower(highlight)
}

#' OLS fit with a 95% confidence ribbon
#'
#' The fit the manuscript panels draw: a straight line and its band, both
#' clipped to the response range so the band never leaves the axis.
#'
#' @param x,y Numeric vectors of equal length.
#' @param ymin_clip,ymax_clip Clamps for the fitted band.
#' @param n Number of points along the line.
#' @return A data.frame with `x`, `fit`, `ymin` and `ymax`.
#' @noRd
.dromas_fit_ribbon <- function(x, y, ymin_clip = -Inf, ymax_clip = Inf,
                               n = 120L) {
  ok <- is.finite(x) & is.finite(y)
  x <- x[ok]
  y <- y[ok]
  if (length(x) < 3L) {
    return(NULL)
  }
  mod <- stats::lm(y ~ x)
  grid <- data.frame(x = seq(min(x), max(x), length.out = n))
  pr <- stats::predict(mod, newdata = grid, interval = "confidence", level = 0.95)
  data.frame(
    x = grid$x,
    fit = pmin(pmax(pr[, "fit"], ymin_clip), ymax_clip),
    ymin = pmin(pmax(pr[, "lwr"], ymin_clip), ymax_clip),
    ymax = pmin(pmax(pr[, "upr"], ymin_clip), ymax_clip)
  )
}

#' A number written for a figure
#'
#' @param x A number.
#' @param digits Decimal places.
#' @return The number as a string, with a real minus sign.
#' @noRd
.dromas_fmt_num <- function(x, digits = 2) {
  sub("^-", "−", sprintf(paste0("%.", digits, "f"), x))
}

#' A p-value written for a figure
#'
#' @param p A p-value.
#' @return The p-value as a string.
#' @noRd
.dromas_fmt_p <- function(p) {
  if (!is.finite(p)) return("p = NA")
  if (p < 0.001) return("p < 0.001")
  sprintf("p = %s", format.pval(p, digits = 2, eps = 0.001))
}

#' A dataset label a reader can read
#'
#' "haematopoietic/lymphoid cancer" becomes "Haematopoietic/lymphoid", the
#' way the manuscript's panels name it.
#'
#' @param x A character vector of tumour types.
#' @return The cleaned labels.
#' @noRd
.dromas_clean_tumor <- function(x) {
  x <- sub(" cancer$", "", x)
  sub("^([a-z])", "\\U\\1", x, perl = TRUE)
}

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
  pal <- .dromas_paper()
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
  df$dataset_type <- factor(df$dataset_type,
                            levels = names(.dromas_dataset_type_colors()))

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

  # The points sit under their box, jittered along the dataset axis only:
  # leaving the default in place also jitters the value axis, which shifts a
  # measured AUC away from the value the table reports.
  plot <- ggplot2::ggplot(df, ggplot2::aes(.data$project, .data$value)) +
    ggplot2::geom_point(ggplot2::aes(colour = .data$dataset_type),
                        position = ggplot2::position_jitter(width = 0.16,
                                                           height = 0,
                                                           seed = 1L),
                        size = 0.9, alpha = 0.3) +
    ggplot2::geom_boxplot(ggplot2::aes(fill = .data$dataset_type,
                                       colour = .data$dataset_type),
                          outlier.shape = NA, alpha = 0.62, width = 0.58,
                          linewidth = 0.32) +
    ggplot2::scale_fill_manual(values = .dromas_dataset_type_colors(),
                               name = NULL,
                               labels = .dromas_dataset_type_labels()) +
    ggplot2::scale_colour_manual(values = .dromas_paper_type_dark(),
                                 name = NULL,
                                 labels = .dromas_dataset_type_labels(),
                                 guide = "none") +
    ggplot2::scale_x_discrete(labels = axis_labels) +
    ggplot2::coord_flip() +
    ggplot2::labs(x = NULL, y = info$name,
                  title = paste0(feature$drug, " response by dataset"),
                  subtitle = subtitle) +
    .dromas_paper_theme() +
    ggplot2::theme(legend.position = "top",
                   panel.grid.major.y = ggplot2::element_blank()) +
    # The legend shows the colour, not a miniature box plot.
    ggplot2::guides(fill = ggplot2::guide_legend(
      override.aes = list(shape = 22, alpha = 0.75, size = 4)))

  # A full-range response gets the AUC = 1 line: the edge of the scale, and
  # the line a reader checks a box against.
  if (identical(info$direction, "lower_is_more_sensitive") &&
      is.finite(min(df$value, na.rm = TRUE)) &&
      min(df$value, na.rm = TRUE) >= 0 && max(df$value, na.rm = TRUE) <= 1) {
    plot <- plot +
      ggplot2::geom_hline(yintercept = 1, linetype = "dashed",
                          colour = pal[["ref"]], linewidth = 0.3)
  }
  plot
}

#' Outline colours for the by-dataset boxes
#'
#' Each dataset type's fill with a darker step of the same hue, so a box
#' keeps its identity when the point layer draws over it.
#'
#' @return A named character vector.
#' @noRd
.dromas_paper_type_dark <- function() {
  pal <- .dromas_paper()
  c(CellLine = pal[["teal_dark"]], PDC = pal[["cobalt_dark"]], PDO = pal[["amber_dark"]],
    PDX = pal[["lilac_dark"]], Clinical = pal[["coral_dark"]])
}

#' Grouped response comparison inside one dataset
#'
#' Three shapes, one per question:
#'
#' * `tumor_type` — one box per tumour type, ordered by median so the most
#'   sensitive group meets the reader first. One tumour type can be
#'   highlighted; the rest recede to grey.
#' * `gender` — a violin, a narrow box and the samples themselves, with the
#'   test and the effect size on a bracket above the groups.
#' * `age` — a scatter of donor age against response with a fitted line and
#'   its band, because binning an age hides the very thing it is meant to
#'   show. A tumour type can be highlighted.
#'
#' Groups with fewer than `min_group` values collapse out; detection-limit
#' bounds leave the box, because a bound is not a measurement.
#'
#' @param feature A result of [dromas_api_drug_feature()] with one metric.
#' @param project One project name from the feature result.
#' @param group_by One of `tumor_type`, `subtype`, `gender`, `age`.
#' @param bins Kept for backward compatibility; the age view is a scatter and
#'   no longer bins.
#' @param min_group Minimum measured values for a group to be plotted.
#' @param highlight A tumour type to highlight in the `tumor_type` and `age`
#'   views, or `NULL` for no highlight.
#' @return A ggplot object.
#' @export
plotDrugFeatureGroups <- function(feature, project, group_by,
                                  bins = 4L, min_group = 5L,
                                  highlight = NULL) {
  df <- .dromas_feature_values(feature)
  df <- df[df$project == project & is.finite(df$value), , drop = FALSE]
  if (nrow(df) == 0L) {
    stop("No measured values for ", feature$drug, " in ", project,
         call. = FALSE)
  }
  group_by <- match.arg(group_by,
                        c("tumor_type", "subtype", "gender", "age"))
  info <- feature$datasets[[1]]$metric_info

  # A highlight names a tumour type the reader is looking at. It is only
  # meaningful where the tumour type is drawn, and only when the dataset
  # actually measures one: an unknown name is an error, not a no-op.
  if (!is.null(highlight)) {
    highlight <- as.character(highlight)[[1]]
    if (!group_by %in% c("tumor_type", "age")) {
      stop("'highlight' applies to the tumor_type and age views only",
           call. = FALSE)
    }
    present <- unique(df$tumor_type[nzchar(df$tumor_type)])
    if (!nzchar(highlight) || !highlight %in% present) {
      stop("'highlight' must be a tumor type measured in ", project,
           call. = FALSE)
    }
  }

  if (identical(group_by, "age")) {
    return(.dromas_feature_age_plot(df, feature, info, highlight))
  }

  df$group <- df[[group_by]]
  df <- df[nzchar(df$group), , drop = FALSE]
  if (nrow(df) == 0L) {
    stop("No annotated values for grouping by ", group_by, call. = FALSE)
  }
  x_label <- switch(group_by, tumor_type = "Tumor type", subtype = "Subtype",
                    gender = "Gender")

  # A detection-limit bound is not a measurement, so it is neither drawn nor
  # counted; every n on the figure describes the observed values the box
  # shows.
  bound <- df$censor %in% .dromas_bound_flags
  n_bound <- sum(bound)
  df <- df[!bound, , drop = FALSE]

  sizes <- table(df$group)
  keep <- names(sizes)[sizes >= min_group]
  dropped <- setdiff(names(sizes), keep)
  df <- df[df$group %in% keep, , drop = FALSE]
  if (nrow(df) < min_group) {
    stop("Every group has fewer than ", min_group, " values", call. = FALSE)
  }

  if (identical(group_by, "tumor_type")) {
    # Most sensitive at the top of the axis. Both metrics read low as
    # sensitive, so the largest median sits at the bottom of the order and
    # the flipped axis puts the most sensitive group first.
    med <- tapply(df$value, df$group, stats::median)
    levels_group <- names(sort(med, decreasing = TRUE))
  } else {
    levels_group <- keep
  }
  df$group <- factor(df$group, levels = levels_group)
  df$highlighted <- .dromas_highlighted(df$tumor_type, highlight)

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
  if (n_bound) {
    subtitle <- paste0(subtitle, "; ", n_bound,
                       " detection-limit bound(s) excluded")
  }
  n_note <- paste0("n = ", format(nrow(df), big.mark = ","))

  if (identical(group_by, "gender")) {
    return(.dromas_feature_gender_plot(df, feature, info, subtitle, n_note))
  }

  # ---- tumour type: one box per type, one colour unless a type is picked ---
  pal <- .dromas_paper()
  highlighted <- !is.null(highlight)
  # One colour per group. The highlighted group takes the accent and the
  # rest recede; without a highlight every box shares one colour. The
  # decision is made per group, not per row, so the scale maps one colour
  # onto one box.
  if (highlighted) {
    group_is_highlighted <- levels(df$group) == highlight
    fill_values <- stats::setNames(
      ifelse(group_is_highlighted, pal[["coral"]], pal[["neutral_fill"]]),
      levels(df$group))
    colour_values <- stats::setNames(
      ifelse(group_is_highlighted, pal[["coral_dark"]], pal[["neutral"]]),
      levels(df$group))
  } else {
    fill_values <- stats::setNames(rep(pal[["teal"]], nlevels(df$group)),
                                   levels(df$group))
    colour_values <- stats::setNames(rep(pal[["teal_dark"]], nlevels(df$group)),
                                     levels(df$group))
  }

  counts <- table(df$group)
  axis_labels <- stats::setNames(
    paste0(.dromas_clean_tumor(levels(df$group)), " (n = ",
           as.integer(counts[levels(df$group)]), ")"),
    levels(df$group)
  )

  plot <- ggplot2::ggplot(df, ggplot2::aes(.data$value, .data$group)) +
    ggplot2::geom_point(ggplot2::aes(colour = .data$group),
                        position = ggplot2::position_jitter(width = 0,
                                                           height = 0.16,
                                                           seed = 2L),
                        size = 0.9, alpha = 0.35) +
    ggplot2::geom_boxplot(ggplot2::aes(fill = .data$group,
                                       colour = .data$group),
                          width = 0.56, outlier.shape = NA, alpha = 0.62,
                          linewidth = 0.3) +
    ggplot2::scale_fill_manual(values = fill_values, guide = "none") +
    ggplot2::scale_colour_manual(values = colour_values, guide = "none") +
    ggplot2::scale_y_discrete(labels = axis_labels) +
    ggplot2::labs(x = info$name, y = NULL,
                  title = paste0(feature$drug, " in ", project, " by ",
                                 tolower(x_label)),
                  subtitle = paste(n_note, subtitle, sep = " | ")) +
    .dromas_paper_theme() +
    ggplot2::theme(panel.grid.major.y = ggplot2::element_blank())

  # The test belongs inside the panel, where the groups it compares are.
  plot <- plot +
    ggplot2::annotate("text", x = min(df$value, na.rm = TRUE),
                      y = 1, label = sprintf(
                        "%s\nKruskal-Wallis\n%s",
                        paste0(project, " (n = ", format(nrow(df), big.mark = ","), ")"),
                        .dromas_fmt_p(p_value)),
                      hjust = 0, vjust = 0.5, size = 2.7, colour = pal[["ink"]],
                      lineheight = 1.15)

  if (highlighted) {
    plot <- plot + ggplot2::labs(caption = paste0(
      "Highlighted: ", highlight, ". The other groups recede to grey."))
  }
  plot
}

#' The by-age view: donor age against response
#'
#' A scatter, because binning an age hides the thing it is meant to show.
#' One point is one sample; the line is an ordinary least-squares fit with
#' its 95% band, and the panel reports the Spearman correlation. When a
#' tumour type is highlighted its samples take the accent colour and the
#' rest recede to grey.
#'
#' @param df The measured values of one dataset.
#' @param feature The feature result the values came from.
#' @param info The metric info.
#' @param highlight A tumour type to highlight, or `NULL`.
#' @return A ggplot object.
#' @noRd
.dromas_feature_age_plot <- function(df, feature, info, highlight = NULL) {
  pal <- .dromas_paper()
  df <- df[is.finite(df$age), , drop = FALSE]
  if (nrow(df) < 4L) {
    stop("Too few annotated ages to plot (", nrow(df), " values)",
         call. = FALSE)
  }
  df$highlighted <- .dromas_highlighted(df$tumor_type, highlight)

  test <- suppressWarnings(
    stats::cor.test(df$age, df$value, method = "spearman", exact = FALSE)
  )
  fit <- .dromas_fit_ribbon(df$age, df$value,
                             ymin_clip = min(df$value, na.rm = TRUE),
                             ymax_clip = max(df$value, na.rm = TRUE))
  annotation <- sprintf("Spearman r = %s, %s (n = %d)",
                         .dromas_fmt_num(unname(test$estimate)),
                         .dromas_fmt_p(test$p.value), nrow(df))

  highlighted <- !is.null(highlight)

  # One fill scale, built either way: with a highlight the two levels get
  # their own colours and a legend, without one the points are all teal and
  # the legend would say nothing.
  fill_values <- if (highlighted) {
    c(`FALSE` = pal[["neutral_fill"]], `TRUE` = pal[["coral"]])
  } else {
    c(`FALSE` = pal[["teal"]], `TRUE` = pal[["teal"]])
  }
  # The legend names the two levels explicitly: the level order is FALSE
  # then TRUE, so a positional label would put the wrong name on each swatch.
  fill_labels <- if (highlighted) {
    c(`FALSE` = "Other tumor types", `TRUE` = highlight)
  } else {
    c(`FALSE` = "", `TRUE` = "")
  }
  colour_values <- if (highlighted) {
    c(`FALSE` = pal[["neutral"]], `TRUE` = pal[["coral_dark"]])
  } else {
    c(`FALSE` = pal[["teal_dark"]], `TRUE` = pal[["teal_dark"]])
  }

  plot <- ggplot2::ggplot(df, ggplot2::aes(.data$age, .data$value))
  if (!is.null(fit)) {
    plot <- plot +
      ggplot2::geom_ribbon(data = fit,
                           ggplot2::aes(x = .data$x, ymin = .data$ymin,
                                        ymax = .data$ymax),
                           inherit.aes = FALSE, fill = pal[["slate"]],
                           alpha = 0.22) +
      ggplot2::geom_line(data = fit,
                         ggplot2::aes(x = .data$x, y = .data$fit),
                         inherit.aes = FALSE, colour = pal[["slate"]],
                         linewidth = 0.5)
  }
  plot <- plot +
    ggplot2::geom_point(ggplot2::aes(fill = .data$highlighted,
                                      colour = .data$highlighted),
                        shape = 21, size = 1.3, stroke = 0.2, alpha = 0.7) +
    ggplot2::scale_fill_manual(values = fill_values, labels = fill_labels,
                               name = NULL,
                               guide = if (highlighted) "legend" else "none") +
    ggplot2::scale_colour_manual(values = colour_values, guide = "none") +
    ggplot2::labs(x = "Donor age (years)", y = info$name,
                  title = paste0(feature$drug, " in ",
                                 feature$datasets[[1]]$project, " by age"),
                  subtitle = paste0("n = ", format(nrow(df), big.mark = ","),
                                     " samples with an annotated age")) +
    .dromas_paper_theme()

  if (identical(info$direction, "lower_is_more_sensitive") &&
      is.finite(min(df$value, na.rm = TRUE)) &&
      min(df$value, na.rm = TRUE) >= 0 && max(df$value, na.rm = TRUE) <= 1) {
    plot <- plot + ggplot2::geom_hline(yintercept = 1, linetype = "dashed",
                                        colour = pal[["ref"]], linewidth = 0.3)
  }

  # The correlation sits at the foot of the panel, on the empty side of a
  # rising fit, with a light plate behind it so it stays readable where a
  # point would otherwise sit under the text.
  plot <- plot +
    ggplot2::annotate("label", x = min(df$age, na.rm = TRUE),
                       y = min(df$value, na.rm = TRUE), label = annotation,
                       hjust = 0, vjust = 0, size = 2.8, colour = pal[["ink"]],
                       fill = ggplot2::alpha("white", 0.8),
                       label.padding = ggplot2::unit(1.5, "mm"))

  if (highlighted) {
    plot <- plot +
      ggplot2::labs(caption = paste0("Highlighted: ", highlight, ".")) +
      ggplot2::theme(legend.position = "bottom",
                     legend.background = ggplot2::element_rect(
                       fill = ggplot2::alpha("white", 0.85), colour = NA),
                     legend.key = ggplot2::element_blank(),
                     legend.text = ggplot2::element_text(size = 8.5,
                                                         colour = pal[["ink"]]))
  }
  plot
}

#' The by-gender view: violin, box and samples
#'
#' @param df The measured values of one dataset.
#' @param feature The feature result the values came from.
#' @param info The metric info.
#' @param subtitle The test summary, already written.
#' @param n_note The sample count, already written.
#' @return A ggplot object.
#' @noRd
.dromas_feature_gender_plot <- function(df, feature, info, subtitle, n_note) {
  pal <- .dromas_paper()
  df$group <- factor(df$group, levels = sort(unique(as.character(df$group))))

  test <- tryCatch(
    stats::wilcox.test(df$value[df$group == levels(df$group)[[2]]],
                        df$value[df$group == levels(df$group)[[1]]]),
    error = function(e) NULL
  )
  # Cliff's delta: the fraction of pairs ordered the same way. It says how
  # large the difference is, which a p-value alone does not.
  delta <- NA_real_
  if (!is.null(test)) {
    a <- df$value[df$group == levels(df$group)[[2]]]
    b <- df$value[df$group == levels(df$group)[[1]]]
    if (length(a) && length(b)) {
      delta <- mean(outer(a, b, function(x, y) sign(x - y)))
    }
  }

  # The colours follow the manuscript's panel c: the responder-side group
  # coral, the other cobalt. They are bound by name, not by position, so a
  # dataset with only one of the two groups still gets the right colour.
  group_cols <- stats::setNames(
    ifelse(levels(df$group) == "Female", pal[["coral_dark"]],
           pal[["cobalt"]]),
    levels(df$group))
  group_fills <- stats::setNames(
    ifelse(levels(df$group) == "Female", pal[["coral"]],
           pal[["cobalt"]]),
    levels(df$group))

  counts <- table(df$group)
  axis_labels <- stats::setNames(
    paste0(levels(df$group), "\n(n = ", as.integer(counts), ")"),
    levels(df$group)
  )

  plot <- ggplot2::ggplot(df, ggplot2::aes(.data$group, .data$value)) +
    ggplot2::geom_violin(ggplot2::aes(fill = .data$group), width = 0.66,
                         trim = TRUE, alpha = 0.14, colour = NA) +
    ggplot2::geom_boxplot(ggplot2::aes(fill = .data$group,
                                       colour = .data$group),
                          width = 0.28, outlier.shape = NA, alpha = 0.24,
                          linewidth = 0.35) +
    ggbeeswarm::geom_quasirandom(ggplot2::aes(fill = .data$group),
                                          shape = 21, colour = "white",
                                          stroke = 0.2, size = 1.25,
                                          width = 0.17, alpha = 0.86) +
    ggplot2::scale_fill_manual(values = group_fills, guide = "none") +
    ggplot2::scale_colour_manual(values = group_cols, guide = "none") +
    ggplot2::scale_x_discrete(labels = axis_labels) +
    ggplot2::labs(x = "Donor sex", y = info$name,
                  title = paste0(feature$drug, " in ",
                                 feature$datasets[[1]]$project, " by gender"),
                  subtitle = paste(n_note, subtitle, sep = " | ")) +
    .dromas_paper_theme() +
    ggplot2::theme(panel.grid.major.x = ggplot2::element_blank())

  if (identical(info$direction, "lower_is_more_sensitive") &&
      is.finite(min(df$value, na.rm = TRUE)) &&
      min(df$value, na.rm = TRUE) >= 0 && max(df$value, na.rm = TRUE) <= 1) {
    plot <- plot + ggplot2::geom_hline(yintercept = 1, linetype = "dashed",
                                        colour = pal[["ref"]], linewidth = 0.3)
  }

  if (!is.null(test) && nlevels(df$group) == 2L) {
    top <- max(df$value, na.rm = TRUE)
    bracket <- top + (top - min(df$value, na.rm = TRUE)) * 0.04
    plot <- plot +
      ggplot2::annotate("segment", x = 1, xend = 2, y = bracket, yend = bracket,
                        colour = "#333333", linewidth = 0.28) +
      ggplot2::annotate("segment", x = c(1, 2), xend = c(1, 2),
                        y = c(bracket - (top - min(df$value, na.rm = TRUE)) * 0.01,
                              bracket - (top - min(df$value, na.rm = TRUE)) * 0.01),
                        yend = c(bracket, bracket), colour = "#333333",
                        linewidth = 0.28) +
      ggplot2::annotate("text", x = 1.5, y = bracket, label = sprintf(
        "Wilcoxon %s, δ = %s", .dromas_fmt_p(test$p.value),
        .dromas_fmt_num(delta)), vjust = 0, size = 2.8, colour = pal[["ink"]])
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

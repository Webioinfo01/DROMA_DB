# R/plot.R — publication-ready figures for the three analysis entry points
#
# Every function returns a ggplot object. The API converts them to base64 PNG
# so the browser and the MCP client render the exact same figure; no figure is
# ever re-implemented in JavaScript or Python.

#' @importFrom rlang .data
#' @importFrom ggrepel geom_text_repel
NULL

#' Figure surface: light page, dark overlay or front-page card
#'
#' Three treatments of the same figure:
#'
#' * `"light"` (default): the analysis page. White panel, a panel border,
#'   ticks, an in-figure title, ordinary marks.
#' * `"dark"`: a transparent background with light marks, for display on a
#'   dark background. An MCP surface (`drug_omic_pair`, `batch_screen`).
#' * `"card"`: the front page card. Same card layout as `"dark"` (no panel
#'   border, no ticks, big type, no in-figure title, the KDE drawn as nested
#'   bands), but with dark marks for the white card on the warm band.
#'
#' `"dark"` and `"card"` share the layout; see [.dromas_is_card()].
#'
#' @param surface `"light"`, `"dark"` or `"card"`.
#' @return A list of colours and the matching PNG background.
#' @noRd
.dromas_surface <- function(surface = c("light", "dark", "card")) {
  surface <- match.arg(surface)
  if (surface == "dark") {
    list(
      background = "transparent",
      panel = "transparent",
      text = "#F0F8F1",
      muted = "#C2D9CB",
      # Ring around annotated volcano points; stays visible on the plate.
      ring = "#F0F8F1",
      grid = "#3C5A4E",
      point = "#9BC9B8",
      accent = "#F0F8F1",
      accent_fill = "#9BC9B8",
      up = "#F2B3BC",
      down = "#A9CBE9",
      ns = "#4E6F62",
      box_fill = c("#9BC9B8", "#BDEDBC"),
      box_line = "#C2D9CB",
      jitter = "#9BC9B8",
      fit = "#F0F8F1"
    )
  } else if (surface == "card") {
    list(
      # Transparent too: the white card shows through. The marks are the
      # site's own: a clear blue for the points, the accent coral for the
      # density and for the "event" group.
      background = "transparent",
      panel = "transparent",
      text = "#261E1B",
      muted = "#7A6A62",
      ring = "#261E1B",
      grid = "#EFE6DD",
      point = "#2E7FB0",
      accent = "#C2413B",
      accent_fill = "#D9584E",
      up = "#C2413B",
      down = "#2E7FB0",
      ns = "grey75",
      box_fill = c("#2E7FB0", "#D9584E"),
      box_line = "#261E1B",
      jitter = "#2E7FB0",
      fit = "#C2413B"
    )
  } else {
    list(
      background = "white",
      panel = "white",
      text = "grey20",
      muted = "grey30",
      ring = "grey10",
      grid = "grey92",
      point = "#2C6E9B",
      accent = "#B23A48",
      accent_fill = "#B23A48",
      up = "#B23A48",
      down = "#2C6E9B",
      ns = "grey75",
      box_fill = c("#6C8EBF", "#B23A48"),
      box_line = "grey30",
      jitter = "grey25",
      fit = "#B23A48"
    )
  }
}

#' Manuscript palette
#'
#' One named vector so a figure cannot drift to its own teal. The tokens are
#' the ones the manuscript figures were drawn with (article/scripts/*.R), so
#' the browser figure and the printed panel are the same picture:
#'
#' * `_dark` entries outline a shape or draw a fit line; the plain entries
#'   fill it. Each `_dark` is the same hue one step down.
#' * `frame`, `grid` and `ref` are the warm neutrals: the panel border, the
#'   major grid, and a reference line such as AUC = 1.
#' * `neutral` / `neutral_fill` are the recessive grey a de-emphasised
#'   group drops back to when another group is highlighted.
#'
#' @return A named character vector.
#' @noRd
.dromas_paper <- function() {
  c(frame = "#8A827C", grid = "#EDE6E0", ref = "#CEC5BC", ink = "#222222",
    teal_dark = "#269990", teal = "#3DB5AC",
    amber_dark = "#C98910", amber = "#F6C245",
    coral_dark = "#D94B5A", coral = "#EE5D6C",
    cobalt_dark = "#204F85", cobalt = "#3272B8",
    lilac_dark = "#7E62AD", lilac = "#B79BE0",
    slate = "#5A544E",
    neutral = "#9A8F8A", neutral_fill = "#D9D2CB")
}

#' The manuscript's warm theme
#'
#' `theme_bw` with the manuscript's warm frame and grid, horizontal grid
#' lines only (a vertical grid competes with the marks in a wide panel),
#' and black axis type so the figure reads the same on screen and in print.
#'
#' @param base_size Base font size in points.
#' @return A ggplot2 theme.
#' @noRd
.dromas_paper_theme <- function(base_size = 11) {
  pal <- .dromas_paper()
  ggplot2::theme_bw(base_size = base_size) +
    ggplot2::theme(
      panel.border = ggplot2::element_rect(colour = pal[["frame"]], fill = NA,
                                           linewidth = 0.4),
      panel.grid.major = ggplot2::element_line(colour = pal[["grid"]],
                                                linewidth = 0.25),
      panel.grid.minor = ggplot2::element_blank(),
      axis.ticks = ggplot2::element_line(colour = "black", linewidth = 0.3),
      axis.ticks.length = ggplot2::unit(1, "mm"),
      axis.text = ggplot2::element_text(colour = "black"),
      axis.title = ggplot2::element_text(colour = "black"),
      plot.title = ggplot2::element_text(face = "bold", size = 12),
      plot.subtitle = ggplot2::element_text(size = 9, colour = "grey30"),
      plot.caption = ggplot2::element_text(size = 8.5, colour = "grey30",
                                           hjust = 0)
    )
}

#' Is this the front page card layout?
#'
#' `"dark"` and `"card"` are the same figure layout on two plates: no panel
#' border, no ticks, large type, no in-figure title, the KDE drawn as nested
#' bands. Only the colours differ. Everything that picks a layout asks this;
#' everything that picks a colour asks [.dromas_surface()].
#'
#' @param surface A validated surface name.
#' @return `TRUE` for the two card surfaces.
#' @noRd
.dromas_is_card <- function(surface) {
  surface %in% c("dark", "card")
}

#' Shared plot theme
#' @noRd
.dromas_theme <- function(compact = FALSE, surface = c("light", "dark", "card")) {
  surface <- match.arg(surface)
  pal <- .dromas_surface(surface)
  if (surface == "dark") {
    # The hero card scales the figure down to the card width, so the type
    # has to be larger than on a full-width analysis figure to stay
    # readable once it is scaled.
    theme <- ggplot2::theme_bw(base_size = if (compact) 9.5 else 13) +
      ggplot2::theme(
        plot.background = ggplot2::element_rect(fill = pal[["background"]],
                                                colour = NA),
        panel.background = ggplot2::element_rect(fill = pal[["panel"]],
                                                 colour = NA),
        panel.grid.minor = ggplot2::element_blank(),
        panel.grid.major = ggplot2::element_line(colour = pal[["grid"]],
                                                 linewidth = 0.3),
        axis.text = ggplot2::element_text(colour = pal[["muted"]]),
        axis.title = ggplot2::element_text(colour = pal[["text"]]),
        axis.ticks = ggplot2::element_line(colour = pal[["muted"]]),
        plot.title = ggplot2::element_text(face = "bold", size = 14,
                                           colour = pal[["text"]]),
        plot.subtitle = ggplot2::element_text(size = 10.5, colour = pal[["muted"]]),
        plot.caption = ggplot2::element_text(size = 9, colour = pal[["muted"]],
                                             hjust = 0)
      )
    if (compact) {
      theme <- theme + ggplot2::theme(
        plot.subtitle = ggplot2::element_text(size = 8.5, colour = pal[["muted"]]),
        plot.caption = ggplot2::element_text(size = 7.5, colour = pal[["muted"]],
                                             hjust = 0),
        axis.title = ggplot2::element_text(size = 9),
        plot.margin = ggplot2::margin(4, 6, 4, 6)
      )
    }
    return(theme)
  }
  theme <- ggplot2::theme_bw(base_size = if (compact) 8 else 11) +
    ggplot2::theme(
      panel.grid.minor = ggplot2::element_blank(),
      plot.title = ggplot2::element_text(face = "bold", size = 12),
      plot.subtitle = ggplot2::element_text(size = 9, colour = "grey30"),
      plot.caption = ggplot2::element_text(size = 8.5, colour = "grey30",
                                           hjust = 0)
    )
  if (compact) {
    theme <- theme + ggplot2::theme(
      plot.subtitle = ggplot2::element_text(size = 7.5, colour = "grey30"),
      plot.caption = ggplot2::element_text(size = 7.5, colour = "grey30",
                                           hjust = 0),
      axis.title = ggplot2::element_text(size = 8),
      plot.margin = ggplot2::margin(4, 6, 4, 6)
    )
  }
  theme
}

#' Hero-card theme
#'
#' The front page cards have no panel border and no tick marks: the
#' outermost grid lines double as the axes, and the type is the site's
#' own. This is the counterpart of [.dromas_theme()] for the two card
#' surfaces and is what makes a live figure sit inside the card instead
#' of on top of it.
#'
#' The grid, the axis edges and the two-tone axis titles are the static
#' artwork's own measurements (`#537263` grid, `#668D7C` axis edges, a
#' near-white y title over a muted x title), shared by the scatter and
#' the event cards so the two cannot drift apart. The `card` surface
#' keeps the layout and takes warm neutrals for the white card.
#'
#' @param base_size Base font size in points.
#' @param surface `"dark"` or `"card"`; see [.dromas_surface()].
#' @return A ggplot2 theme.
#' @noRd
.dromas_hero_theme <- function(base_size = 16,
                               surface = c("dark", "card")) {
  surface <- match.arg(surface)
  pal <- .dromas_surface(surface)
  chrome <- if (surface == "card") {
    list(grid = "#EFE6DD", edge = "#D2C2B6")
  } else {
    list(grid = "#537263", edge = "#668D7C")
  }
  ggplot2::theme_bw(base_size = base_size) +
    ggplot2::theme(
      plot.background = ggplot2::element_rect(fill = "transparent",
                                              colour = NA),
      panel.background = ggplot2::element_rect(fill = "transparent",
                                               colour = NA),
      panel.border = ggplot2::element_blank(),
      panel.grid.minor = ggplot2::element_blank(),
      panel.grid.major = ggplot2::element_line(colour = chrome$grid,
                                               linewidth = 0.4),
      axis.ticks = ggplot2::element_blank(),
      axis.text = ggplot2::element_text(colour = pal[["muted"]], size = 14),
      axis.title.y = ggplot2::element_text(colour = pal[["text"]], size = 17),
      axis.title.x = ggplot2::element_text(colour = pal[["muted"]], size = 17),
      axis.line.x = ggplot2::element_line(colour = chrome$edge,
                                          linewidth = 0.7),
      axis.line.y = ggplot2::element_line(colour = chrome$edge,
                                          linewidth = 0.7),
      plot.title = ggplot2::element_blank(),
      plot.subtitle = ggplot2::element_blank(),
      legend.position = "none",
      plot.margin = ggplot2::margin(8, 10, 6, 4)
    )
}

#' Translucent mark colour
#'
#' The card artwork layers marks at partial alpha rather than pre-blending
#' them, so the plate colour shows through. `grDevices::adjustcolor` is
#' already an Imports dependency; `scales::alpha` is not.
#'
#' @param colour Base colour (hex).
#' @param alpha Alpha in [0, 1].
#' @return An 8-digit hex colour string.
#' @noRd
.dromas_alpha <- function(colour, alpha) {
  grDevices::adjustcolor(colour, alpha.f = alpha)
}

#' AUC axis tick labels
#'
#' The static card writes the AUC ticks as `0, 0.25, 0.50, 0.75, 1.00`;
#' ggplot2 would print the origin as `0.00`.
#'
#' @param breaks Numeric vector of breaks.
#' @return Character vector of labels.
#' @noRd
.dromas_auc_labels <- function(breaks) {
  ifelse(breaks == 0, "0", sprintf("%.2f", breaks))
}

#' Reflected kernel density for a bounded response
#'
#' AUC is bounded at 0 and 1, so a plain KDE spills past the measured
#' range and a ceiling (many cell lines at exactly 1.0) becomes a smear.
#' Mirroring the values at both ends keeps the shape inside the domain,
#' which is how the hero category card reads.
#'
#' @param values Numeric vector.
#' @return A list with `y` (grid) and `w` (density scaled to [0, 1]).
#' @noRd
.dromas_hero_kde <- function(values) {
  values <- as.numeric(values)
  values <- values[is.finite(values)]
  rng <- range(values)
  if (!is.finite(rng[1]) || diff(rng) <= 0) {
    return(list(y = rng, w = c(1, 1)))
  }
  mirrored <- c(values, 2 * rng[1] - values, 2 * rng[2] - values)
  d <- stats::density(mirrored, n = 320)
  keep <- d$x >= rng[1] & d$x <= rng[2]
  y <- d$x[keep]
  w <- d$y[keep] / max(d$y[keep])
  list(y = y, w = w)
}

#' Hero category panel: beeswarm + half violin + mini box
#'
#' Mirrors the front page category card: one column per group, points on
#' the left of the group centre, a half violin on the right, and a narrow
#' IQR box with a median line. Group names and n counts sit below the
#' panel in the card's own type.
#'
#' @param df Data frame with `group` (factor) and `value`.
#' @param y_label Axis label.
#' @param groups Group order (levels of `df$group`).
#' @param surface `"dark"` or `"card"`; picks the plate's text colours and
#'   the two group tints, see [.dromas_surface()].
#' @return A ggplot object.
#' @noRd
.dromas_hero_event_plot <- function(df, y_label, groups,
                                    surface = c("dark", "card")) {
  surface <- match.arg(surface)
  pal <- .dromas_surface(surface)
  tints <- pal[["box_fill"]]
  centers <- seq_along(groups)
  rng <- range(df$value)
  auc_like <- rng[1] >= 0 && rng[2] <= 1
  ylim <- if (auc_like) c(0, 1.015) else rng + c(-1, 1) * diff(rng) * 0.06
  breaks <- if (auc_like) {
    c(0, 0.25, 0.5, 0.75, 1)
  } else {
    pretty(rng, 4)
  }

  p <- ggplot2::ggplot() +
    ggplot2::scale_x_continuous(limits = c(0.35, length(groups) + 0.65),
                                expand = c(0, 0)) +
    ggplot2::scale_y_continuous(
      breaks = breaks,
      labels = if (auc_like) .dromas_auc_labels else ggplot2::waiver()
    ) +
    ggplot2::coord_cartesian(ylim = ylim, clip = "off") +
    ggplot2::labs(x = NULL, y = y_label) +
    .dromas_hero_theme(surface = surface) +
    ggplot2::theme(
      panel.grid.major.x = ggplot2::element_blank(),
      axis.text.x = ggplot2::element_blank(),
      plot.margin = ggplot2::margin(8, 12, 78, 4)
    )

  # Dark marks on the white card need more presence than light marks on
  # the dark plate, which already glow against it.
  point_alpha <- if (surface == "card") c(many = 0.5, few = 0.72) else c(many = 0.34, few = 0.62)
  count_colour <- if (surface == "card") pal[["muted"]] else NULL

  label_y <- ylim[1] - diff(ylim) * 0.10
  long <- any(nchar(groups) > 26)
  label_size <- if (long) 4.4 else 5.1
  lines <- vapply(groups, function(g) {
    length(strwrap(g, width = if (long) 22 else 30))
  }, integer(1))
  count_y <- label_y - diff(ylim) * (0.02 + 0.07 * max(lines))

  for (i in seq_along(groups)) {
    values <- df$value[df$group == groups[[i]]]
    values <- values[is.finite(values)]
    if (!length(values)) next
    tint <- tints[[i]]
    center <- centers[[i]]
    k <- .dromas_hero_kde(values)
    width <- 0.26 * k$w
    base <- center + 0.045

    # Half violin: a few nested translucent fills (the card stacks them
    # for a soft edge) plus a brighter outline.
    n <- length(k$y)
    for (fraction in seq(0.15, 1, length.out = 8)) {
      p <- p + ggplot2::geom_polygon(
        data = data.frame(
          x = c(rep(base, n), rev(base + fraction * width)),
          y = c(k$y, rev(k$y))
        ),
        ggplot2::aes(x = .data$x, y = .data$y),
        fill = tint, alpha = 0.018, colour = NA
      )
    }
    p <- p + ggplot2::geom_path(
      data = data.frame(x = base + width, y = k$y),
      ggplot2::aes(x = .data$x, y = .data$y),
      colour = tint, alpha = 0.7, linewidth = 0.4
    )

    # Beeswarm: the cloud is as wide as the local density, so the points
    # outline the violin instead of forming a rectangular strip.
    local <- stats::approx(k$y, k$w, values, rule = 2)$y
    span <- 0.065 + 0.235 * sqrt(local)
    set.seed(20261123 + i)
    x <- center - 0.193 + span * stats::runif(length(values), -0.5, 0.5)
    many <- length(values) > 100
    p <- p + ggplot2::geom_point(
      data = data.frame(x = x, y = values),
      ggplot2::aes(x = .data$x, y = .data$y),
      colour = tint,
      alpha = point_alpha[[if (many) "many" else "few"]],
      size = if (many) 0.8 else 1.05
    )

    # Mini box: IQR only, no whiskers, median line in the card's text colour
    # (near-white on the dark plate, ink on the white card).
    q <- stats::quantile(values, c(0.25, 0.5, 0.75), names = FALSE)
    p <- p +
      ggplot2::annotate("rect", xmin = center - 0.016, xmax = center + 0.042,
                        ymin = q[[1]], ymax = q[[3]],
                        fill = tint, alpha = 0.18, colour = tint,
                        linewidth = 0.4) +
      ggplot2::annotate("segment", x = center - 0.024, xend = center + 0.05,
                        y = q[[2]], yend = q[[2]],
                        colour = pal[["text"]], linewidth = 0.7)

    label <- paste(strwrap(groups[[i]], width = if (long) 22 else 30),
                   collapse = "\n")
    p <- p +
      ggplot2::annotate("text", x = center, y = label_y, label = label,
                        colour = pal[["text"]], size = label_size,
                        fontface = "bold", vjust = 1, lineheight = 1.05) +
      ggplot2::annotate("text", x = center, y = count_y,
                        label = sprintf("n = %d", length(values)),
                        colour = if (is.null(count_colour)) tint else count_colour,
                        size = 4.3, vjust = 1)
  }
  p
}

#' Scatter plot of paired expression and drug response
#'
#' @param x Either a list with `expression` and `drug` (one element of
#'   `analyzeDrugOmicPair()$pairs`) or the full result of
#'   [analyzeDrugOmicPair()].
#' @param y Drug response vector when `x` is a plain numeric vector.
#' @param x_label,y_label Axis labels.
#' @param title Plot title.
#' @param method Correlation method passed to [stats::cor.test()].
#' @param surface `"light"` (white card), `"dark"` (transparent background
#'   with light marks) or `"card"` (the front page card: transparent with
#'   dark marks). The two card surfaces draw the hero's KDE density bands.
#' @return A ggplot object.
#' @export
plotCorrelation <- function(x, y = NULL,
                            x_label = "Feature expression",
                            y_label = "Drug response",
                            title = NULL, method = "spearman",
                            surface = c("light", "dark", "card")) {
  surface <- match.arg(surface)
  pal <- .dromas_surface(surface)
  pair <- NULL
  if (is.list(x) && !is.null(x$expression)) {
    pair <- x
    x <- pair$expression
    if (is.null(y)) y <- pair$drug
  }
  if (is.null(y)) {
    stop("plotCorrelation() needs an expression vector and a drug vector",
         call. = FALSE)
  }

  df <- data.frame(x = as.numeric(x), y = as.numeric(y))
  if (!is.null(pair$samples) && length(pair$samples) == nrow(df)) {
    df$sample <- as.character(pair$samples)
  }
  df <- df[is.finite(df$x) & is.finite(df$y), , drop = FALSE]
  # What the figure plots, plus the sample id when the pair carries one:
  # the download is the same points, not a re-query that could disagree.
  plot_data <- data.frame(feature = df$x, drug = df$y,
                          stringsAsFactors = FALSE)
  if (!is.null(df$sample)) {
    plot_data <- cbind(sample = df$sample, plot_data)
  }
  test <- suppressWarnings(stats::cor.test(df$x, df$y, method = method))
  subtitle <- sprintf("%s rho = %.3f, p = %.3g, n = %d",
                      method, unname(test$estimate), test$p.value,
                      nrow(df))

  if (.dromas_is_card(surface)) {
    # Front page card: the static artwork is a 2-D KDE onion -- nested
    # translucent bands with a thin contour at each band edge, under a
    # scatter -- so the live figure draws the same thing rather than bare
    # contour lines, and carries no in-figure title or subtitle (the card
    # supplies both in its own type).
    rng <- range(df$y)
    # How solid the density bands, their contour and the scatter are. The
    # dark plate keeps its published values; the white card wants the
    # bands a little lighter so the dense corner still shows its rings,
    # and the points a little firmer to hold their own on white.
    band <- if (surface == "card") c(0.02, 0.40, 0.50) else c(0.03, 0.50, 0.65)
    point_alpha <- if (surface == "card") 0.38 else 0.35
    p <- ggplot2::ggplot(df, ggplot2::aes(x = .data$x, y = .data$y))
    # Below ~10 points a 2-D KDE is noise, not shape; the card path
    # rejects thin draws upstream, the analysis path still gets points.
    if (nrow(df) >= 10L) {
      p <- p +
        ggplot2::stat_density_2d(
          ggplot2::aes(fill = ggplot2::after_stat(level)),
          geom = "polygon", bins = 9L, n = 200, colour = NA
        ) +
        ggplot2::scale_fill_gradient(
          low = .dromas_alpha(pal[["accent_fill"]], band[[1]]),
          high = .dromas_alpha(pal[["accent_fill"]], band[[2]])
        ) +
        ggplot2::geom_density_2d(colour = .dromas_alpha(pal[["accent_fill"]], band[[3]]),
                                 linewidth = 0.45, bins = 9L, n = 200)
    }
    p <- p +
      ggplot2::geom_point(colour = .dromas_alpha(pal[["point"]], point_alpha),
                          size = 1.05) +
      ggplot2::labs(x = x_label, y = y_label) +
      ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = 0.02)) +
      .dromas_hero_theme(surface = surface)
    if (rng[1] >= 0 && rng[2] <= 1) {
      p <- p + ggplot2::scale_y_continuous(
        limits = c(0, 1), breaks = c(0, 0.25, 0.5, 0.75, 1),
        labels = .dromas_auc_labels, expand = c(0, 0)
      )
    } else {
      p <- p + ggplot2::scale_y_continuous(
        expand = ggplot2::expansion(mult = 0.02)
      )
    }
    return(.dromas_with_data(p, plot_data))
  }

  .dromas_with_data(ggplot2::ggplot(df, ggplot2::aes(x = .data$x, y = .data$y)) +
    ggplot2::geom_point(alpha = 0.55, size = 1.4, colour = pal[["point"]]) +
    ggplot2::geom_smooth(method = "lm", formula = y ~ x, se = TRUE,
                         colour = pal[["accent"]], fill = pal[["accent_fill"]],
                         alpha = 0.15, linewidth = 0.8) +
    ggplot2::labs(x = x_label, y = y_label, title = title,
                  subtitle = subtitle) +
    .dromas_theme(surface = surface), plot_data)
}

#' Forest plot of per-dataset effects with a pooled estimate
#'
#' Study points are sized by random-effects weight. When the pooled result
#' carries a prediction interval (`pi_lower` / `pi_upper`, k >= 3) it is drawn
#' as an open diamond behind the pooled point, and heterogeneity (I2, tau2)
#' is annotated in the subtitle.
#'
#' @param x A result of [analyzeDrugOmicPair()] or a data.frame with `study`,
#'   `effect` and `n`.
#' @param meta Optional pooled meta data.frame (defaults to `x$meta`).
#' @param effect_label Axis label for the effect size.
#' @param title Plot title.
#' @param surface `"light"`, `"dark"` or `"card"`; see [plotCorrelation()].
#' @return A ggplot object.
#' @export
createForestPlot <- function(x, meta = NULL,
                             effect_label = "Spearman rho",
                             title = "Per-dataset effects",
                             se = NULL,
                             surface = c("light", "dark", "card")) {
  surface <- match.arg(surface)
  pal <- .dromas_surface(surface)
  if (is.list(x) && !is.data.frame(x)) {
    if (is.null(meta)) meta <- x$meta
    x <- x$data
  }
  if (is.null(x) || nrow(x) == 0L) {
    stop("createForestPlot() needs at least one dataset", call. = FALSE)
  }
  # Cliff's delta rows carry n1/n2 group sizes; their CI comes from the
  # delta's standard error, not Fisher z on n.
  condis <- all(c("n1", "n2") %in% names(x)) &&
    all(is.finite(x$n1)) && all(is.finite(x$n2))
  if (is.null(meta)) meta <- if (condis) dromas_meta_condis(x) else dromas_meta_concon(x)
  if (missing(effect_label) && condis) effect_label <- "Cliff's delta"

  df <- data.frame(
    study = x$study,
    effect = x$effect,
    n = x$n,
    stringsAsFactors = FALSE
  )
  if (condis) {
    se <- sqrt((1 - df$effect^2) * (x$n1 + x$n2 + 1) / (12 * x$n1 * x$n2))
    df$ci_lower <- df$effect - 1.96 * se
    df$ci_upper <- df$effect + 1.96 * se
  } else {
    df$ci_lower <- .dromas_fisher_z_inv(
      .dromas_fisher_z(df$effect) - 1.96 / sqrt(pmax(df$n - 3, 1))
    )
    df$ci_upper <- .dromas_fisher_z_inv(
      .dromas_fisher_z(df$effect) + 1.96 / sqrt(pmax(df$n - 3, 1))
    )
  }
  # random-effects weights on the z scale (same scale the pooling uses)
  tau2 <- if (!is.null(meta) && is.finite(meta$tau2)) meta$tau2 else 0
  if (condis) {
    w <- 1 / (tau2 + pmax((1 - df$effect^2) * (x$n1 + x$n2 + 1) /
                            (12 * x$n1 * x$n2), .Machine$double.eps))
  } else {
    w <- 1 / (tau2 + 1 / pmax(df$n - 3, 1))
  }
  df$weight <- 100 * w / sum(w)
  df$size <- 1.6 + 2.6 * df$weight / max(df$weight)
  df$study <- factor(df$study, levels = rev(df$study))
  # The axis shows the display label (CMP (PDO)); the table underneath keeps
  # the study id.
  df$study_label <- factor(
    dromas_project_label(as.character(df$study)),
    levels = rev(dromas_project_label(levels(df$study)))
  )

  # prediction interval: open diamonds + pale band at the pooled row. These
  # annotate() layers must come AFTER the discrete study layers: in ggplot2 4
  # a continuous annotate() trained first would flip the y scale (see tests).
  pi_lower <- if (!is.null(meta)) meta$pi_lower else NULL
  has_pi <- !is.null(pi_lower) && is.finite(pi_lower)

  p <- ggplot2::ggplot(df, ggplot2::aes(y = .data$study_label)) +
    ggplot2::geom_vline(xintercept = 0, linetype = "dashed",
                        colour = pal[["muted"]]) +
    ggplot2::geom_errorbar(
      ggplot2::aes(xmin = .data$ci_lower, xmax = .data$ci_upper),
      orientation = "y", width = 0.15, colour = pal[["muted"]]
    ) +
    ggplot2::geom_point(ggplot2::aes(x = .data$effect, size = .data$size),
                        colour = pal[["point"]]) +
    ggplot2::scale_size_identity()

  if (!is.null(meta) && is.finite(meta$effect_size)) {
    pooled <- data.frame(
      study = "Pooled",
      study_label = "Pooled",
      effect = meta$effect_size,
      ci_lower = meta$ci_lower,
      ci_upper = meta$ci_upper,
      size = 3.4
    )
    if (!is.finite(pooled$ci_lower)) {
      pooled$ci_lower <- pooled$effect
      pooled$ci_upper <- pooled$effect
    }
    p <- p +
      ggplot2::geom_point(data = pooled, ggplot2::aes(x = .data$effect),
                          shape = 23, size = 3.4, fill = pal[["accent"]]) +
      ggplot2::geom_errorbar(
        data = pooled,
        ggplot2::aes(xmin = .data$ci_lower, xmax = .data$ci_upper),
        orientation = "y", width = 0.12, colour = pal[["accent"]], linewidth = 0.9
      ) +
      ggplot2::geom_hline(yintercept = 0.5, linetype = "dotted",
                          colour = pal[["muted"]])
  }

  if (has_pi) {
    p <- p +
      ggplot2::annotate(
        "segment", x = meta$pi_lower, xend = meta$pi_upper,
        y = 0.5, yend = 0.5, linetype = "solid", colour = pal[["accent"]],
        linewidth = 2.2, alpha = 0.18
      ) +
      ggplot2::annotate(
        "point", x = c(meta$pi_lower, meta$pi_upper), y = 0.5,
        shape = 18, size = 2.6, colour = pal[["accent"]], alpha = 0.45
      )
  }

  subtitle <- sprintf("%d dataset(s)", nrow(df))
  if (!is.null(meta) && is.finite(meta$i2)) {
    # Meta rows carry I2 as a fraction (the same scale the advanced table
    # multiplies by 100); the subtitle is the reader-facing percentage.
    subtitle <- paste0(subtitle,
                       sprintf("\nI2 = %.0f%%, tau2 = %.4g",
                               100 * meta$i2, meta$tau2))
  }
  if (has_pi) {
    subtitle <- paste0(subtitle,
                       sprintf("\nprediction interval [%.3f, %.3f]",
                               meta$pi_lower, meta$pi_upper))
  }

  # The pooled estimate belongs at the figure's foot, where every reader
  # looks for the headline number; the subtitle keeps the study count and
  # heterogeneity, which describe the combination rather than the answer.
  caption <- NULL
  if (!is.null(meta) && is.finite(meta$effect_size)) {
    ci <- if (is.finite(meta$ci_lower) && is.finite(meta$ci_upper)) {
      sprintf(" (95%% CI %.3f to %.3f)", meta$ci_lower, meta$ci_upper)
    } else {
      ""
    }
    p_text <- if (is.finite(meta$p_value)) {
      format.pval(meta$p_value, digits = 2, eps = 0.001)
    } else {
      "NA"
    }
    if (!startsWith(p_text, "<")) p_text <- paste0("= ", p_text)
    caption <- sprintf("Pooled %s = %.3f%s; p %s", effect_label,
                       meta$effect_size, ci, p_text)
  }

  p +
    ggplot2::labs(x = effect_label, y = NULL, title = title,
                  subtitle = subtitle, caption = caption) +
    .dromas_theme(surface = surface)
}

#' The rows a volcano labels, and the names it could not find
#'
#' Two ways to pick them, and one rule that makes both honest: the figure
#' must be able to say whose label it drew. `labels` wins over the automatic
#' tails because a reader who names a gene means that gene, not that gene
#' plus five more.
#' @param df The plotted table (`feature_id`, `group`, `effect_size`).
#' @param label_top Rows per direction in the automatic mode.
#' @param labels Explicit ids, or `NULL` for the automatic mode.
#' @return The labelled rows, with the names no row matched on the
#'   `"labels_unmatched"` attribute.
#' @noRd
.dromas_volcano_labels <- function(df, label_top = 5L, labels = NULL,
                                   max_labels = 20L) {
  if (!is.null(labels)) {
    labels <- unique(trimws(as.character(unlist(labels, use.names = FALSE))))
    labels <- labels[!is.na(labels) & nzchar(labels)]
    if (length(labels) > max_labels) {
      stop(sprintf("at most %d features can be labelled (got %d)",
                   max_labels, length(labels)), call. = FALSE)
    }
    if (!length(labels)) labels <- character(0)
    # Feature ids are matched the way the screen matches a name the user
    # typed: case-insensitively, on the table the figure actually draws.
    index <- match(tolower(labels), tolower(df$feature_id))
    out <- df[index[!is.na(index)], , drop = FALSE]
    attr(out, "labels_unmatched") <- labels[is.na(index)]
    return(out)
  }

  label_top <- as.integer(label_top)[[1]]
  if (length(label_top) != 1L || is.na(label_top) ||
      label_top < 0L || label_top * 2L > max_labels) {
    stop(sprintf("'label_top' must be between 0 and %d", max_labels %/% 2L),
         call. = FALSE)
  }
  sig <- df[df$group != "NS", , drop = FALSE]
  if (!nrow(sig) || label_top == 0L) {
    out <- sig[0L, , drop = FALSE]
    attr(out, "labels_unmatched") <- character(0)
    return(out)
  }
  # Label the tails, not the smallest p-values: the most negative effects
  # among the significant points and the most positive ones. A p-value
  # ranking buries the direction story in the middle of the cloud.
  # Each side draws from its own direction: when one tail has fewer hits
  # than `label_top` it labels those and stops, instead of borrowing
  # points from the other side to fill the quota.
  # (reference: DROMA_R plotMetaVolcano, top_label_each)
  up <- sig[sig$group == "Up", , drop = FALSE]
  down <- sig[sig$group == "Down", , drop = FALSE]
  tails <- rbind(
    utils::head(down[order(down$effect_size), , drop = FALSE], label_top),
    utils::head(up[order(-up$effect_size), , drop = FALSE], label_top)
  )
  # A feature measured twice could reach the same tail twice; one row per
  # feature keeps one label and one ring.
  tails <- tails[!duplicated(tails$feature_id), , drop = FALSE]
  attr(tails, "labels_unmatched") <- character(0)
  tails
}

#' Volcano plot of a batch screen
#'
#' @param x A result of [batchFindSignificantFeatures()] or its `$data`.
#' @param p_threshold,effect_threshold Significance and effect cutoffs drawn
#'   on the plot.
#' @param label_top Number of most extreme hits to label **per direction**
#'   (the most positive effects among the significant, and the most
#'   negative). Fewer significant points label them all. At most 10, so a
#'   figure never carries more than 20 automatic labels.
#' @param labels Optional feature ids to label instead of the automatic
#'   tails, e.g. the genes a reader wants to follow across figures. At most
#'   20. A name that the screen did not test is reported back on the plot's
#'   `"labels_unmatched"` attribute and drawn nowhere; a tested feature that
#'   did not pass the thresholds is labelled like any other (the point keeps
#'   its own colour, so the reader can see it is not a hit).
#' @param title Plot title.
#' @param surface `"light"`, `"dark"` or `"card"`; see [plotCorrelation()].
#' @param use_q Use `q_value` for the vertical axis and significance cutoff.
#' @param point_size Size of a point, in mm. The browser figure keeps the
#'   default; a manuscript panel at 17 pt type and a wider page can raise it.
#' @param label_size Size of a gene label, in mm. Same reasoning as
#'   `point_size`.
#' @return A ggplot object. Its data carries `q_value` (when the table has
#'   one), the plotted value (`log_p` or `log_q`) and a `labelled` column.
#' @export
plotMetaVolcano <- function(x, p_threshold = 0.05, effect_threshold = 0,
                            label_top = 5, labels = NULL,
                            title = "Drug-omic screen",
                            surface = c("light", "dark", "card"), use_q = FALSE,
                            point_size = 2.3, label_size = 3.4) {
  surface <- match.arg(surface)
  pal <- .dromas_surface(surface)
  event <- FALSE
  unit <- "features"
  if (is.list(x) && !is.data.frame(x)) {
    event <- any(x$feature_type %in% .dromas_event_types)
    if (identical(x$direction, "drugs")) unit <- "drugs"
    x <- x$data
  }
  if (is.null(x) || nrow(x) == 0L) {
    stop("plotMetaVolcano() needs a non-empty screening table", call. = FALSE)
  }
  statistic <- if (isTRUE(use_q)) "q" else "p"
  value_column <- paste0(statistic, "_value")
  log_column <- paste0("log_", statistic)
  if (!value_column %in% names(x)) {
    stop("plotMetaVolcano() needs a ", value_column, " column", call. = FALSE)
  }

  df <- data.frame(
    feature_id = x$feature_id,
    effect_size = x$effect_size,
    p_value = x$p_value,
    stringsAsFactors = FALSE
  )
  # The screen's own FDR travels with the figure: a reader who downloads the
  # table behind it should not have to re-derive q from an invisible test set.
  if (!is.null(x$q_value)) df$q_value <- as.numeric(x$q_value)
  df <- df[is.finite(df$effect_size) & is.finite(df[[value_column]]) &
             df[[value_column]] >= 0, , drop = FALSE]
  values <- df[[value_column]]
  df[[log_column]] <- -log10(pmax(values, .Machine$double.xmin))
  passes <- values <= p_threshold
  df$group <- ifelse(
    passes & df$effect_size >= effect_threshold, "Up",
    ifelse(passes & df$effect_size <= -effect_threshold,
           "Down", "NS"))
  df$group <- factor(df$group, levels = c("Up", "Down", "NS"))
  n_up <- sum(df$group == "Up")
  n_down <- sum(df$group == "Down")

  labelled <- .dromas_volcano_labels(df, label_top = label_top,
                                     labels = labels)
  labels_unmatched <- attr(labelled, "labels_unmatched")
  df$labelled <- df$feature_id %in% labelled$feature_id

  effect_note <- if (effect_threshold > 0) {
    sprintf(" & |%s| >= %.3g", if (event) "delta" else "rho", effect_threshold)
  } else {
    ""
  }

  ggplot2::ggplot(df, ggplot2::aes(x = .data$effect_size,
                                   y = .data[[log_column]])) +
    ggplot2::geom_point(ggplot2::aes(colour = .data$group),
                        alpha = 0.55, size = point_size) +
    ggplot2::scale_colour_manual(
      values = c(Up = pal[["up"]], Down = pal[["down"]], NS = pal[["ns"]]),
      guide = "none") +
    ggplot2::geom_vline(xintercept = c(-effect_threshold, effect_threshold),
                        linetype = "dashed", colour = pal[["muted"]],
                        linewidth = 0.4) +
    ggplot2::geom_hline(yintercept = -log10(max(p_threshold, .Machine$double.xmin)),
                        linetype = "dashed", colour = pal[["muted"]],
                        linewidth = 0.4) +
    # A hollow ring around each labelled point: it separates the annotated
    # hits from the unlabelled cloud without changing the fill that encodes
    # direction.
    ggplot2::geom_point(
      data = labelled,
      shape = 21, fill = NA, colour = pal[["ring"]], stroke = 0.7,
      size = max(3.6, point_size * 1.5),
      show.legend = FALSE
    ) +
    ggrepel::geom_text_repel(
      data = labelled,
      ggplot2::aes(label = .data$feature_id),
      size = label_size, colour = pal[["text"]], seed = 1L, force = 8,
      max.overlaps = 20, box.padding = 0.45, point.padding = 0.3,
      min.segment.length = 0.5, segment.colour = pal[["muted"]],
      segment.size = 0.3) +
    ggplot2::labs(x = if (event) "Effect size (Cliff's delta)" else "Effect size (Spearman rho)",
                  y = if (isTRUE(use_q)) expression(-log[10](q)) else expression(-log[10](p)),
                  title = title,
                  subtitle = sprintf("%d %s · %d up, %d down pass %s <= %.3g%s",
                                     nrow(df), unit, n_up, n_down, statistic, p_threshold,
                                     effect_note)) +
    .dromas_theme(surface = surface) -> plot

  # A name the screen did not test cannot be drawn, so the caller has to be
  # able to say which ones those were instead of letting them vanish.
  attr(plot, "labels_unmatched") <- labels_unmatched
  plot
}

#' ROC curve for clinical response classification
#'
#' @param x A result of [analyzeClinicalDrugResponse()] or a list with `fpr`,
#'   `tpr` and `auc`.
#' @param title Plot title.
#' @return A ggplot object.
#' @export
plotClinicalDrugResponseRoc <- function(x, title = "Clinical response ROC") {
  roc <- if (is.list(x) && !is.null(x$roc)) x$roc else x
  auc <- if (!is.null(x$roc_auc)) x$roc_auc else roc$auc
  df <- data.frame(FPR = roc$fpr, TPR = roc$tpr)

  ggplot2::ggplot(df, ggplot2::aes(x = .data$FPR, y = .data$TPR)) +
    ggplot2::geom_abline(slope = 1, intercept = 0, linetype = "dashed",
                         colour = "grey60") +
    ggplot2::geom_step(direction = "hv", colour = "#B23A48",
                       linewidth = 1) +
    ggplot2::coord_equal() +
    ggplot2::labs(
      x = "False positive rate", y = "True positive rate",
      title = title,
      subtitle = if (is.list(x) && !is.null(x$merged_roc_auc)) {
        # this curve ranks raw pooled values; the pooled AUC headline comes
        # from the per-cohort meta-analysis instead
        sprintf("raw-pool AUC = %.3f (cohort-confounded); pooled AUC = %.3f",
                x$merged_roc_auc, auc)
      } else {
        sprintf("AUC = %.3f, n = %d", auc, nrow(df) - 1L)
      }
    ) +
    .dromas_theme()
}

#' Forest plot of per-cohort discrimination with the pooled estimate
#'
#' One row per cohort: its AUC with a 95% CI (Hanley-McNeil standard error,
#' logit scale) sized by inverse-variance weight, plus the meta-pooled AUC as an
#' open diamond. The dashed line at 0.5 is "no discrimination".
#'
#' @param x A result of [analyzeClinicalDrugResponse()].
#' @param title Plot title.
#' @return A ggplot object.
#' @export
plotClinicalAucForest <- function(x, title = "Discrimination by cohort") {
  stats <- x$data
  if (is.null(stats) || nrow(stats) == 0L) {
    stop("plotClinicalAucForest() needs per-cohort results", call. = FALSE)
  }
  a <- pmin(pmax(stats$auc, 0.02), 0.98)
  se <- .dromas_auc_se(stats$auc, stats$n_response, stats$n_non_response)
  se_logit <- se / (a * (1 - a))
  z <- qlogis(a)
  df <- data.frame(
    study = stats$cohort,
    auc = stats$auc,
    ci_lower = plogis(z - 1.96 * se_logit),
    ci_upper = plogis(z + 1.96 * se_logit),
    n = stats$n_samples,
    stringsAsFactors = FALSE
  )
  w <- 1 / pmax(se_logit^2, .Machine$double.eps)
  df$weight <- 100 * w / sum(w)
  df$size <- 1.6 + 2.6 * df$weight / max(df$weight)
  df$study <- factor(df$study, levels = rev(df$study))

  meta <- x$auc_meta
  p <- ggplot2::ggplot(df, ggplot2::aes(y = .data$study)) +
    ggplot2::geom_vline(xintercept = 0.5, linetype = "dashed",
                        colour = "grey50") +
    ggplot2::geom_errorbar(
      ggplot2::aes(xmin = .data$ci_lower, xmax = .data$ci_upper),
      orientation = "y", width = 0.15, colour = "grey35"
    ) +
    ggplot2::geom_point(ggplot2::aes(x = .data$auc, size = .data$size),
                        colour = "#2C6E9B") +
    ggplot2::scale_size_identity() +
    ggplot2::scale_x_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.25))

  if (!is.null(meta) && is.finite(meta$effect_size)) {
    pooled <- data.frame(
      study = "Pooled",
      auc = meta$effect_size,
      ci_lower = if (is.finite(meta$ci_lower)) meta$ci_lower else meta$effect_size,
      ci_upper = if (is.finite(meta$ci_upper)) meta$ci_upper else meta$effect_size
    )
    p <- p +
      ggplot2::geom_point(data = pooled, ggplot2::aes(x = .data$auc),
                          shape = 23, size = 3.4, fill = "#B23A48") +
      ggplot2::geom_errorbar(
        data = pooled,
        ggplot2::aes(xmin = .data$ci_lower, xmax = .data$ci_upper),
        orientation = "y", width = 0.12, colour = "#B23A48", linewidth = 0.9
      )
  }

  subtitle <- if (!is.null(meta)) {
    sprintf("pooled AUROC = %.3f%s (%d cohort%s)",
            meta$effect_size,
            if (is.finite(meta$ci_lower)) {
              sprintf(", 95%% CI %.3f-%.3f", meta$ci_lower, meta$ci_upper)
            } else "",
            meta$n_datasets,
            if (identical(meta$n_datasets, 1L)) "" else "s")
  } else {
    ""
  }

  p + ggplot2::labs(x = "AUROC (expression vs response)", y = NULL,
                    title = title, subtitle = subtitle) +
    .dromas_theme()
}

#' Per-cohort panels of expression by response
#'
#' One small box plot per cohort on a shared response axis, so several datasets
#' can be read side by side. Each panel carries its own AUROC, Cliff's delta,
#' p-value and group sizes.
#'
#' @param x A result of [analyzeClinicalDrugResponse()].
#' @param title Plot title.
#' @return A ggplot object, or `NULL` when the result carries no sample-level
#'   values.
#' @export
plotClinicalCohorts <- function(x, title = "Expression by response, per cohort") {
  values <- x$cohort_values
  if (is.null(values) || nrow(values) == 0L) {
    return(NULL)
  }
  values$response <- factor(values$response,
                            levels = c("Non_response", "Response"),
                            labels = c("Non response", "Response"))
  stats <- x$data
  labels <- data.frame(
    cohort = stats$cohort,
    label = sprintf("AUROC %.2f\n\u03b4 %.2f (p %.2g)\nR %d / NR %d",
                    stats$auc, stats$effect_size, stats$p_value,
                    stats$n_response, stats$n_non_response),
    stringsAsFactors = FALSE
  )

  ggplot2::ggplot(values, ggplot2::aes(x = .data$response, y = .data$value,
                                       fill = .data$response)) +
    ggplot2::geom_boxplot(width = 0.55, outlier.shape = NA, alpha = 0.5,
                          colour = "grey30") +
    ggplot2::geom_jitter(width = 0.12, size = 0.9, alpha = 0.45,
                         colour = "grey25") +
    ggplot2::facet_wrap(~cohort, scales = "free_y") +
    ggplot2::geom_text(
      data = labels, inherit.aes = FALSE,
      ggplot2::aes(x = 1.5, y = Inf, label = .data$label),
      vjust = 1.2, size = 2.5, lineheight = 0.95, colour = "grey25"
    ) +
    ggplot2::scale_fill_manual(values = c("Non response" = "#6C8EBF",
                                          "Response" = "#B23A48"),
                               guide = "none") +
    ggplot2::labs(x = NULL, y = "Expression (log2)", title = title) +
    .dromas_theme()
}

#' Box plot comparing responders and non-responders
#'
#' @param x A result of [analyzeClinicalDrugResponse()] or a numeric vector of
#'   non-responder values.
#' @param yes Responder values when `x` is a numeric vector.
#' @param group_labels Labels for the two groups.
#' @param y_label Axis label.
#' @param title Plot title.
#' @return A ggplot object.
#' @export
plotGroupComparison <- function(x, yes = NULL,
                                group_labels = c("Non response", "Response"),
                                y_label = "Expression",
                                title = "Clinical response") {
  if (is.list(x) && !is.null(x$merged)) {
    no <- x$merged$non_response
    yes <- x$merged$response
  } else if (is.list(x) && !is.null(x$non_response)) {
    no <- x$non_response
    yes <- x$response
  } else {
    no <- x
  }
  if (is.null(yes)) {
    stop("plotGroupComparison() needs two groups", call. = FALSE)
  }

  df <- data.frame(
    group = factor(
      c(rep(group_labels[[1]], length(no)), rep(group_labels[[2]], length(yes))),
      levels = group_labels
    ),
    value = c(as.numeric(no), as.numeric(yes))
  )
  df <- df[is.finite(df$value), , drop = FALSE]
  test <- suppressWarnings(stats::wilcox.test(
    df$value[df$group == group_labels[[2]]],
    df$value[df$group == group_labels[[1]]]
  ))

  ggplot2::ggplot(df, ggplot2::aes(x = .data$group, y = .data$value,
                                   fill = .data$group)) +
    ggplot2::geom_boxplot(width = 0.5, outlier.shape = NA, alpha = 0.5,
                          colour = "grey30") +
    ggplot2::geom_jitter(width = 0.12, size = 1.1, alpha = 0.5,
                         colour = "grey25") +
    ggplot2::scale_fill_manual(values = c("#6C8EBF", "#B23A48"),
                               guide = "none") +
    ggplot2::labs(x = NULL, y = y_label, title = title,
                  subtitle = sprintf("Wilcoxon p = %.3g", test$p.value)) +
    .dromas_theme()
}

#' Box plot comparing two groups (event vs no-record)
#'
#' Reference style (DROMA_R plotGroupComparison): box + jitter with the
#' Wilcoxon p-value in the subtitle.
#'
#' @param x A per-project result of [analyzeDrugEventPair()] (a list with
#'   `event_values` and `no_values`), or a numeric vector of no-event values.
#' @param event_values Event-group values when `x` is a numeric vector.
#' @param group_labels Labels for the two groups.
#' @param y_label Axis label.
#' @param title Plot title.
#' @param subtitle Extra subtitle text.
#' @param surface `"light"`, `"dark"` or `"card"`; see [plotCorrelation()].
#' @return A ggplot object.
#' @export
plotEventComparison <- function(x, event_values = NULL,
                                group_labels = c("No record", "Event"),
                                y_label = "Drug response",
                                title = "Event vs drug response",
                                subtitle = NULL,
                                surface = c("light", "dark", "card")) {
  surface <- match.arg(surface)
  pal <- .dromas_surface(surface)
  if (is.list(x)) {
    no <- x$no_values
    event_values <- x$event_values
  } else {
    no <- x
  }
  if (is.null(event_values) || is.null(no)) {
    stop("plotEventComparison() needs two groups", call. = FALSE)
  }

  df <- data.frame(
    group = factor(
      c(rep(group_labels[[1]], length(no)),
        rep(group_labels[[2]], length(event_values))),
      levels = group_labels
    ),
    value = c(as.numeric(no), as.numeric(event_values))
  )
  df <- df[is.finite(df$value), , drop = FALSE]
  test <- suppressWarnings(stats::wilcox.test(
    df$value[df$group == group_labels[[2]]],
    df$value[df$group == group_labels[[1]]]
  ))

  if (.dromas_is_card(surface)) {
    # Front page card: two columns with the points, half violin and mini
    # box of the static artwork; names and n counts below the panel.
    return(.dromas_hero_event_plot(
      df, y_label = y_label, groups = group_labels, surface = surface
    ))
  }

  ggplot2::ggplot(df, ggplot2::aes(x = .data$group, y = .data$value,
                                   fill = .data$group)) +
    ggplot2::geom_boxplot(width = 0.5, outlier.shape = NA, alpha = 0.5,
                          colour = pal[["box_line"]]) +
    ggplot2::geom_jitter(width = 0.12, size = 1.1, alpha = 0.5,
                         colour = pal[["jitter"]]) +
    ggplot2::scale_fill_manual(values = pal[["box_fill"]],
                               guide = "none") +
    ggplot2::labs(x = NULL, y = y_label, title = title,
                  subtitle = paste(c(
                    sprintf("Wilcoxon p = %.3g", test$p.value), subtitle
                  ), collapse = "\n")) +
    .dromas_theme(surface = surface)
}

#' Multi-panel event comparison grid
#'
#' One box-plot panel per project, in the style of [plotMultipleCorrelations()].
#'
#' @param pairs Named list of per-project event results.
#' @inheritParams plotEventComparison
#' @return A ggplot object.
#' @export
plotMultipleEventComparisons <- function(pairs, y_label = "Drug response",
                                         title = NULL,
                                         surface = c("light", "dark", "card")) {
  surface <- match.arg(surface)
  pal <- .dromas_surface(surface)
  parts <- lapply(names(pairs), function(nm) {
    p <- pairs[[nm]]
    sub <- sprintf("%s\nCliff's delta = %.3f, p = %.3g, n = %d+%d",
                   dromas_project_label(nm),
                   p$effect, if (is.finite(p$p_value)) p$p_value else NA,
                   p$n_event, p$n_no_event)
    df <- data.frame(
      group = factor(rep(c("No record", "Event"), c(p$n_no_event, p$n_event)),
                     levels = c("No record", "Event")),
      value = c(as.numeric(p$no_values), as.numeric(p$event_values))
    )
    df <- df[is.finite(df$value), , drop = FALSE]
    ggplot2::ggplot(df, ggplot2::aes(x = .data$group, y = .data$value,
                                     fill = .data$group)) +
      ggplot2::geom_boxplot(width = 0.5, outlier.shape = NA, alpha = 0.5,
                            colour = pal[["box_line"]]) +
      ggplot2::geom_jitter(width = 0.12, size = 0.9, alpha = 0.5,
                           colour = pal[["jitter"]]) +
      ggplot2::scale_fill_manual(values = pal[["box_fill"]],
                                 guide = "none") +
      ggplot2::labs(subtitle = sub) +
      .dromas_theme(compact = TRUE, surface = surface)
  })
  names(parts) <- names(pairs)

  plot <- patchwork::wrap_plots(parts)
  if (!is.null(title)) {
    plot <- plot + patchwork::plot_annotation(title = title)
  }
  plot & ggplot2::labs(y = y_label)
}

#' Faceted scatter plots for several datasets
#'
#' @param pairs Named list of `list(expression, drug)` pairs.
#' @param x_label,y_label Axis labels.
#' @param common_axes Share one x and y range across panels (default). Panel
#'   subtitles report Spearman rho, p and n when the values carry them.
#' @param nrow Number of panel rows; passed to [ggplot2::facet_wrap()].
#' @return A ggplot object.
#' @export
plotMultipleCorrelations <- function(pairs, x_label = "Expression",
                                     y_label = "Drug response",
                                     common_axes = TRUE, nrow = NULL,
                                     surface = c("light", "dark", "card")) {
  surface <- match.arg(surface)
  pal <- .dromas_surface(surface)
  df <- do.call(rbind, lapply(names(pairs), function(nm) {
    p <- pairs[[nm]]
    data.frame(dataset = nm,
               x = as.numeric(p$expression),
               y = as.numeric(p$drug),
               stringsAsFactors = FALSE)
  }))
  df <- df[is.finite(df$x) & is.finite(df$y), , drop = FALSE]

  # per-panel subtitle: rho / p / n when the pair carries a test result
  subtitles <- vapply(names(pairs), function(nm) {
    p <- pairs[[nm]]
    label <- dromas_project_label(nm)
    if (is.null(p$effect) || !is.finite(p$effect)) return(label)
    sprintf("%s\nrho = %.3f, p = %.3g, n = %d", label,
            p$effect, if (is.finite(p$p_value)) p$p_value else NA,
            p$n_samples)
  }, character(1))

  p <- ggplot2::ggplot(df, ggplot2::aes(x = .data$x, y = .data$y)) +
    ggplot2::geom_point(alpha = 0.45, size = 1, colour = pal[["point"]]) +
    ggplot2::geom_smooth(method = "lm", formula = y ~ x, se = FALSE,
                         colour = pal[["fit"]], linewidth = 0.7) +
    ggplot2::facet_wrap(
      ~dataset, scales = if (common_axes) "fixed" else "free",
      nrow = nrow,
      labeller = ggplot2::as_labeller(subtitles,
                                      default = function(x) x)
    ) +
    ggplot2::labs(x = x_label, y = y_label) +
    .dromas_theme(surface = surface)
  p
}

#' Multi-panel grid of drug x omic dataset combinations
#'
#' Panels are one drug-response dataset per row and one omics dataset per
#' column (the patchwork layout of the reference web app), with shared axes
#' and per-panel rho / p / n subtitles. Combinations that did not run are
#' shown as an empty panel with the reason, so the grid stays rectangular.
#'
#' @param x A result of [analyzeDrugOmicCross()] or [analyzeDrugOmicPair()].
#' @param x_label,y_label Axis labels.
#' @param title Plot title.
#' @return A ggplot object.
#' @export
plotCrossCombinationGrid <- function(x, x_label = "Feature value",
                                     y_label = "Drug response",
                                     title = "Drug x omic dataset combinations") {
  if (is.list(x) && !is.null(x$pairs)) {
    pairs <- x$pairs
    skipped <- if (!is.null(x$skipped)) x$skipped else NULL
  } else {
    stop("plotCrossCombinationGrid() needs an analyzeDrugOmicCross() result",
         call. = FALSE)
  }
  if (!length(pairs)) {
    stop("plotCrossCombinationGrid() needs at least one combination",
         call. = FALSE)
  }
  if (any(x$feature_type %in% .dromas_event_types)) {
    return(plotMultipleEventComparisons(pairs, y_label = y_label, title = title))
  }

  # Built once: the theme is the same object for every panel, and building it
  # (theme_bw() + theme()) costs more than the rest of a panel. With one
  # theme and patchwork adding the labels to all panels, nothing about the
  # picture depends on which panel the theme was first attached to.
  theme <- .dromas_theme(compact = TRUE)
  parts <- lapply(names(pairs), function(nm) {
    p <- pairs[[nm]]
    sub <- sprintf("rho = %.3f, p = %.3g, n = %d", p$effect,
                   if (is.finite(p$p_value)) p$p_value else NA,
                   p$n_samples)
    df <- data.frame(x = as.numeric(p$expression), y = as.numeric(p$drug))
    ggplot2::ggplot(df, ggplot2::aes(x = .data$x, y = .data$y)) +
      ggplot2::geom_point(alpha = 0.45, size = 1, colour = "#2C6E9B") +
      ggplot2::geom_smooth(method = "lm", formula = y ~ x, se = FALSE,
                           colour = "#B23A48", linewidth = 0.7) +
      ggplot2::labs(subtitle = sub) +
      theme
  })
  names(parts) <- names(pairs)

  patchwork::wrap_plots(parts) +
    patchwork::plot_annotation(title = title) &
    ggplot2::labs(x = x_label, y = y_label)
}

#' Render a ggplot to a base64 image string
#'
#' One renderer for every delivery format. PNG is the on-screen default;
#' SVG and PDF are vector formats for papers and slides, where a rasterised
#' figure cannot be edited or scaled.
#'
#' @param plot A ggplot object.
#' @param format One of `"png"`, `"svg"` or `"pdf"`.
#' @param width,height Size in inches.
#' @param dpi Resolution (raster formats only; ignored by the vector ones).
#' @param bg Background colour, or `"transparent"` for a figure that sits
#'   on a coloured plate (the front page hero). The plot and panel
#'   backgrounds must be transparent as well, which is what
#'   [plotCorrelation()] and friends do for `surface = "dark"`.
#' @return A single base64-encoded file (no `data:` prefix), or `NULL` when
#'   `plot` is `NULL`.
#' @export
dromas_to_base64 <- function(plot, format = c("png", "svg", "pdf"),
                             width = 7, height = 5, dpi = 150, bg = "white") {
  if (is.null(plot)) {
    return(NULL)
  }
  format <- match.arg(format)
  file <- tempfile(fileext = paste0(".", format))
  on.exit(unlink(file), add = TRUE)
  # The default pdf() device writes single-byte text, so a Greek delta or a
  # CJK label in a subtitle turns into a "conversion failure" blank.
  # cairo_pdf embeds UTF-8 fonts; fall back only when cairo is absent.
  device <- if (identical(format, "pdf") && capabilities("cairo")) {
    grDevices::cairo_pdf
  } else {
    NULL
  }
  ggplot2::ggsave(file, plot = plot, width = width, height = height,
                  dpi = dpi, units = "in", bg = bg, device = device)
  base64enc::base64encode(file)
}

#' Render a ggplot to a base64 PNG string
#'
#' @param plot A ggplot object.
#' @param width,height Size in inches.
#' @param dpi Resolution.
#' @param bg Background colour; see [dromas_to_base64()].
#' @return A single base64-encoded PNG string (no `data:` prefix).
#' @export
dromas_to_png_base64 <- function(plot, width = 7, height = 5, dpi = 150,
                                 bg = "white") {
  dromas_to_base64(plot, format = "png", width = width, height = height,
                   dpi = dpi, bg = bg)
}

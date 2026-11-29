# R/plotdata.R — the data behind a figure, for download
#
# Every figure the API returns can be downloaded as a file (PNG, SVG, PDF)
# and as the numbers it was drawn from. The numbers come from the plot
# object itself rather than from a second query: ggplot keeps the data
# frame it was built from, so the download is by construction the same
# table the figure shows. A second loader could drift from the plot.

#' Validate an image format
#'
#' One name per delivery format, checked at the API edge so an unknown
#' value is a 400 rather than a failed render deep inside ggsave.
#' @noRd
.droma_check_format <- function(format) {
  format <- as.character(format)[[1]]
  if (!format %in% c("png", "svg", "pdf")) {
    stop("'format' must be 'png', 'svg' or 'pdf'", call. = FALSE)
  }
  format
}

#' Attach the source table to a figure
#'
#' Some figures are built from several panels (the self-drawn UpSet plots)
#' or draw a table that is not the panel data (the coverage matrix draws a
#' subset per layer). Such a figure states its downloadable table here, so
#' [droma_plot_data()] returns that table rather than guessing.
#'
#' @param plot A ggplot or patchwork object.
#' @param data A data frame, or `NULL` to leave the figure unchanged.
#' @return The figure, with the table attached as the `"droma_data"`
#'   attribute.
#' @noRd
.droma_with_data <- function(plot, data) {
  if (!is.null(plot) && is.data.frame(data)) {
    attr(plot, "droma_data") <- data
  }
  plot
}

#' The data a figure was drawn from
#'
#' Extracts the data frame behind a ggplot object so a user can download
#' the numbers behind a figure. A plain ggplot exposes its data in
#' `$data`; a figure that states its table with [droma_plot_data()] wins
#' over that default.
#'
#' Factors are turned into characters (a factor level is an ordering, not
#' a value) and row names are dropped, so the result is what a CSV should
#' hold.
#'
#' @param plot A ggplot or patchwork object.
#' @return A data frame, or `NULL` when the figure carries no data.
#' @export
droma_plot_data <- function(plot) {
  if (is.null(plot)) {
    return(NULL)
  }
  stated <- attr(plot, "droma_data", exact = TRUE)
  if (is.data.frame(stated)) {
    return(.droma_clean_plot_data(stated))
  }
  frame <- .droma_plot_data_frame(plot)
  if (is.null(frame)) {
    return(NULL)
  }
  .droma_clean_plot_data(frame)
}

#' Normalise a plot's data frame for export
#' @noRd
.droma_clean_plot_data <- function(frame) {
  if (!is.data.frame(frame) || !nrow(frame)) {
    return(NULL)
  }
  keep <- vapply(frame, function(column) {
    !is.list(column) && !is.matrix(column)
  }, logical(1))
  frame <- frame[, keep, drop = FALSE]
  if (!nrow(frame) || !ncol(frame)) {
    return(NULL)
  }
  for (name in names(frame)) {
    if (is.factor(frame[[name]])) {
      frame[[name]] <- as.character(frame[[name]])
    }
  }
  rownames(frame) <- NULL
  frame
}

#' Locate the data frame behind a plot object
#' @noRd
.droma_plot_data_frame <- function(plot) {
  if (inherits(plot, "patchwork")) {
    panels <- plot$patches$plots
    for (panel in panels) {
      frame <- .droma_plot_data_frame(panel)
      if (!is.null(frame)) {
        return(frame)
      }
    }
    return(NULL)
  }
  if (is.data.frame(plot$data)) {
    return(plot$data)
  }
  NULL
}

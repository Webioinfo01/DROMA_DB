# The page asks for the same screen three times: once to show it, once for
# the table behind the figure (a CSV download), and once per export format.
# Running the screen again is already answered by .droma_screen_cache in
# api.R, which keeps the screened table across threshold moves; what every
# one of those requests still paid for was redrawing the figure and
# rebuilding the table behind it. This keep holds the drawn answer -- the
# figure and its table -- for the last few screens, so the repeats are
# served without redrawing. Same contract as the task store: keyed by the
# database, so a rebuilt database is picked up by restarting the API.
#
# The key tells the two apart: it covers everything that shapes the drawn
# answer, which is every parameter except the two delivery knobs. `plot_data`
# chooses whether the table behind the figure travels with it, and `format`
# chooses how the same figure is rendered. Everything else -- the screen's
# parameters, and `top_n` and `surface`, which cap the rows and colour the
# figure -- is part of it, so a request that differs in any of them redraws.
.droma_batch_keep <- new.env(parent = emptyenv())
.droma_batch_keep_state <- new.env(parent = emptyenv())
.droma_batch_keep_state$order <- character(0)
.droma_batch_keep_state$hit <- 0L
.droma_batch_keep_state$miss <- 0L
.droma_batch_keep_state$renders <- 0L
.droma_batch_keep_limit <- 4L

.droma_batch_keep_key <- function(con, params) {
  # everything that changes the answer, in a stable order; only the delivery
  # knobs (plot_data, format) are left out. Hash the structured values: an id
  # can contain a comma, so a comma-joined string can give two requests one
  # key (and the first request's screen to the second).
  fields <- sort(setdiff(names(params), c("plot_data", "format")))
  values <- lapply(params[fields], function(value) {
    unname(as.character(unlist(value, use.names = FALSE)))
  })
  rlang::hash(list(database = .droma_connection_key(con),
                   fields = fields, values = values))
}

.droma_batch_keep_get <- function(con, params) {
  key <- .droma_batch_keep_key(con, params)
  hit <- get0(key, envir = .droma_batch_keep)
  if (!is.null(hit)) {
    .droma_batch_keep_state$hit <- .droma_batch_keep_state$hit + 1L
    .droma_batch_keep_state$order <- c(
      .droma_batch_keep_state$order[.droma_batch_keep_state$order != key], key)
    return(hit)
  }
  .droma_batch_keep_state$miss <- .droma_batch_keep_state$miss + 1L
  NULL
}

.droma_batch_keep_put <- function(con, params, value) {
  key <- .droma_batch_keep_key(con, params)
  assign(key, value, envir = .droma_batch_keep)
  .droma_batch_keep_state$order <- c(
    .droma_batch_keep_state$order[.droma_batch_keep_state$order != key], key)
  while (length(.droma_batch_keep_state$order) > .droma_batch_keep_limit) {
    rm(list = .droma_batch_keep_state$order[[1]], envir = .droma_batch_keep)
    .droma_batch_keep_state$order <- .droma_batch_keep_state$order[-1]
  }
  invisible(value)
}

#' Forget every kept batch screen
#'
#' The counters go back to zero with them, the way
#' [.droma_matrix_cache_disable()] resets the matrix cache's counters: the
#' numbers then describe the screens run since the last clear.
#'
#' @return Invisibly the number of entries dropped.
#' @keywords internal
#' @noRd
.droma_batch_keep_clear <- function() {
  n <- length(.droma_batch_keep_state$order)
  if (n) rm(list = .droma_batch_keep_state$order, envir = .droma_batch_keep)
  .droma_batch_keep_state$order <- character(0)
  .droma_batch_keep_state$hit <- 0L
  .droma_batch_keep_state$miss <- 0L
  .droma_batch_keep_state$renders <- 0L
  invisible(n)
}

#' Hit and miss counters since the keep was last cleared
#'
#' @return A list with `hit`, `miss` and `held`.
#' @keywords internal
#' @noRd
.droma_batch_keep_stats <- function() {
  list(hit = .droma_batch_keep_state$hit, miss = .droma_batch_keep_state$miss,
       held = length(.droma_batch_keep_state$order),
       renders = .droma_batch_keep_state$renders)
}

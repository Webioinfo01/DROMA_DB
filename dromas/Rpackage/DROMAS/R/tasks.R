# R/tasks.R — long requests cut into slices for the API process
#
# The API is one R process, and R runs one thing at a time. A default
# advanced screen is about 20 s; while it ran, every other request to the
# process waited that long, /api/health included. The work is therefore cut
# into slices, and between two slices the process goes back to the event
# loop (httpuv, through later) and answers whatever is waiting.
#
# What another request waits for is the longest slice, so the cuts sit where
# the work is naturally chunky:
#
#   loading     one whole table per slice. A cold read of the widest table
#               is the longest slice (3.7-6 s here, more when the machine
#               is busy). Cutting inside a table would need the read to
#               resume mid-way, which was left out on purpose.
#   computing   one block of 4,000 rows of one combination per slice. While
#               a full screen ran, another request waited 0.30 s at the
#               median and 0.48 s at the 90th percentile. Preparing one
#               combination (its whole sub-matrix) is a single slice of
#               about half a second on an idle machine.
#   finishing   pooling, summarising and drawing the volcano: one slice of
#               2.5-5 s that cannot be cut, because it needs every
#               combination at once.
#
# Those numbers are from the default 17 x 12 screen over real HTTP while
# another session loaded the same laptop, so they are the pessimistic side.
#
# Nothing here runs in parallel. The same work takes the same CPU; it is
# only interleaved with the other requests, and it can be stopped between
# two slices.
#
# A task's record is an environment on purpose. A list is copied when it is
# taken out of the store, so an update to the copy is lost, the progress
# never advances and the loop that waits for it never ends.

.dromas_tasks <- new.env(parent = emptyenv())
.dromas_tasks_counter <- new.env(parent = emptyenv())
.dromas_tasks_counter$n <- 0L

# finished tasks kept for their results, most recent first
.dromas_tasks_keep <- function() 8L
# how long one slice may run before the process yields
.dromas_task_slice_seconds <- 0.1
# screen rows of statistics per slice: about 0.06 s on the heaviest combination
.dromas_task_block_rows <- function() 4000L

#' Clear every task
#' @keywords internal
#' @noRd
.dromas_tasks_clear <- function() {
  rm(list = ls(.dromas_tasks, all.names = TRUE), envir = .dromas_tasks)
  invisible(NULL)
}

# A task being stopped still holds the process until its next slice has
# pooled what it computed.
#' The ids of tasks that are queued or running
#' @keywords internal
#' @noRd
.dromas_tasks_active <- function() {
  ids <- character(0)
  for (id in ls(.dromas_tasks, all.names = TRUE)) {
    if (get(id, envir = .dromas_tasks)$status %in% c("queued", "running", "cancelling")) {
      ids <- c(ids, id)
    }
  }
  ids
}

#' The ids of every task still held
#' @keywords internal
#' @noRd
.dromas_tasks_all <- function() {
  ls(.dromas_tasks, all.names = TRUE)
}

# Kinds a task can run: the endpoint's handler, and how its work is cut.
.dromas_task_kinds <- function() {
  list(
    advanced = list(handler = dromas_api_batch_advanced, cursor = .dromas_advanced_cursor),
    cross = list(handler = dromas_api_cross, cursor = .dromas_cross_cursor)
  )
}

#' The cursor of a task: where its work stands and how to do the next slice
#'
#' A cursor is a list of functions over one environment. `plan()` is the
#' cheap part (which combinations, which columns); `slice()` does one slice
#' and returns `FALSE` when the work is over; `progress()` reports the
#' stage and how far it is; `finish()` builds the response.
#' @keywords internal
#' @noRd
.dromas_task_new_cursor <- function(kind, params, con, cancel = NULL) {
  if (identical(kind, "advanced")) {
    .dromas_advanced_cursor(con, params, cancel)
  } else {
    .dromas_cross_cursor(con, params, cancel)
  }
}

#' Submit a long request as a task
#'
#' One task runs at a time: the process has one core for this work, and two
#' tasks would only halve each other. A submit with the same kind and body
#' as the task in flight returns that task's id, so a page that re-submits
#' (a reload, a second tab) attaches to the work instead of queueing a twin.
#' A different request while one runs is refused: the caller is told which
#' task holds the process.
#' @param kind `"advanced"` or `"cross"`: the screen to run.
#' @param params The body the synchronous endpoint takes.
#' @param con A read-only connection.
#' @param schedule Function that runs its argument later, on the event loop
#'   (`later::later` in the API process; the tests call the slices by hand).
#' @param on_progress Optional `function(status)`, called after every slice
#'   with what [.dromas_task_status()] returns.
#' @return The task id.
#' @keywords internal
#' @noRd
.dromas_task_submit <- function(kind, params, con, schedule = NULL,
                                on_progress = NULL) {
  kinds <- names(.dromas_task_kinds())
  if (!kind %in% kinds) {
    stop("A task can run one of: ", paste(kinds, collapse = ", "), call. = FALSE)
  }
  active <- .dromas_tasks_active()
  if (length(active)) {
    running <- .dromas_task_get(active[[1]])
    if (identical(running$kind, kind) && identical(running$params, params)) {
      return(running$id)
    }
    stop(structure(list(message = sprintf("Another %s screen is already running (%s)", running$kind, running$id),
                        call = NULL, task_id = running$id),
                   class = c("dromas_task_busy", "error", "condition")))
  }
  .dromas_tasks_counter$n <- .dromas_tasks_counter$n + 1L
  id <- sprintf("%s-%06d", format(Sys.time(), "%Y%m%d%H%M%S"), .dromas_tasks_counter$n)
  task <- new.env(parent = emptyenv())
  task$id <- id
  task$kind <- kind
  task$params <- params
  task$status <- "queued"
  task$stage <- "loading"
  task$done <- 0
  task$total <- 1
  task$unit <- ""
  task$result <- NULL
  task$volcano <- NULL
  task$message <- NULL
  task$cursor <- NULL
  task$con <- con
  task$on_progress <- on_progress
  task$created <- Sys.time()
  task$cancelled <- FALSE
  assign(id, task, envir = .dromas_tasks)
  task$schedule <- schedule
  if (!is.null(schedule)) schedule(function() .dromas_task_run(task))
  id
}

# After a task is over, nothing will run another of its slices. Its cursor
# holds the screen matrices it worked on (a full advanced screen reads about
# 700 MB), and a finished task is kept for its result, so the cursor would
# keep that memory for as long as the result is kept. The result and the
# figure it drew are what the store holds; the cursor is let go.
.dromas_task_release <- function(task) {
  task$cursor <- NULL
  invisible(NULL)
}

#' Run a task's slices until it is finished, stopped or failing
#'
#' Between two slices the time is checked: once a slice has used about
#' [.dromas_task_slice_seconds], the rest is left for the next call, which
#' the task's `schedule` puts on the event loop.
#' @keywords internal
#' @noRd
.dromas_task_run <- function(task) {
  if (task$status %in% c("cancelled", "done", "error", "cancelling")) {
    if (task$cancelled && !identical(task$status, "cancelled")) {
      .dromas_task_finish_cancel(task)
    }
    return(invisible(NULL))
  }
  if (task$cancelled) { .dromas_task_finish_cancel(task); return(invisible(NULL)) }
  task$status <- "running"
  started <- proc.time()[["elapsed"]]
  tryCatch({
    if (is.null(task$cursor)) {
      task$cursor <- .dromas_task_new_cursor(
        task$kind, task$params, task$con,
        cancel = function() task$cancelled
      )
    }
    repeat {
      if (task$cancelled) { .dromas_task_finish_cancel(task); return(invisible(NULL)) }
      more <- task$cursor$slice()
      .dromas_task_record(task)
      # a stop that arrived while the slice was running: finish with what it
      # computed instead of treating the empty slice as a completed screen
      if (task$cancelled) { .dromas_task_finish_cancel(task); return(invisible(NULL)) }
      if (!is.null(task$on_progress)) task$on_progress(.dromas_task_status(task))
      if (!more) break
      if (proc.time()[["elapsed"]] - started > .dromas_task_slice_seconds) {
        if (!is.null(task$schedule)) {
          task$schedule(function() .dromas_task_run(task))
          return(invisible(NULL))
        }
      }
    }
    task$result <- task$cursor$finish()
    task$volcano <- task$cursor$volcano
    .dromas_task_release(task)
    if (isTRUE(task$result$cancelled)) task$status <- "cancelled" else task$status <- "done"
    task$finished <- Sys.time()
    .dromas_tasks_trim()
  }, error = function(e) {
    task$status <- "error"
    task$message <- conditionMessage(e)
    task$finished <- Sys.time()
    .dromas_task_release(task)
  })
  invisible(NULL)
}

# A cancelled task is finished with what it had computed: an advanced
# screen pools the combinations it completed.
.dromas_task_finish_cancel <- function(task) {
  tryCatch({
    if (is.null(task$cursor)) {
      task$result <- NULL
    } else {
      task$result <- task$cursor$finish(cancelled = TRUE)
      task$volcano <- task$cursor$volcano
    }
  }, error = function(e) { task$message <- conditionMessage(e) })
  task$status <- "cancelled"
  task$finished <- Sys.time()
  .dromas_task_release(task)
  invisible(NULL)
}

#' Run one slice of a task (the tests drive tasks by hand)
#' @return Whether more work remains.
#' @keywords internal
#' @noRd
.dromas_task_step <- function(task_or_id) {
  task <- .dromas_task_get(task_or_id)
  if (is.null(task) || task$status %in% c("done", "error", "cancelled")) return(FALSE)
  if (task$cancelled) { .dromas_task_finish_cancel(task); return(FALSE) }
  task$status <- "running"
  tryCatch({
    if (is.null(task$cursor)) {
      task$cursor <- .dromas_task_new_cursor(
        task$kind, task$params, task$con,
        cancel = function() task$cancelled
      )
    }
    more <- task$cursor$slice()
    .dromas_task_record(task)
    if (task$cancelled) { .dromas_task_finish_cancel(task); return(FALSE) }
    if (!is.null(task$on_progress)) task$on_progress(.dromas_task_status(task))
    if (!more) {
      task$result <- task$cursor$finish()
      task$volcano <- task$cursor$volcano
      task$status <- if (isTRUE(task$result$cancelled)) "cancelled" else "done"
      task$finished <- Sys.time()
      .dromas_task_release(task)
      .dromas_tasks_trim()
    }
  }, error = function(e) {
    task$status <- "error"
    task$message <- conditionMessage(e)
    task$finished <- Sys.time()
    .dromas_task_release(task)
    more <<- FALSE
  })
  more
}

#' Run a task to its end, slice by slice (without the event loop)
#' @keywords internal
#' @noRd
.dromas_task_run_to_end <- function(task_or_id) {
  task <- .dromas_task_get(task_or_id)
  if (is.null(task)) return(invisible(NULL))
  while (!task$status %in% c("done", "error", "cancelled")) .dromas_task_step(task)
  invisible(NULL)
}

# Copy the cursor's position into the task's record.
.dromas_task_record <- function(task) {
  info <- task$cursor$progress()
  task$stage <- info$stage; task$done <- info$done; task$total <- info$total
  task$unit <- info$unit
  invisible(NULL)
}

# After a stop, carry out what the cursor will do with the work it has.
.dromas_task_drain <- function(task_or_id) {
  task <- .dromas_task_get(task_or_id)
  if (!is.null(task)) .dromas_task_finish_cancel(task)
  invisible(NULL)
}

.dromas_task_get <- function(task_or_id) {
  id <- if (is.environment(task_or_id)) task_or_id$id else task_or_id
  if (id %in% ls(.dromas_tasks, all.names = TRUE)) get(id, envir = .dromas_tasks) else NULL
}

#' Stop a task
#'
#' Marks the task and returns at once: the pooling of what it computed is
#' done by its next slice, on the event loop, not inside this call. A task
#' that already finished is left as it is.
#' @return `TRUE` when there was a task to stop.
#' @keywords internal
#' @noRd
.dromas_task_cancel <- function(task_or_id) {
  task <- .dromas_task_get(task_or_id)
  if (is.null(task)) return(FALSE)
  if (task$status %in% c("done", "error", "cancelled", "cancelling")) return(FALSE)
  task$cancelled <- TRUE
  task$status <- "cancelling"
  TRUE
}

#' Where a task stands
#'
#' `cancelling` means the stop was asked for and the work computed so far is
#' not pooled yet: the result follows at the task's next slice, so a caller
#' that sees it waits for `cancelled`.
#' @return A list with `status` (`queued`, `running`, `cancelling`, `done`,
#'   `cancelled`, `error` or `missing`), `stage`, `done`, `total`, `unit`,
#'   and `message` for a failed one.
#' @keywords internal
#' @noRd
.dromas_task_status <- function(task_or_id) {
  task <- .dromas_task_get(task_or_id)
  if (is.null(task)) {
    return(list(status = "missing", stage = NULL, done = 0, total = 1, unit = "",
                progress = 0, message = NULL))
  }
  list(status = task$status,
       stage = task$stage, done = task$done,
       total = task$total, unit = task$unit,
       progress = if (task$total > 0) min(task$done / task$total, 1) else 1,
       message = task$message)
}

#' The response of a finished task, as the synchronous endpoint gives it
#'
#' `plot_data` adds the table behind the volcano, and `format` renders the
#' volcano again in that format, both from the figure the task kept, so a
#' download never runs the screen again.
#'
#' `p_threshold`, `effect_threshold`, `label_top`, `labels` and `use_q` control
#' the axis, hit selection and labels. Redraw from the saved screening table.
#' @return The response, or `NULL` while it is not finished.
#' @keywords internal
#' @noRd
.dromas_task_result <- function(task_or_id, plot_data = FALSE, format = NULL,
                                p_threshold = NULL, effect_threshold = NULL,
                                label_top = NULL, labels = NULL, use_q = NULL) {
  task <- .dromas_task_get(task_or_id)
  if (is.null(task) || !task$status %in% c("done", "cancelled")) return(NULL)
  out <- task$result
  volcano <- task$volcano
  retune <- !is.null(p_threshold) || !is.null(effect_threshold) ||
    !is.null(label_top) || !is.null(labels) || !is.null(use_q)
  if (retune && identical(out$mode, "advanced")) {
    out$use_q <- isTRUE(use_q %||% out$use_q)
  }
  if (retune && !is.null(volcano)) {
    drawn <- volcano$data
    p <- if (is.null(p_threshold)) {
      .dromas_param_num(task$params, "p_threshold", 0.05)
    } else p_threshold
    e <- if (is.null(effect_threshold)) {
      .dromas_param_num(task$params, "effect_threshold", 0)
    } else effect_threshold
    k <- if (is.null(label_top)) {
      .dromas_param_int(task$params, "label_top", 5L)
    } else label_top
    # A retune carries the whole label state when it carries `label_top`;
    # when it carries neither, the screen keeps the labels it was drawn with.
    lab <- if (is.null(labels) && is.null(label_top)) {
      .dromas_param_chr_vec(task$params, "labels")
    } else labels
    volcano <- plotMetaVolcano(list(data = drawn, feature_type = out$feature_type,
                                    direction = out$direction),
                               p_threshold = p, effect_threshold = e,
                               label_top = k, labels = lab,
                               title = volcano$labels$title, use_q = out$use_q)
    sig <- getSignificantFeatures(drawn, p_threshold = p,
                                  effect_threshold = e, n_samples_min = NULL,
                                  use_q = out$use_q)
    out$n_significant <- nrow(sig)
    out$n_significant_positive <- sum(sig$effect_size > 0, na.rm = TRUE)
    out$n_significant_negative <- sum(sig$effect_size < 0, na.rm = TRUE)
    retuned <- dromas_plot_data(volcano)
    out$n_labelled <- if (is.null(retuned)) 0L else sum(retuned$labelled)
    out$labels_unmatched <- as.list(attr(volcano, "labels_unmatched"))
  }
  # the figure travels beside the response, not in it
  attr(out, "volcano") <- NULL
  if (isTRUE(plot_data)) {
    out$plot_data <- if (is.null(volcano)) NULL else
      list(volcano = dromas_plot_data(volcano))
  }
  # A download asks for one format; a retune always has to redraw, and then
  # the PNG is the default the page shows.
  want <- if (retune) format %||% "png" else format
  if (!is.null(want)) {
    out$plots <- if (is.null(volcano)) NULL else
      list(volcano = dromas_to_base64(volcano, format = want,
                                      width = 8, height = 5.5))
  }
  out
}

# Keep only the last few finished tasks.
.dromas_tasks_trim <- function() {
  finished <- character(0)
  for (id in ls(.dromas_tasks, all.names = TRUE)) {
    task <- get(id, envir = .dromas_tasks)
    if (task$status %in% c("done", "cancelled", "error")) finished <- c(finished, id)
  }
  if (length(finished) > .dromas_tasks_keep()) {
    old <- finished[seq_len(length(finished) - .dromas_tasks_keep())]
    rm(list = old, envir = .dromas_tasks)
  }
  invisible(NULL)
}


# ---- cursors ----------------------------------------------------------------
#
# A cursor is where one screen stands between two slices. It owns the loops:
#
#   loading    one screen table per slice
#   computing  one block of rows of one combination per slice
#   finishing  pool, summarise, draw: not cut, it needs every combination
#
# Loading yields between tables, not inside one: the widest table takes
# about 3 s cold, and it is the only slice that long. Cutting inside a
# table would need the read to resume mid-way; a cold load is a row of 12
# such slices, and the gain was not worth that. Computing yields every
# block, about 0.06 s on the heaviest combination.

# Progress of one stage, counted in its own unit.
.dromas_cursor_report <- function(stage, done, total, unit) {
  list(stage = stage, done = done, total = total, unit = unit)
}

#' The cursor of an advanced screen
#' @keywords internal
#' @noRd
.dromas_advanced_cursor <- function(con, params, cancel = NULL) {
  self <- new.env(parent = emptyenv())
  self$cancel <- if (is.null(cancel)) function() FALSE else cancel
  self$stage <- "planning"
  self$report <- .dromas_cursor_report("planning", 0, 1, "")
  self$plan <- NULL
  self$setup <- NULL
  self$tables <- character(0)      # screen tables to read, in order
  self$preloaded <- list()         # project -> source, read already
  self$combos <- NULL              # combinations to compute
  self$next_combo <- 1L
  self$next_block <- 1L
  self$prep <- NULL                # the combination being computed, prepared
  self$blocks <- NULL               # ... and how many blocks it has
  self$parts <- list()             # statistics per block
  self$work <- numeric(0)          # cells per combination
  self$cells_done <- 0
  self$stopped <- FALSE
  self$finished_with <- NULL
  self$volcano <- NULL

  self$plan_now <- function() {
    self$plan <- .dromas_advanced_plan(con, params)
    # tables that have a combination to compute and a column to read
    alive <- Filter(function(k) is.null(k$problem), self$plan$cross$combos)
    self$combos <- alive
    self$tables <- intersect(self$plan$cross$screen_projects,
                             unique(vapply(alive, function(k) k$screen_project, character(1))))
    self$tables <- Filter(function(p) {
      cols <- self$plan$cross$screen_samples[[p]]
      !is.character(cols) || length(cols) > 0L
    }, self$tables)
  }

  # one slice: a table read, a block of statistics, or nothing left
  self$slice <- function() {
    if (!is.null(self$finished_with)) return(FALSE)
    # A stop during loading must not read the next table: the matrices are
    # the expensive part of a cold screen, and the request is already over.
    if (isTRUE(self$cancel())) return(FALSE)
    if (is.null(self$plan)) self$plan_now()

    if (length(self$preloaded) < length(self$tables)) {
      self$stage <- "loading"
      project <- self$tables[[length(self$preloaded) + 1L]]
      self$preloaded[[project]] <- .dromas_cross_read_screen(self$plan$cross, project)
      self$report <- .dromas_cursor_report(
        "loading", length(self$preloaded), length(self$tables), "tables"
      )
      return(TRUE)
    }

    if (is.null(self$setup)) {
      self$setup <- .dromas_cross_load(self$plan$cross, preloaded = self$preloaded)
      self$combos <- Filter(function(k) is.null(k$problem), self$setup$combos)
      self$work <- vapply(self$combos, function(k) {
        as.numeric(nrow(self$setup$screen_sources[[k$screen_project]]$values)) *
          length(k[["a"]])
      }, numeric(1))
    }
    if (self$next_combo > length(self$combos)) {
      self$stage <- "finishing"
      self$report <- .dromas_cursor_report("finishing", 1, 1, "")
      return(FALSE)
    }

    # statistics of the next block of the combination being computed. A
    # combination is prepared once (the expensive part: its whole
    # sub-matrix), and its blocks are then taken one per slice.
    self$stage <- "computing"
    combo <- self$combos[[self$next_combo]]
    if (is.null(self$prep)) {
      self$prep <- .dromas_cross_combo_prepare(
        self$setup, combo, .dromas_task_block_rows()
      )
      self$blocks <- if (is.null(self$prep)) 0L else length(self$prep$blocks)
    }
    work <- self$work[[self$next_combo]]
    if (self$blocks == 0L) {
      # nothing to test in this combination: its work is over with this slice
      self$cells_done <- self$cells_done + work
      self$advance_combo()
    } else {
      part <- .dromas_cross_block_stats(
        combo, self$prep, self$prep$blocks[[self$next_block]]
      )
      if (!is.null(part)) self$parts[[length(self$parts) + 1L]] <- part
      # the work of a combination is spread evenly over its blocks, so the
      # bar moves with every block and ends exactly at the total
      self$cells_done <- self$cells_done + work / self$blocks
      self$next_block <- self$next_block + 1L
      if (self$next_block > self$blocks) self$advance_combo()
    }
    self$report <- .dromas_cursor_report(
      "computing", min(self$cells_done, sum(self$work)), sum(self$work), "cells"
    )
    TRUE
  }

  self$advance_combo <- function() {
    self$next_combo <- self$next_combo + 1L
    self$next_block <- 1L
    self$prep <- NULL
    self$blocks <- NULL
  }

  self$progress <- function() self$report

  # The response. With `cancelled`, the combinations computed so far are
  # pooled and the rest is reported as not computed. A stop before any table
  # was loaded is answered from the plan alone; loading the remaining tables
  # just to say that nothing was screened would make the stop wait for the
  # work it cancelled.
  self$finish <- function(cancelled = FALSE) {
    if (!is.null(self$finished_with)) return(self$finished_with)
    if (is.null(self$plan)) self$plan_now()
    if (is.null(self$setup) && cancelled) {
      setup <- list(
        direction = self$plan$cross$direction,
        combos = self$plan$cross$combos,
        anchor_sources = list(), screen_sources = list(),
        min_samples = self$plan$cross$min_samples
      )
      stats <- .dromas_cross_stats(setup, list())
      pending <- vapply(
        Filter(function(k) is.null(k$problem), setup$combos),
        function(k) k$key, character(1)
      )
      attr(stats, "cancelled") <- TRUE
      attr(stats, "finished") <- character(0)
      attr(stats, "pending") <- pending
      self$stage <- "done"
      res <- .dromas_advanced_assemble(
        setup, stats, adjust_method = self$plan$adjust_method,
        feature_type = self$plan$feature_type, metric = self$plan$metric,
        feature_match = self$plan$feature_match,
        feature_skipped = self$plan$feature_skipped
      )
      self$finished_with <- .dromas_api_batch_advanced_format(res, params)
      self$volcano <- attr(self$finished_with, "volcano")
      return(self$finished_with)
    }
    if (is.null(self$setup)) {
      self$setup <- .dromas_cross_load(self$plan$cross, preloaded = self$preloaded)
    }
    parts <- Filter(Negate(is.null), self$parts)
    stats <- if (length(parts)) do.call(rbind, parts) else .dromas_cross_stats(self$setup, list())
    # a combination is computed when the cursor has moved past it
    computed <- min(self$next_combo - 1L, length(self$combos))
    if (cancelled || computed < length(self$combos)) {
      # the statistics frame says what is missing, the way a cancelled
      # .dromas_cross_stats() does
      attr(stats, "cancelled") <- TRUE
      attr(stats, "finished") <- vapply(
        self$combos[seq_len(computed)], function(k) k$key, character(1))
      # seq.int(N + 1, N) counts backwards when the last combination has
      # just finished; a stop at that point has no pending work.
      pending <- if (computed < length(self$combos)) {
        seq.int(computed + 1L, length(self$combos))
      } else {
        integer(0)
      }
      attr(stats, "pending") <- vapply(
        self$combos[pending], function(k) k$key, character(1))
    }
    self$stage <- "done"
    res <- .dromas_advanced_assemble(
      self$setup, stats, adjust_method = self$plan$adjust_method,
      feature_type = self$plan$feature_type, metric = self$plan$metric,
      feature_match = self$plan$feature_match,
      feature_skipped = self$plan$feature_skipped
    )
    self$finished_with <- .dromas_api_batch_advanced_format(res, params)
    # the figure is kept so that a download (CSV, SVG, PDF) is served from
    # this task instead of running the screen again
    self$volcano <- attr(self$finished_with, "volcano")
    self$finished_with
  }

  self
}

#' The cursor of a cross screen
#'
#' A cross screen is short: under a second of statistics on one feature
#' across every combination, then about two seconds drawing the panels.
#' Nothing in it is worth cutting, and the figure cannot be. It runs as a
#' task for the other two things a task gives: the page is not held by a
#' long request, and a screen the user has replaced is dropped. Its first
#' slice is the whole synchronous screen.
#' @keywords internal
#' @noRd
.dromas_cross_cursor <- function(con, params, cancel = NULL) {
  self <- new.env(parent = emptyenv())
  self$stage <- "computing"
  self$report <- .dromas_cursor_report("computing", 0, 1, "screens")
  self$finished_with <- NULL

  self$slice <- function() {
    if (!is.null(self$finished_with)) return(FALSE)
    if (!is.null(cancel) && isTRUE(cancel())) return(FALSE)
    self$finished_with <- dromas_api_cross(con, params)
    self$stage <- "done"
    self$report <- .dromas_cursor_report("done", 1, 1, "screens")
    FALSE
  }
  self$progress <- function() self$report
  self$finish <- function(cancelled = FALSE) {
    if (is.null(self$finished_with)) stop("The screen was stopped before it ran",
                                          call. = FALSE)
    self$finished_with
  }
  self
}

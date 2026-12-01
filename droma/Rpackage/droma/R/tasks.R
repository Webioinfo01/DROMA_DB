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
# Several users may want the one slot at once. A submit that finds it taken
# joins a queue instead of being refused: the caller is told its position at
# once, and the next in line is started by itself when the slot frees. The
# order is the order of submission, so nobody has to keep asking again.

.droma_tasks <- new.env(parent = emptyenv())
.droma_tasks_counter <- new.env(parent = emptyenv())
.droma_tasks_counter$n <- 0L
.droma_tasks_counter$completed <- 0L
.droma_task_submissions <- new.env(parent = emptyenv())
.droma_task_clock <- function() proc.time()[["elapsed"]]

# finished tasks kept for their results, most recent first
.droma_tasks_keep <- function() 8L
# how long one slice may run before the process yields
.droma_task_slice_seconds <- 0.1
# screen rows of statistics per slice: about 0.06 s on the heaviest combination
.droma_task_block_rows <- function() 4000L
# screens waiting for the one slot; a submit past this is refused at once
# rather than made to wait for a turn it may never reach
.droma_task_queue_capacity <- function() {
  value <- suppressWarnings(as.integer(Sys.getenv("DROMA_TASK_QUEUE_MAX", "")))
  if (is.na(value) || value < 0L) 20L else value
}
# wall-clock time one screen may take, from taking the slot. A screen that
# runs past it is stopped the way a user stop works, with what it computed.
.droma_task_max_seconds <- function() {
  value <- suppressWarnings(as.numeric(Sys.getenv("DROMA_TASK_MAX_SECONDS", "")))
  if (!is.finite(value) || value <= 0) 600 else value
}
.droma_task_client_max <- function() 2L
.droma_task_rate_max <- function() 10L
.droma_task_drain_seconds <- function() 15

.droma_task_refuse <- function(class, message) {
  stop(structure(list(message = message, call = NULL),
                 class = c(class, "droma_task_limit", "error", "condition")))
}

# Shared by HTTP and MCP, after the proxy has supplied the original client.
# Only admitted work consumes this rolling per-minute budget.
.droma_task_admit <- function(client) {
  if (is.null(client)) return(invisible(NULL))
  now <- .droma_task_clock()
  for (key in ls(.droma_task_submissions, all.names = TRUE)) {
    times <- .droma_task_submissions[[key]]
    times <- times[times > now - 60]
    if (length(times)) .droma_task_submissions[[key]] <- times else
      rm(list = key, envir = .droma_task_submissions)
  }
  times <- .droma_task_submissions[[client]]
  if (length(times) >= .droma_task_rate_max()) {
    .droma_task_refuse("droma_task_rate_limited",
      "At most 10 new screens per minute per client; please retry later")
  }
  .droma_task_submissions[[client]] <- c(times, now)
  invisible(NULL)
}

#' Clear every task
#' @keywords internal
#' @noRd
.droma_tasks_clear <- function() {
  rm(list = ls(.droma_tasks, all.names = TRUE), envir = .droma_tasks)
  rm(list = ls(.droma_task_submissions, all.names = TRUE), envir = .droma_task_submissions)
  invisible(NULL)
}

# A task being stopped still holds the process until its next slice has
# pooled what it computed.
#' The ids of tasks that are queued or running
#' @keywords internal
#' @noRd
.droma_tasks_active <- function() {
  ids <- character(0)
  for (id in ls(.droma_tasks, all.names = TRUE)) {
    if (get(id, envir = .droma_tasks)$status %in% c("queued", "running", "cancelling")) {
      ids <- c(ids, id)
    }
  }
  ids
}

# Use submission order rather than wall time, which can move backwards.
.droma_tasks_queued <- function() {
  ids <- character(0)
  for (id in ls(.droma_tasks, all.names = TRUE)) {
    if (identical(get(id, envir = .droma_tasks)$status, "queued")) ids <- c(ids, id)
  }
  ids[order(vapply(ids, function(id) .droma_tasks[[id]]$sequence, integer(1)))]
}

# The task holding the slot, or NULL: the one that is running or being
# stopped. At most one exists at any time.
.droma_tasks_running <- function() {
  for (id in ls(.droma_tasks, all.names = TRUE)) {
    status <- get(id, envir = .droma_tasks)$status
    if (status %in% c("running", "cancelling")) {
      return(get(id, envir = .droma_tasks))
    }
  }
  NULL
}

# Both enqueueing a callback and running it can fail. Keep that failure on
# the task the caller already knows, and never strand the only running slot.
.droma_task_schedule <- function(task) {
  failed <- function(e) {
    if (task$status %in% c("done", "error", "cancelled")) return(invisible(NULL))
    task$status <- "error"
    task$message <- conditionMessage(e)
    .droma_task_complete(task)
  }
  tryCatch(task$schedule(function() tryCatch(.droma_task_run(task), error = failed)),
           error = failed)
}

# Start the oldest queued screen now that the slot is free. Its `schedule`
# puts the first slice on the event loop, so this call returns at once. A
# queued screen that was stopped while it waited is finished instead of run.
.droma_task_promote_next <- function() {
  if (!is.null(.droma_tasks_running())) return(invisible(NULL))
  queued <- .droma_tasks_queued()
  if (!length(queued)) return(invisible(NULL))
  task <- get(queued[[1L]], envir = .droma_tasks)
  task$started <- Sys.time()
  task$started_clock <- .droma_task_clock()
  task$status <- "running"
  # Without a scheduler the caller drives the slices by hand (the tests);
  # with one, the first slice goes on the event loop and this returns at once.
  if (!is.null(task$schedule)) .droma_task_schedule(task)
  invisible(NULL)
}

# Every terminal path releases matrices, bounds retained results and advances
# the same queue. Keeping this in one place also covers cancellation/errors.
.droma_task_complete <- function(task) {
  if (!is.null(task$finished)) return(invisible(NULL))
  task$finished <- Sys.time()
  .droma_tasks_counter$completed <- .droma_tasks_counter$completed + 1L
  task$completion_sequence <- .droma_tasks_counter$completed
  .droma_task_release(task)
  .droma_tasks_trim()
  .droma_task_promote_next()
}

#' The ids of every task still held
#' @keywords internal
#' @noRd
.droma_tasks_all <- function() {
  ls(.droma_tasks, all.names = TRUE)
}

# Kinds a task can run: the endpoint's handler, and how its work is cut.
.droma_task_kinds <- function() {
  list(
    advanced = list(handler = droma_api_batch_advanced, cursor = .droma_advanced_cursor),
    cross = list(handler = droma_api_cross, cursor = .droma_cross_cursor),
    batch = list(handler = droma_api_batch, cursor = .droma_batch_cursor)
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
.droma_task_new_cursor <- function(kind, params, con, cancel = NULL) {
  .droma_task_kinds()[[kind]]$cursor(con, params, cancel)
}

#' Submit a long request as a task
#'
#' One task runs at a time: the process has one core for this work, and two
#' tasks would only halve each other. A submit with the same kind and body
#' as a queued or running task returns that task's id, so a page that
#' re-submits (a reload, a second tab) attaches to the work instead of
#' queueing a twin. A different request joins the queue behind the others in
#' the order it arrived, and is started by itself when its turn comes; the
#' caller is told its position, and may stop it while it waits. A queue that
#' is already at [.droma_task_queue_capacity()] refuses the submit at once.
#' @param kind `"advanced"` or `"cross"`: the screen to run.
#' @param params The body the synchronous endpoint takes.
#' @param con A read-only connection.
#' @param schedule Function that runs its argument later, on the event loop
#'   (`later::later` in the API process; the tests call the slices by hand).
#' @param on_progress Optional `function(status)`, called after every slice
#'   with what [.droma_task_status()] returns.
#' @return The task id.
#' @keywords internal
#' @noRd
.droma_task_submit <- function(kind, params, con, schedule = NULL,
                                on_progress = NULL, client = NULL) {
  kinds <- names(.droma_task_kinds())
  if (!kind %in% kinds) {
    stop("A task can run one of: ", paste(kinds, collapse = ", "), call. = FALSE)
  }
  for (id in .droma_tasks_active()) {
    active <- .droma_task_get(id)
    if (active$status != "cancelling" && identical(active$client, client) &&
        identical(active$kind, kind) && identical(active$params, params)) {
      return(active$id)
    }
  }
  waiting <- .droma_tasks_queued()
  if (!is.null(.droma_tasks_running()) && length(waiting) >= .droma_task_queue_capacity()) {
    .droma_task_refuse("droma_task_queue_full", sprintf(
      "The screen queue is full (%d waiting); please retry later", length(waiting)))
  }
  if (!is.null(client)) {
    owned <- vapply(.droma_tasks_active(), function(id) {
      identical(.droma_tasks[[id]]$client, client)
    }, logical(1))
    if (sum(owned) >= .droma_task_client_max()) {
      .droma_task_refuse("droma_task_client_full",
        "At most 2 unfinished screens per client; wait for one or cancel it")
    }
  }
  .droma_task_admit(client)
  .droma_tasks_counter$n <- .droma_tasks_counter$n + 1L
  id <- sprintf("%s-%06d", format(Sys.time(), "%Y%m%d%H%M%S"), .droma_tasks_counter$n)
  task <- new.env(parent = emptyenv())
  task$id <- id
  task$sequence <- .droma_tasks_counter$n
  task$client <- client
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
  task$schedule <- schedule
  assign(id, task, envir = .droma_tasks)
  # a free slot is taken at once; a taken one is handed over by the task
  # that holds it when it ends
  .droma_task_promote_next()
  id
}

# After a task is over, nothing will run another of its slices. Its cursor
# holds the screen matrices it worked on (a full advanced screen reads about
# 700 MB), and a finished task is kept for its result, so the cursor would
# keep that memory for as long as the result is kept. The result and the
# figure it drew are what the store holds; the cursor is let go.
.droma_task_release <- function(task) {
  task$cursor <- NULL
  invisible(NULL)
}

#' Run a task's slices until it is finished, stopped or failing
#'
#' Between two slices the time is checked: once a slice has used about
#' [.droma_task_slice_seconds], the rest is left for the next callback.
#' @keywords internal
#' @noRd
.droma_task_run <- function(task) {
  if (!identical(.droma_task_get(task$id), task) || task$status == "queued") return(invisible(NULL))
  started <- .droma_task_clock()
  while (.droma_task_step(task)) {
    if (!is.null(task$schedule) && .droma_task_clock() - started >= .droma_task_slice_seconds) {
      .droma_task_schedule(task)
      break
    }
  }
  invisible(NULL)
}

# Waiting consumes no runtime. Check at slice boundaries; native code that
# does not check R interrupts can overrun until that slice returns.
.droma_task_over_time <- function(task) {
  .droma_task_clock() - task$started_clock >= .droma_task_max_seconds()
}

.droma_task_evaluate <- function(task, expr,
    seconds = .droma_task_max_seconds() - (.droma_task_clock() - task$started_clock)) {
  setTimeLimit(cpu = Inf, elapsed = max(0.001, seconds), transient = TRUE)
  on.exit(setTimeLimit(cpu = Inf, elapsed = Inf, transient = FALSE), add = TRUE)
  force(expr)
}

# The time limit is a stop like the user's, with a reason the caller can read.
.droma_task_stop_over_time <- function(task) {
  task$message <- sprintf("Stopped: the screen exceeded the %g s time limit",
                           .droma_task_max_seconds())
  task$cancelled <- TRUE
  .droma_task_finish_cancel(task)
}

# A cancelled task is finished with what it had computed: an advanced
# screen pools the combinations it completed.
.droma_task_finish_cancel <- function(task) {
  tryCatch({
    if (is.null(task$cursor)) {
      task$result <- NULL
    } else {
      task$result <- .droma_task_evaluate(task, task$cursor$finish(cancelled = TRUE),
                                          seconds = .droma_task_drain_seconds())
      task$volcano <- task$cursor$volcano
    }
  }, error = function(e) {
    task$message <- paste(c(task$message, conditionMessage(e)), collapse = "; ")
  })
  task$status <- "cancelled"
  .droma_task_complete(task)
  invisible(NULL)
}

#' Run one slice of a task (the tests drive tasks by hand)
#' @return Whether more work remains.
#' @keywords internal
#' @noRd
.droma_task_step <- function(task_or_id) {
  task <- .droma_task_get(task_or_id)
  if (is.null(task) || task$status %in% c("done", "error", "cancelled")) return(FALSE)
  if (task$status == "queued") return(FALSE)
  if (task$cancelled) { .droma_task_finish_cancel(task); return(FALSE) }
  if (.droma_task_over_time(task)) { .droma_task_stop_over_time(task); return(FALSE) }
  task$status <- "running"
  more <- tryCatch({
    if (is.null(task$cursor)) {
      task$cursor <- .droma_task_new_cursor(
        task$kind, task$params, task$con,
        cancel = function() task$cancelled
      )
    }
    more <- .droma_task_evaluate(task, task$cursor$slice())
    .droma_task_record(task)
    if (.droma_task_over_time(task)) { .droma_task_stop_over_time(task); return(FALSE) }
    if (task$cancelled) { .droma_task_finish_cancel(task); return(FALSE) }
    if (!is.null(task$on_progress)) task$on_progress(.droma_task_status(task))
    if (!more) {
      task$result <- .droma_task_evaluate(task, task$cursor$finish())
      task$volcano <- task$cursor$volcano
      task$status <- if (isTRUE(task$result$cancelled)) "cancelled" else "done"
    }
    more
  }, error = function(e) {
    if (.droma_task_over_time(task) || grepl("elapsed time limit", conditionMessage(e), fixed = TRUE)) {
      .droma_task_stop_over_time(task)
      return(FALSE)
    }
    task$status <- "error"
    task$message <- conditionMessage(e)
    FALSE
  })
  if (!task$status %in% c("queued", "running", "cancelling")) .droma_task_complete(task)
  more
}

#' Run a task to its end, slice by slice (without the event loop)
#' @keywords internal
#' @noRd
.droma_task_run_to_end <- function(task_or_id) {
  task <- .droma_task_get(task_or_id)
  if (is.null(task)) return(invisible(NULL))
  if (task$status == "queued") stop("This screen is still queued", call. = FALSE)
  while (!task$status %in% c("done", "error", "cancelled")) .droma_task_step(task)
  invisible(NULL)
}

# Copy the cursor's position into the task's record.
.droma_task_record <- function(task) {
  info <- task$cursor$progress()
  task$stage <- info$stage; task$done <- info$done; task$total <- info$total
  task$unit <- info$unit
  invisible(NULL)
}

# After a stop, carry out what the cursor will do with the work it has.
.droma_task_drain <- function(task_or_id) {
  task <- .droma_task_get(task_or_id)
  if (!is.null(task) && !task$status %in% c("done", "error", "cancelled")) .droma_task_finish_cancel(task)
  invisible(NULL)
}

.droma_task_get <- function(task_or_id) {
  id <- if (is.environment(task_or_id)) task_or_id$id else task_or_id
  if (id %in% ls(.droma_tasks, all.names = TRUE)) get(id, envir = .droma_tasks) else NULL
}

#' Stop a task
#'
#' Marks the task and returns at once: the pooling of what it computed is
#' done by its next slice, on the event loop, not inside this call. A task
#' that already finished is left as it is. A task still waiting in the
#' queue has computed nothing, so it is finished on the spot and the next
#' in line takes its place.
#' @return `TRUE` when there was a task to stop.
#' @keywords internal
#' @noRd
.droma_task_cancel <- function(task_or_id, client = NULL, queued_only = FALSE) {
  task <- .droma_task_get(task_or_id)
  if (is.null(task)) return(FALSE)
  .droma_task_authorize(task, client)
  if (queued_only && task$status != "queued") return(FALSE)
  if (task$status %in% c("done", "error", "cancelled", "cancelling")) return(FALSE)
  task$cancelled <- TRUE
  if (identical(task$status, "queued")) {
    .droma_task_finish_cancel(task)
    return(TRUE)
  }
  task$status <- "cancelling"
  TRUE
}

.droma_task_authorize <- function(task, client) {
  if (!is.null(task) && !is.null(client) && !identical(client, task$client)) {
    .droma_task_refuse("droma_task_forbidden", "Only the submitting client can access this screen")
  }
  invisible(NULL)
}

#' Where a task stands
#'
#' `cancelling` means the stop was asked for and the work computed so far is
#' not pooled yet: the result follows at the task's next slice, so a caller
#' that sees it waits for `cancelled`. `queue_position` is how many screens
#' are waiting for the slot with this one counted in: 1 for the next in
#' line, 0 for the one that is running or has ended.
#' @return A list with `status` (`queued`, `running`, `cancelling`, `done`,
#'   `cancelled`, `error` or `missing`), `stage`, `done`, `total`, `unit`,
#'   `queue_position`, and `message` for a failed one.
#' @keywords internal
#' @noRd
.droma_task_status <- function(task_or_id) {
  task <- .droma_task_get(task_or_id)
  if (is.null(task)) {
    return(list(status = "missing", stage = NULL, done = 0, total = 1, unit = "",
                progress = 0, queue_position = 0L, message = NULL))
  }
  # queued: 1 for the next in line, 2 behind that one, ...; 0 once it runs
  position <- if (identical(task$status, "queued")) {
    match(task$id, .droma_tasks_queued())[1L]
  } else {
    0L
  }
  list(status = task$status,
       stage = task$stage, done = task$done,
       total = task$total, unit = task$unit,
       progress = if (task$total > 0) min(task$done / task$total, 1) else 1,
       queue_position = as.integer(position),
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
.droma_task_result <- function(task_or_id, plot_data = FALSE, format = NULL,
                                p_threshold = NULL, effect_threshold = NULL,
                                label_top = NULL, labels = NULL, use_q = NULL) {
  task <- .droma_task_get(task_or_id)
  if (is.null(task) || !task$status %in% c("done", "cancelled")) return(NULL)
  out <- task$result
  if (is.null(out)) return(NULL)
  # Cross figures are rendered in the format requested at submission.
  if (task$kind == "cross") return(out)
  volcano <- task$volcano
  retune <- !is.null(p_threshold) || !is.null(effect_threshold) ||
    !is.null(label_top) || !is.null(labels) || !is.null(use_q)
  if (retune) {
    out$use_q <- isTRUE(use_q %||% out$use_q)
  }
  if (retune && !is.null(volcano)) {
    drawn <- volcano$data
    p <- if (is.null(p_threshold)) {
      .droma_param_num(task$params, "p_threshold", 0.05)
    } else p_threshold
    e <- if (is.null(effect_threshold)) {
      .droma_param_num(task$params, "effect_threshold", 0)
    } else effect_threshold
    k <- if (is.null(label_top)) {
      .droma_param_int(task$params, "label_top", 5L)
    } else label_top
    # A retune carries the whole label state when it carries `label_top`;
    # when it carries neither, the screen keeps the labels it was drawn with.
    lab <- if (is.null(labels) && is.null(label_top)) {
      .droma_param_chr_vec(task$params, "labels")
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
    retuned <- droma_plot_data(volcano)
    out$n_labelled <- if (is.null(retuned)) 0L else sum(retuned$labelled)
    out$labels_unmatched <- as.list(attr(volcano, "labels_unmatched"))
  }
  # the figure travels beside the response, not in it
  attr(out, "volcano") <- NULL
  if (isTRUE(plot_data)) {
    out$plot_data <- if (is.null(volcano)) NULL else
      list(volcano = droma_plot_data(volcano))
  }
  # A download asks for one format; a retune always has to redraw, and then
  # the PNG is the default the page shows.
  want <- if (retune) format %||% "png" else format
  if (!is.null(want)) {
    single <- task$kind == "batch"
    out$plots <- if (is.null(volcano)) NULL else
       list(volcano = droma_to_base64(volcano, format = want,
                                       width = if (single) 7 else 8,
                                       height = if (single) 5 else 5.5,
                                       bg = .droma_surface(task$params$surface %||% "light")$background))
  }
  out
}

# Keep only the last few finished tasks.
.droma_tasks_trim <- function() {
  finished <- character(0)
  for (id in ls(.droma_tasks, all.names = TRUE)) {
    task <- get(id, envir = .droma_tasks)
    if (task$status %in% c("done", "cancelled", "error")) finished <- c(finished, id)
  }
  if (length(finished) > .droma_tasks_keep()) {
    finished <- finished[order(vapply(finished, function(id) .droma_tasks[[id]]$completion_sequence, integer(1)))]
    old <- finished[seq_len(length(finished) - .droma_tasks_keep())]
    rm(list = old, envir = .droma_tasks)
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
.droma_cursor_report <- function(stage, done, total, unit) {
  list(stage = stage, done = done, total = total, unit = unit)
}

#' The cursor of an advanced screen
#' @keywords internal
#' @noRd
.droma_advanced_cursor <- function(con, params, cancel = NULL) {
  self <- new.env(parent = emptyenv())
  self$cancel <- if (is.null(cancel)) function() FALSE else cancel
  self$stage <- "planning"
  self$report <- .droma_cursor_report("planning", 0, 1, "")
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
    self$plan <- .droma_advanced_plan(con, params)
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
      self$preloaded[[project]] <- .droma_cross_read_screen(self$plan$cross, project)
      self$report <- .droma_cursor_report(
        "loading", length(self$preloaded), length(self$tables), "tables"
      )
      return(TRUE)
    }

    if (is.null(self$setup)) {
      self$setup <- .droma_cross_load(self$plan$cross, preloaded = self$preloaded)
      self$combos <- Filter(function(k) is.null(k$problem), self$setup$combos)
      self$work <- vapply(self$combos, function(k) {
        as.numeric(nrow(self$setup$screen_sources[[k$screen_project]]$values)) *
          length(k[["a"]])
      }, numeric(1))
    }
    if (self$next_combo > length(self$combos)) {
      self$stage <- "finishing"
      self$report <- .droma_cursor_report("finishing", 1, 1, "")
      return(FALSE)
    }

    # statistics of the next block of the combination being computed. A
    # combination is prepared once (the expensive part: its whole
    # sub-matrix), and its blocks are then taken one per slice.
    self$stage <- "computing"
    combo <- self$combos[[self$next_combo]]
    if (is.null(self$prep)) {
      self$prep <- .droma_cross_combo_prepare(
        self$setup, combo, .droma_task_block_rows()
      )
      self$blocks <- if (is.null(self$prep)) 0L else length(self$prep$blocks)
    }
    work <- self$work[[self$next_combo]]
    if (self$blocks == 0L) {
      # nothing to test in this combination: its work is over with this slice
      self$cells_done <- self$cells_done + work
      self$advance_combo()
    } else {
      part <- .droma_cross_block_stats(
        combo, self$prep, self$prep$blocks[[self$next_block]]
      )
      if (!is.null(part)) self$parts[[length(self$parts) + 1L]] <- part
      # the work of a combination is spread evenly over its blocks, so the
      # bar moves with every block and ends exactly at the total
      self$cells_done <- self$cells_done + work / self$blocks
      self$next_block <- self$next_block + 1L
      if (self$next_block > self$blocks) self$advance_combo()
    }
    self$report <- .droma_cursor_report(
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
      stats <- .droma_cross_stats(setup, list())
      pending <- vapply(
        Filter(function(k) is.null(k$problem), setup$combos),
        function(k) k$key, character(1)
      )
      attr(stats, "cancelled") <- TRUE
      attr(stats, "finished") <- character(0)
      attr(stats, "pending") <- pending
      self$stage <- "done"
      res <- .droma_advanced_assemble(
        setup, stats, adjust_method = self$plan$adjust_method,
        feature_type = self$plan$feature_type, metric = self$plan$metric,
        feature_match = self$plan$feature_match,
        feature_skipped = self$plan$feature_skipped, dedup = self$plan$dedup
      )
      self$finished_with <- .droma_api_batch_advanced_format(res, params)
      self$volcano <- attr(self$finished_with, "volcano")
      return(self$finished_with)
    }
    if (is.null(self$setup)) {
      self$setup <- .droma_cross_load(self$plan$cross, preloaded = self$preloaded)
    }
    parts <- Filter(Negate(is.null), self$parts)
    stats <- if (length(parts)) do.call(rbind, parts) else .droma_cross_stats(self$setup, list())
    # a combination is computed when the cursor has moved past it
    computed <- min(self$next_combo - 1L, length(self$combos))
    if (cancelled || computed < length(self$combos)) {
      # the statistics frame says what is missing, the way a cancelled
      # .droma_cross_stats() does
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
    res <- .droma_advanced_assemble(
      self$setup, stats, adjust_method = self$plan$adjust_method,
      feature_type = self$plan$feature_type, metric = self$plan$metric,
      feature_match = self$plan$feature_match,
      feature_skipped = self$plan$feature_skipped, dedup = self$plan$dedup
    )
    self$finished_with <- .droma_api_batch_advanced_format(res, params)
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
.droma_cross_cursor <- function(con, params, cancel = NULL) {
  self <- new.env(parent = emptyenv())
  self$stage <- "computing"
  self$report <- .droma_cursor_report("computing", 0, 1, "screens")
  self$finished_with <- NULL

  self$slice <- function() {
    if (!is.null(self$finished_with)) return(FALSE)
    if (!is.null(cancel) && isTRUE(cancel())) return(FALSE)
    self$finished_with <- droma_api_cross(con, params)
    self$stage <- "done"
    self$report <- .droma_cursor_report("done", 1, 1, "screens")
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

# A single-dataset screen keeps the existing cached statistics and plot.
# It shares the same admission/queue as Advanced and Cross; its computation
# is one slice, so it yields when that slice returns.
.droma_batch_cursor <- function(con, params, cancel = NULL) {
  self <- new.env(parent = emptyenv())
  self$report <- .droma_cursor_report("computing", 0, 1, "screens")
  self$result <- NULL
  self$volcano <- NULL
  self$slice <- function() {
    if (!is.null(cancel) && cancel()) return(FALSE)
    self$result <- droma_api_batch(con, params)
    kept <- .droma_batch_keep_get(con, .droma_resolve_project_params(params))
    self$volcano <- kept$volcano
    self$report <- .droma_cursor_report("done", 1, 1, "screens")
    FALSE
  }
  self$progress <- function() self$report
  self$finish <- function(cancelled = FALSE) self$result
  self
}

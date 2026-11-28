# Tasks: one long request (an advanced screen) cut into slices that yield to
# the event loop, so that the API process keeps answering other requests and
# the work can be stopped. A task's record must be an environment: a list
# would be copied on access and its progress would never advance.

skip_if_no_db()
con <- dromas_connect(dromas_test_db())
on.exit(dromas_disconnect(con), add = TRUE)
DROMAS:::.dromas_matrix_cache_disable()
on.exit(DROMAS:::.dromas_matrix_cache_disable(), add = TRUE)
# every test starts with no task in the process
clear_tasks <- function() {
  DROMAS:::.dromas_tasks_clear()
  invisible(NULL)
}

# Lifecycle checks need real combinations, not a genome-wide workload.
# The full-scale parity check below opts out of the cap explicitly.
advanced <- function(drug_projects = c("CCLE", "GDSC2"),
                     omic_projects = c("CCLE", "GDSC"), max_features = 150L) {
  list(direction = "features", drug_projects = drug_projects,
       omic_projects = omic_projects, feature_type = "mRNA", metric = "auc",
       min_samples = 3, top_n = 25, plot_data = FALSE, drug = "Paclitaxel",
       max_features = max_features)
}
cross <- function() {
  list(drug = "Paclitaxel", feature = "TP53", direction = "features",
       drug_projects = c("CCLE", "GDSC2"), omic_projects = c("CCLE", "GDSC"), plot_data = FALSE)
}

test_that("a task is a record in an environment, and its progress advances", {
  clear_tasks()
  id <- DROMAS:::.dromas_task_submit("advanced", advanced(), con)
  expect_type(id, "character")
  task <- get(id, envir = DROMAS:::.dromas_tasks)
  expect_type(task, "environment")
  # no slice has run yet
  expect_identical(DROMAS:::.dromas_task_status(id)$status, "queued")
  DROMAS:::.dromas_task_run_to_end(id)
  status <- DROMAS:::.dromas_task_status(id)
  expect_identical(status$status, "done")
  expect_identical(status$progress, 1)
})

test_that("a finished task returns what the synchronous endpoint returns", {
  clear_tasks()
  params <- advanced()
  DROMAS:::.dromas_matrix_cache_enable(64)
  id <- DROMAS:::.dromas_task_submit("advanced", params, con)
  DROMAS:::.dromas_task_run_to_end(id)
  got <- DROMAS:::.dromas_task_result(id)
  DROMAS:::.dromas_matrix_cache_disable()
  want <- dromas_api_batch_advanced(con, params)
  expect_identical(got, want)
})

test_that("a task yields between blocks and computes the short final block", {
  clear_tasks()
  skip_if_not(exists("local_mocked_bindings", envir = asNamespace("testthat")),
              "testthat too old for local_mocked_bindings")
  testthat::local_mocked_bindings(
    .dromas_task_block_rows = function() 3L,
    .package = "DROMAS"
  )
  params <- advanced("CCLE", "CCLE", max_features = 7L)
  seen <- list()
  id <- DROMAS:::.dromas_task_submit("advanced", params, con,
    on_progress = function(s) seen[[length(seen) + 1L]] <<- s)
  DROMAS:::.dromas_task_run_to_end(id)
  computing <- Filter(function(s) identical(s$stage, "computing"), seen)
  expect_equal(vapply(computing, `[[`, numeric(1), "progress"), c(1/3, 2/3, 1))
  got <- DROMAS:::.dromas_task_result(id)
  expect_identical(nrow(got$single), 7L)
  expect_identical(got, dromas_api_batch_advanced(con, params))
})

test_that("a task reports its stage: loading, then computing, then finishing", {
  clear_tasks()
  DROMAS:::.dromas_matrix_cache_disable()
  seen <- character(0)
  id <- DROMAS:::.dromas_task_submit("advanced", advanced(), con,
                                     on_progress = function(s) seen <<- c(seen, s$stage))
  DROMAS:::.dromas_task_run_to_end(id)
  stages <- unique(seen)
  expect_true(all(stages %in% c("loading", "computing", "finishing")))
  expect_identical(stages[[1]], "loading")
  expect_identical(stages[[length(stages)]], "finishing")
  expect_true("computing" %in% stages)
})

test_that("a finished screen retunes its thresholds and labels without rerunning", {
  clear_tasks()
  params <- c(advanced(), list(p_threshold = 0.05, effect_threshold = 0.2))
  id <- DROMAS:::.dromas_task_submit("advanced", params, con)
  DROMAS:::.dromas_task_run_to_end(id)
  base <- DROMAS:::.dromas_task_result(id)
  # a tighter cut and a label the screen never tested: both answered from
  # the table the figure kept, not from a second run of the screen
  tight <- DROMAS:::.dromas_task_result(
    id, p_threshold = 1e-6, effect_threshold = 0.2,
    label_top = 3, labels = list("NOT_A_FEATURE")
  )
  expect_identical(tight$n_features, base$n_features)
  expect_lte(tight$n_significant, base$n_significant)
  # the ranking is the same table: thresholds never change a pooled effect
  expect_identical(tight$data, base$data)
  expect_identical(unlist(tight$labels_unmatched), "NOT_A_FEATURE")
  expect_identical(tight$n_labelled, 0L)
  expect_gt(nchar(tight$plots$volcano), 1000)
  expect_identical(DROMAS:::.dromas_task_status(id)$status, "done")

  # a retune that only moves the cut keeps the screen's own annotation mode
  plain <- DROMAS:::.dromas_task_result(id, p_threshold = 0.2)
  expect_gt(nchar(plain$plots$volcano), 1000)
  expect_length(plain$labels_unmatched, 0L)

  adjusted <- DROMAS:::.dromas_task_result(id, use_q = TRUE, plot_data = TRUE)
  plotted <- adjusted$plot_data$volcano
  expect_true(adjusted$use_q)
  expect_equal(plotted$log_q, -log10(plotted$q_value))
  expect_equal(adjusted$n_significant,
               sum(plotted$q_value <= 0.05 & abs(plotted$effect_size) >= 0.2))
  expect_lt(adjusted$n_significant, base$n_significant)
  expect_identical(adjusted$data, base$data)
})

test_that("cancelling stops the task at the next slice", {
  clear_tasks()
  id <- DROMAS:::.dromas_task_submit("advanced", advanced(), con)
  # run two slices, then cancel
  DROMAS:::.dromas_task_step(id); DROMAS:::.dromas_task_step(id)
  before <- DROMAS:::.dromas_task_status(id)
  expect_true(DROMAS:::.dromas_task_cancel(id))
  # the stop is an order: it is carried out by the next slice, not by the
  # call, so the caller is not held while the pooling runs
  expect_identical(DROMAS:::.dromas_task_status(id)$status, "cancelling")
  expect_null(DROMAS:::.dromas_task_result(id))
  # a second order changes nothing
  expect_false(DROMAS:::.dromas_task_cancel(id))
  for (i in 1:50) DROMAS:::.dromas_task_step(id)
  after <- DROMAS:::.dromas_task_status(id)
  expect_identical(after$status, "cancelled")
  expect_lte(after$progress, before$progress)
})

test_that("a cancelled advanced task keeps the combinations it finished", {
  clear_tasks()
  skip_if_not(exists("local_mocked_bindings", envir = asNamespace("testthat")),
              "testthat too old for local_mocked_bindings")
  testthat::local_mocked_bindings(
    .dromas_task_block_rows = function() 3L,
    .package = "DROMAS"
  )
  id <- DROMAS:::.dromas_task_submit("advanced", advanced(max_features = 7L), con)
  # Stop within the first combination, after one of its three blocks.
  # run slices until the status reports the computing stage has begun
  for (i in 1:200) {
    DROMAS:::.dromas_task_step(id)
    s <- DROMAS:::.dromas_task_status(id)
    if (identical(s$stage, "computing") && s$progress > 0) break
  }
  DROMAS:::.dromas_task_cancel(id)
  DROMAS:::.dromas_task_drain(id)
  res <- DROMAS:::.dromas_task_result(id)
  expect_identical(res$cancelled, TRUE)
  expect_identical(res$n_combinations, 1L)
  expect_false(is.null(res$data))
  # one combination cannot pool: what it computed is a single-dataset row
  expect_equal(nrow(res$data), 0L)
  expect_identical(nrow(res$single), 3L)
  expect_gt(res$n_pending, 0L)
})

test_that("only advanced and cross run as tasks; one at a time", {
  clear_tasks()
  expect_error(DROMAS:::.dromas_task_submit("pair", list(), con), "advanced.*cross")
  id <- DROMAS:::.dromas_task_submit("advanced", advanced(), con)
  # the same request again attaches to the task in flight
  expect_identical(DROMAS:::.dromas_task_submit("advanced", advanced(), con), id)
  # a different request is refused, and told which task holds the process
  busy <- tryCatch(DROMAS:::.dromas_task_submit("advanced", advanced("CCLE"), con),
                   dromas_task_busy = identity)
  expect_s3_class(busy, "dromas_task_busy")
  expect_identical(attr(busy, "task_id") %||% busy$task_id, id)
  expect_identical(length(DROMAS:::.dromas_tasks_active()), 1L)
  DROMAS:::.dromas_task_run_to_end(id)
  expect_identical(DROMAS:::.dromas_tasks_active(), character(0))
  # the slot is free again
  next_id <- DROMAS:::.dromas_task_submit("advanced", advanced("CCLE"), con)
  expect_false(identical(next_id, id))
  expect_true(DROMAS:::.dromas_task_cancel(next_id))
  DROMAS:::.dromas_task_drain(next_id)
  expect_identical(DROMAS:::.dromas_tasks_active(), character(0))
})

test_that("a failing task reports the error and releases the slot", {
  clear_tasks()
  # an unknown dataset or drug is not a failure (its combinations are
  # skipped); an adjustment method that does not exist is
  id <- DROMAS:::.dromas_task_submit("advanced", c(advanced(), list(adjust_method = "no such method")), con)
  DROMAS:::.dromas_task_run_to_end(id)
  status <- DROMAS:::.dromas_task_status(id)
  expect_identical(status$status, "error")
  expect_match(status$message, ".")
  expect_identical(DROMAS:::.dromas_tasks_active(), character(0))
})

test_that("a cross task ends with the synchronous endpoint's answer", {
  clear_tasks()
  id <- DROMAS:::.dromas_task_submit("cross", cross(), con)
  DROMAS:::.dromas_task_run_to_end(id)
  expect_identical(DROMAS:::.dromas_task_result(id), dromas_api_cross(con, cross()))
})

test_that("an unknown task is not found", {
  clear_tasks()
  expect_identical(DROMAS:::.dromas_task_status("nope")$status, "missing")
  expect_null(DROMAS:::.dromas_task_result("nope"))
  expect_false(DROMAS:::.dromas_task_cancel("nope"))
})

test_that("finished tasks do not pile up", {
  clear_tasks()
  for (i in 1:(DROMAS:::.dromas_tasks_keep() + 3L)) {
    id <- DROMAS:::.dromas_task_submit("advanced", advanced(), con)
    DROMAS:::.dromas_task_run_to_end(id)
  }
  expect_lte(length(DROMAS:::.dromas_tasks_all()), DROMAS:::.dromas_tasks_keep())
})

test_that("a finished task serves the downloads without running the screen again", {
  clear_tasks()
  params <- c(advanced(), list(plot_data = FALSE))
  id <- DROMAS:::.dromas_task_submit("advanced", params, con)
  DROMAS:::.dromas_task_run_to_end(id)
  thin <- DROMAS:::.dromas_task_result(id)
  expect_null(thin$plot_data)
  # the figure the task kept answers both download variants
  with_data <- DROMAS:::.dromas_task_result(id, plot_data = TRUE)
  expect_identical(with_data$data, thin$data)
  expect_true(is.list(with_data$plot_data$volcano))
  expect_identical(nrow(with_data$plot_data$volcano), params$max_features)
  svg <- DROMAS:::.dromas_task_result(id, format = "svg")
  expect_identical(svg$data, thin$data)
  # base64 of an SVG document, not of a PNG
  decoded <- rawToChar(base64enc::base64decode(svg$plots$volcano))
  expect_match(decoded, "<svg", fixed = TRUE)
  expect_false(identical(svg$plots$volcano, thin$plots$volcano))
  # the response itself does not carry the figure
  expect_null(attr(thin, "volcano"))
})

test_that("a cancelled screen also serves what it computed", {
  clear_tasks()
  id <- DROMAS:::.dromas_task_submit("advanced", advanced(), con)
  for (i in 1:60) {
    DROMAS:::.dromas_task_step(id)
    s <- DROMAS:::.dromas_task_status(id)
    if (identical(s$stage, "computing") && s$progress > 0) break
    if (!s$status %in% c("queued", "running")) break
  }
  expect_true(DROMAS:::.dromas_task_cancel(id))
  # the pooling is the next slice's work, not the cancel's
  DROMAS:::.dromas_task_drain(id)
  res <- DROMAS:::.dromas_task_result(id, plot_data = TRUE)
  expect_true(res$cancelled)
  # nothing was pooled, so there is no volcano; the computed combination is
  # still served in the single-dataset table
  expect_gt(nrow(res$single), 0L)
  expect_null(res$plot_data$volcano)
})

test_that("a stop is an order, not a finished state: the result follows later", {
  clear_tasks()
  id <- DROMAS:::.dromas_task_submit("advanced", advanced(), con)
  for (i in 1:3) DROMAS:::.dromas_task_step(id)
  DROMAS:::.dromas_task_cancel(id)
  # the order is in, but nothing has been pooled yet
  expect_identical(DROMAS:::.dromas_task_status(id)$status, "cancelling")
  expect_null(DROMAS:::.dromas_task_result(id))
  # the next slice does the pooling
  expect_false(DROMAS:::.dromas_task_step(id))
  expect_identical(DROMAS:::.dromas_task_status(id)$status, "cancelled")
  res <- DROMAS:::.dromas_task_result(id)
  expect_true(res$cancelled)
  # asking again changes nothing
  expect_false(DROMAS:::.dromas_task_cancel(id))
})

test_that("a queued task that is stopped before it ran has no result, and says so", {
  clear_tasks()
  id <- DROMAS:::.dromas_task_submit("advanced", advanced(), con)
  expect_true(DROMAS:::.dromas_task_cancel(id))
  expect_false(DROMAS:::.dromas_task_step(id))
  expect_identical(DROMAS:::.dromas_task_status(id)$status, "cancelled")
  expect_null(DROMAS:::.dromas_task_result(id))
})

test_that("a stop during loading does not read another table", {
  clear_tasks()
  skip_if_not(exists("local_mocked_bindings", envir = asNamespace("testthat")),
              "testthat too old for local_mocked_bindings")
  reads <- new.env(parent = emptyenv())
  reads$n <- 0L
  real <- DROMAS:::.dromas_load_matrix_cached
  # Count every read through the loader the cursor uses. A trace() cannot
  # see this test's environment, so the wrapper is installed in the package
  # namespace for the duration of the test.
  testthat::local_mocked_bindings(
    .dromas_load_matrix_cached = function(...) {
      reads$n <- reads$n + 1L
      real(...)
    },
    .package = "DROMAS"
  )
  params <- advanced(max_features = 50L)
  id <- DROMAS:::.dromas_task_submit("advanced", params, con)
  DROMAS:::.dromas_task_step(id)
  expect_gt(reads$n, 0L)
  before <- reads$n
  expect_true(DROMAS:::.dromas_task_cancel(id))
  expect_false(DROMAS:::.dromas_task_step(id))
  # the stop is answered from the plan; the remaining tables stay unread
  expect_identical(reads$n, before)
  expect_identical(DROMAS:::.dromas_task_status(id)$status, "cancelled")
  res <- DROMAS:::.dromas_task_result(id)
  expect_true(res$cancelled)
  expect_identical(nrow(res$data), 0L)
  expect_gt(res$n_pending, 0L)
})

test_that("a stop after the last block keeps the pooled result", {
  clear_tasks()
  params <- advanced("CCLE", "CCLE", max_features = 300L)
  id <- DROMAS:::.dromas_task_submit("advanced", params, con)
  repeat {
    DROMAS:::.dromas_task_step(id)
    s <- DROMAS:::.dromas_task_status(id)
    if ((identical(s$stage, "computing") && s$progress == 1) ||
        !s$status %in% c("queued", "running")) break
  }
  expect_true(DROMAS:::.dromas_task_cancel(id))
  expect_false(DROMAS:::.dromas_task_step(id))
  s <- DROMAS:::.dromas_task_status(id)
  expect_identical(s$status, "cancelled")
  # the old pending range counted backwards at the last block and the task
  # ended in an error with no result
  expect_null(s$message)
  res <- DROMAS:::.dromas_task_result(id)
  expect_true(res$cancelled)
  expect_gt(nrow(res$single), 0L)
})

test_that("a finished task lets go of the matrices it screened", {
  clear_tasks()
  DROMAS:::.dromas_matrix_cache_disable()
  id <- DROMAS:::.dromas_task_submit("advanced", advanced(), con)
  DROMAS:::.dromas_task_run_to_end(id)
  task <- get(id, envir = DROMAS:::.dromas_tasks)
  # the cursor held the screen matrices while it worked; a finished task
  # must not keep them for as long as its result is kept
  expect_null(task$cursor)
  # what the task is kept for still works
  thin <- DROMAS:::.dromas_task_result(id)
  expect_gt(nrow(thin$data), 0L)
  expect_true(is.list(DROMAS:::.dromas_task_result(id, plot_data = TRUE)$plot_data$volcano))
  svg <- DROMAS:::.dromas_task_result(id, format = "svg")
  expect_identical(svg$data, thin$data)
})

test_that("a full-feature task matches the synchronous endpoint", {
  skip_if_too_slow()
  clear_tasks()
  params <- advanced(max_features = NULL)
  id <- DROMAS:::.dromas_task_submit("advanced", params, con)
  DROMAS:::.dromas_task_run_to_end(id)
  got <- DROMAS:::.dromas_task_result(id, plot_data = TRUE)
  expect_identical(DROMAS:::.dromas_task_status(id)$status, "done")
  expect_gt(nrow(got$plot_data$volcano), 1000L)
  expect_identical(DROMAS:::.dromas_task_result(id),
                   dromas_api_batch_advanced(con, params))
})

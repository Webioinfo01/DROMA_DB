# Tasks: one long request (an advanced screen) cut into slices that yield to
# the event loop, so that the API process keeps answering other requests and
# the work can be stopped. A task's record must be an environment: a list
# would be copied on access and its progress would never advance.

skip_if_no_db()
con <- droma_connect(droma_test_db())
on.exit(droma_disconnect(con), add = TRUE)
droma:::.droma_matrix_cache_disable()
on.exit(droma:::.droma_matrix_cache_disable(), add = TRUE)
# every test starts with no task in the process
clear_tasks <- function() {
  droma:::.droma_tasks_clear()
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
  id <- droma:::.droma_task_submit("advanced", advanced(), con)
  expect_type(id, "character")
  task <- get(id, envir = droma:::.droma_tasks)
  expect_type(task, "environment")
  # no slice has run yet: the submit took the slot, so it is running
  expect_identical(droma:::.droma_task_status(id)$status, "running")
  droma:::.droma_task_run_to_end(id)
  status <- droma:::.droma_task_status(id)
  expect_identical(status$status, "done")
  expect_identical(status$progress, 1)
})

test_that("a finished task returns what the synchronous endpoint returns", {
  clear_tasks()
  params <- advanced()
  droma:::.droma_matrix_cache_enable(64)
  id <- droma:::.droma_task_submit("advanced", params, con)
  droma:::.droma_task_run_to_end(id)
  got <- droma:::.droma_task_result(id)
  droma:::.droma_matrix_cache_disable()
  want <- droma_api_batch_advanced(con, params)
  expect_identical(got, want)
})

test_that("tasks preserve dedup off through computation and exports", {
  clear_tasks()
  params <- c(advanced(max_features = 7L), list(dedup = FALSE))
  id <- droma:::.droma_task_submit("advanced", params, con)
  droma:::.droma_task_run_to_end(id)
  got <- droma:::.droma_task_result(id)
  expect_false(got$dedup)
  expect_true(all(got$data$n_datasets == 4L))
  expect_true(all(got$studies$used))
  expect_identical(got, droma_api_batch_advanced(con, params))
  exported <- droma:::.droma_task_result(id, format = "svg", plot_data = TRUE)
  expect_false(exported$dedup)
  expect_identical(exported$data, got$data)
  expect_match(rawToChar(base64enc::base64decode(exported$plots$volcano)), "<svg", fixed = TRUE)

  params <- c(cross(), list(dedup = FALSE))
  id <- droma:::.droma_task_submit("cross", params, con)
  droma:::.droma_task_run_to_end(id)
  got <- droma:::.droma_task_result(id)
  expect_false(got$dedup)
  expect_identical(nrow(got$data), 4L)
  expect_identical(got, droma_api_cross(con, params))
})

test_that("a task yields between blocks and computes the short final block", {
  clear_tasks()
  skip_if_not(exists("local_mocked_bindings", envir = asNamespace("testthat")),
              "testthat too old for local_mocked_bindings")
  testthat::local_mocked_bindings(
    .droma_task_block_rows = function() 3L,
    .package = "droma"
  )
  params <- advanced("CCLE", "CCLE", max_features = 7L)
  seen <- list()
  id <- droma:::.droma_task_submit("advanced", params, con,
    on_progress = function(s) seen[[length(seen) + 1L]] <<- s)
  droma:::.droma_task_run_to_end(id)
  computing <- Filter(function(s) identical(s$stage, "computing"), seen)
  expect_equal(vapply(computing, `[[`, numeric(1), "progress"), c(1/3, 2/3, 1))
  got <- droma:::.droma_task_result(id)
  expect_identical(nrow(got$single), 7L)
  expect_identical(got, droma_api_batch_advanced(con, params))
})

test_that("a task reports its stage: loading, then computing, then finishing", {
  clear_tasks()
  droma:::.droma_matrix_cache_disable()
  seen <- character(0)
  id <- droma:::.droma_task_submit("advanced", advanced(), con,
                                     on_progress = function(s) seen <<- c(seen, s$stage))
  droma:::.droma_task_run_to_end(id)
  stages <- unique(seen)
  expect_true(all(stages %in% c("loading", "computing", "finishing")))
  expect_identical(stages[[1]], "loading")
  expect_identical(stages[[length(stages)]], "finishing")
  expect_true("computing" %in% stages)
})

test_that("a finished screen retunes its thresholds and labels without rerunning", {
  clear_tasks()
  params <- c(advanced(), list(p_threshold = 0.05, effect_threshold = 0.2))
  id <- droma:::.droma_task_submit("advanced", params, con)
  droma:::.droma_task_run_to_end(id)
  base <- droma:::.droma_task_result(id)
  # a tighter cut and a label the screen never tested: both answered from
  # the table the figure kept, not from a second run of the screen
  tight <- droma:::.droma_task_result(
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
  expect_identical(droma:::.droma_task_status(id)$status, "done")

  # a retune that only moves the cut keeps the screen's own annotation mode
  plain <- droma:::.droma_task_result(id, p_threshold = 0.2)
  expect_gt(nchar(plain$plots$volcano), 1000)
  expect_length(plain$labels_unmatched, 0L)

  adjusted <- droma:::.droma_task_result(id, use_q = TRUE, plot_data = TRUE)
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
  id <- droma:::.droma_task_submit("advanced", advanced(), con)
  # run two slices, then cancel
  droma:::.droma_task_step(id); droma:::.droma_task_step(id)
  before <- droma:::.droma_task_status(id)
  expect_true(droma:::.droma_task_cancel(id))
  # the stop is an order: it is carried out by the next slice, not by the
  # call, so the caller is not held while the pooling runs
  expect_identical(droma:::.droma_task_status(id)$status, "cancelling")
  expect_null(droma:::.droma_task_result(id))
  # a second order changes nothing
  expect_false(droma:::.droma_task_cancel(id))
  for (i in 1:50) droma:::.droma_task_step(id)
  after <- droma:::.droma_task_status(id)
  expect_identical(after$status, "cancelled")
  expect_lte(after$progress, before$progress)
})

test_that("a cancelled advanced task keeps the combinations it finished", {
  clear_tasks()
  skip_if_not(exists("local_mocked_bindings", envir = asNamespace("testthat")),
              "testthat too old for local_mocked_bindings")
  testthat::local_mocked_bindings(
    .droma_task_block_rows = function() 3L,
    .package = "droma"
  )
  id <- droma:::.droma_task_submit("advanced", advanced(max_features = 7L), con)
  # Stop within the first combination, after one of its three blocks.
  # run slices until the status reports the computing stage has begun
  for (i in 1:200) {
    droma:::.droma_task_step(id)
    s <- droma:::.droma_task_status(id)
    if (identical(s$stage, "computing") && s$progress > 0) break
  }
  droma:::.droma_task_cancel(id)
  droma:::.droma_task_drain(id)
  res <- droma:::.droma_task_result(id)
  expect_identical(res$cancelled, TRUE)
  expect_identical(res$n_combinations, 1L)
  expect_false(is.null(res$data))
  # one combination cannot pool: what it computed is a single-dataset row
  expect_equal(nrow(res$data), 0L)
  expect_identical(nrow(res$single), 3L)
  expect_gt(res$n_pending, 0L)
})

test_that("a different screen queues behind the running one and runs in order", {
  clear_tasks()
  first <- droma:::.droma_task_submit("advanced", advanced(), con)
  second <- droma:::.droma_task_submit("advanced", advanced("CCLE"), con)
  third <- droma:::.droma_task_submit("cross", cross(), con)
  expect_false(identical(second, first))
  expect_false(identical(third, second))
  # the first submit takes the slot at once; the others wait behind it
  expect_identical(droma:::.droma_task_status(first)$status, "running")
  expect_identical(droma:::.droma_task_status(first)$queue_position, 0L)
  expect_identical(droma:::.droma_task_status(second)$queue_position, 1L)
  expect_identical(droma:::.droma_task_status(third)$queue_position, 2L)
  # a twin of a queued screen attaches to it, not to the one before it
  expect_identical(droma:::.droma_task_submit("cross", cross(), con), third)
  # the first runs to its end; the other two are still waiting
  droma:::.droma_task_run_to_end(first)
  expect_identical(droma:::.droma_task_status(first)$status, "done")
  expect_true(droma:::.droma_task_status(second)$status %in% c("queued", "running"))
  expect_identical(droma:::.droma_task_status(second)$queue_position, 0L)
  expect_identical(droma:::.droma_task_status(third)$queue_position, 1L)
  droma:::.droma_task_run_to_end(second)
  expect_identical(droma:::.droma_task_status(third)$queue_position, 0L)
  expect_identical(length(droma:::.droma_tasks_active()), 1L)
  droma:::.droma_task_run_to_end(third)
  expect_identical(droma:::.droma_tasks_active(), character(0))
})

test_that("when the running screen ends, the next queued one starts by itself", {
  clear_tasks()
  # run every scheduled callback at once, as a very fast event loop would
  immediate <- function(f) f()
  first <- droma:::.droma_task_submit("advanced", advanced(), con, schedule = immediate)
  second <- droma:::.droma_task_submit("advanced", advanced("CCLE"), con)
  # the first ran to its end on submit; the second, which has no scheduler,
  # was promoted and waits for the caller to drive its slices
  expect_identical(droma:::.droma_task_status(first)$status, "done")
  expect_identical(droma:::.droma_task_status(second)$status, "running")
  droma:::.droma_task_run_to_end(second)
  expect_identical(droma:::.droma_task_status(second)$status, "done")
})

test_that("the next queued screen is scheduled when the running one ends", {
  clear_tasks()
  scheduled <- character(0)
  note <- function(id) function(f) {
    if (!id %in% scheduled) scheduled <<- c(scheduled, id)
    f()
  }
  first <- droma:::.droma_task_submit("advanced", advanced(), con)
  second <- droma:::.droma_task_submit("advanced", advanced("CCLE"), con,
                                       schedule = note("second"))
  expect_identical(scheduled, character(0))
  droma:::.droma_task_run_to_end(first)
  expect_identical(scheduled, "second")
  expect_identical(droma:::.droma_task_status(second)$status, "done")
})

test_that("a screen that runs too long is stopped like a user stop", {
  clear_tasks()
  skip_if_not(exists("local_mocked_bindings", envir = asNamespace("testthat")),
              "testthat too old for local_mocked_bindings")
  testthat::local_mocked_bindings(
    .droma_task_max_seconds = function() 0, .package = "droma"
  )
  id <- droma:::.droma_task_submit("advanced", advanced(), con)
  droma:::.droma_task_run_to_end(id)
  s <- droma:::.droma_task_status(id)
  expect_identical(s$status, "cancelled")
  expect_match(s$message, "time limit")
  expect_identical(droma:::.droma_tasks_active(), character(0))
})

test_that("a full queue refuses a new screen and says how long it is", {
  clear_tasks()
  skip_if_not(exists("local_mocked_bindings", envir = asNamespace("testthat")),
              "testthat too old for local_mocked_bindings")
  # one waiting screen is the most this queue holds
  testthat::local_mocked_bindings(
    .droma_task_queue_capacity = function() 1L, .package = "droma"
  )
  first <- droma:::.droma_task_submit("advanced", advanced(), con)
  second <- droma:::.droma_task_submit("advanced", advanced("CCLE"), con)
  # a twin still attaches to a queued screen when the queue is full
  expect_identical(droma:::.droma_task_submit("advanced", advanced("CCLE"), con), second)
  full <- tryCatch(droma:::.droma_task_submit("cross", cross(), con),
                   droma_task_queue_full = identity)
  expect_s3_class(full, "droma_task_queue_full")
  expect_match(conditionMessage(full), "1 waiting")
  expect_identical(length(droma:::.droma_tasks_active()), 2L)
  # a stopped waiter makes room for the next one
  expect_true(droma:::.droma_task_cancel(second))
  expect_type(droma:::.droma_task_submit("cross", cross(), con), "character")
  expect_identical(length(droma:::.droma_tasks_active()), 2L)
})

test_that("a queued screen that is stopped leaves the queue without running", {
  clear_tasks()
  first <- droma:::.droma_task_submit("advanced", advanced(), con)
  second <- droma:::.droma_task_submit("advanced", advanced("CCLE"), con)
  third <- droma:::.droma_task_submit("cross", cross(), con)
  expect_true(droma:::.droma_task_cancel(second))
  expect_identical(droma:::.droma_task_status(second)$status, "cancelled")
  expect_identical(droma:::.droma_task_status(third)$queue_position, 1L)
  droma:::.droma_task_run_to_end(first)
  expect_true(droma:::.droma_task_status(third)$status %in% c("running", "done"))
  droma:::.droma_task_run_to_end(third)
  expect_identical(droma:::.droma_task_status(third)$status, "done")
})

test_that("only the supported screen kinds run as tasks", {
  clear_tasks()
  expect_error(droma:::.droma_task_submit("pair", list(), con), "advanced.*cross")
})

test_that("a single-dataset task preserves the synchronous result and its exports", {
  clear_tasks()
  params <- list(project = "CCLE", drug = "Paclitaxel", max_features = 7L,
                 plot_data = FALSE, top_n = 0L)
  id <- droma:::.droma_task_submit("batch", params, con)
  droma:::.droma_task_run_to_end(id)
  expect_identical(droma:::.droma_task_result(id), droma_api_batch(con, params))
  result <- droma:::.droma_task_result(id, plot_data = TRUE, format = "svg")
  expect_equal(nrow(result$plot_data$volcano), 7L)
  expect_match(rawToChar(base64enc::base64decode(result$plots$volcano)), "<svg", fixed = TRUE)
})

test_that("a failing task reports the error and releases the slot", {
  clear_tasks()
  # an unknown dataset or drug is not a failure (its combinations are
  # skipped); an adjustment method that does not exist is
  id <- droma:::.droma_task_submit("advanced", c(advanced(), list(adjust_method = "no such method")), con)
  droma:::.droma_task_run_to_end(id)
  status <- droma:::.droma_task_status(id)
  expect_identical(status$status, "error")
  expect_match(status$message, ".")
  expect_identical(droma:::.droma_tasks_active(), character(0))
})

test_that("a cross task ends with the synchronous endpoint's answer", {
  clear_tasks()
  id <- droma:::.droma_task_submit("cross", cross(), con)
  droma:::.droma_task_run_to_end(id)
  expect_identical(droma:::.droma_task_result(id), droma_api_cross(con, cross()))
})

test_that("an unknown task is not found", {
  clear_tasks()
  expect_identical(droma:::.droma_task_status("nope")$status, "missing")
  expect_null(droma:::.droma_task_result("nope"))
  expect_false(droma:::.droma_task_cancel("nope"))
})

test_that("finished tasks do not pile up", {
  clear_tasks()
  for (i in 1:(droma:::.droma_tasks_keep() + 3L)) {
    id <- droma:::.droma_task_submit("advanced", advanced(), con)
    droma:::.droma_task_run_to_end(id)
  }
  expect_lte(length(droma:::.droma_tasks_all()), droma:::.droma_tasks_keep())
})

test_that("a finished task serves the downloads without running the screen again", {
  clear_tasks()
  params <- c(advanced(), list(plot_data = FALSE))
  id <- droma:::.droma_task_submit("advanced", params, con)
  droma:::.droma_task_run_to_end(id)
  thin <- droma:::.droma_task_result(id)
  expect_null(thin$plot_data)
  # the figure the task kept answers both download variants
  with_data <- droma:::.droma_task_result(id, plot_data = TRUE)
  expect_identical(with_data$data, thin$data)
  expect_true(is.list(with_data$plot_data$volcano))
  expect_identical(nrow(with_data$plot_data$volcano), params$max_features)
  svg <- droma:::.droma_task_result(id, format = "svg")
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
  id <- droma:::.droma_task_submit("advanced", advanced(), con)
  for (i in 1:60) {
    droma:::.droma_task_step(id)
    s <- droma:::.droma_task_status(id)
    if (identical(s$stage, "computing") && s$progress > 0) break
    if (!s$status %in% c("queued", "running")) break
  }
  expect_true(droma:::.droma_task_cancel(id))
  # the pooling is the next slice's work, not the cancel's
  droma:::.droma_task_drain(id)
  res <- droma:::.droma_task_result(id, plot_data = TRUE)
  expect_true(res$cancelled)
  # nothing was pooled, so there is no volcano; the computed combination is
  # still served in the single-dataset table
  expect_gt(nrow(res$single), 0L)
  expect_null(res$plot_data$volcano)
})

test_that("a stop is an order, not a finished state: the result follows later", {
  clear_tasks()
  id <- droma:::.droma_task_submit("advanced", advanced(), con)
  for (i in 1:3) droma:::.droma_task_step(id)
  droma:::.droma_task_cancel(id)
  # the order is in, but nothing has been pooled yet
  expect_identical(droma:::.droma_task_status(id)$status, "cancelling")
  expect_null(droma:::.droma_task_result(id))
  # the next slice does the pooling
  expect_false(droma:::.droma_task_step(id))
  expect_identical(droma:::.droma_task_status(id)$status, "cancelled")
  res <- droma:::.droma_task_result(id)
  expect_true(res$cancelled)
  # asking again changes nothing
  expect_false(droma:::.droma_task_cancel(id))
})

test_that("a queued task that is stopped before it ran has no result, and says so", {
  clear_tasks()
  id <- droma:::.droma_task_submit("advanced", advanced(), con)
  expect_true(droma:::.droma_task_cancel(id))
  expect_false(droma:::.droma_task_step(id))
  expect_identical(droma:::.droma_task_status(id)$status, "cancelled")
  expect_null(droma:::.droma_task_result(id))
})

test_that("a stop during loading does not read another table", {
  clear_tasks()
  skip_if_not(exists("local_mocked_bindings", envir = asNamespace("testthat")),
              "testthat too old for local_mocked_bindings")
  reads <- new.env(parent = emptyenv())
  reads$n <- 0L
  real <- droma:::.droma_load_matrix_cached
  # Count every read through the loader the cursor uses. A trace() cannot
  # see this test's environment, so the wrapper is installed in the package
  # namespace for the duration of the test.
  testthat::local_mocked_bindings(
    .droma_load_matrix_cached = function(...) {
      reads$n <- reads$n + 1L
      real(...)
    },
    .package = "droma"
  )
  params <- advanced(max_features = 50L)
  id <- droma:::.droma_task_submit("advanced", params, con)
  droma:::.droma_task_step(id)
  expect_gt(reads$n, 0L)
  before <- reads$n
  expect_true(droma:::.droma_task_cancel(id))
  expect_false(droma:::.droma_task_step(id))
  # the stop is answered from the plan; the remaining tables stay unread
  expect_identical(reads$n, before)
  expect_identical(droma:::.droma_task_status(id)$status, "cancelled")
  res <- droma:::.droma_task_result(id)
  expect_true(res$cancelled)
  expect_identical(nrow(res$data), 0L)
  expect_gt(res$n_pending, 0L)
})

test_that("a stop after the last block keeps the pooled result", {
  clear_tasks()
  params <- advanced("CCLE", "CCLE", max_features = 300L)
  id <- droma:::.droma_task_submit("advanced", params, con)
  repeat {
    droma:::.droma_task_step(id)
    s <- droma:::.droma_task_status(id)
    if ((identical(s$stage, "computing") && s$progress == 1) ||
        !s$status %in% c("queued", "running")) break
  }
  expect_true(droma:::.droma_task_cancel(id))
  expect_false(droma:::.droma_task_step(id))
  s <- droma:::.droma_task_status(id)
  expect_identical(s$status, "cancelled")
  # the old pending range counted backwards at the last block and the task
  # ended in an error with no result
  expect_null(s$message)
  res <- droma:::.droma_task_result(id)
  expect_true(res$cancelled)
  expect_gt(nrow(res$single), 0L)
})

test_that("a finished task lets go of the matrices it screened", {
  clear_tasks()
  droma:::.droma_matrix_cache_disable()
  id <- droma:::.droma_task_submit("advanced", advanced(), con)
  droma:::.droma_task_run_to_end(id)
  task <- get(id, envir = droma:::.droma_tasks)
  # the cursor held the screen matrices while it worked; a finished task
  # must not keep them for as long as its result is kept
  expect_null(task$cursor)
  # what the task is kept for still works
  thin <- droma:::.droma_task_result(id)
  expect_gt(nrow(thin$data), 0L)
  expect_true(is.list(droma:::.droma_task_result(id, plot_data = TRUE)$plot_data$volcano))
  svg <- droma:::.droma_task_result(id, format = "svg")
  expect_identical(svg$data, thin$data)
})

test_that("a full-feature task matches the synchronous endpoint", {
  skip_if_too_slow()
  clear_tasks()
  params <- advanced(max_features = NULL)
  id <- droma:::.droma_task_submit("advanced", params, con)
  droma:::.droma_task_run_to_end(id)
  got <- droma:::.droma_task_result(id, plot_data = TRUE)
  expect_identical(droma:::.droma_task_status(id)$status, "done")
  expect_gt(nrow(got$plot_data$volcano), 1000L)
  expect_identical(droma:::.droma_task_result(id),
                   droma_api_batch_advanced(con, params))
})

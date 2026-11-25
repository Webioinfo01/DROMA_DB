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

advanced <- function(drug_projects = c("CCLE", "GDSC2"), omic_projects = c("CCLE", "GDSC")) {
  list(direction = "features", drug_projects = drug_projects,
       omic_projects = omic_projects, feature_type = "mRNA", metric = "auc",
       min_samples = 3, top_n = 25, plot_data = FALSE, drug = "Paclitaxel")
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

test_that("cancelling stops the task at the next slice", {
  clear_tasks()
  id <- DROMAS:::.dromas_task_submit("advanced", advanced(), con)
  # run two slices, then cancel
  DROMAS:::.dromas_task_step(id); DROMAS:::.dromas_task_step(id)
  before <- DROMAS:::.dromas_task_status(id)
  DROMAS:::.dromas_task_cancel(id)
  expect_identical(DROMAS:::.dromas_task_status(id)$status, "cancelled")
  for (i in 1:50) DROMAS:::.dromas_task_step(id)
  after <- DROMAS:::.dromas_task_status(id)
  expect_identical(after$status, "cancelled")
  expect_lte(after$progress, before$progress)
})

test_that("a cancelled advanced task keeps the combinations it finished", {
  clear_tasks()
  id <- DROMAS:::.dromas_task_submit("advanced", advanced(), con)
  # let it load and compute the first combination, then stop
  seen <- 0L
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
  expect_gt(nrow(res$data), 0L)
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

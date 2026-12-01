# Scheduler tests use a tiny cursor and a controlled event loop. They cover
# callbacks and admission, independently of the statistics/data tests.
queue_fixture <- function() {
  droma:::.droma_tasks_clear()
  state <- new.env(parent = emptyenv())
  state$callbacks <- list()
  state$clock <- 0
  state$started <- character()
  state$schedule <- function(f) state$callbacks[[length(state$callbacks) + 1L]] <- f
  state$tick <- function() {
    f <- state$callbacks[[1L]]
    state$callbacks <- state$callbacks[-1L]
    f()
  }
  state$cursor <- function(kind, params, con, cancel = NULL) {
    state$started <- c(state$started, params$name)
    n <- 0L
    list(slice = function() { n <<- n + 1L; n < 2L },
         progress = function() list(stage = "computing", done = n, total = 2, unit = "blocks"),
         finish = function(cancelled = FALSE) list(status = "ok", cancelled = cancelled),
         volcano = NULL)
  }
  state$submit <- function(name, client = NULL) droma:::.droma_task_submit(
    "advanced", list(name = name), NULL, schedule = state$schedule, client = client)
  state
}

test_that("the actual runner promotes the next waiter after cancellation", {
  q <- queue_fixture()
  testthat::local_mocked_bindings(.droma_task_new_cursor = q$cursor,
    .droma_task_clock = function() q$clock, .droma_task_slice_seconds = -1, .package = "droma")
  first <- q$submit("one")
  second <- q$submit("two")
  q$tick()
  expect_identical(q$started, "one")
  droma:::.droma_task_cancel(first)
  q$tick()
  expect_identical(droma:::.droma_task_status(first)$status, "cancelled")
  expect_identical(droma:::.droma_task_status(second)$status, "running")
  while (length(q$callbacks)) q$tick()
  expect_identical(q$started, c("one", "two"))
  expect_identical(droma:::.droma_task_status(second)$status, "done")
})

test_that("timeouts release the slot and waiting time does not consume the next runtime", {
  q <- queue_fixture()
  testthat::local_mocked_bindings(.droma_task_new_cursor = q$cursor,
    .droma_task_clock = function() q$clock, .droma_task_slice_seconds = -1, .package = "droma")
  first <- q$submit("one")
  second <- q$submit("two")
  q$tick()
  q$clock <- 601
  q$tick()
  expect_match(droma:::.droma_task_status(first)$message, "time limit")
  while (length(q$callbacks)) q$tick()
  expect_identical(droma:::.droma_task_status(second)$status, "done")
})

test_that("a zero-waiter queue still allows an idle slot", {
  q <- queue_fixture()
  testthat::local_mocked_bindings(.droma_task_queue_capacity = function() 0L, .package = "droma")
  first <- q$submit("one")
  expect_identical(droma:::.droma_task_status(first)$status, "running")
  expect_error(q$submit("two"), class = "droma_task_queue_full")
})

test_that("one client cannot occupy more than two outstanding slots across entry points", {
  q <- queue_fixture()
  one <- q$submit("one", "client-a")
  two <- q$submit("two", "client-a")
  expect_identical(q$submit("two", "client-a"), two)
  expect_error(q$submit("three", "client-a"), class = "droma_task_client_full")
  other <- q$submit("three", "client-b")
  expect_identical(droma:::.droma_task_status(other)$queue_position, 2L)
  expect_error(droma:::.droma_task_cancel(one, client = "client-b"), class = "droma_task_forbidden")
  expect_identical(droma:::.droma_task_status(one)$status, "running")
  expect_true(droma:::.droma_task_cancel(two, client = "client-a"))
  expect_type(q$submit("four", "client-a"), "character")
})

test_that("different clients do not share a cancellation handle", {
  q <- queue_fixture()
  one <- q$submit("same", "client-a")
  other <- q$submit("same", "client-b")
  expect_false(identical(one, other))
  droma:::.droma_task_cancel(other, client = "client-b")
  expect_identical(droma:::.droma_task_status(one)$status, "running")
})

test_that("submissions are limited across repeated completed jobs and old rate keys expire", {
  q <- queue_fixture()
  testthat::local_mocked_bindings(.droma_task_new_cursor = q$cursor,
    .droma_task_clock = function() q$clock, .droma_task_rate_max = function() 2L, .package = "droma")
  q$submit("one", "client-a")
  while (length(q$callbacks)) q$tick()
  q$submit("two", "client-a")
  while (length(q$callbacks)) q$tick()
  expect_error(q$submit("three", "client-a"), class = "droma_task_rate_limited")
  q$clock <- 61
  expect_type(q$submit("three", "client-a"), "character")
})

test_that("cancelled waiters and failed jobs obey result retention too", {
  q <- queue_fixture()
  q$submit("running")
  for (i in 1:30) {
    id <- q$submit(paste0("waiter", i))
    droma:::.droma_task_cancel(id)
  }
  expect_lte(length(droma:::.droma_tasks_all()), droma:::.droma_tasks_keep() + 1L)
})

test_that("a native R execution deadline interrupts a long slice and starts the next job", {
  q <- queue_fixture()
  cursor <- q$cursor
  testthat::local_mocked_bindings(
    .droma_task_new_cursor = function(kind, params, con, cancel = NULL) {
      out <- cursor(kind, params, con, cancel)
      if (params$name == "slow") out$slice <- function() { repeat sqrt(42) }
      out
    }, .droma_task_max_seconds = function() 0.05, .package = "droma")
  first <- q$submit("slow")
  second <- q$submit("fast")
  while (length(q$callbacks)) q$tick()
  expect_identical(droma:::.droma_task_status(first)$status, "cancelled")
  expect_match(droma:::.droma_task_status(first)$message, "time limit")
  expect_identical(droma:::.droma_task_status(second)$status, "done")
})

test_that("synchronous HTTP work cannot bypass queued screens or retain a time limit", {
  q <- queue_fixture()
  q$submit("running")
  expect_error(droma:::.droma_sync_screen(stop("must not execute"), "client-a"),
               class = "droma_task_busy")
  droma:::.droma_tasks_clear()
  testthat::local_mocked_bindings(.droma_sync_max_seconds = function() 0.05, .package = "droma")
  expect_error(droma:::.droma_sync_screen({ repeat sqrt(42) }, "client-a"), "elapsed time limit")
  expect_identical(droma:::.droma_sync_screen(42, "client-a"), 42)
})

test_that("only a loopback proxy may supply the original client identity", {
  req <- list(REMOTE_ADDR = "127.0.0.1", HTTP_X_REAL_IP = "203.0.113.1")
  expect_identical(droma:::.droma_request_client(req), "203.0.113.1")
  req$REMOTE_ADDR <- "203.0.113.2"
  expect_identical(droma:::.droma_request_client(req), "203.0.113.2")
  req <- list(REMOTE_ADDR = "127.0.0.1", HTTP_X_REAL_IP = "forged, header")
  expect_identical(droma:::.droma_request_client(req), "127.0.0.1")
})

test_that("a failed scheduler releases the slot and gives the caller a terminal task", {
  q <- queue_fixture()
  id <- droma:::.droma_task_submit("advanced", list(name = "one"), NULL,
                                 schedule = function(f) stop("later failed"))
  expect_identical(droma:::.droma_task_status(id)$status, "error")
  expect_match(droma:::.droma_task_status(id)$message, "later failed")
  next_id <- q$submit("two")
  expect_identical(droma:::.droma_task_status(next_id)$status, "running")
})

test_that("a completed long job is retained ahead of previously cancelled waiters", {
  q <- queue_fixture()
  testthat::local_mocked_bindings(.droma_task_new_cursor = q$cursor, .package = "droma")
  first <- q$submit("long")
  for (i in 1:12) droma:::.droma_task_cancel(q$submit(paste0("cancel", i)))
  while (length(q$callbacks)) q$tick()
  expect_identical(droma:::.droma_task_status(first)$status, "done")
  expect_identical(droma:::.droma_task_result(first)$status, "ok")
})

test_that("timeout reporting survives failure in the bounded cancellation drain", {
  q <- queue_fixture()
  testthat::local_mocked_bindings(.droma_task_new_cursor = q$cursor,
    .droma_task_clock = function() q$clock, .droma_task_slice_seconds = -1,
    .droma_task_drain_seconds = function() 0.05, .package = "droma")
  first <- q$submit("one")
  q$tick()
  task <- droma:::.droma_task_get(first)
  task$cursor$finish <- function(cancelled = FALSE) { repeat sqrt(42) }
  q$clock <- 601
  q$tick()
  expect_identical(droma:::.droma_task_status(first)$status, "cancelled")
  expect_match(droma:::.droma_task_status(first)$message, "exceeded the 600 s time limit")
  expect_null(droma:::.droma_tasks_running())
})

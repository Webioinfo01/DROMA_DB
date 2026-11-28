# A cold load is one SELECT per table, seconds long for a wide one, and a
# new drug is always cold (its sample columns differ, so the matrix cache
# misses). .dromas_load_matrix() reads a table in batches of rows so that a
# long load can report progress and be stopped, like the statistics can.

# Tiny batches exercise the same query loop on 23 rows as on 18,881, including
# a short final batch. Known values also check sample order and missing cells
# without depending on a second call to the loader as the only reference.
tmp <- tempfile(fileext = ".sqlite")
con <- DBI::dbConnect(RSQLite::SQLite(), tmp)
on.exit({ DBI::dbDisconnect(con); unlink(tmp) }, add = TRUE)
fixture <- data.frame(
  feature_id = sprintf("GENE_%02d", seq_len(23)),
  "sample 1" = seq_len(23) / 10,
  "sample-2" = c(NA_real_, -seq_len(22) / 3),
  unused = 0,
  check.names = FALSE
)
DBI::dbWriteTable(con, "Slice_mRNA", fixture)
samples <- c("sample-2", "sample 1")
whole <- as.matrix(fixture[, samples])
rownames(whole) <- fixture$feature_id
DROMAS:::.dromas_matrix_cache_disable()
on.exit(DROMAS:::.dromas_matrix_cache_disable(), add = TRUE)

test_that("a table read in batches equals the table read at once", {
  expect_identical(dromas_load_matrix(con, "Slice_mRNA", samples = samples), whole)
  for (rows in c(1L, 7L, 23L, 24L, Inf)) {
    expect_identical(
      DROMAS:::.dromas_load_matrix(con, "Slice_mRNA", samples = samples, batch_rows = rows),
      whole
    )
  }
  # with a feature selection the read is batched on the features already
  features <- fixture$feature_id[c(5, 2, 17)]
  expect_identical(
    DROMAS:::.dromas_load_matrix(con, "Slice_mRNA", features = features,
                                 samples = samples, batch_rows = 1L),
    whole[features, , drop = FALSE]
  )
})

test_that("loading reports its progress by rows and reaches the row count", {
  seen <- list()
  m <- DROMAS:::.dromas_load_matrix(
    con, "Slice_mRNA", samples = samples, batch_rows = 7L,
    progress = function(done, total) seen[[length(seen) + 1L]] <<- c(done, total)
  )
  dones <- vapply(seen, function(x) x[[1]], numeric(1))
  totals <- vapply(seen, function(x) x[[2]], numeric(1))
  expect_identical(unique(totals), 23)
  expect_identical(dones, c(7, 14, 21, 23))
  expect_identical(m, whole)
})

test_that("a stopped load returns the rows read so far", {
  batches <- 0L
  part <- DROMAS:::.dromas_load_matrix(
    con, "Slice_mRNA", samples = samples, batch_rows = 7L,
    progress = function(done, total) batches <<- batches + 1L,
    cancel = function() batches >= 2L
  )
  expect_true(isTRUE(attr(part, "cancelled")))
  expect_identical(nrow(part), 14L)
  # the rows read so far are the table's first rows, value for value
  bare <- part; attr(bare, "cancelled") <- NULL
  expect_identical(bare, whole[1:14, , drop = FALSE])
  # stopped before the first batch: nothing, and still a matrix
  none <- DROMAS:::.dromas_load_matrix(
    con, "Slice_mRNA", samples = samples, batch_rows = 7L, cancel = function() TRUE
  )
  expect_identical(dim(none), c(0L, length(samples)))
  expect_true(is.matrix(none))
})

test_that("the cached loader passes the hooks through, on a miss only", {
  DROMAS:::.dromas_matrix_cache_enable(64)
  calls <- 0L
  cold <- DROMAS:::.dromas_load_matrix_cached(
    con, "Slice_mRNA", samples = samples, batch_rows = 5L,
    progress = function(done, total) calls <<- calls + 1L
  )
  expect_identical(calls, 5L)
  expect_identical(cold, whole)
  # a hit reads nothing, so there is no progress to report
  calls <- 0L
  warm <- DROMAS:::.dromas_load_matrix_cached(
    con, "Slice_mRNA", samples = samples, batch_rows = 5L,
    progress = function(done, total) calls <<- calls + 1L
  )
  expect_identical(calls, 0L)
  expect_identical(warm, cold)
})

test_that("a table that cannot be ordered by rowid is read at once", {
  # WITHOUT ROWID tables have no rowid; the batched query fails and the
  # whole-table query takes over
  tmp <- tempfile(fileext = ".sqlite")
  dbc <- DBI::dbConnect(RSQLite::SQLite(), tmp)
  on.exit({ DBI::dbDisconnect(dbc); unlink(tmp) }, add = TRUE)
  DBI::dbWriteTable(dbc, "T_mRNA",
                    data.frame(feature_id = c("a", "b", "c"), s1 = 1:3, s2 = 3:1))
  DBI::dbExecute(dbc, "DROP TABLE T_mRNA")
  DBI::dbExecute(dbc, "CREATE TABLE T_mRNA (feature_id TEXT PRIMARY KEY, s1 REAL, s2 REAL) WITHOUT ROWID")
  DBI::dbExecute(dbc, "INSERT INTO T_mRNA VALUES ('a', 1, 3), ('b', 2, 2), ('c', 3, 1)")
  seen <- 0L
  m <- DROMAS:::.dromas_load_matrix(
    dbc, "T_mRNA", samples = c("s1", "s2"), batch_rows = 1L,
    progress = function(done, total) seen <<- seen + 1L
  )
  expect_identical(unname(m), matrix(c(1, 2, 3, 3, 2, 1), nrow = 3L))
  expect_identical(rownames(m), c("a", "b", "c"))
  expect_identical(seen, 0L)
})

test_that("real expression data agrees across realistic batch sizes", {
  skip_if_no_db()
  real_con <- dromas_connect(dromas_test_db())
  on.exit(dromas_disconnect(real_con), add = TRUE)
  real_samples <- head(DROMAS:::.dromas_sample_columns(real_con, "CCLE_mRNA"), 60)
  expected <- DROMAS:::.dromas_load_matrix(
    real_con, "CCLE_mRNA", samples = real_samples, batch_rows = Inf
  )
  expect_identical(nrow(expected), 18881L)
  for (rows in c(4000L, 10000L, 50000L)) {
    expect_identical(DROMAS:::.dromas_load_matrix(
      real_con, "CCLE_mRNA", samples = real_samples, batch_rows = rows
    ), expected)
  }
})

test_that("tiny batches also agree on the full real expression table", {
  skip_if_too_slow()
  skip_if_no_db()
  real_con <- dromas_connect(dromas_test_db())
  on.exit(dromas_disconnect(real_con), add = TRUE)
  real_samples <- head(DROMAS:::.dromas_sample_columns(real_con, "CCLE_mRNA"), 60)
  expected <- DROMAS:::.dromas_load_matrix(
    real_con, "CCLE_mRNA", samples = real_samples, batch_rows = Inf
  )
  for (rows in c(1L, 7L)) {
    expect_identical(DROMAS:::.dromas_load_matrix(
      real_con, "CCLE_mRNA", samples = real_samples, batch_rows = rows
    ), expected)
  }
})

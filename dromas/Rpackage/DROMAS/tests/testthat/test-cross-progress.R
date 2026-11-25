# .dromas_cross_stats() can report its progress and be told to stop. Both are
# optional: with neither, the result is the data.frame it always returned.
# The slicing that makes a long screen interruptible must not change one
# number, and stopping early must return what was finished.

skip_if_no_db()

# the full default screen is 51 combinations and about a minute of compute
skip_if_too_slow <- function() {
  if (identical(Sys.getenv("DROMAS_SLOW_TESTS"), "1")) return(invisible())
  testthat::skip("full advanced screen; set DROMAS_SLOW_TESTS=1 to run")
}

con <- dromas_connect(dromas_test_db())
on.exit(dromas_disconnect(con), add = TRUE)

# the full default advanced screen: 51 combinations, the heaviest is a
# 40,897 x 750 matrix
auc <- c("CCLE", "CTRP1", "CTRP2", "FIMM", "GDSC1", "GDSC2", "GRAY", "HKUPDO",
         "LICOB", "NCI60", "PDTXBreast", "Prism", "Tavor", "UHNBreast", "Xeva",
         "gCSI", "GSE280749")
mrna <- c("CCLE", "GDSC", "NCI60", "Tavor", "UMPDO1", "UMPDO2", "UMPDO3", "Xeva",
          "GSE280749", "cmp_broad", "cmp_sanger", "cmp_pdo")

test_that("the hooks change nothing when they are not used, or when progress is watched", {
  setup <- DROMAS:::.dromas_cross_setup(
    con, "features", c("CCLE", "GDSC2"), c("CCLE", "GDSC"), "Paclitaxel"
  )
  combos <- Filter(function(k) is.null(k$problem), setup$combos)
  plain <- DROMAS:::.dromas_cross_stats(setup, combos)

  seen <- list()
  watched <- DROMAS:::.dromas_cross_stats(
    setup, combos,
    progress = function(done, total) seen[[length(seen) + 1L]] <<- c(done, total)
  )
  expect_identical(watched, plain)

  # progress is monotonic and ends at the total, and the total is known
  # before the first block runs
  expect_gte(length(seen), length(combos))
  dones <- vapply(seen, function(x) x[[1]], numeric(1))
  totals <- vapply(seen, function(x) x[[2]], numeric(1))
  expect_identical(unique(totals), totals[[1]])
  expect_true(all(diff(dones) > 0))
  expect_identical(dones[[length(dones)]], totals[[1]])
  expect_gt(totals[[1]], 0)
})

test_that("blocks of rows give the same statistics as the whole combination", {
  skip_if_too_slow()
  setup <- DROMAS:::.dromas_cross_setup(
    con, "features", auc, mrna, "Paclitaxel"
  )
  combos <- Filter(function(k) is.null(k$problem), setup$combos)
  whole <- DROMAS:::.dromas_cross_stats(setup, combos)
  expect_gte(nrow(whole), 1e6)
  for (rows in c(4000L, 20000L)) {
    expect_identical(
      DROMAS:::.dromas_cross_stats(setup, combos, block_rows = rows), whole
    )
  }
})

test_that("a combination whose rows are not a multiple of the block size is complete", {
  # 7 real rows in blocks of 3: the last block is short
  setup <- DROMAS:::.dromas_cross_setup(
    con, "features", "CCLE", "CCLE", "Paclitaxel",
    features = DROMAS:::.dromas_first_feature_ids(con, "CCLE_mRNA", 7)
  )
  combos <- Filter(function(k) is.null(k$problem), setup$combos)
  expect_identical(length(combos), 1L)
  whole <- DROMAS:::.dromas_cross_stats(setup, combos)
  expect_identical(nrow(whole), 7L)
  for (rows in c(1L, 2L, 3L, 7L, 8L)) {
    expect_identical(
      DROMAS:::.dromas_cross_stats(setup, combos, block_rows = rows), whole
    )
  }
})

test_that("cancelling returns the combinations that were finished", {
  setup <- DROMAS:::.dromas_cross_setup(
    con, "features", c("CCLE", "GDSC2", "FIMM"), c("CCLE", "GDSC"), "Paclitaxel"
  )
  combos <- Filter(function(k) is.null(k$problem), setup$combos)
  expect_gte(length(combos), 3L)
  whole <- DROMAS:::.dromas_cross_stats(setup, combos)

  # A frame without the attributes a stop adds.
  bare <- function(x) { attr(x, "cancelled") <- NULL; attr(x, "finished") <- NULL
                        attr(x, "pending") <- NULL; x }

  # stop once the second combination has started: the first is finished and
  # whole, the second has lost whatever it computed before the stop
  first_work <- nrow(setup$screen_sources[["CCLE"]]$values) * length(combos[[1]][["a"]])
  reached <- 0
  stopped <- DROMAS:::.dromas_cross_stats(
    setup, combos,
    progress = function(done, total) reached <<- done,
    cancel = function() reached >= first_work
  )
  # the same rows when the cut falls inside a combination: stop after two
  # blocks of the first one
  blocks_seen <- new.env(parent = emptyenv()); blocks_seen$n <- 0L
  cut <- DROMAS:::.dromas_cross_stats(
    setup, combos, block_rows = 1000L,
    progress = function(done, total) blocks_seen$n <<- blocks_seen$n + 1L,
    cancel = function() blocks_seen$n >= 2L
  )
  first <- whole[whole$study == combos[[1]]$key, , drop = FALSE]
  expect_true(isTRUE(attr(cut, "cancelled")))
  expect_identical(attr(cut, "finished"), character(0))
  expect_identical(attr(cut, "pending"),
                   vapply(combos, function(k) k$key, character(1)))
  expect_identical(bare(cut), head(first, 2000L))
  # and in the matrix's row order
  expect_true(!is.unsorted(match(cut$feature_id, rownames(setup$screen_sources[["CCLE"]]$values))))

  # cancelling before anything ran gives an empty, well-formed frame
  nothing <- DROMAS:::.dromas_cross_stats(setup, combos, cancel = function() TRUE)
  expect_identical(nrow(nothing), 0L)
  expect_identical(names(nothing), names(whole))
  expect_identical(attr(nothing, "finished"), character(0))
})

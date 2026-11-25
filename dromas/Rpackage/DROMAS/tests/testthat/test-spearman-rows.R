# The row-wise Spearman screen must reproduce what the engine reported before
# it existed: cor(t(x), y, method = "spearman", use = "pairwise.complete.obs")
# plus the per-row tie test of .dromas_any_ties(). These tests compare the two
# routes number by number, on data shaped like a real screen (many rows, one
# anchor, a different missing pattern per row, tied values on both sides).

make_screen <- function(rows, cols, na_rate, tie_breaks = NULL) {
  rng <- matrix(stats::rnorm(rows * cols), nrow = rows)
  na <- matrix(stats::runif(rows * cols) < na_rate, nrow = rows)
  rng[na] <- NA_real_
  if (!is.null(tie_breaks)) {
    # discrete values produce tied ranks inside rows and inside the anchor
    disc <- matrix(sample(tie_breaks, rows * cols, replace = TRUE), nrow = rows)
    disc[na] <- NA_real_
    which_disc <- matrix(stats::runif(rows * cols) < 0.5, nrow = rows)
    rng[which_disc] <- disc[which_disc]
  }
    rownames(rng) <- sprintf("f%04d", seq_len(rows))
    colnames(rng) <- sprintf("s%03d", seq_len(cols))
  rng
}

reference_rho <- function(x, y) {
  as.numeric(suppressWarnings(stats::cor(
    t(x), y, method = "spearman", use = "pairwise.complete.obs"
  )))
}

# cor() drops non-finite values to NA *before* ranking on the y side but
# counts them as missing on the x side; the screen converts them first.
prepare <- function(x, y) {
  keep <- is.finite(y)
  x <- x[, keep, drop = FALSE]
  y <- y[keep]
  x[!is.finite(x)] <- NA_real_
  list(x = x, y = y)
}

test_that(".dromas_spearman_rows reproduces cor(spearman) without ties or NAs", {
  set.seed(1)
  x <- make_screen(300, 60, na_rate = 0)
  y <- stats::rnorm(60)
  got <- DROMAS:::.dromas_spearman_rows(x, y)
  expect_equal(got$rho, reference_rho(x, y), tolerance = 1e-12)
  expect_false(any(got$tied))
  expect_identical(got$n, as.integer(rep(60L, 300L)))
})

test_that(".dromas_spearman_rows reproduces cor(spearman) with a missing pattern per row", {
  set.seed(2)
  x <- make_screen(400, 80, na_rate = 0.25)
  y <- stats::rnorm(80)
  got <- DROMAS:::.dromas_spearman_rows(x, y)
  expect_equal(got$rho, reference_rho(x, y), tolerance = 1e-12)
  expect_identical(got$n, as.integer(rowSums(!is.na(x))))
})

test_that(".dromas_spearman_rows reproduces cor(spearman) with ties in rows and in the anchor", {
  set.seed(3)
  x <- make_screen(400, 70, na_rate = 0.15, tie_breaks = c(-1, 0, 1, 2))
  y <- sample(c(-1, 0, 0, 1, 2), 70, replace = TRUE)   # tied anchor
  got <- DROMAS:::.dromas_spearman_rows(x, y)
  expect_equal(got$rho, reference_rho(x, y), tolerance = 1e-12)
  # tie flag identical to the engine's previous per-row test
  p <- prepare(x, y)
  expect_identical(got$tied, DROMAS:::.dromas_any_ties(p$x, p$y))
  expect_true(any(got$tied))
})

test_that(".dromas_spearman_rows keeps cor()'s NA for constant rows and short rows", {
  x <- rbind(
    c(1, 2, 3, 4, 5, 6),          # fine
    c(2, 2, 2, 2, 2, 2),          # constant row -> NA
    c(1, NA, NA, NA, NA, 2),      # 2 complete pairs -> NA (n - 2 = 0)
    c(NA, NA, NA, NA, NA, NA)     # no data -> NA
  )
  y <- c(3, 1, 4, 1, 5, 9)
  got <- DROMAS:::.dromas_spearman_rows(x, y)
  expect_equal(got$rho, reference_rho(x, y), tolerance = 1e-12)
  # cor() defines n = 2 (always exactly +-1); the screen callers apply
  # their own n > 2 rule afterwards, so the rows route must not pre-filter
  expect_identical(is.finite(got$rho), c(TRUE, FALSE, TRUE, FALSE))
  expect_identical(got$n, c(6L, 6L, 2L, 0L))
})

test_that(".dromas_spearman_rows drops a non-finite anchor value like combo_pairs()", {
  x <- make_screen(50, 30, na_rate = 0.1)
  y <- stats::rnorm(30)
  y[c(3, 17)] <- NA_real_
  p <- prepare(x, y)
  got <- DROMAS:::.dromas_spearman_rows(p$x, p$y)
  expect_equal(got$rho, reference_rho(p$x, p$y), tolerance = 1e-12)
})

test_that(".dromas_spearman_rows handles edge shapes", {
  # one row, one column-of-data
  x1 <- matrix(c(1, 2, 3, NA, 5), nrow = 1, dimnames = list("a", NULL))
  got <- DROMAS:::.dromas_spearman_rows(x1, c(5, 4, 3, 2, 1))
  expect_equal(got$rho, -1, tolerance = 1e-12)
  expect_identical(got$n, 4L)
  # zero rows
  x0 <- matrix(numeric(0), nrow = 0L, ncol = 4L)
  got0 <- DROMAS:::.dromas_spearman_rows(x0, 1:4)
  expect_length(got0$rho, 0L)
  expect_length(got0$tied, 0L)
  expect_length(got0$n, 0L)
  # a row that is complete but with n = 3: defined rho, no ties
  x3 <- matrix(c(1, 2, 3, 3, 2, 1), nrow = 2, byrow = TRUE,
               dimnames = list(c("a", "b"), NULL))
  got3 <- DROMAS:::.dromas_spearman_rows(x3, c(1, 2, 3))
  expect_equal(got3$rho, c(1, -1), tolerance = 1e-12)
  expect_identical(got3$tied, c(FALSE, FALSE))
})

test_that(".dromas_spearman_rows matches cor() on 300 random screens", {
  # the same discipline as the Fisher-z pooling rewrite: many random cases,
  # every value compared, zero disagreement allowed
  set.seed(2024)
  worst <- 0
  for (i in seq_len(300)) {
    rows <- sample(5:60, 1)
    cols <- sample(4:120, 1)
    na_rate <- runif(1, 0, 0.5)
    x <- make_screen(rows, cols, na_rate)
    if (i %% 3 == 0) {
      # every third case: discrete values on both sides, so ties are common
      disc <- sample(c(-2, -1, 0, 1, 2), rows * cols, replace = TRUE)
      disc[is.na(x)] <- NA_real_
      x <- matrix(disc, nrow = rows, dimnames = dimnames(x))
      y <- sample(c(-1, 0, 1, 2), cols, replace = TRUE)
    } else if (i %% 3 == 1) {
      y <- stats::rnorm(cols)
    } else {
      y <- stats::rnorm(cols)
      y[sample(cols, max(1, cols %/% 4))] <- NA_real_   # missing anchor too
    }
    p <- prepare(x, y)
    got <- DROMAS:::.dromas_spearman_rows(p$x, p$y)
    ref <- reference_rho(p$x, p$y)
    both <- is.finite(ref) & is.finite(got$rho)
    expect_identical(is.finite(got$rho), is.finite(ref),
                     label = paste("finite pattern, case", i))
    d <- abs(got$rho[both] - ref[both])
    if (length(d)) worst <- max(worst, max(d))
    expect_true(all(d < 1e-10), label = paste("rho, case", i))
    expect_identical(got$tied, DROMAS:::.dromas_any_ties(p$x, p$y),
                     label = paste("tied, case", i))
    expect_identical(got$n, as.integer(rowSums(!is.na(p$x))))
  }
  expect_lt(worst, 1e-10)
})

test_that("the native row-ranker is registered and agrees with the R fallback", {
  skip_if(is.null(get0("dromas_row_spearman", envir = asNamespace("DROMAS"))), "native routine not compiled")
  set.seed(42)
  for (i in 1:20) {
    rows <- sample(3:200, 1); cols <- sample(3:90, 1)
    x <- matrix(stats::rnorm(rows * cols), rows, cols)
    x[stats::runif(rows * cols) < runif(1, 0, 0.4)] <- NA_real_
    if (i %% 2 == 0) x <- round(x)          # ties on the row side
    y <- stats::rnorm(cols)
    if (i %% 3 == 0) y <- round(sample(c(-1, 0, 1), cols, TRUE))
    native <- .Call(DROMAS:::dromas_row_spearman, x, y)
    fallback <- DROMAS:::.dromas_spearman_rows_r(x, y)
    expect_equal(native$rho, fallback$rho, tolerance = 1e-12, label = paste("rho", i))
    expect_identical(native$n, fallback$n, label = paste("n", i))
    expect_identical(native$tied, fallback$tied, label = paste("tied", i))
  }
})

test_that("a constant anchor gives NA instead of a shape error", {
  x <- matrix(c(1, 2, 3, 4, 5, 6), nrow = 2, byrow = TRUE)
  y <- rep(1, 3)
  got <- DROMAS:::.dromas_spearman_rows_r(x, y)
  expect_true(all(is.na(got$rho)))
  expect_identical(got$n, c(3L, 3L))
  # one row, one block: the apply()/cumsum() path must keep its shape
  one <- DROMAS:::.dromas_spearman_rows_r(matrix(c(1, 2, 3), nrow = 1), y)
  expect_true(is.na(one$rho))
  expect_identical(one$n, 3L)
})

test_that("the native ranker treats a non-finite anchor value as missing", {
  skip_if(is.null(get0("dromas_row_spearman", envir = asNamespace("DROMAS"))),
          "native routine not compiled")
  x <- matrix(c(2, NA, 1, 3), nrow = 1)
  y <- c(2, NA, 1, 3)
  native <- .Call(DROMAS:::dromas_row_spearman, x, y)
  fallback <- DROMAS:::.dromas_spearman_rows_r(x, y)
  expect_equal(native$rho, fallback$rho, tolerance = 1e-12)
  expect_identical(native$n, fallback$n)
  expect_identical(native$tied, fallback$tied)
  # a constant anchor is NA on both routes, not an error
  constant <- .Call(DROMAS:::dromas_row_spearman, x, rep(1, 4))
  expect_true(is.na(constant$rho))
})

test_that("the dispatcher uses the native routine and stays equal to the R route", {
  x <- matrix(stats::rnorm(50 * 40), 50, 40)
  y <- stats::rnorm(40)
  got <- DROMAS:::.dromas_spearman_rows(x, y)
  ref <- DROMAS:::.dromas_spearman_rows_r(x, y)
  expect_equal(got$rho, ref$rho, tolerance = 1e-12)
  expect_identical(got$n, ref$n)
  expect_identical(got$tied, ref$tied)
  if (!is.null(get0("dromas_row_spearman", envir = asNamespace("DROMAS")))) {
    native <- .Call(DROMAS:::dromas_row_spearman, x, y)
    expect_identical(got, native)
  }
})

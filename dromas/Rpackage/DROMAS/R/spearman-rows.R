# R/spearman-rows.R — row-wise Spearman against one anchor, as matrix algebra
#
# A screen correlates every row of a matrix with the same anchor vector over
# the samples the two share. The textbook route is one cor() call with
# use = "pairwise.complete.obs", which ranks and centres each pair
# separately in interpreted code. This file computes the same estimator with
# two sweeps over the matrix, in a fixed order that does not depend on n^2.
#
# Why the result is identical to cor():
#
#  * Row ranks. rank() with na.last = "keep" and average ties assigns ranks
#    among the non-missing values and leaves NA where the value is missing,
#    which is exactly the rank a complete-pair correlation uses.
#  * Anchor ranks. The anchor must be ranked on each row's own subset of
#    present samples. Sort the samples by anchor value once. Walking that
#    order, the number of present samples seen so far is the rank of the
#    next present sample: a cumulative count per row, i.e. one cumsum()
#    along the sorted columns. Ties in the anchor are averaged over the
#    block of equal values that the row has in common.
#  * Pearson on ranks. With row means subtracted, the numerator is a row
#    sum of products and the sums of squares are row sums.
#
# The first version of this file compared every sample with every other
# sample (an n x n matrix product per row block); for 467 samples that was
# slower than cor(). Nothing here is quadratic in the number of samples.

#' Spearman correlation of every row of a matrix with one anchor
#'
#' Reproduces `cor(t(x), y, method = "spearman", use = "pairwise.complete.obs")`
#' value for value, including `NA` for a row with no variation and a defined
#' `+/-1` for two complete pairs. Ties use average ranks on both sides.
#' The compiled routine in `src/spearman_rows.cpp` is used when the package
#' was installed with compilation; [.dromas_spearman_rows_r()] is the pure-R
#' fallback and the reference the tests compare against.
#'
#' @param x A numeric matrix (rows to screen x samples). Non-finite values are
#'   treated as missing, as in [.dromas_combo_pairs()].
#' @param y The anchor, one value per column of `x`. Non-finite values are
#'   treated as missing.
#' @return A list with `rho` (numeric, one per row), `n` (integer, complete
#'   pairs per row) and `tied` (logical, whether the row or the anchor has
#'   tied ranks among that row's complete pairs).
#' @noRd
.dromas_spearman_rows <- function(x, y) {
  x <- as.matrix(x)
  storage.mode(x) <- "double"
  y <- as.double(y)
  # With useDynLib registration the compiled entry point is a symbol object
  # in the namespace; is.loaded() by name would always be FALSE because the
  # DLL disallows name lookup (R_forceSymbols).
  sym <- get0("dromas_row_spearman", envir = asNamespace("DROMAS"))
  if (!is.null(sym)) return(.Call(sym, x, y))
  .dromas_spearman_rows_r(x, y)
}

#' Pure-R row-wise Spearman (fallback and test reference)
#' @inheritParams .dromas_spearman_rows
#' @noRd
.dromas_spearman_rows_r <- function(x, y) {
  rows <- nrow(x)
  keep <- is.finite(y)
  x <- x[, keep, drop = FALSE]
  y <- y[keep]
  x[!is.finite(x)] <- NA_real_
  present <- !is.na(x)
  n <- as.integer(rowSums(present))
  tied <- rep(FALSE, rows)
  if (rows == 0L || ncol(x) < 2L) {
    return(list(rho = rep(NA_real_, rows), n = n, tied = tied))
  }

  # --- row ranks: one rank() per row, NA kept in place
  rx <- t(vapply(seq_len(rows), function(i) {
    v <- x[i, ]
    out <- rep(NA_real_, length(v))
    hit <- present[i, ]
    out[hit] <- rank(v[hit], ties.method = "average")
    out
  }, numeric(ncol(x))))

  # --- anchor ranks on each row's own subset. Samples sorted by anchor;
  # equal anchor values form a block that shares one average rank.
  ord <- order(y)
  y_sorted <- y[ord]
  # block index per sorted position (1 for the lowest anchor value, ...)
  block_id <- match(y_sorted, unique(y_sorted))
  n_blocks <- max(block_id)
  present_in_block <- if (n_blocks < ncol(x)) {
    # ties: count the present samples of each block per row
    t(rowsum(t(present[, ord, drop = FALSE]) * 1, block_id))
  } else {
    present[, ord, drop = FALSE] * 1
  }
  # Accumulate along the sorted blocks: transpose to blocks x rows so the
  # cumsum() runs down each row's column (one compiled call per block, and
  # there are far fewer blocks than rows), then transpose back.
  # t(present_in_block) is blocks x rows; cumsum() runs down the blocks for
  # each row. With one block apply() drops the matrix, so put the shape back
  # before transposing (a constant anchor has exactly one block).
  upto <- apply(t(present_in_block), 2, cumsum)
  if (is.null(dim(upto))) upto <- matrix(upto, nrow = 1L)
  upto <- t(upto)
  # present samples strictly before each block = total up to it minus its own
  before <- upto - present_in_block
  # average rank of a block = (first rank + last rank) / 2
  block_avg <- before + (present_in_block + 1) / 2
  ry <- matrix(NA_real_, rows, ncol(x))
  ry[, ord] <- block_avg[, block_id, drop = FALSE]
  ry[!present] <- NA_real_

  # --- Pearson on the ranks, centred within each row
  mx <- rowSums(rx, na.rm = TRUE) / n
  my <- rowSums(ry, na.rm = TRUE) / n
  dx <- rx - mx
  dy <- ry - my
  dx[!present] <- 0
  dy[!present] <- 0
  sxy <- rowSums(dx * dy)
  sxx <- rowSums(dx * dx)
  syy <- rowSums(dy * dy)
  rho <- sxy / sqrt(sxx * syy)
  rho[!is.finite(rho)] <- NA_real_

  # --- ties among the complete pairs of each row
  #
  # With no ties the ranks are a permutation of 1..n, whose sum of squares
  # is n(n+1)(2n+1)/6. Average ranks under ties are strictly smaller in
  # total, so a deficit on either side marks a tie. Both sums are already
  # computed above, which makes the tie test free.
  untied_ss <- n * (n + 1) * (2 * n + 1) / 6
  ss_x <- sxx + n * mx^2
  ss_y <- syy + n * my^2
  tied <- is.finite(untied_ss) & is.finite(ss_x) & is.finite(ss_y) &
    (abs(ss_x - untied_ss) > 1e-6 | abs(ss_y - untied_ss) > 1e-6)
  tied[n < 2L] <- FALSE
  list(rho = unname(rho), n = unname(n), tied = unname(tied))
}

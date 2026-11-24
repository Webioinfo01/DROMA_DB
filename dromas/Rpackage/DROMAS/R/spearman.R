#' Spearman p-values, exactly as cor.test() computes them
#'
#' cor.test(method = "spearman") does not use one formula: for n <= 1290 and
#' rank vectors without ties it evaluates the exact null distribution of S
#' (the compiled C_pRho); with ties, or for a larger n, it falls back to the
#' t approximation on n - 2 degrees of freedom. A screen must report the
#' same number the pair page does, so this reproduces that branch for a
#' whole feature axis at once instead of calling cor.test() per feature.
#'
#' @param rho Spearman correlations (one per feature).
#' @param n Complete pairs per feature.
#' @param tied Whether each feature's rank vector has ties (`TIES` in
#'   cor.test); a tie forces the approximation there.
#' @return Two-sided p-values.
#' @noRd
.dromas_spearman_p <- function(rho, n, tied = FALSE) {
  q <- (n^3 - n) * (1 - rho) / 6
  den <- (n^3 - n) / 6
  p <- rep(NA_real_, length(rho))
  exact <- !tied & n <= 1290
  if (any(exact)) {
    # C_pRho is registered in stats but not exported, so ::: cannot reach it;
    # .Call() takes the NativeSymbolInfo object directly.
    prho <- get("C_pRho", envir = asNamespace("stats"))
    lower_tail <- !(q[exact] > den[exact])
    tail_p <- mapply(function(s, m, lt) .Call(prho, round(s) + 2 * lt, m, lt),
                     q[exact], n[exact], lower_tail)
    # the exact tail is doubled and capped, as in cor.test()'s two.sided
    p[exact] <- pmin(2 * tail_p, 1)
  }
  approx <- !exact
  if (any(approx)) {
    r <- 1 - q[approx] / den[approx]
    p[approx] <- 2 * stats::pt(-abs(r / sqrt((1 - r^2) / (n[approx] - 2))),
                               df = n[approx] - 2)
  }
  p
}

#' Whether any tested vector has tied ranks
#'
#' cor.test() falls back to the t approximation as soon as either vector has
#' ties, per test. A screen pairs one anchor with many feature rows over
#' different sample subsets (missing values differ per row), so both sides
#' are checked per row, on that row's complete pairs: ties among the
#' feature values, or ties in the anchor values among the paired samples.
#'
#' The screens now get this flag from [.dromas_spearman_rows()] in the same
#' pass as rho. This per-row R loop is kept as the independent reference the
#' tests compare that flag against (test-spearman-rows.R).
#' @param sub Features x samples, NA where missing.
#' @param anchor_values The anchor vector, one value per column of `sub`,
#'   all finite.
#' @return A logical vector, one per row of `sub`.
#' @noRd
.dromas_any_ties <- function(sub, anchor_values) {
  vapply(seq_len(nrow(sub)), function(i) {
    present <- !is.na(sub[i, ])
    anyDuplicated(sub[i, present]) > 0L ||
      anyDuplicated(anchor_values[present]) > 0L
  }, logical(1))
}

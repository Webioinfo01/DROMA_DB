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

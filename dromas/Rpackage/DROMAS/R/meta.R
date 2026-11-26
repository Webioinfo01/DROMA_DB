# R/meta.R — meta-analysis of per-dataset drug-omic associations
#
# Continuous-vs-continuous effects are Spearman correlations. They are pooled
# on Fisher's z scale with inverse-variance weights, matching the reference
# DROMA.R implementation (meta::metagen, `sm = "Z"`), then back-transformed to
# a correlation for reporting.

#' Clamp correlations away from +/-1
#' @noRd
.dromas_clamp_rho <- function(r, limit = 0.999) {
  pmax(pmin(r, limit), -limit)
}

#' Fisher z transform
#' @noRd
.dromas_fisher_z <- function(r) {
  r <- .dromas_clamp_rho(r)
  0.5 * log((1 + r) / (1 - r))
}

#' Inverse Fisher z transform
#' @noRd
.dromas_fisher_z_inv <- function(z) {
  (exp(2 * z) - 1) / (exp(2 * z) + 1)
}

#' REML score of the between-study variance, for many fits at once
#'
#' d ll / d tau2 of the random-intercept REML likelihood. `Z` and `Vi` are
#' fits x studies with NA where a study is absent.
#' @noRd
.dromas_reml_score <- function(tau2, Z, Vi) {
  w <- 1 / (Vi + tau2)
  sw <- rowSums(w, na.rm = TRUE)
  mu <- rowSums(w * Z, na.rm = TRUE) / sw
  -.5 * (sw - rowSums(w^2, na.rm = TRUE) / sw -
           rowSums(w^2 * (Z - mu)^2, na.rm = TRUE))
}

#' REML log-likelihood of the between-study variance, up to a constant
#'
#' The constant does not depend on `tau2`, so comparing two values of this
#' function is comparing the restricted likelihoods. `Z` and `Vi` are
#' fits x studies with NA where a study is absent; `tau2` is one value per
#' fit (recycled row-wise).
#' @noRd
.dromas_reml_ll <- function(tau2, Z, Vi) {
  v <- Vi + tau2
  w <- 1 / v
  sw <- rowSums(w, na.rm = TRUE)
  mu <- rowSums(w * Z, na.rm = TRUE) / sw
  -.5 * (rowSums(log(v), na.rm = TRUE) + log(sw) +
           rowSums(w * (Z - mu)^2, na.rm = TRUE))
}

#' Between-study variance by REML, for many fits at once
#'
#' The estimate is the maximiser of the restricted likelihood over
#' `tau2 >= 0`, not merely the largest root of the score. The score is not
#' monotone when the sampling variances are unbalanced (it can dip below 0
#' just above the boundary and rise again), so every positive-to-negative
#' crossing on a geometric grid is a candidate root; the boundary `tau2 = 0`
#' is a candidate too, and the restricted likelihood decides between them.
#' Without the boundary comparison the solver could return a local maximum
#' whose likelihood is lower than the no-heterogeneity estimate, which moves
#' a pooled p-value across the significance line. Roots are located by
#' bisection to a relative width of 1e-12; the pair page and the batch screen
#' share this solver so they agree to the last digit.
#' @param Z Fits x studies Fisher z values, NA where absent.
#' @param Vi Fits x studies sampling variances, NA where absent.
#' @return Numeric vector of tau2 estimates (one per fit).
#' @noRd
.dromas_reml_tau2 <- function(Z, Vi, iter = 50L) {
  n <- nrow(Z)
  if (n == 0L) return(numeric(0))
  grid <- 10^seq(-6, 4, by = 0.5)
  scores <- vapply(grid, function(g) .dromas_reml_score(g, Z, Vi), numeric(n))
  if (is.null(dim(scores))) scores <- matrix(scores, nrow = n)
  score0 <- .dromas_reml_score(0, Z, Vi)
  ll0 <- .dromas_reml_ll(0, Z, Vi)

  candidates <- list()
  add <- function(fit, lo, hi) {
    if (length(fit)) {
      candidates[[length(candidates) + 1L]] <<- list(fit = fit, lo = lo, hi = hi)
    }
  }
  # a maximum just above the boundary
  add(which(score0 > 0 & scores[, 1L] <= 0), 0, grid[[1L]])
  # every positive-to-negative crossing of the grid
  for (j in seq_len(length(grid) - 1L)) {
    add(which(scores[, j] > 0 & scores[, j + 1L] <= 0),
        grid[[j]], grid[[j + 1L]])
  }
  # a score still positive at the top of the grid: keep the boundary as a
  # candidate, so it is chosen only when its likelihood beats tau2 = 0
  add(which(scores[, length(grid)] > 0),
      grid[[length(grid)]], grid[[length(grid)]])

  tau2 <- numeric(n)
  if (!length(candidates)) return(tau2)

  fit_idx <- unlist(lapply(candidates, `[[`, "fit"), use.names = FALSE)
  lo <- unlist(lapply(candidates, function(c) rep(c$lo, length(c$fit))),
                use.names = FALSE)
  hi <- unlist(lapply(candidates, function(c) rep(c$hi, length(c$fit))),
                use.names = FALSE)
  Zc <- Z[fit_idx, , drop = FALSE]
  Vc <- Vi[fit_idx, , drop = FALSE]
  for (i in seq_len(iter)) {
    mid <- (lo + hi) / 2
    up <- .dromas_reml_score(mid, Zc, Vc) > 0
    lo[up] <- mid[up]
    hi[!up] <- mid[!up]
  }
  cand_tau <- (lo + hi) / 2
  cand_ll <- .dromas_reml_ll(cand_tau, Zc, Vc)
  by_fit <- split(seq_along(cand_tau), fit_idx)
  best <- vapply(by_fit, function(ix) ix[[which.max(cand_ll[ix])]], integer(1))
  fits <- as.integer(names(by_fit))
  take <- cand_ll[best] > ll0[fits]
  tau2[fits[take]] <- cand_tau[best[take]]
  tau2
}

#' Pool many sets of Fisher z effects at once
#'
#' Random-effects pooling with the estimator [dromas_meta_concon()] uses
#' (REML tau2, Hartung-Knapp CI and test, prediction interval for k >= 3),
#' computed for every fit in one pass instead of one `meta::metagen()` call
#' per fit. A study with a non-finite standard error carries no information
#' and is dropped, as `metagen` does.
#'
#' @param Z Fits x studies, Fisher z values; NA where a study is absent.
#' @param SE Fits x studies, standard errors of `Z`; NA where absent.
#' @param P Optional fits x studies, the per-study p-values passed through
#'   as `p_value` for single-study fits.
#' @return A data.frame with one row per fit and the columns of
#'   [dromas_meta_concon()] except `method`, which is `fisher_z_reml_hk`
#'   for k >= 2 and `single` for k = 1.
#' @noRd
.dromas_pool_fisher_z <- function(Z, SE, P = NULL) {
  Z[!is.finite(SE)] <- NA
  SE[!is.finite(SE)] <- NA
  Vi <- SE^2
  k <- rowSums(!is.na(Z) & is.finite(Z))
  # a single-study fit needs a finite mu/se_hk to pass through ifelse(); the
  # multi-study formulas are only read where k >= 2
  k_calc <- pmax(k, 2L)
  rows <- function(m) rowSums(m, na.rm = TRUE)
  w0 <- 1 / Vi
  mu0 <- rows(w0 * Z) / rows(w0)
  Q <- rows(w0 * (Z - mu0)^2)
  tau2 <- .dromas_reml_tau2(Z, Vi)
  w <- 1 / (Vi + tau2)
  sw <- rows(w)
  mu <- rows(w * Z) / sw
  # Hartung-Knapp variance for the pooled estimate, test and CI
  se_hk <- sqrt(rows(w * (Z - mu)^2) / ((k_calc - 1) * sw))
  # metagen's prediction interval uses the unadjusted (inverse-variance)
  # standard error plus tau2, with the same t_{k-1} quantile (method.predict
  # "V"); reproduced here so the pair page and a batch screen agree exactly
  se_pi <- sqrt(1 / sw + tau2)
  crit <- stats::qt(0.975, pmax(k - 1, 1))
  pred <- k >= 3L
  half_pi <- ifelse(pred, crit * se_pi, NA_real_)
  single <- k == 1L
  if (is.null(P)) P <- matrix(NA_real_, nrow(Z), ncol(Z))
  none <- k < 2L
  data.frame(
    effect_size = .dromas_fisher_z_inv(ifelse(single, Z[, 1], mu)),
    p_value = ifelse(single, P[, 1], 2 * stats::pt(-abs(mu) / se_hk, df = k_calc - 1)),
    n_datasets = as.integer(k),
    ci_lower = .dromas_fisher_z_inv(ifelse(none, NA_real_, mu - crit * se_hk)),
    ci_upper = .dromas_fisher_z_inv(ifelse(none, NA_real_, mu + crit * se_hk)),
    pi_lower = .dromas_fisher_z_inv(ifelse(none | !pred, NA_real_, mu - half_pi)),
    pi_upper = .dromas_fisher_z_inv(ifelse(none | !pred, NA_real_, mu + half_pi)),
    tau2 = ifelse(none, NA_real_, tau2),
    i2 = ifelse(none | !is.finite(Q) | Q == 0, NA_real_,
                pmax(0, (Q - (k - 1)) / Q)),
    stringsAsFactors = FALSE
  )
}

#' Pool per-dataset Spearman correlations
#'
#' Random-effects pooling on the Fisher z scale. Compared to the reference
#' implementation the estimator is upgraded: tau2 is REML, the pooled
#' confidence interval uses the Hartung-Knapp adjustment (better small-k
#' coverage than Wald) and a back-transformed prediction interval is reported
#' for k >= 3.
#'
#' @param stats A data.frame with columns `study`, `effect` (Spearman rho),
#'   `p` and `n`.
#' @return A one-row data.frame with `effect_size`, `p_value`, `n_datasets`,
#'   `ci_lower`, `ci_upper`, `pi_lower`, `pi_upper`, `tau2`, `i2`,
#'   `method` and `direction`.
#' @export
dromas_meta_concon <- function(stats) {
  # n = 3 gives an infinite Fisher z SE: no weight, so it is not a study
  .dromas_pooled_row(.dromas_pool_stats(stats), "fisher_z_reml_hk")
}

#' Pool the eligible rows of a per-study table
#' @inheritParams dromas_meta_concon
#' @return A one-row data.frame as [.dromas_pool_fisher_z()] gives.
#' @noRd
.dromas_pool_stats <- function(stats) {
  stats <- stats[stats$n > 3 & is.finite(stats$effect) & is.finite(stats$n), ,
                 drop = FALSE]
  if (!nrow(stats)) {
    return(data.frame(
      effect_size = NA_real_, p_value = NA_real_, n_datasets = 0L,
      ci_lower = NA_real_, ci_upper = NA_real_, pi_lower = NA_real_,
      pi_upper = NA_real_, tau2 = NA_real_, i2 = NA_real_,
      stringsAsFactors = FALSE
    ))
  }
  .dromas_pool_fisher_z(
    matrix(.dromas_fisher_z(stats$effect), nrow = 1L),
    matrix(1 / sqrt(stats$n - 3), nrow = 1L),
    matrix(stats$p, nrow = 1L)
  )
}

#' Shape one pooled fit for reporting
#' @noRd
.dromas_pooled_row <- function(pooled, method) {
  r <- pooled$effect_size[[1]]
  k <- pooled$n_datasets[[1]]
  if (k == 0L) {
    pooled$method <- "none"
    pooled$direction <- NA_character_
  } else if (k == 1L) {
    pooled$method <- "single"
    pooled$direction <- if (r < 0) "negative" else "positive"
  } else {
    pooled$method <- method
    pooled$direction <- if (r < 0) "negative" else "positive"
  }
  pooled
}

#' Pool per-dataset correlations for many features at once
#'
#' The estimator of [dromas_meta_concon()] applied to every feature in one
#' pass, so a batch screen and the pair page report the same pooled numbers.
#' Used by the advanced batch screen; the per-feature cost is a few matrix
#' operations, not one `meta::metagen()` call.
#'
#' @param stats A data.frame with columns `feature_id`, `study`, `effect`
#'   (Spearman rho), `p` and `n`: one row per feature and dataset.
#' @return A data.frame with one row per feature: `feature_id` and the
#'   columns of [dromas_meta_concon()]. Rows are sorted by `p_value`.
#' @export
dromas_meta_concon_many <- function(stats) {
  empty <- data.frame(
    feature_id = character(0), effect_size = numeric(0), p_value = numeric(0),
    n_datasets = integer(0), ci_lower = numeric(0), ci_upper = numeric(0),
    pi_lower = numeric(0), pi_upper = numeric(0), tau2 = numeric(0),
    i2 = numeric(0), method = character(0), direction = character(0),
    stringsAsFactors = FALSE
  )
  if (is.null(stats) || !nrow(stats)) return(empty)
  # same eligibility as dromas_meta_concon(): n = 3 has an infinite SE
  stats <- stats[stats$n > 3 & is.finite(stats$effect) & is.finite(stats$n), ,
                 drop = FALSE]
  if (!nrow(stats)) return(empty)
  features <- unique(stats$feature_id)
  idx <- match(stats$feature_id, features)
  K <- max(tabulate(idx))
  Z <- SE <- P <- matrix(NA_real_, length(features), K)
  # column = position of the study within its feature
  col <- ave(seq_along(idx), idx, FUN = seq_along)
  Z[cbind(idx, col)] <- .dromas_fisher_z(stats$effect)
  SE[cbind(idx, col)] <- 1 / sqrt(stats$n - 3)
  P[cbind(idx, col)] <- stats$p
  pooled <- .dromas_pool_fisher_z(Z, SE, P)
  pooled$feature_id <- features
  pooled <- pooled[order(pooled$p_value, pooled$feature_id), , drop = FALSE]
  methods <- ifelse(pooled$n_datasets == 1L, "single", "fisher_z_reml_hk")
  methods[pooled$n_datasets == 0L] <- "none"
  pooled$method <- methods
  pooled$direction <- ifelse(
    pooled$n_datasets == 0L, NA_character_,
    ifelse(pooled$effect_size < 0, "negative", "positive")
  )
  rownames(pooled) <- NULL
  pooled[, c("feature_id", "effect_size", "p_value", "n_datasets", "ci_lower",
             "ci_upper", "pi_lower", "pi_upper", "tau2", "i2", "method",
             "direction")]
}

#' Pool per-cohort ROC AUC values
#'
#' Random-effects meta-analysis of AUCs on the logit scale (REML, Hartung-Knapp
#' CI, back-transformed for reporting), with the Hanley-McNeil standard error
#' per cohort. This is the cross-cohort counterpart of pooling Cliff's deltas
#' via [dromas_meta_condis()]: each cohort contributes its own discrimination
#' estimate, so a cohort with an extreme response rate cannot drag the pooled
#' number the way pooling raw expression values would.
#'
#' AUCs are clamped to [0.02, 0.98] before the transform so the logit stays
#' finite; a single cohort is reported as-is (`method = "single"`).
#'
#' @param stats A data.frame with columns `study`, `auc`, `se` (the
#'   Hanley-McNeil SE), and optionally `n1` / `n0` (response / non-response
#'   counts). `se` is computed from `n1` / `n0` when missing.
#' @return A one-row data.frame in the same shape as [dromas_meta_condis()],
#'   with `effect_size` / `ci_lower` / `ci_upper` on the AUC scale.
#' @export
dromas_meta_auc <- function(stats) {
  if (!all(c("study", "auc") %in% names(stats))) {
    stop("stats needs `study` and `auc` columns", call. = FALSE)
  }
  if (is.null(stats$se)) {
    if (!all(c("n1", "n0") %in% names(stats))) {
      stop("stats needs `se` or `n1`/`n0` columns", call. = FALSE)
    }
    stats$se <- .dromas_auc_se(stats$auc, stats$n1, stats$n0)
  }
  stats <- stats[is.finite(stats$auc) & is.finite(stats$se) & stats$se > 0, ,
                 drop = FALSE]
  if (nrow(stats) == 0L) {
    return(.dromas_meta_auc_empty())
  }
  if (nrow(stats) == 1L) {
    return(data.frame(
      effect_size = stats$auc[[1]],
      p_value = NA_real_,
      n_datasets = 1L,
      ci_lower = plogis(qlogis(stats$auc[[1]]) - 1.96 * stats$se[[1]] /
                          (stats$auc[[1]] * (1 - stats$auc[[1]]))),
      ci_upper = plogis(qlogis(stats$auc[[1]]) + 1.96 * stats$se[[1]] /
                          (stats$auc[[1]] * (1 - stats$auc[[1]]))),
      pi_lower = NA_real_, pi_upper = NA_real_,
      tau2 = NA_real_, i2 = NA_real_,
      method = "single",
      direction = if (stats$auc[[1]] >= 0.5) "positive" else "negative",
      stringsAsFactors = FALSE
    ))
  }

  a <- pmin(pmax(stats$auc, 0.02), 0.98)
  z <- qlogis(a)
  se <- stats$se / (a * (1 - a))  # delta method: SE(logit p) = SE(p)/(p(1-p))
  fit <- suppressWarnings(meta::metagen(
    TE = z, seTE = se, studlab = stats$study, sm = "SMD",
    method.tau = "REML", method.random.ci = "HK", prediction = TRUE
  ))
  pooled_z <- fit$TE.random
  p <- fit$pval.random
  if (!is.finite(pooled_z)) {
    pooled_z <- fit$TE.fixed
    p <- fit$pval.fixed
  }
  k <- nrow(stats)
  pi <- if (k >= 3L && is.finite(fit$lower.predict)) {
    c(fit$lower.predict, fit$upper.predict)
  } else {
    c(NA_real_, NA_real_)
  }
  data.frame(
    effect_size = unname(plogis(pooled_z)),
    p_value = unname(p),
    n_datasets = k,
    ci_lower = unname(plogis(fit$lower.random)),
    ci_upper = unname(plogis(fit$upper.random)),
    pi_lower = unname(plogis(pi[[1]])),
    pi_upper = unname(plogis(pi[[2]])),
    tau2 = unname(fit$tau2),
    i2 = unname(fit$I2),
    method = "logit_auc_reml_hk",
    direction = if (plogis(pooled_z) >= 0.5) "positive" else "negative",
    stringsAsFactors = FALSE
  )
}

#' Hanley-McNeil standard error of an empirical AUC
#' @noRd
.dromas_auc_se <- function(auc, n1, n0) {
  a <- pmin(pmax(auc, 0), 1)
  q1 <- a / (2 - a)
  q2 <- 2 * a^2 / (1 + a)
  sqrt((a * (1 - a) + (n1 - 1) * (q1 - a^2) + (n0 - 1) * (q2 - a^2)) /
         (n1 * n0))
}

.dromas_meta_auc_empty <- function() {
  data.frame(
    effect_size = NA_real_, p_value = NA_real_, n_datasets = 0L,
    ci_lower = NA_real_, ci_upper = NA_real_, pi_lower = NA_real_,
    pi_upper = NA_real_, tau2 = NA_real_, i2 = NA_real_,
    method = "none", direction = NA_character_, stringsAsFactors = FALSE
  )
}

#' Pool per-dataset Cliff's delta values (continuous vs discrete)
#'
#' Random-effects REML pooling with Wald intervals. Each study's sampling
#' variance is the tie-corrected null variance of its rank-sum statistic
#' mapped to Cliff's delta,
#' `(n1 + n2 + 1 - ties / ((n1 + n2) * (n1 + n2 - 1))) / (3 * n1 * n2)`,
#' with `ties` the sum of `t^3 - t` over the tied groups. This is the variance
#' the stratified rank test uses: it does not shrink as `|delta|` approaches
#' 1, so a completely separated study keeps a finite weight instead of taking
#' over the pool, and it stays finite at a delta of exactly +/-1. Coverage is
#' slightly conservative for large effects, which is the safe direction.
#' A single study keeps its Wilcoxon p-value.
#'
#' @param stats A data.frame with columns `study`, `effect` (Cliff's delta),
#'   `p`, `n1` and `n2`, and optionally `ties` (the sum of `t^3 - t` over the
#'   tied groups; a missing column is read as no ties).
#' @return A one-row data.frame with the estimate, interval, heterogeneity and
#'   number of studies used.
#' @export
dromas_meta_condis <- function(stats) {
  stats$feature_id <- rep("event", nrow(stats))
  out <- .dromas_meta_condis_many(stats)
  if (!nrow(out)) out <- .dromas_meta_auc_empty()
  out[c("effect_size", "p_value", "n_datasets", "ci_lower", "ci_upper",
        "tau2", "i2", "method", "direction")]
}

# Rows eligible for an event meta-analysis.
.dromas_condis_pool_rows <- function(stats) {
  which(is.finite(stats$effect) & abs(stats$effect) <= 1 &
          is.finite(stats$n1) & stats$n1 >= 3L &
          is.finite(stats$n2) & stats$n2 >= 3L)
}

# Pack the studies of every item into rows and fit REML in parallel across
# those rows, as for the continuous screen. Delta is reported on its own scale.
.dromas_meta_condis_many <- function(stats) {
  stats <- stats[.dromas_condis_pool_rows(stats), , drop = FALSE]
  features <- unique(stats$feature_id)
  idx <- match(stats$feature_id, features)
  k <- tabulate(idx, nbins = length(features))
  first <- match(features, stats$feature_id)
  missing <- rep(NA_real_, length(features))
  out <- data.frame(
    feature_id = features, effect_size = stats$effect[first], p_value = stats$p[first],
    n_datasets = k, ci_lower = missing, ci_upper = missing,
    pi_lower = missing, pi_upper = missing, tau2 = missing, i2 = missing,
    method = rep("single", length(features)), stringsAsFactors = FALSE
  )

  multi <- which(k > 1L)
  if (length(multi)) {
    keep <- idx %in% multi
    fit_idx <- match(idx[keep], multi)
    row_stats <- stats[keep, , drop = FALSE]
    cols <- ave(seq_along(fit_idx), fit_idx, FUN = seq_along)
    coords <- cbind(fit_idx, cols)
    effects <- variances <- matrix(NA_real_, length(multi), max(k[multi]))
    effects[coords] <- row_stats$effect
    # The null variance of the rank-sum statistic, mapped to Cliff's delta.
    # It does not depend on the observed delta, so the weights cannot reward a
    # study for a large |delta| (the (1 - delta^2) form did: with two studies
    # it made the pooled test reject 6-8% of true nulls at n1 = 3, n2 = 30).
    # It is also finite at |delta| = 1, where any variance read off the
    # observed dominance matrix is zero.
    n_total <- as.double(row_stats$n1) + row_stats$n2
    ties <- if (is.null(row_stats$ties)) 0 else row_stats$ties
    variances[coords] <- (n_total + 1 - ties / (n_total * (n_total - 1))) /
      (3 * as.double(row_stats$n1) * row_stats$n2)
    tau2 <- .dromas_reml_tau2(effects, variances)
    w <- 1 / (variances + tau2)
    total <- rowSums(w, na.rm = TRUE)
    pooled <- rowSums(w * effects, na.rm = TRUE) / total
    se <- 1 / sqrt(total)
    half_ci <- stats::qnorm(0.975) * se
    w0 <- 1 / variances
    fixed <- rowSums(w0 * effects, na.rm = TRUE) / rowSums(w0, na.rm = TRUE)
    q <- rowSums(w0 * (effects - fixed)^2, na.rm = TRUE)

    out$effect_size[multi] <- pooled
    out$p_value[multi] <- 2 * stats::pnorm(-abs(pooled) / se)
    out$ci_lower[multi] <- pooled - half_ci
    out$ci_upper[multi] <- pooled + half_ci
    out$tau2[multi] <- tau2
    out$i2[multi] <- pmax(0, 1 - (k[multi] - 1) / q)
    out$method[multi] <- "cliff_delta_random"
  }
  out$direction <- ifelse(out$effect_size < 0, "negative", "positive")
  out[order(out$p_value, out$feature_id), , drop = FALSE]
}

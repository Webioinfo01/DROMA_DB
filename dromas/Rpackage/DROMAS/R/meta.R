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
  stats <- stats[stats$n >= 3 & is.finite(stats$effect), , drop = FALSE]
  if (nrow(stats) == 0L) {
    return(data.frame(
      effect_size = NA_real_, p_value = NA_real_, n_datasets = 0L,
      ci_lower = NA_real_, ci_upper = NA_real_, pi_lower = NA_real_,
      pi_upper = NA_real_, tau2 = NA_real_, i2 = NA_real_,
      method = "none", direction = NA_character_
    ))
  }

  if (nrow(stats) == 1L) {
    r <- stats$effect[[1]]
    return(data.frame(
      effect_size = r,
      p_value = stats$p[[1]],
      n_datasets = 1L,
      ci_lower = NA_real_,
      ci_upper = NA_real_,
      pi_lower = NA_real_,
      pi_upper = NA_real_,
      tau2 = NA_real_,
      i2 = NA_real_,
      method = "single",
      direction = if (r < 0) "negative" else "positive",
      stringsAsFactors = FALSE
    ))
  }

  z <- .dromas_fisher_z(stats$effect)
  se <- 1 / sqrt(stats$n - 3)
  fit <- suppressWarnings(meta::metagen(
    TE = z, seTE = se, studlab = stats$study, sm = "Z",
    method.tau = "REML", method.random.ci = "HK", prediction = TRUE
  ))

  pooled_z <- fit$TE.random
  p <- fit$pval.random
  if (!is.finite(pooled_z)) {
    pooled_z <- fit$TE.fixed
    p <- fit$pval.fixed
  }
  effect <- .dromas_fisher_z_inv(pooled_z)
  k <- nrow(stats)

  pi <- if (k >= 3L && is.finite(fit$lower.predict)) {
    c(fit$lower.predict, fit$upper.predict)
  } else {
    c(NA_real_, NA_real_)
  }

  data.frame(
    effect_size = unname(effect),
    p_value = unname(p),
    n_datasets = k,
    ci_lower = unname(.dromas_fisher_z_inv(fit$lower.random)),
    ci_upper = unname(.dromas_fisher_z_inv(fit$upper.random)),
    pi_lower = unname(.dromas_fisher_z_inv(pi[[1]])),
    pi_upper = unname(.dromas_fisher_z_inv(pi[[2]])),
    tau2 = unname(fit$tau2),
    i2 = unname(fit$I2),
    method = "fisher_z_reml_hk",
    direction = if (effect < 0) "negative" else "positive",
    stringsAsFactors = FALSE
  )
}

#' Pool per-dataset Cliff's delta values (continuous vs discrete)
#'
#' @param stats A data.frame with columns `study`, `effect` (Cliff's delta),
#'   `p`, `n1` and `n2`.
#' @return A one-row data.frame in the same shape as [dromas_meta_concon()].
#' @export
dromas_meta_condis <- function(stats) {
  stats <- stats[is.finite(stats$effect) & stats$n1 >= 3 & stats$n2 >= 3,
                 , drop = FALSE]
  if (nrow(stats) == 0L) {
    return(data.frame(
      effect_size = NA_real_, p_value = NA_real_, n_datasets = 0L,
      ci_lower = NA_real_, ci_upper = NA_real_, tau2 = NA_real_,
      i2 = NA_real_, method = "none", direction = NA_character_
    ))
  }
  if (nrow(stats) == 1L) {
    return(data.frame(
      effect_size = stats$effect[[1]], p_value = stats$p[[1]],
      n_datasets = 1L, ci_lower = NA_real_, ci_upper = NA_real_,
      tau2 = NA_real_, i2 = NA_real_, method = "single",
      direction = if (stats$effect[[1]] < 0) "negative" else "positive",
      stringsAsFactors = FALSE
    ))
  }

  se <- sqrt((1 - stats$effect^2) * (stats$n1 + stats$n2 + 1) /
               (12 * stats$n1 * stats$n2))
  fit <- suppressWarnings(meta::metagen(
    TE = stats$effect, seTE = se, studlab = stats$study, sm = "CMD"
  ))
  effect <- fit$TE.random
  p <- fit$pval.random
  if (!is.finite(effect)) {
    effect <- fit$TE.fixed
    p <- fit$pval.fixed
  }
  data.frame(
    effect_size = unname(effect),
    p_value = unname(p),
    n_datasets = nrow(stats),
    ci_lower = unname(fit$lower.random),
    ci_upper = unname(fit$upper.random),
    tau2 = unname(fit$tau2),
    i2 = unname(fit$I2),
    method = "cliff_delta_random",
    direction = if (effect < 0) "negative" else "positive",
    stringsAsFactors = FALSE
  )
}

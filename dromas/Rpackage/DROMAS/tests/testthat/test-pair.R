test_that("dromas_meta_concon() pools studies on the Fisher z scale", {
  stats <- data.frame(
    study = c("A", "B"),
    effect = c(-0.5, -0.3),
    p = c(0.001, 0.02),
    n = c(50, 80),
    stringsAsFactors = FALSE
  )
  meta <- dromas_meta_concon(stats)
  expect_identical(meta$n_datasets, 2L)
  expect_identical(meta$method, "fisher_z_reml_hk")
  expect_lt(meta$effect_size, 0)
  expect_gt(meta$effect_size, -0.5)
  expect_true(meta$p_value >= 0 && meta$p_value <= 1)
  expect_identical(meta$direction, "negative")
})

test_that("dromas_meta_concon() handles single and empty inputs", {
  one <- dromas_meta_concon(data.frame(
    study = "A", effect = -0.2, p = 0.1, n = 40,
    stringsAsFactors = FALSE
  ))
  expect_identical(one$method, "single")
  expect_identical(one$n_datasets, 1L)
  expect_equal(one$effect_size, -0.2)
  # one study has nothing to pool: its own p passes through, no CI / PI / I2
  expect_equal(one$p_value, 0.1)
  expect_true(all(is.na(one[c("ci_lower", "ci_upper", "pi_lower", "pi_upper",
                              "tau2", "i2")])))

  none <- dromas_meta_concon(data.frame(
    study = character(0), effect = numeric(0), p = numeric(0),
    n = numeric(0), stringsAsFactors = FALSE
  ))
  expect_identical(none$n_datasets, 0L)
  expect_true(is.na(none$effect_size))
})

test_that("dromas_meta_concon() reproduces meta::metagen (REML, HK)", {
  skip_if_not_installed("meta")
  # Reference values printed by meta::metagen(sm = "Z", method.tau = "REML",
  # method.random.ci = "HK", prediction = TRUE), meta 8.2-1 / metafor 4.8-0.
  # metafor stops its Fisher scoring once tau2 moves less than 1e-5 per step,
  # so tau2-derived quantities are compared to that tolerance, not bitwise.
  cases <- list(
    list(effect = c(0.30, 0.25), n = c(400L, 300L),
         rho = 0.278785178123, p = 0.0593425873, tau2 = 0,
         ci = c(-0.0537425254, 0.5556534826), pi = c(NA, NA)),
    list(effect = c(0.40, -0.35), n = c(400L, 300L),
         rho = 0.029631307896, p = 0.9522640613, tau2 = 0.3083906848108,
         ci = c(-0.9999061660, 0.9999166564), pi = c(NA, NA)),
    list(effect = c(0.301, 0.300, 0.299, 0.302), n = c(400L, 300L, 350L, 500L),
         rho = 0.300679238327, p = 2.848268354e-08, tau2 = 0, i2 = 0,
         ci = c(0.2985705280, 0.3027850130), pi = c(0.2251905197, 0.3725795662)),
    list(effect = c(0.3, -0.1, 0.25, 0.05), n = c(400L, 300L, 350L, 500L),
         rho = 0.128684090697, p = 0.2633859631, tau2 = 0.03258507578832,
         i2 = 0.9192635866,
         ci = c(-0.1689058930, 0.4047723608), pi = c(-0.4762760111, 0.6509581847)),
    list(effect = c(0.3, 0.1, 0.2), n = c(400L, 300L, 350L),
         rho = 0.203989766574, p = 0.0755371483, tau2 = 0.008000692311,
         i2 = 0.7334525653,
         ci = c(-0.0526627729, 0.4353635004), pi = c(-0.2517483624, 0.5856784832)),
    # unbalanced sampling variances: the REML score dips below zero just
    # above the boundary and rises again, so the sign at 0 is not enough
    list(effect = c(-0.853, -0.319, -0.343), n = c(14L, 942L, 564L),
         rho = -0.520287533708, p = 0.1789643296, tau2 = 0.1838509086,
         i2 = 0.7922688914,
         ci = c(-0.9464718328, 0.5671524565), pi = c(-0.9917205005, 0.9198448765)),
    # a study with n = 3 has an infinite Fisher z SE and is not pooled at
    # all (the remaining three studies give k = 3, df = 2)
    list(effect = c(0.9, -0.8, 0.7, 0.5), n = c(3L, 4L, 5L, 6L),
         rho = 0.363272864186, p = 0.5097092219, tau2 = 0,
         i2 = 0.2719884273, ci = c(-0.9326069378, 0.9849008807),
         pi = c(-0.8800297227, 0.9725415359), n_kept = 3L)
  )
  for (case in cases) {
    meta <- dromas_meta_concon(data.frame(
      study = LETTERS[seq_along(case$effect)], effect = case$effect,
      p = 0.01, n = case$n, stringsAsFactors = FALSE
    ))
    expect_identical(meta$method, "fisher_z_reml_hk")
    expect_identical(meta$n_datasets, case$n_kept %||% length(case$effect))
    expect_equal(meta$effect_size, case$rho, tolerance = 1e-9)
    expect_equal(meta$p_value, case$p, tolerance = 1e-6)
    expect_equal(meta$tau2, case$tau2, tolerance = 1e-9)
    if (!is.null(case$i2)) expect_equal(meta$i2, case$i2, tolerance = 1e-9)
    expect_equal(meta$ci_lower, case$ci[[1]], tolerance = 1e-6)
    expect_equal(meta$ci_upper, case$ci[[2]], tolerance = 1e-6)
    if (is.na(case$pi[[1]])) {
      expect_true(is.na(meta$pi_lower) && is.na(meta$pi_upper))
    } else {
      expect_equal(meta$pi_lower, case$pi[[1]], tolerance = 1e-6)
      expect_equal(meta$pi_upper, case$pi[[2]], tolerance = 1e-6)
    }
  }
})

test_that("REML keeps the boundary when it has the higher likelihood", {
  skip_if_not_installed("meta")
  # One small study and two large ones: the REML score dips below zero just
  # above the boundary and rises again, so the old solver returned the larger
  # root (tau2 = 0.77) although tau2 = 0 has the greater restricted
  # likelihood. The pooled p-value moved from 0.00284 to 0.76.
  stats <- data.frame(
    study = c("a", "b", "c"),
    effect = c(-0.9486833, 0.6638789, 0.6615337),
    p = c(0.0513167, 1e-12, 1e-12),
    n = c(4L, 769L, 1128L),
    stringsAsFactors = FALSE
  )
  got <- dromas_meta_concon(stats)
  ref <- suppressWarnings(meta::metagen(
    TE = atanh(stats$effect), seTE = 1 / sqrt(stats$n - 3),
    studlab = stats$study, sm = "Z", method.tau = "REML",
    method.random.ci = "HK", prediction = TRUE
  ))
  expect_equal(got$tau2, 0, tolerance = 1e-8)
  expect_equal(got$p_value, ref$pval.random, tolerance = 1e-6)
  expect_equal(got$effect_size, tanh(ref$TE.random), tolerance = 1e-6)

  # the returned estimate never has a lower restricted likelihood than the
  # no-heterogeneity boundary
  set.seed(7)
  for (i in seq_len(50)) {
    k <- sample(2:8, 1)
    n <- sample(4:1200, k, TRUE)
    z <- matrix(stats::rnorm(k, 0, 0.7), nrow = 1)
    vi <- matrix(1 / (n - 3), nrow = 1)
    tau2 <- DROMAS:::.dromas_reml_tau2(z, vi)
    expect_gte(DROMAS:::.dromas_reml_ll(tau2, z, vi),
               DROMAS:::.dromas_reml_ll(0, z, vi) - 1e-8)
  }
})

test_that("dromas_meta_concon_many() matches one dromas_meta_concon() per feature", {
  stats <- data.frame(
    feature_id = c(rep("A", 4), rep("B", 2), "C", rep("D", 3)),
    study = c("s1", "s2", "s3", "s4", "s1", "s2", "s1", "s1", "s2", "s3"),
    effect = c(0.3, -0.1, 0.25, 0.05, 0.4, -0.35, 0.2, 0.3, 0.1, 0.2),
    p = c(0.01, 0.4, 0.02, 0.6, 0.001, 0.002, 0.3, 0.01, 0.3, 0.05),
    n = c(400L, 300L, 350L, 500L, 400L, 300L, 100L, 400L, 300L, 350L),
    stringsAsFactors = FALSE
  )
  many <- dromas_meta_concon_many(stats)
  # sorted by pooled p: D (k = 3) < A (k = 4) < C (single, p passed through) < B
  expect_identical(many$feature_id, c("D", "A", "C", "B"))
  for (i in seq_len(nrow(many))) {
    one <- dromas_meta_concon(stats[stats$feature_id == many$feature_id[[i]], ])
    for (col in c("effect_size", "p_value", "n_datasets", "ci_lower", "ci_upper",
                  "pi_lower", "pi_upper", "tau2", "i2", "method", "direction")) {
      expect_equal(many[[col]][[i]], one[[col]], tolerance = 0,
                   label = paste(many$feature_id[[i]], col))
    }
  }
  expect_identical(many$method, c("fisher_z_reml_hk", "fisher_z_reml_hk",
                                  "single", "fisher_z_reml_hk"))

  expect_identical(nrow(dromas_meta_concon_many(stats[0, ])), 0L)
  expect_identical(nrow(dromas_meta_concon_many(NULL)), 0L)
})

test_that("analyzeDrugOmicPair() runs one project end to end", {
  skip_if_no_db()
  con <- dromas_connect(dromas_test_db())
  on.exit(dromas_disconnect(con), add = TRUE)

  res <- analyzeDrugOmicPair(con, "CCLE", "CACNA1H", "Paclitaxel",
                             metric = "auc")
  expect_identical(res$feature, "CACNA1H")
  expect_identical(res$drug, "Paclitaxel")
  expect_identical(res$metric, "auc")
  expect_identical(res$metric_info$direction, "lower_is_more_sensitive")

  expect_identical(nrow(res$data), 1L)
  expect_true(all(c("study", "effect", "p", "n") %in% names(res$data)))
  expect_true(res$data$effect >= -1 && res$data$effect <= 1)
  expect_gt(res$data$n, 400L)

  pairs <- res$pairs[["CCLE"]]
  expect_identical(length(pairs$expression), length(pairs$drug))
  expect_identical(length(pairs$expression), pairs$n_samples)
  expect_false(anyNA(pairs$expression))

  expect_identical(res$meta$n_datasets, 1L)
  expect_identical(res$meta$method, "single")
  expect_null(res$plots)
})

test_that("single-pair intervals are approximate and unavailable when unsupported", {
  ci <- DROMAS:::.dromas_spearman_ci(0.3, 50L)
  expect_equal(ci, tanh(atanh(0.3) + c(-1, 1) * qnorm(0.975) / sqrt(47)))
  expect_true(all(is.na(DROMAS:::.dromas_spearman_ci(0.3, 3L))))
  expect_true(all(is.na(DROMAS:::.dromas_spearman_ci(1, 50L))))
  expect_true(all(is.na(DROMAS:::.dromas_spearman_ci(NA_real_, 50L))))
})

test_that("pair samples and exclusions describe the same observations as the test", {
  skip_if_no_db()
  con <- dromas_connect(dromas_test_db())
  on.exit(dromas_disconnect(con), add = TRUE)

  res <- analyzeDrugOmicPair(con, "CCLE", "CACNA1H", "Paclitaxel")
  pair <- res$pairs$CCLE
  samples <- pair$sample_data
  expect_equal(nrow(samples), res$data$n)
  expect_equal(samples$sample, pair$samples)
  expect_equal(samples$feature, unname(pair$expression))
  expect_equal(samples$drug, unname(pair$drug))
  expect_identical(samples$tumor_type[match("22RV1", samples$sample)],
                   "prostate cancer")
  expect_equal(pair$n_matched, nrow(samples) + pair$n_incomplete)
  expect_equal(c(res$data$ci_lower, res$data$ci_upper),
               DROMAS:::.dromas_spearman_ci(res$data$effect, res$data$n))
  expect_identical(res$feature_transform, "z-score")
})

test_that("paired sample rows preserve cross-dataset identifiers and IC50 flags", {
  skip_if_no_db()
  con <- dromas_connect(dromas_test_db())
  on.exit(dromas_disconnect(con), add = TRUE)

  cross <- analyzeDrugOmicPair(con, "GDSC2", "TP53", "Paclitaxel",
                               omic_project = "CCLE")$pairs$GDSC2$sample_data
  expect_true(any(cross$sample != cross$drug_sample))
  anno <- DROMAS:::.dromas_project_anno(con, "GDSC2")
  expect_equal(cross$tumor_type, anno$TumorType[match(cross$drug_sample, anno$SampleID)])

  result <- analyzeDrugOmicPair(con, "GDSC2", "TP53", "Paclitaxel",
                                omic_project = "GDSC", metric = "log10_ic50")
  samples <- result$pairs$GDSC2$sample_data
  flags <- attr(dromas_load_drug(con, "GDSC2", "Paclitaxel", metric = "log10_ic50"), "censor")
  expect_identical(samples$censor, unname(flags[samples$drug_sample]))
  expect_true(any(samples$censor == "right", na.rm = TRUE))
})

test_that("analyzeDrugOmicPair() supports log10_ic50", {
  skip_if_no_db()
  con <- dromas_connect(dromas_test_db())
  on.exit(dromas_disconnect(con), add = TRUE)

  res <- analyzeDrugOmicPair(con, "CCLE", "CACNA1H", "Paclitaxel",
                             metric = "log10_ic50")
  expect_identical(res$metric, "log10_ic50")
  expect_true(is.finite(res$data$effect))
  expect_true(all(res$pairs$CCLE$drug >= -5 &
                    res$pairs$CCLE$drug <= 3, na.rm = TRUE))
})

test_that("analyzeDrugOmicPair() pools two projects with a merged scatter", {
  skip_if_no_db()
  con <- dromas_connect(dromas_test_db())
  on.exit(dromas_disconnect(con), add = TRUE)

  res <- analyzeDrugOmicPair(con, c("CCLE", "GDSC2"), "CACNA1H",
                             "Paclitaxel", metric = "auc")
  expect_identical(nrow(res$data), 2L)
  expect_identical(res$meta$n_datasets, 2L)
  expect_identical(res$meta$method, "fisher_z_reml_hk")
  expect_false(is.null(res$merged))
  expect_gt(res$merged$n_samples, res$data$n[[1]])
  expect_identical(res$pairs[["GDSC2"]]$omics_project, "GDSC")
})

test_that("analyzeDrugOmicPair() filters by tumor type", {
  skip_if_no_db()
  con <- dromas_connect(dromas_test_db())
  on.exit(dromas_disconnect(con), add = TRUE)

  all_res <- analyzeDrugOmicPair(con, "CCLE", "CACNA1H", "Paclitaxel")
  lung <- analyzeDrugOmicPair(con, "CCLE", "CACNA1H", "Paclitaxel",
                              tumor_type = "lung cancer")
  expect_lt(lung$data$n, all_res$data$n)
  expect_gt(lung$data$n, 10L)
})

test_that("analyzeDrugOmicPair() enforces min_samples", {
  skip_if_no_db()
  con <- dromas_connect(dromas_test_db())
  on.exit(dromas_disconnect(con), add = TRUE)

  expect_error(
    analyzeDrugOmicPair(con, "CCLE", "CACNA1H", "Paclitaxel",
                        min_samples = 100000L),
    "min_samples"
  )
})

test_that("dromas_roc() returns a perfect curve for separable scores", {
  perfect <- dromas_roc(c(1, 2, 3), c(7, 8, 9))
  expect_equal(perfect$auc, 1)
  expect_identical(perfect$fpr[[1]], 0)
  expect_identical(perfect$tpr[[1]], 0)

  reversed <- dromas_roc(c(7, 8, 9), c(1, 2, 3)) # auto flips direction
  expect_equal(reversed$auc, 1)

  flat <- dromas_roc(c(5, 5), c(5, 5))
  expect_true(is.na(flat$auc) || (flat$auc >= 0 && flat$auc <= 1))
})

test_that("dromas_clinical_samples() finds Paclitaxel breast cohorts", {
  skip_if_no_db()
  con <- dromas_connect(dromas_test_db())
  on.exit(dromas_disconnect(con), add = TRUE)

  all_samples <- dromas_clinical_samples(con, "Paclitaxel")
  breast <- dromas_clinical_samples(con, "Paclitaxel",
                                    tumor_type = "breast cancer")
  expect_gt(nrow(all_samples), nrow(breast))
  expect_identical(sort(unique(breast$PatientID)),
                   c("GSE163882", "GSE194040"))
  expect_true(all(breast$Response %in% c("Response", "Non_response")))
})

test_that("dromas_clinical_samples() matches the whole drug name only", {
  skip_if_no_db()
  con <- dromas_connect(dromas_test_db())
  on.exit(dromas_disconnect(con), add = TRUE)

  # "nib" is a substring of seven CTRDB drugs (Imatinib, Tipifarnib,
  # ibrutinib, ...); pooling them as one drug is not a match.
  expect_error(dromas_clinical_samples(con, "nib"), "No CTRDB samples")
  lower <- dromas_clinical_samples(con, "paclitaxel")
  stored <- dromas_clinical_samples(con, "Paclitaxel")
  expect_equal(lower, stored)
})

test_that("analyzeClinicalDrugResponse() reproduces the manuscript gold standard", {
  skip_if_no_db()
  skip_if_no_ctrdb()
  con <- dromas_connect(dromas_test_db())
  ctrdb <- dromas_connect(dromas_ctrdb_db())
  on.exit({
    dromas_disconnect(con)
    dromas_disconnect(ctrdb)
  }, add = TRUE)

  res <- analyzeClinicalDrugResponse(
    con, ctrdb, "Paclitaxel", "CACNA1H", tumor_type = "breast cancer"
  )
  expect_identical(nrow(res$data), 2L)

  gse194040 <- res$data[res$data$cohort == "GSE194040", ]
  expect_lt(abs(gse194040$p_value - 0.002), 0.001)
  expect_lt(gse194040$effect_size, -0.3)

  # manuscript: pooled effect -0.242, p = 0.027, ROC AUC = 0.669
  expect_lt(abs(res$meta$effect_size + 0.242), 0.01)
  expect_lt(abs(res$meta$p_value - 0.027), 0.005)
  expect_identical(res$meta$n_datasets, 2L)
  expect_lt(abs(res$roc_auc - 0.669), 0.01)
  expect_null(res$plots)
})

test_that("analyzeClinicalDrugResponse() includes the ovarian cohort when unfiltered", {
  skip_if_no_db()
  skip_if_no_ctrdb()
  con <- dromas_connect(dromas_test_db())
  ctrdb <- dromas_connect(dromas_ctrdb_db())
  on.exit({
    dromas_disconnect(con)
    dromas_disconnect(ctrdb)
  }, add = TRUE)

  res <- analyzeClinicalDrugResponse(con, ctrdb, "Paclitaxel", "CACNA1H")
  expect_identical(nrow(res$data), 3L)
  expect_identical(res$meta$n_datasets, 3L)
  expect_true("GSE15622" %in% res$data$cohort)
})

test_that("batchFindClinicalSigResponse() screens several genes", {
  skip_if_no_db()
  skip_if_no_ctrdb()
  con <- dromas_connect(dromas_test_db())
  ctrdb <- dromas_connect(dromas_ctrdb_db())
  on.exit({
    dromas_disconnect(con)
    dromas_disconnect(ctrdb)
  }, add = TRUE)

  res <- batchFindClinicalSigResponse(
    con, ctrdb, c("CACNA1H", "TP53", "BRCA1"), "Paclitaxel",
    tumor_type = "breast cancer"
  )
  expect_identical(nrow(res), 3L)
  expect_true(all(c("feature_id", "effect_size", "p_value", "n_cohorts",
                    "direction", "q_value") %in% names(res)))
  cacna1h <- res[res$feature_id == "CACNA1H", ]
  expect_identical(cacna1h$n_cohorts, 2L)
  expect_identical(cacna1h$direction, "negative")
  expect_lt(abs(cacna1h$p_value - 0.027), 0.01)
})

test_that("clinical functions fail clearly without a drug match", {
  skip_if_no_db()
  con <- dromas_connect(dromas_test_db())
  on.exit(dromas_disconnect(con), add = TRUE)

  expect_error(dromas_clinical_samples(con, "NOT_A_DRUG"),
               "No CTRDB samples")
})

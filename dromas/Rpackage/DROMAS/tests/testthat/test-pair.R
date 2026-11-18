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

  none <- dromas_meta_concon(data.frame(
    study = character(0), effect = numeric(0), p = numeric(0),
    n = numeric(0), stringsAsFactors = FALSE
  ))
  expect_identical(none$n_datasets, 0L)
  expect_true(is.na(none$effect_size))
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

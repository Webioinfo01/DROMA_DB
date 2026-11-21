test_that("batch screens features of one selected omics project", {
  skip_if_no_db()
  con <- dromas_connect(dromas_test_db())
  on.exit(dromas_disconnect(con), add = TRUE)

  res <- dromas_api_batch(con, list(
    mode = "features", project = "CCLE", omic_project = "CCLE",
    drug = "Paclitaxel", feature_type = "mRNA", metric = "auc",
    max_features = 150, top_n = 20
  ))
  expect_identical(res$status, "ok")
  expect_identical(res$direction, "features")
  expect_identical(res$drug_project, "CCLE")
  expect_identical(res$omics_project, "CCLE")
  expect_lte(res$n_features, 150L)
  expect_lte(nrow(res$data), 20L)
  expect_gt(res$n_significant, 0L)
  expect_gt(nchar(res$plots$volcano), 1000)
})

test_that("batch screens drugs of one selected response project", {
  skip_if_no_db()
  con <- dromas_connect(dromas_test_db())
  on.exit(dromas_disconnect(con), add = TRUE)

  res <- dromas_api_batch(con, list(
    mode = "drugs", drug_project = "GDSC2", omic_project = "GDSC",
    feature = "TP53", feature_type = "mRNA", metric = "auc",
    max_features = 100, top_n = 20
  ))
  expect_identical(res$status, "ok")
  expect_identical(res$direction, "drugs")
  expect_identical(res$feature, "TP53")
  expect_identical(res$drug_project, "GDSC2")
  expect_identical(res$omics_project, "GDSC")
  expect_lte(res$n_features, 100L)
  expect_lte(nrow(res$data), 20L)
  expect_true(all(c("feature_id", "effect_size", "p_value", "q_value",
                    "n_samples") %in% names(res$data)))
  expect_gt(nchar(res$plots$volcano), 1000)
})

test_that("advanced batch screens every matching dataset pair", {
  skip_if_no_db()
  con <- dromas_connect(dromas_test_db())
  on.exit(dromas_disconnect(con), add = TRUE)

  res <- dromas_api_batch_advanced(con, list(
    mode = "features",
    drug_projects = as.list(c("CCLE", "GDSC2")),
    omic_projects = as.list(c("CCLE", "GDSC")),
    drug = "Paclitaxel", feature_type = "mRNA", metric = "auc",
    max_features = 100, top_n = 10
  ))
  expect_identical(res$status, "ok")
  expect_identical(res$n_combinations, 4L)
  expect_identical(nrow(res$skipped), 0L)
  expect_equal(sort(unique(res$summary$drug_project)), c("CCLE", "GDSC2"))
  expect_equal(sort(unique(res$summary$omics_project)), c("CCLE", "GDSC"))
  expect_true(all(c("drug_project", "omics_project", "n_features",
                    "n_significant") %in% names(res$summary)))
  expect_true(all(c("drug_project", "omics_project", "feature_id",
                    "effect_size", "p_value", "q_value", "n_samples") %in%
                    names(res$data)))
  expect_gt(nchar(res$plots$volcano), 1000)
})

test_that("a drug screen accepts the legacy project name", {
  skip_if_no_db()
  con <- dromas_connect(dromas_test_db())
  on.exit(dromas_disconnect(con), add = TRUE)

  res <- dromas_api_batch(con, list(
    mode = "drugs", project = "GDSC2", omic_project = "GDSC",
    feature = "TP53", feature_type = "mRNA", metric = "auc",
    max_features = 50
  ))
  expect_identical(res$direction, "drugs")
  expect_identical(res$drug_project, "GDSC2")
  expect_identical(res$omics_project, "GDSC")
  expect_gt(res$n_features, 0L)
})

test_that("a drug screen needs both datasets and an anchor", {
  skip_if_no_db()
  con <- dromas_connect(dromas_test_db())
  on.exit(dromas_disconnect(con), add = TRUE)

  expect_error(
    dromas_api_batch(con, list(mode = "drugs", drug_project = "GDSC2")),
    "required"
  )
  expect_error(
    dromas_api_batch_advanced(con, list(mode = "features")),
    "At least one response and one omics dataset"
  )
})

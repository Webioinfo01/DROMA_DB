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

test_that("advanced batch pools every dataset pair into one row per feature", {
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

  # one pooled row per feature; the limit is on shared features, so 10
  # means 10 rows, not the union of two different "first 10" sets
  expect_identical(nrow(res$data), 10L)
  expect_identical(anyDuplicated(res$data$feature_id), 0L)
  expect_true(all(c("feature_id", "effect_size", "p_value", "q_value",
                    "n_datasets", "n_total", "ci_lower", "ci_upper", "i2",
                    "tau2", "method", "direction") %in% names(res$data)))
  # the two omics datasets paired with the same response dataset share
  # response samples, so one study per response dataset enters the pool
  expect_true(all(res$data$n_datasets == 2L))
  expect_true(all(res$data$method == "fisher_z_reml_hk"))
  expect_true(all(is.finite(res$data$n_total) & res$data$n_total > 0L))
  expect_identical(nrow(res$overlap), 2L)
  expect_true(all(res$overlap$n_shared > 0L))
  # the per-dataset rows the pooled estimate came from travel with the response
  expect_true(all(c("study", "feature_id", "effect", "p", "n", "used") %in%
                    names(res$studies)))
  expect_identical(nrow(res$studies), 40L)
  expect_identical(sum(res$studies$used), 20L)
  expect_gt(nchar(res$plots$volcano), 1000)

  # the headline count is the rows that meet both thresholds across the whole
  # screen, computed from the same table the reader downloads (the pooled
  # table has no n_samples column, which once made every count 0). The API
  # defaults effect_threshold to 0; the web form always sends its own value.
  screen <- function(effect) list(
    mode = "features", drug_projects = as.list(c("CCLE", "GDSC2")),
    omic_projects = as.list(c("CCLE", "GDSC")), drug = "Paclitaxel",
    feature_type = "mRNA", metric = "auc", max_features = 100,
    effect_threshold = effect
  )
  full <- batchScreenAdvanced(con, screen(0.2))
  expect_identical(res$n_features, nrow(full$data))
  expect_identical(head(full$data$feature_id, 10), res$data$feature_id)
  for (effect in c(0, 0.2)) {
    counted <- dromas_api_batch_advanced(con, c(screen(effect), list(top_n = 100)))
    expect_identical(
      counted$n_significant,
      sum(full$data$p_value <= 0.05 & abs(full$data$effect_size) >= effect),
      label = paste("effect_threshold =", effect)
    )
    # with every row shown, the count is readable off the table itself
    expect_identical(counted$n_significant,
                     sum(counted$data$p_value <= 0.05 &
                           abs(counted$data$effect_size) >= effect),
                     label = paste("shown rows, effect_threshold =", effect))
    expect_identical(counted$n_significant_positive,
                     sum(counted$data$p_value <= 0.05 &
                           abs(counted$data$effect_size) >= effect &
                           counted$data$effect_size > 0),
                     label = paste("positive rows, effect_threshold =", effect))
    expect_identical(counted$n_significant_negative,
                     sum(counted$data$p_value <= 0.05 &
                           abs(counted$data$effect_size) >= effect &
                           counted$data$effect_size < 0),
                     label = paste("negative rows, effect_threshold =", effect))
  }
})

test_that("advanced batch rows equal the pair page's pooled estimate", {
  skip_if_no_db()
  con <- dromas_connect(dromas_test_db())
  on.exit(dromas_disconnect(con), add = TRUE)

  # the same four combinations, screened and pooled
  res <- batchScreenAdvanced(con, list(
    mode = "features",
    drug_projects = as.list(c("CCLE", "GDSC2")),
    omic_projects = as.list(c("CCLE", "GDSC")),
    drug = "Paclitaxel", feature_type = "mRNA", metric = "auc",
    max_features = 100
  ))
  feature <- res$data$feature_id[[1]]
  row <- res$data[res$data$feature_id == feature, ]
  cross <- analyzeDrugOmicCross(
    con, drug_projects = c("CCLE", "GDSC2"), omic_projects = c("CCLE", "GDSC"),
    feature = feature, drug = "Paclitaxel", feature_type = "mRNA", metric = "auc"
  )
  expect_equal(row$effect_size, cross$meta$effect_size, tolerance = 0)
  expect_equal(row$p_value, cross$meta$p_value, tolerance = 0)
  expect_identical(row$n_datasets, cross$meta$n_datasets)
  expect_equal(row$ci_lower, cross$meta$ci_lower, tolerance = 0)
  expect_equal(row$i2, cross$meta$i2, tolerance = 0)
  # and each pooled row is the pooling of its own used per-dataset rows
  studies <- res$studies[res$studies$feature_id == feature & res$studies$used, ]
  expect_equal(row$effect_size, dromas_meta_concon(studies)$effect_size,
               tolerance = 0)
})

test_that("a screen can answer with every tested row", {
  skip_if_no_db()
  con <- dromas_connect(dromas_test_db())
  on.exit(dromas_disconnect(con), add = TRUE)

  params <- list(
    mode = "features", project = "CCLE", omic_project = "CCLE",
    drug = "Paclitaxel", feature_type = "mRNA", metric = "auc",
    max_features = 300
  )
  preview <- dromas_api_batch(con, c(params, list(top_n = 10)))
  expect_identical(nrow(preview$data), 10L)
  # top_n = 0 asks for the whole screen, so the table's search covers it
  full <- dromas_api_batch(con, c(params, list(top_n = 0)))
  expect_identical(nrow(full$data), full$n_features)
  expect_identical(full$n_features, 300L)
  expect_identical(head(full$data$feature_id, 10), preview$data$feature_id)
})

test_that("an advanced screen can answer with every pooled row", {
  skip_if_no_db()
  con <- dromas_connect(dromas_test_db())
  on.exit(dromas_disconnect(con), add = TRUE)

  params <- list(
    mode = "features",
    drug_projects = as.list(c("CCLE", "GDSC2")),
    omic_projects = as.list(c("CCLE", "GDSC")),
    drug = "Paclitaxel", feature_type = "mRNA", metric = "auc",
    max_features = 80
  )
  preview <- dromas_api_batch_advanced(con, c(params, list(top_n = 10)))
  expect_identical(nrow(preview$data), 10L)

  full <- dromas_api_batch_advanced(con, c(params, list(top_n = 0)))
  expect_identical(nrow(full$data), full$n_features)
  expect_identical(nrow(full$single), full$n_single)
  expect_identical(head(full$data$feature_id, 10), preview$data$feature_id)
  # the per-dataset rows behind the pooled estimates stay bounded: one row
  # per feature and study would be tens of thousands of rows
  expect_lte(nrow(full$studies), 100L * full$n_combinations)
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

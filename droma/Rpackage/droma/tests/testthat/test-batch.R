test_that("batchFindSignificantFeatures() screens a feature subset", {
  skip_if_no_db()
  con <- droma_connect(droma_test_db())
  on.exit(droma_disconnect(con), add = TRUE)

  res <- batchFindSignificantFeatures(
    con, "CCLE", "Paclitaxel", metric = "auc", max_features = 50
  )
  expect_lte(nrow(res$data), 50L)
  expect_true(all(c("feature_id", "effect_size", "p_value", "q_value",
                    "n_samples", "direction") %in% names(res$data)))
  expect_true(all(res$data$effect_size >= -1 & res$data$effect_size <= 1))
  expect_true(all(res$data$p_value >= 0 & res$data$p_value <= 1))
  expect_true(all(res$data$q_value >= res$data$p_value))
  expect_true(all(res$data$direction %in% c("negative", "positive")))
  expect_true(all(res$data$n_samples > 400L))
  expect_identical(res$metric, "auc")
  expect_identical(res$omics_project, "CCLE")
  expect_null(res$plots)
})

test_that("batchFindSignificantFeatures() reports a borrowed feature matrix", {
  skip_if_no_db()
  con <- droma_connect(droma_test_db())
  on.exit(droma_disconnect(con), add = TRUE)

  res <- batchFindSignificantFeatures(
    con, "GDSC1", "Paclitaxel", feature_type = "cnv", max_features = 10
  )
  expect_identical(res$project, "GDSC1")
  expect_identical(res$omics_project, "GDSC")
  expect_equal(nrow(res$data), 10)
})

test_that("batchFindSignificantFeatures() screens the whole transcriptome quickly", {
  skip_if_no_db()
  con <- droma_connect(droma_test_db())
  on.exit(droma_disconnect(con), add = TRUE)

  elapsed <- system.time(
    res <- batchFindSignificantFeatures(con, "CCLE", "Paclitaxel")
  )[["elapsed"]]
  expect_gt(nrow(res$data), 18000L)
  expect_lt(elapsed, 30)
})

test_that("batchFindSignificantFeatures() works with log10_ic50", {
  skip_if_no_db()
  con <- droma_connect(droma_test_db())
  on.exit(droma_disconnect(con), add = TRUE)

  res <- batchFindSignificantFeatures(
    con, "CCLE", "Paclitaxel", metric = "log10_ic50", max_features = 30
  )
  expect_gt(nrow(res$data), 20L)
  expect_true(all(is.finite(res$data$effect_size)))
})

test_that("getSignificantFeatures() filters by p and effect size", {
  data <- data.frame(
    feature_id = c("A", "B", "C", "D"),
    effect_size = c(-0.5, 0.2, 0.45, -0.01),
    p_value = c(0.001, 0.01, 0.2, 0.5),
    q_value = c(0.004, 0.04, 0.4, 0.9),
    n_samples = c(20L, 20L, 20L, 20L),
    direction = c("negative", "positive", "positive", "negative"),
    stringsAsFactors = FALSE
  )
  sig <- getSignificantFeatures(data, p_threshold = 0.05,
                                effect_threshold = 0.15)
  expect_identical(sig$feature_id, c("A", "B"))

  q <- getSignificantFeatures(data, p_threshold = 0.05,
                              effect_threshold = 0, use_q = TRUE)
  expect_identical(q$feature_id, c("A", "B"))

  none <- getSignificantFeatures(data, p_threshold = 0.0001)
  expect_identical(nrow(none), 0L)
})

test_that("getIntersectSignificantFeatures() keeps concordant directions", {
  a <- data.frame(
    feature_id = c("A", "B", "C"),
    effect_size = c(-0.5, 0.3, 0.1),
    p_value = 0.01, q_value = 0.02, n_samples = 20L,
    direction = c("negative", "positive", "positive"),
    stringsAsFactors = FALSE
  )
  b <- data.frame(
    feature_id = c("A", "B", "D"),
    effect_size = c(-0.2, -0.4, 0.5),
    p_value = 0.01, q_value = 0.02, n_samples = 20L,
    direction = c("negative", "negative", "positive"),
    stringsAsFactors = FALSE
  )

  concordant <- getIntersectSignificantFeatures(list(a, b), by = "direction")
  expect_identical(concordant$feature_id, "A")
  expect_identical(concordant$n_screens, 2L)
  expect_identical(concordant$direction, "negative")

  any_shared <- getIntersectSignificantFeatures(list(a, b), by = "any")
  expect_identical(sort(any_shared$feature_id), c("A", "B"))
  expect_true(all(c("effect_size_1", "effect_size_2") %in%
                    names(any_shared)))
})

test_that("a screen can run on an explicit feature list", {
  skip_if_no_db()
  con <- droma_connect(droma_test_db())
  on.exit(droma_disconnect(con), add = TRUE)

  res <- batchFindSignificantFeatures(
    con, "CCLE", "Paclitaxel",
    features = c("tp53", "BRCA1", "NOT-A-GENE")
  )
  expect_setequal(res$data$feature_id, c("TP53", "BRCA1"))
  expect_identical(res$feature_match$unmatched, "NOT-A-GENE")
  expect_identical(res$feature_match$matched, c("TP53", "BRCA1"))

  screen <- batchScreen(
    con, "features", drug_project = "CCLE", omics_project = "CCLE",
    drug = "Paclitaxel", features = c("egfr", "TP53")
  )
  expect_setequal(screen$data$feature_id, c("EGFR", "TP53"))
  expect_identical(screen$feature_match$requested, c("egfr", "TP53"))

  expect_error(
    batchFindSignificantFeatures(con, "CCLE", "Paclitaxel",
                                 features = "TP53", max_features = 10),
    "mutually exclusive"
  )
  expect_error(
    batchFindSignificantFeatures(con, "CCLE", "Paclitaxel",
                                 features = "NOT-A-GENE"),
    "None of the requested features"
  )
})

test_that("an advanced screen pools only the requested features", {
  skip_if_no_db()
  con <- droma_connect(droma_test_db())
  on.exit(droma_disconnect(con), add = TRUE)

  res <- batchScreenAdvanced(con, list(
    direction = "features", drug_projects = list("CCLE"),
    omic_projects = list("CCLE", "GDSC"), drug = "Paclitaxel",
    feature_type = "mRNA", metric = "auc",
    features = c("tp53", "BRCA1", "EGFR", "NOT-A-GENE")
  ))
  # both omics datasets are paired with CCLE response, so the two studies
  # share response samples and only one enters the pool: these items are
  # single-dataset results, not pooled estimates.
  expect_setequal(res$single$feature_id, c("TP53", "BRCA1", "EGFR"))
  expect_true(all(res$single$n_datasets == 1L))
  expect_equal(nrow(res$data), 0L)
  expect_identical(nrow(res$overlap), 1L)
  expect_identical(res$feature_match$unmatched, "NOT-A-GENE")
  counts <- res$feature_match$datasets
  expect_identical(counts$project, c("CCLE", "GDSC"))
  expect_true(all(counts$n_matched == 3L))
})

test_that("an advanced screen can pool every study with dedup = FALSE", {
  skip_if_no_db()
  con <- droma_connect(droma_test_db())
  on.exit(droma_disconnect(con), add = TRUE)

  params <- list(
    direction = "features", drug_projects = list("CCLE"),
    omic_projects = list("CCLE", "GDSC"), drug = "Paclitaxel",
    feature_type = "mRNA", metric = "auc",
    features = c("TP53", "BRCA1")
  )
  kept <- batchScreenAdvanced(con, params)
  all <- batchScreenAdvanced(con, c(params, list(dedup = FALSE)))

  # same screen, same overlap table, same studies computed
  expect_identical(kept$dedup, TRUE)
  expect_identical(all$dedup, FALSE)
  expect_identical(kept$overlap, all$overlap)
  expect_identical(nrow(kept$studies), nrow(all$studies))
  expect_setequal(kept$studies$study, all$studies$study)
  # every row is used when dedup is off, so each item is a two-study pool
  expect_true(all(all$studies$used))
  expect_true(all(all$data$n_datasets == 2L))
  expect_identical(nrow(all$single), 0L)
  expect_true(all(kept$single$n_datasets == 1L))
  expect_identical(nrow(kept$data), 0L)
  expect_setequal(all$data$feature_id, c("TP53", "BRCA1"))
})

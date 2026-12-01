test_that("analyzeDrugOmicCross() pairs every drug x omic combination", {
  skip_if_no_db()
  con <- droma_connect(droma_test_db())
  on.exit(droma_disconnect(con), add = TRUE)

  res <- analyzeDrugOmicCross(
    con,
    drug_projects = c("CCLE", "GDSC2"),
    omic_projects = c("CCLE", "GDSC"),
    feature = "CACNA1H", drug = "Paclitaxel", metric = "auc"
  )
  expect_identical(res$n_combinations, 4L)
  # the two omics datasets paired with one response dataset share response
  # samples; one study per response dataset enters data/meta
  expect_identical(nrow(res$data), 2L)
  expect_identical(res$data$study[[1]], "CCLE \u00d7 CCLE")
  # the CCLE x CCLE cell reproduces the pair-analysis golden anchor
  expect_equal(res$data$effect[[1]], 0.1063, tolerance = 1e-3)
  expect_equal(res$data$p[[1]], 0.0216, tolerance = 1e-3)
  expect_equal(res$data$q, p.adjust(res$data$p, method = "BH"))
  expect_identical(res$data$n[[1]], 467L)
  # cross-dataset pairing matches more samples than either alone
  expect_gt(res$data$n[[2]], 500L)  # the GDSC2 study kept for its anchor
  expect_identical(res$meta$n_datasets, 2L)
  expect_identical(res$meta$method, "fisher_z_reml_hk")
  expect_identical(nrow(res$overlap), 2L)
  expect_identical(nrow(res$skipped), 0L)
})

test_that("analyzeDrugOmicCross(dedup = FALSE) pools every combination", {
  skip_if_no_db()
  con <- droma_connect(droma_test_db())
  on.exit(droma_disconnect(con), add = TRUE)

  args <- list(
    con,
    drug_projects = c("CCLE", "GDSC2"), omic_projects = c("CCLE", "GDSC"),
    feature = "CACNA1H", drug = "Paclitaxel", metric = "auc"
  )
  kept <- do.call(analyzeDrugOmicCross, args)
  full <- do.call(analyzeDrugOmicCross, c(args, list(dedup = FALSE)))

  # the same four combinations were analysed and the same two pairs overlap;
  # only the pooling rule differs
  expect_identical(kept$dedup, TRUE)
  expect_identical(full$dedup, FALSE)
  expect_identical(kept$n_combinations, full$n_combinations)
  expect_identical(kept$overlap, full$overlap)
  expect_identical(nrow(kept$data), 2L)
  expect_identical(nrow(full$data), 4L)
  expect_identical(kept$pairs, full$pairs)
  expect_identical(full$meta$n_datasets, 4L)
  expect_equal(full$meta, droma_meta_concon(full$data))
  expect_match(as.character(createForestPlot(full)$labels$subtitle), "nominal")
  expect_identical(full$data$q, p.adjust(full$data$p, method = "BH"))
  limited <- do.call(analyzeDrugOmicCross, c(args, list(dedup = FALSE, min_samples = 100000L)))
  expect_identical(limited$n_combinations, 0L)
  expect_identical(nrow(limited$skipped), 4L)
  expect_false(limited$dedup)
})

test_that("analyzeDrugOmicCross() resolves drug names case-insensitively", {
  skip_if_no_db()
  con <- droma_connect(droma_test_db())
  on.exit(droma_disconnect(con), add = TRUE)

  res <- analyzeDrugOmicCross(
    con,
    drug_projects = "CCLE",
    omic_projects = "CCLE",
    feature = "CACNA1H", drug = "paclitaxel", metric = "auc"
  )
  expect_identical(nrow(res$data), 1L)
  expect_equal(res$data$effect[[1]], 0.1063, tolerance = 1e-3)
})

test_that("analyzeDrugOmicCross() records skipped combinations", {
  skip_if_no_db()
  con <- droma_connect(droma_test_db())
  on.exit(droma_disconnect(con), add = TRUE)

  res <- analyzeDrugOmicCross(
    con,
    drug_projects = c("CCLE", "GDSC2"),
    omic_projects = c("CCLE"),
    feature = "CACNA1H", drug = "Paclitaxel",
    min_samples = 100000L
  )
  expect_identical(res$n_combinations, 0L)
  expect_identical(nrow(res$skipped), 2L)
  expect_true(all(nzchar(res$skipped$reason)))
})

test_that("analyzeDrugOmicPair() pins the omics project", {
  skip_if_no_db()
  con <- droma_connect(droma_test_db())
  on.exit(droma_disconnect(con), add = TRUE)

  # drug response from GDSC2, expression pinned to CCLE
  res <- analyzeDrugOmicPair(con, "GDSC2", "CACNA1H", "Paclitaxel",
                             omic_project = "CCLE")
  expect_identical(res$pairs[["GDSC2"]]$omics_project, "CCLE")
  expect_gt(res$data$n, 500L)

  # auto resolution still finds GDSC expression for GDSC2 drug response
  auto <- analyzeDrugOmicPair(con, "GDSC2", "CACNA1H", "Paclitaxel")
  expect_identical(auto$pairs[["GDSC2"]]$omics_project, "GDSC")

  # the pinned analysis matches the same cross cell from analyzeDrugOmicCross
  cross <- analyzeDrugOmicCross(con, drug_projects = "GDSC2",
                                omic_projects = "CCLE",
                                feature = "CACNA1H", drug = "Paclitaxel")
  expect_equal(res$data$effect, cross$data$effect, tolerance = 1e-12)
})

test_that("analyzeDrugOmicCross() matches analyzeDrugOmicPair() in every combination", {
  skip_if_no_db()
  con <- droma_connect(droma_test_db())
  on.exit(droma_disconnect(con), add = TRUE)

  # The cross engine runs one vectorised cor() per combination; the pair
  # workflow runs cor.test() per project. The two must agree to numerical
  # precision in every combination, or the batch screen (which uses the
  # cross engine) could not be trusted against the pair page.
  combos <- list(c("CCLE", "CCLE"), c("GDSC2", "CCLE"), c("CCLE", "GDSC"))
  cross <- analyzeDrugOmicCross(
    con, drug_projects = unique(vapply(combos, `[`, character(1), 1)),
    omic_projects = unique(vapply(combos, `[`, character(1), 2)),
    feature = "CACNA1H", drug = "Paclitaxel", metric = "auc"
  )
  for (combo in combos) {
    key <- paste(combo, collapse = " \u00d7 ")
    expect_true(key %in% names(cross$pairs), label = key)
    pair <- analyzeDrugOmicPair(con, combo[[1]], "CACNA1H", "Paclitaxel",
                                omic_project = combo[[2]])
    # the per-combination values live in `pairs`; `data` keeps the studies
    # that entered the pooled estimate (overlapping ones are not pooled)
    part <- cross$pairs[[key]]
    expect_equal(part$effect, pair$data$effect[[1]], tolerance = 1e-12)
    expect_equal(part$p_value, pair$data$p[[1]], tolerance = 1e-12)
    expect_equal(part$n_samples, pair$data$n[[1]])
  }
})

test_that("droma_meta_concon() reports REML/HK estimates and a prediction interval", {
  stats <- data.frame(
    study = c("A", "B", "C", "D"),
    effect = c(-0.5, -0.3, -0.4, -0.2),
    p = c(0.001, 0.02, 0.005, 0.1),
    n = c(50, 80, 60, 40),
    stringsAsFactors = FALSE
  )
  meta <- droma_meta_concon(stats)
  expect_identical(meta$method, "fisher_z_reml_hk")
  expect_true(is.finite(meta$pi_lower) && is.finite(meta$pi_upper))
  expect_lt(meta$pi_lower, meta$ci_lower)
  expect_gt(meta$pi_upper, meta$ci_upper)

  # no prediction interval with k = 2
  two <- droma_meta_concon(stats[1:2, ])
  expect_true(is.na(two$pi_lower) && is.na(two$pi_upper))

  # single study keeps the plain passthrough
  one <- droma_meta_concon(stats[1, ])
  expect_identical(one$method, "single")
  expect_true(is.na(one$pi_lower))
})

test_that("createForestPlot() renders weighted points and a prediction interval", {
  skip_if_no_db()
  con <- droma_connect(droma_test_db())
  on.exit(droma_disconnect(con), add = TRUE)

  res <- analyzeDrugOmicCross(con, drug_projects = c("CCLE", "GDSC2"),
                              omic_projects = c("CCLE", "GDSC"),
                              feature = "CACNA1H", drug = "Paclitaxel")
  p <- createForestPlot(res)
  expect_s3_class(p, "ggplot")
  b64 <- droma_to_png_base64(p, width = 7, height = 5)
  expect_gt(nchar(b64), 1000)
})

test_that("plotCrossCombinationGrid() builds a multi-panel figure", {
  skip_if_no_db()
  con <- droma_connect(droma_test_db())
  on.exit(droma_disconnect(con), add = TRUE)

  res <- analyzeDrugOmicCross(con, drug_projects = c("CCLE", "GDSC2"),
                              omic_projects = "CCLE",
                              feature = "CACNA1H", drug = "Paclitaxel")
  p <- plotCrossCombinationGrid(res)
  expect_s3_class(p, "patchwork")
  b64 <- droma_to_png_base64(p, width = 8, height = 5)
  expect_gt(nchar(b64), 1000)
})

test_that("droma_api_cross() returns rows, skips and figures", {
  skip_if_no_db()
  con <- droma_connect(droma_test_db())
  on.exit(droma_disconnect(con), add = TRUE)

  res <- droma_api_cross(con, list(
    drug_projects = c("CCLE", "GDSC2"),
    omic_projects = c("CCLE", "GDSC"),
    drug = "Paclitaxel", feature = "CACNA1H"
  ))
  expect_identical(res$status, "ok")
  # one pooled study per response dataset; the grid still has four panels
  expect_identical(nrow(res$data), 2L)
  expect_identical(nrow(res$overlap), 2L)
  expect_gt(nchar(res$plots$grid), 1000)
  expect_gt(nchar(res$plots$forest), 1000)
})

test_that("droma_api_cross() validates required parameters", {
  skip_if_no_db()
  con <- droma_connect(droma_test_db())
  on.exit(droma_disconnect(con), add = TRUE)

  expect_error(droma_api_cross(con, list(feature = "CACNA1H")), "required")
})

test_that("a skipped combination contributes no screen columns", {
  # A drug missing from one response dataset skips its combinations. Their
  # column lists are dropped from the combination (x$a <- NULL on a list
  # *removes* the element), and a later `combo$a` then partial-matches
  # `anchor_project` and returns the project's name. Those names reached
  # droma_load_matrix() as sample columns and were resolved by alias.
  skip_if_no_db()
  con <- droma_connect(droma_test_db())
  on.exit(droma_disconnect(con), add = TRUE)

  drug_projects <- c("CCLE", "GDSC2")
  omic_projects <- c("CCLE", "GDSC")
  # a drug CCLE has and GDSC2 does not: the GDSC2 combinations are skipped
  ccle_drugs <- droma:::.droma_first_feature_ids(con, "CCLE_drug_auc", Inf)
  gdsc2_drugs <- droma:::.droma_first_feature_ids(con, "GDSC2_drug_auc", Inf)
  only_ccle <- setdiff(ccle_drugs, gdsc2_drugs)
  skip_if(length(only_ccle) == 0L)
  anchor <- only_ccle[[1]]

  setup <- droma:::.droma_cross_setup(
    con, "features", drug_projects, omic_projects, anchor
  )
  skipped <- Filter(function(k) !is.null(k$problem), setup$combos)
  expect_gt(length(skipped), 0L)
  expect_true(all(grepl("^Drug not found", vapply(skipped, function(k) k$problem, character(1)))))

  # every combination that failed has lost its column lists ...
  expect_true(all(vapply(skipped, function(k) is.null(k[["a"]]) && is.null(k[["b"]]), logical(1))))
  # ... so the columns to read are real sample columns of the table, nothing else
  screen <- droma:::.droma_cross_screen_samples(setup$combos, omic_projects)
  for (project in names(screen)) {
    columns <- droma:::.droma_sample_columns(con, paste0(project, "_mRNA"))
    expect_true(all(screen[[project]] %in% columns),
                info = sprintf("%s: not sample columns: %s", project,
                               paste(setdiff(screen[[project]], columns), collapse = ", ")))
  }
  # the list is the union of the surviving combinations' columns
  alive <- Filter(function(k) is.null(k$problem), setup$combos)
  expected <- unlist(lapply(alive, function(k) k[["a"]]), use.names = FALSE)
  expect_identical(sort(unique(unlist(screen, use.names = FALSE))), sort(unique(expected)))
  # a skipped combination still reports which datasets it was
  expect_identical(skipped[[1]]$drug_project, "GDSC2")
})

# Discrete event features: mutation_gene / mutation_site / fusion -----------
#
# Event tables only store observed events. A sample that never appears in the
# table is unknown (maybe never assayed) and is excluded; a sample that appears
# without the requested feature is the comparison group ("no record").

test_that("event tables resolve and list their samples", {
  skip_if_no_db()
  con <- dromas_connect(dromas_test_db())
  on.exit(dromas_disconnect(con), add = TRUE)

  expect_identical(dromas_event_table(con, "CCLE", "mutation_gene"),
                   "CCLE_mutation_gene")
  expect_identical(dromas_event_table(con, "CCLE", "fusion"), "CCLE_fusion")
  expect_identical(dromas_event_table(con, "GDSC2", "mutation_gene"),
                   "GDSC_mutation_gene")
  expect_error(dromas_event_table(con, "CCLE", "mRNA"), "event types")
  # LICOB has no fusion data; without drug samples to score, nothing resolves
  expect_error(
    dromas_event_table(con, "LICOB", "fusion",
                       samples = colnames("x")),
    "No event table"
  )

  samples <- dromas_event_samples(con, "CCLE_mutation_gene")
  expect_true("22RV1" %in% samples)   # panel line, surely assayed
  expect_gt(length(samples), 1000L)

  braf <- dromas_event_feature_samples(con, "GDSC_mutation_gene", "BRAF")
  expect_length(braf, 84L)
})

test_that("BRAF mutation vs Dabrafenib splits 63 / 642 and excludes 48", {
  skip_if_no_db()
  con <- dromas_connect(dromas_test_db())
  on.exit(dromas_disconnect(con), add = TRUE)

  res <- analyzeDrugEventPair(
    con, project = "GDSC2", drug = "Dabrafenib", feature = "BRAF",
    feature_type = "mutation_gene", metric = "auc"
  )
  row <- res$pairs[[1]]
  expect_identical(row$table, "GDSC_mutation_gene")
  expect_identical(row$n_event, 63L)
  expect_identical(row$n_no_event, 642L)
  expect_identical(row$n_excluded, 48L)
  # mutated lines are more sensitive: lower AUC (AUC is high = resistant)
  expect_lt(median(row$event_values), median(row$no_values))
  expect_lt(res$data$p[[1]], 1e-10)
  expect_lt(res$data$effect[[1]], 0)
  expect_false(is.null(res$meta))
})

test_that("event pair samples and summaries preserve group membership", {
  skip_if_no_db()
  con <- dromas_connect(dromas_test_db())
  on.exit(dromas_disconnect(con), add = TRUE)

  res <- analyzeDrugEventPair(
    con, project = "GDSC2", drug = "Dabrafenib", feature = "BRAF",
    feature_type = "mutation_gene", metric = "auc"
  )
  pair <- res$pairs[[1]]
  samples <- pair$sample_data
  expect_equal(nrow(samples), pair$n_event + pair$n_no_event)
  expect_equal(sum(samples$event_status == "Recorded"), pair$n_event)
  expect_equal(sum(samples$event_status == "Not recorded"), pair$n_no_event)
  expect_equal(sort(samples$drug[samples$event_status == "Recorded"]),
               sort(pair$event_values))
  expect_equal(res$data$median_event, median(pair$event_values))
  expect_equal(res$data$q1_no_event, unname(quantile(pair$no_values, 0.25)))
  expect_equal(res$data$q3_no_event, unname(quantile(pair$no_values, 0.75)))
  expect_lte(res$data$ci_lower, res$data$effect)
  expect_gte(res$data$ci_upper, res$data$effect)
})

test_that("BCR-ABL1 fusion vs Nilotinib splits 5 / 383 and excludes 28", {
  skip_if_no_db()
  con <- dromas_connect(dromas_test_db())
  on.exit(dromas_disconnect(con), add = TRUE)

  res <- analyzeDrugEventPair(
    con, project = "CCLE", drug = "Nilotinib", feature = "BCR--ABL1",
    feature_type = "fusion", metric = "auc"
  )
  row <- res$pairs[[1]]
  expect_identical(row$table, "CCLE_fusion")
  expect_identical(row$n_event, 5L)
  expect_identical(row$n_no_event, 383L)
  expect_identical(row$n_excluded, 28L)
  # fusion-positive lines respond: far lower AUC
  expect_lt(median(row$event_values), median(row$no_values))
  expect_lt(res$data$p[[1]], 0.001)
})

test_that("mutation_site works and honours tumor filtering", {
  skip_if_no_db()
  con <- dromas_connect(dromas_test_db())
  on.exit(dromas_disconnect(con), add = TRUE)

  res <- analyzeDrugEventPair(
    con, project = "GDSC2", drug = "Dabrafenib", feature = "BRAF_p.V600E",
    feature_type = "mutation_site", metric = "auc"
  )
  expect_identical(res$pairs[[1]]$table, "GDSC_mutation_site")
  expect_identical(res$pairs[[1]]$n_event, 45L)
  expect_identical(res$pairs[[1]]$n_no_event, 644L)

  # an unannotated tumor type removes every sample and errors
  expect_error(
    analyzeDrugEventPair(
      con, project = "GDSC2", drug = "Dabrafenib", feature = "BRAF",
      feature_type = "mutation_gene", tumor_type = "not a tumor"
    ),
    "event and"
  )
})

test_that("the pair inventory lists event feature types for drug projects", {
  skip_if_no_db()
  con <- dromas_connect(dromas_test_db())
  on.exit(dromas_disconnect(con), add = TRUE)

  res <- dromas_api_pair_sides(con)
  event_pairs <- Filter(function(p) isTRUE(p$event), res$compatible_pairs)
  expect_gte(length(event_pairs), 6L)

  gdsc_mut <- Filter(function(p) {
    p$drug_project == "GDSC2" && p$feature_type == "mutation_gene"
  }, event_pairs)
  expect_gte(length(gdsc_mut), 1L)
  expect_identical(gdsc_mut[[1]]$omic_project, "GDSC")
  expect_identical(gdsc_mut[[1]]$metric, "auc")
  expect_gt(gdsc_mut[[1]]$n_matched, 700L)

  ccle_fusion <- Filter(function(p) {
    p$drug_project == "CCLE" && p$feature_type == "fusion"
  }, event_pairs)
  expect_identical(ccle_fusion[[1]]$omic_project, "CCLE")
  expect_gt(ccle_fusion[[1]]$n_matched, 400L)

  # a project without fusion data never pairs on fusion
  licob_fusion <- Filter(function(p) {
    p$drug_project == "LICOB" && p$feature_type == "fusion"
  }, event_pairs)
  expect_length(licob_fusion, 0L)
})

test_that("POST /api/pair returns box plots for event features", {
  skip_if_no_db()
  con <- dromas_connect(dromas_test_db())
  on.exit(dromas_disconnect(con), add = TRUE)

  res <- dromas_api_pair(con, list(
    project = "CCLE", drug = "Nilotinib", feature = "BCR--ABL1",
    feature_type = "fusion", metric = "auc"
  ))
  expect_identical(res$status, "ok")
  expect_identical(res$pairs[[1]]$n_event, 5L)
  expect_identical(res$pairs[[1]]$n_no_event, 383L)
  expect_true(nzchar(res$plots$scatter))
  expect_null(res$plots$forest)   # single project: no pooling plot

  # multi-project pooling still works for events
  res2 <- dromas_api_pair(con, list(
    project = c("GDSC1", "GDSC2"), drug = "Trametinib", feature = "BRAF",
    feature_type = "mutation_gene", metric = "auc"
  ))
  expect_identical(res2$status, "ok")
  expect_equal(nrow(res2$data), 2L)
  expect_true(nzchar(res2$plots$scatter))
  expect_true(nzchar(res2$plots$forest))
  expect_lt(res2$data$p[[1]], 0.01)
})

test_that("pair selection validates event features and counts both groups", {
  skip_if_no_db()
  con <- dromas_connect(dromas_test_db())
  on.exit(dromas_disconnect(con), add = TRUE)

  res <- dromas_api_pair_selection(con, "GDSC2", "GDSC", "mutation_gene",
                                   drug = "Dabrafenib", feature = "BRAF")
  expect_identical(res$drug, "Dabrafenib")
  expect_identical(res$feature, "BRAF")
  expect_identical(res$n_samples, 63L + 642L)
  expect_true(res$ready)

  # unknown gene never appears in the event table
  bad <- dromas_api_pair_selection(con, "GDSC2", "GDSC", "mutation_gene",
                                   drug = "Dabrafenib", feature = "NOT-A-GENE")
  expect_null(bad$feature)
  expect_false(bad$ready)

  # a project without the event table is not ready
  none <- dromas_api_pair_selection(con, "LICOB", "LICOB", "fusion",
                                    drug = "Paclitaxel", feature = "BCR--ABL1")
  expect_false(none$ready)
})

test_that("cross-project events match samples through aliases", {
  skip_if_no_db()
  con <- dromas_connect(dromas_test_db())
  on.exit(dromas_disconnect(con), add = TRUE)

  # CCLE provides the fusion table, GDSC2 the drug response
  res <- analyzeDrugEventPair(
    con, project = "GDSC2", drug = "Trametinib", feature = "BRAF",
    feature_type = "mutation_gene"
  )
  expect_identical(res$pairs[[1]]$table, "GDSC_mutation_gene")
  expect_gt(res$pairs[[1]]$n_event, 50L)
})

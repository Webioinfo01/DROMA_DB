test_that("pair dataset options use matched samples and the stored metric", {
  skip_if_no_db()
  con <- dromas_connect(dromas_test_db())
  on.exit(dromas_disconnect(con), add = TRUE)

  expect_true("UMPDO1" %in% dromas_projects_with_metric(con, "log10_ic50"))
  res <- dromas_api_pair_sides(con, metric = "log10_ic50")
  expect_true("UMPDO1" %in% unlist(res$drug_projects))
  expect_true("cmp_pdo" %in% unlist(res$drug_projects))

  pairs <- res$compatible_pairs
  ump <- Filter(function(row) {
    row$drug_project == "UMPDO1" && row$feature_type == "mRNA"
  }, pairs)
  expect_identical(vapply(ump, `[[`, "", "omic_project"), "UMPDO1")
  expect_identical(vapply(ump, `[[`, "", "metric"), "log10_ic50")

  gdsc <- Filter(function(row) {
    row$drug_project == "GDSC2" && row$omic_project == "GDSC" &&
      row$metric == "auc" && row$feature_type == "mRNA"
  }, pairs)
  expect_length(gdsc, 1L)
  expect_identical(gdsc[[1]]$n_matched, nrow(dromas_match_samples(
    con, "GDSC_mRNA", "GDSC2_drug_auc"
  )))
  expect_true("lung cancer" %in% unlist(gdsc[[1]]$tumor_types))
})

test_that("the pair inventory counts the matched samples of every tumor type", {
  skip_if_no_db()
  con <- dromas_connect(dromas_test_db())
  on.exit(dromas_disconnect(con), add = TRUE)

  pairs <- dromas_api_pair_sides(con, metric = "auc")$compatible_pairs
  ccle <- Filter(function(row) {
    row$drug_project == "CCLE" && row$omic_project == "CCLE" &&
      row$feature_type == "mRNA" && row$metric == "auc"
  }, pairs)
  expect_length(ccle, 1L)
  counts <- ccle[[1]]$tumor_counts
  expect_type(counts, "list")
  expect_gt(length(counts), 0)
  # The counts name the tumor types the pair offers, and every one of them
  # has the three matched samples the tumour filter requires.
  expect_setequal(names(counts), unlist(ccle[[1]]$tumor_types))
  expect_true(all(unlist(counts) >= 3L))
  # A count is the number of matched samples the tumour type keeps, so a
  # caller can count a filtered combination without screening it again.
  matched <- dromas_match_samples(con, "CCLE_mRNA", "CCLE_drug_auc")
  tumor <- names(counts)[[1]]
  kept <- .dromas_filter_pair_samples(con, "CCLE", matched, tumor)
  expect_identical(as.integer(counts[[tumor]]), nrow(kept))
})

test_that("pair input checks use the selected matrices and complete pairs", {
  skip_if_no_db()
  con <- dromas_connect(dromas_test_db())
  on.exit(dromas_disconnect(con), add = TRUE)

  check <- function(drug, feature = "CACNA1H", tumor_type = "all") {
    dromas_api_pair_selection(con, "GSE280749", "GSE280749",
                              drug = drug, feature = feature,
                              tumor_type = tumor_type)
  }
  absent <- check("Paclitaxel")
  expect_null(absent$drug)
  expect_identical(absent$feature, "CACNA1H")
  expect_false(absent$ready)

  present <- check("cisplatin", "cacna1h")
  expect_identical(present$drug, "Cisplatin")
  expect_identical(present$feature, "CACNA1H")
  expect_true(present$ready)
  expect_identical(present$n_samples, 8L)

  filtered <- check("Cisplatin", tumor_type = "a tumor type absent from this dataset")
  expect_identical(filtered$n_samples, 0L)
  expect_false(filtered$ready)
})

test_that("an explicitly selected omics project never falls back", {
  skip_if_no_db()
  con <- dromas_connect(dromas_test_db())
  on.exit(dromas_disconnect(con), add = TRUE)

  expect_error(analyzeDrugOmicPair(con, "GDSC2", "CACNA1H", "Paclitaxel",
                                   omic_project = "GDSC2"),
               "No mRNA table for project GDSC2", fixed = TRUE)
})

test_that("advanced analysis explains combinations with no usable match", {
  skip_if_no_db()
  con <- dromas_connect(dromas_test_db())
  on.exit(dromas_disconnect(con), add = TRUE)

  res <- dromas_api_cross(con, list(
    drug_projects = "UMPDO1", omic_projects = "HKUPDO", metric = "log10_ic50",
    drug = "Paclitaxel", feature = "CACNA1H"
  ))
  expect_identical(res$n_combinations, 0L)
  expect_identical(res$skipped$n_matched, 0L)
  expect_match(res$skipped$reason, "matched samples")
  expect_null(res$plots$grid)
  expect_null(res$plots$forest)
})

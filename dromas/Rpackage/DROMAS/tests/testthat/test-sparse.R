test_that("sparse event lists are not offered as screenable feature types", {
  skip_if_no_db()
  con <- dromas_connect(dromas_test_db())
  on.exit(dromas_disconnect(con), add = TRUE)

  screenable <- DROMAS:::.dromas_screenable_feature_types(con, "CCLE")
  expect_true("mRNA" %in% screenable)
  expect_true("cnv" %in% screenable)
  # the mutation and fusion tables are sparse event lists
  expect_false("mutation_gene" %in% screenable)
  expect_false("mutation_site" %in% screenable)
  expect_false("fusion" %in% screenable)

  # they are still part of the inventory, just not screenable
  all_types <- DROMAS:::.dromas_available_feature_types(con, "CCLE")
  expect_true("mutation_gene" %in% all_types)
  long_types <- DROMAS:::.dromas_long_table_feature_types(con, "CCLE")
  expect_true("mutation_gene" %in% long_types)
  expect_false("mRNA" %in% long_types)
})

test_that("resolving a sparse feature type explains why it cannot be loaded", {
  skip_if_no_db()
  con <- dromas_connect(dromas_test_db())
  on.exit(dromas_disconnect(con), add = TRUE)

  expect_error(
    dromas_matrix_table(con, "CCLE", "mutation_gene"),
    "sparse event list"
  )
  expect_error(
    dromas_matrix_table(con, "CCLE", "fusion"),
    "sparse event list"
  )
  # the message names the screenable alternatives
  expect_error(
    dromas_matrix_table(con, "CCLE", "mutation_gene"),
    "mRNA"
  )
})

test_that("the cross-project omics resolver reports sparse event lists", {
  skip_if_no_db()
  con <- dromas_connect(dromas_test_db())
  on.exit(dromas_disconnect(con), add = TRUE)

  # sparse event lists resolve (for the event layer) and are labelled as such;
  # matrix callers reject them through .dromas_reject_sparse_omics()
  res <- dromas_resolve_omics_table(con, "CCLE", "mutation_gene")
  expect_identical(res$table, "CCLE_mutation_gene")
  expect_identical(res$layout, "sparse")
  expect_error(DROMAS:::.dromas_reject_sparse_omics(con, res),
               "sparse event list")

  # a wide type still resolves across projects; without a sample list the
  # table with the most sample columns wins
  res <- dromas_resolve_omics_table(con, "GDSC2", "mRNA")
  expect_identical(DROMAS:::.dromas_table_layout(con, res$table), "wide")
  expect_gt(res$overlap, 0L)
})

test_that("dromas_api_features() searches a sparse event list", {
  skip_if_no_db()
  con <- dromas_connect(dromas_test_db())
  on.exit(dromas_disconnect(con), add = TRUE)

  res <- dromas_api_features(con, "CCLE", "mutation_gene", query = "TP53",
                             limit = 3)
  expect_identical(res$status, "ok")
  expect_true("TP53" %in% unlist(res$features))

  fusions <- dromas_api_features(con, "CCLE", "fusion", query = "BCR--ABL1",
                                 limit = 3)
  expect_true("BCR--ABL1" %in% unlist(fusions$features))

  # the wide path still works
  res <- dromas_api_features(con, "CCLE", "mRNA", query = "TP53", limit = 3)
  expect_identical(res$status, "ok")
  expect_true("TP53" %in% unlist(res$features))
})

test_that("dromas_api_batch() refuses a sparse feature type", {
  skip_if_no_db()
  con <- dromas_connect(dromas_test_db())
  on.exit(dromas_disconnect(con), add = TRUE)

  # event types belong to the pair/event layer, not the matrix screen
  expect_error(
    dromas_api_batch(con, list(project = "CCLE", drug = "Paclitaxel",
                               feature_type = "mutation_gene")),
    "sparse event list"
  )
  expect_error(
    dromas_api_batch(con, list(project = "CCLE", drug = "Paclitaxel",
                               feature_type = "fusion")),
    "sparse event list"
  )
})

test_that("the project inventory separates screenable and sparse types", {
  skip_if_no_db()
  con <- dromas_connect(dromas_test_db())
  on.exit(dromas_disconnect(con), add = TRUE)

  res <- dromas_api_projects(con)
  cc <- Filter(function(p) p$project_name == "CCLE", res$projects)[[1]]
  expect_true("mRNA" %in% unlist(cc$feature_types))
  expect_false("mutation_gene" %in% unlist(cc$feature_types))
  expect_true("mutation_gene" %in% unlist(cc$sparse_feature_types))
})

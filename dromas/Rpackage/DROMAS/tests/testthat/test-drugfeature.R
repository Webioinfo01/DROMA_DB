# Drug Feature distribution figures: dataset view + grouped views.

test_that("dataset view plots every measuring dataset with n labels", {
  skip_if_no_db()
  con <- dromas_connect(dromas_test_db())
  on.exit(dromas_disconnect(con))

  feature <- dromas_api_drug_feature(con, "Paclitaxel", metric = "auc")
  p <- plotDrugFeatureDatasets(feature)
  expect_s3_class(p, "ggplot")
  expect_equal(length(unique(p$data$project)), feature$n_datasets)
  # subtitle carries the direction note, not a z-score promise
  expect_match(p$labels$subtitle, "lower = more sensitive")
})

test_that("grouped view bins age and hides small groups", {
  skip_if_no_db()
  con <- dromas_connect(dromas_test_db())
  on.exit(dromas_disconnect(con))

  feature <- dromas_api_drug_feature(con, "Paclitaxel", metric = "auc")
  p <- plotDrugFeatureGroups(feature, "CCLE", "age", bins = 4L)
  expect_s3_class(p, "ggplot")
  expect_match(p$labels$x, "Age")
  expect_match(p$labels$subtitle, "Kruskal-Wallis")

  p2 <- plotDrugFeatureGroups(feature, "CCLE", "gender")
  expect_s3_class(p2, "ggplot")
  expect_true(all(nzchar(as.character(p2$data$group))))
})

test_that("grouped view refuses groups it cannot plot honestly", {
  skip_if_no_db()
  con <- dromas_connect(dromas_test_db())
  on.exit(dromas_disconnect(con))

  feature <- dromas_api_drug_feature(con, "Paclitaxel", metric = "auc")
  # unknown group variable
  expect_error(plotDrugFeatureGroups(feature, "CCLE", "tnm"), "arg")
  # project not in the result
  expect_error(plotDrugFeatureGroups(feature, "NoSuchProject", "gender"),
               "No measured values")
})

test_that("grouped view keeps unannotated samples out, annotated in", {
  skip_if_no_db()
  con <- dromas_connect(dromas_test_db())
  on.exit(dromas_disconnect(con))

  feature <- dromas_api_drug_feature(con, "Paclitaxel", metric = "auc")
  ccle <- feature$datasets[[which(vapply(feature$datasets,
                                         function(d) d$project == "CCLE",
                                         logical(1)))]]
  annotated <- sum(nzchar(vapply(ccle$values,
                                 function(row) row$tumor_type %||% "",
                                 character(1))))
  p <- plotDrugFeatureGroups(feature, "CCLE", "tumor_type", min_group = 1L)
  expect_lte(nrow(p$data), annotated)
})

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
  # the measured count rides on the axis label, not inside the panel
  labels <- p$scales$get_scales("x")$labels
  expect_true(all(grepl("\\(n = ", labels)))
})

test_that("sample points stay on the measured value", {
  feature <- list(
    drug = "Constant",
    datasets = list(list(
      project = "CCLE", dataset_type = "CellLine",
      metric_info = dromas_metric_info("auc"),
      values = rep(list(list(value = 1, tumor_type = "", subtype = "",
                             gender = "Female", age = NA_real_,
                             censor = "")), 6)
    ))
  )
  p <- plotDrugFeatureDatasets(feature)
  points <- ggplot2::ggplot_build(p)$data[[2]]
  # jitter runs along the dataset axis only; a constant AUC of 1 stays 1
  expect_equal(range(points$y), c(1, 1))

  grouped <- plotDrugFeatureGroups(feature, "CCLE", "gender")
  grouped_points <- ggplot2::ggplot_build(grouped)$data[[2]]
  expect_equal(range(grouped_points$y), c(1, 1))
})

test_that("IC50 detection-limit bounds are marked in the figure", {
  skip_if_no_db()
  con <- dromas_connect(dromas_test_db())
  on.exit(dromas_disconnect(con))

  feature <- dromas_api_drug_feature(con, "Paclitaxel", metric = "log10_ic50")
  p <- plotDrugFeatureDatasets(feature)
  expect_match(p$labels$subtitle, "detection-limit bounds")
  data <- dromas_plot_data(p)
  expect_true("censor" %in% names(data))
  expect_true(any(data$censor %in% c("right", "left")))

  # grouped views say the same thing
  grouped <- plotDrugFeatureGroups(feature, "CCLE", "tumor_type")
  expect_match(grouped$labels$subtitle, "detection-limit bound")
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
  # ASCII separator: the PNG device under a C locale turns a middle dot
  # into the literal "<U+00B7>"
  expect_match(p2$labels$subtitle, " \\| ")

  # sixteen tumour types flip to horizontal boxes; two genders stay vertical
  many <- plotDrugFeatureGroups(feature, "CCLE", "tumor_type")
  expect_s3_class(many$coordinates, "CoordFlip")
  expect_s3_class(p2$coordinates, "CoordCartesian")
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

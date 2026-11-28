# Drug Feature distribution figures: dataset view + grouped views.
#
# The four views follow the manuscript's Supplementary Figure 1 a-d
# (article/scripts/sp1_drugfeature_agy.R): boxes on the stored scale,
# warm theme, and a user-chosen tumour type highlighted in the by-tumour-type
# and by-age views.

# The built data of a figure's box layer, so a test can read the colours a
# reader sees.
.dromas_box_layer <- function(plot) {
  built <- ggplot2::ggplot_build(plot)
  index <- which(vapply(built$data, function(d) "xlower" %in% names(d),
                         logical(1)))
  if (!length(index)) {
    return(NULL)
  }
  built$data[[index[[1]]]]
}

# The geom class of every layer, e.g. "GeomPoint".
.dromas_geoms <- function(plot) {
  vapply(plot$layers, function(l) class(l$geom)[[1]], character(1))
}

test_that("paper palette is one named vector with the manuscript tokens", {
  pal <- DROMAS:::.dromas_paper()
  expect_type(pal, "character")
  expect_true(all(c("frame", "grid", "ref", "teal", "coral", "cobalt",
                    "neutral", "neutral_fill") %in% names(pal)))
  # every token is a distinct role
  expect_equal(length(unique(unname(pal))), length(pal))
  # the warm frame and grid the manuscript draws
  expect_equal(unname(pal[["frame"]]), "#8A827C")
  expect_equal(unname(pal[["grid"]]), "#EDE6E0")
})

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

test_that("dataset view uses the Fig. 2 type palette and the warm theme", {
  skip_if_no_db()
  con <- dromas_connect(dromas_test_db())
  on.exit(dromas_disconnect(con))

  feature <- dromas_api_drug_feature(con, "Paclitaxel", metric = "auc")
  p <- plotDrugFeatureDatasets(feature)
  built <- ggplot2::ggplot_build(p)
  box <- .dromas_box_layer(p)
  expect_true(all(box$fill %in% unname(.dromas_dataset_type_colors())))
  expect_equal(p$theme$panel.border$colour, "#8A827C")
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
})

test_that("grouped view keeps the ASCII separator and the group labels", {
  skip_if_no_db()
  con <- dromas_connect(dromas_test_db())
  on.exit(dromas_disconnect(con))

  feature <- dromas_api_drug_feature(con, "Paclitaxel", metric = "auc")
  p2 <- plotDrugFeatureGroups(feature, "CCLE", "gender")
  expect_s3_class(p2, "ggplot")
  expect_true(all(nzchar(as.character(p2$data$group))))
  # ASCII separator: the PNG device under a C locale turns a middle dot
  # into the literal "<U+00B7>"
  expect_match(p2$labels$subtitle, " \\| ")

  # the tumour-type view keeps its groups on a vertical axis, one row each
  many <- plotDrugFeatureGroups(feature, "CCLE", "tumor_type")
  expect_s3_class(many$coordinates, "CoordCartesian")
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

# ---- SP1 style: the by-tumour-type and by-age views ----------------------

test_that("tumour-type view orders by median and draws one colour per group", {
  skip_if_no_db()
  con <- dromas_connect(dromas_test_db())
  on.exit(dromas_disconnect(con))

  feature <- dromas_api_drug_feature(con, "Bortezomib", metric = "log10_ic50",
                                     projects = "CTRP2")
  p <- plotDrugFeatureGroups(feature, "CTRP2", "tumor_type")
  expect_s3_class(p, "ggplot")

  # a detection-limit bound is not a measurement: it leaves the box and the
  # count, exactly as the manuscript's panel b does
  expect_false(any(p$data$censor %in% .dromas_bound_flags))

  # the groups run from the largest median at the top of a flipped axis to
  # the smallest, so a reader meets the most sensitive group first
  med <- tapply(p$data$value, p$data$group, stats::median)
  expect_true(all(diff(rev(med[levels(p$data$group)])) >= -1e-9))

  # without a highlight every box shares one fill
  box <- .dromas_box_layer(p)
  expect_equal(length(unique(box$fill)), 1L)
})

test_that("the tumour-type highlight picks one group and recedes the rest", {
  skip_if_no_db()
  con <- dromas_connect(dromas_test_db())
  on.exit(dromas_disconnect(con))

  feature <- dromas_api_drug_feature(con, "Bortezomib", metric = "log10_ic50",
                                     projects = "CTRP2")
  plain <- plotDrugFeatureGroups(feature, "CTRP2", "tumor_type")
  target <- levels(plain$data$group)[[1]]

  p <- plotDrugFeatureGroups(feature, "CTRP2", "tumor_type", highlight = target)
  box <- .dromas_box_layer(p)
  expect_equal(sum(box$fill == "#EE5D6C"), 1L)          # the highlighted group
  expect_true(all(box$fill %in% c("#EE5D6C", "#D9D2CB")))

  # an unknown tumour type is an error, not a silent no-op
  expect_error(plotDrugFeatureGroups(feature, "CTRP2", "tumor_type",
                                      highlight = "NotATumour"),
               "highlight")
  # and the highlight belongs to the two views that can show it
  expect_error(plotDrugFeatureGroups(feature, "CTRP2", "gender",
                                      highlight = target),
               "highlight")
})

test_that("the age view is a scatter with a fit ribbon, not quantile bins", {
  skip_if_no_db()
  con <- dromas_connect(dromas_test_db())
  on.exit(dromas_disconnect(con))

  feature <- dromas_api_drug_feature(con, "Cytarabine", metric = "auc",
                                     projects = "GDSC2")
  p <- plotDrugFeatureGroups(feature, "GDSC2", "age")
  expect_s3_class(p, "ggplot")
  geoms <- .dromas_geoms(p)
  expect_true("GeomPoint" %in% geoms)
  expect_true("GeomRibbon" %in% geoms)
  expect_true("GeomLine" %in% geoms)
  expect_match(p$labels$x, "age", ignore.case = TRUE)
  # the correlation the panel reports, drawn inside the panel
  expect_true(any(grepl("Spearman", .dromas_layer_labels(p))))
  # every plotted point carries a real age
  expect_true(all(is.finite(p$data$age)))
})

test_that("the age view honours the tumour-type highlight", {
  skip_if_no_db()
  con <- dromas_connect(dromas_test_db())
  on.exit(dromas_disconnect(con))

  feature <- dromas_api_drug_feature(con, "Cytarabine", metric = "auc",
                                     projects = "GDSC2")
  plain <- plotDrugFeatureGroups(feature, "GDSC2", "age")
  types <- unique(plain$data$tumor_type[nzchar(plain$data$tumor_type)])
  skip_if(length(types) < 2L)
  target <- types[[1]]

  p <- plotDrugFeatureGroups(feature, "GDSC2", "age", highlight = target)
  expect_true(any(p$data$highlighted))
  expect_false(all(p$data$highlighted))
  expect_true(all(p$data$tumor_type[p$data$highlighted] == target))
})

test_that("the gender view draws a violin, a box and a swarm with an effect size", {
  skip_if_no_db()
  con <- dromas_connect(dromas_test_db())
  on.exit(dromas_disconnect(con))

  feature <- dromas_api_drug_feature(con, "Trametinib", metric = "auc",
                                     projects = "GDSC2",
                                     tumor_type = "lung cancer")
  p <- plotDrugFeatureGroups(feature, "GDSC2", "gender")
  expect_s3_class(p, "ggplot")
  geoms <- .dromas_geoms(p)
  expect_true("GeomViolin" %in% geoms)
  expect_true("GeomBoxplot" %in% geoms)
  # the swarm is a point layer placed by a quasirandom position
  expect_true(any(vapply(p$layers, function(l) {
    inherits(l$position, "PositionQuasirandom")
  }, logical(1))))
  # the panel reports the test and the effect size together
  expect_true(any(grepl("δ", .dromas_layer_labels(p), fixed = TRUE)))
  expect_true(any(grepl("Wilcoxon", .dromas_layer_labels(p))))
})

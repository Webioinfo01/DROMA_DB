clinical_plot_example <- function() {
  values <- data.frame(
    cohort = rep(c("A", "B"), each = 8),
    sample = paste0("sample", seq_len(16)),
    response = rep(rep(c("Non_response", "Response"), each = 4), 2),
    value = c(1:8, 105:108, 101:104)
  )
  list(
    feature = "GENE", drug = "Drug", normalization = "none",
    cohort_values = values,
    data = data.frame(
      cohort = c("A", "B"), auc = c(1, 1),
      effect_size = c(1, -1), p_value = c(0.03, 0.03),
      n_response = c(4L, 4L), n_non_response = c(4L, 4L),
      n_samples = c(8L, 8L)
    ),
    roc = list(fpr = c(0, 1), tpr = c(0, 1), auc = 0.5),
    roc_auc = 1, merged_roc_auc = 0.5
  )
}

test_that("clinical ROC curves use each cohort's own samples and direction", {
  res <- clinical_plot_example()
  p <- plotClinicalDrugResponseRoc(res)
  curves <- dromas_plot_data(p)
  expect_setequal(unique(as.character(curves$cohort)), c("A", "B"))
  expect_equal(nrow(curves), 18L)
  expect_true(all(curves$auc == 1))
  expect_true(all(curves$positive_direction[curves$cohort == "A"] == "high"))
  expect_true(all(curves$positive_direction[curves$cohort == "B"] == "low"))
  for (cohort in c("A", "B")) {
    curve <- curves[curves$cohort == cohort, ]
    expect_equal(c(curve$FPR[1], curve$TPR[1]), c(0, 0))
    expect_equal(c(tail(curve$FPR, 1), tail(curve$TPR, 1)), c(1, 1))
  }
  # A pooled curve must never replace the cohort curves, even when supplied.
  res$roc <- list(fpr = c(0, 0, 1), tpr = c(0, 1, 1), auc = 1)
  res$merged_roc_auc <- 1
  expect_equal(dromas_plot_data(plotClinicalDrugResponseRoc(res)), curves)
  expect_no_warning(ggplot2::ggplot_build(p))
})

test_that("clinical ROC still accepts a single cohort and plain coordinates", {
  res <- clinical_plot_example()
  res$data <- res$data[1, , drop = FALSE]
  res$cohort_values <- res$cohort_values[res$cohort_values$cohort == "A", ]
  p <- plotClinicalDrugResponseRoc(res)
  expect_equal(nrow(dromas_plot_data(p)), 9L)
  expect_no_warning(ggplot2::ggplot_build(p))

  plain <- plotClinicalDrugResponseRoc(dromas_roc(1:4, 5:8))
  expect_s3_class(plain, "ggplot")
  expect_equal(nrow(dromas_plot_data(plain)), 9L)
})

test_that("clinical distributions retain all samples and label normalization", {
  res <- clinical_plot_example()
  p <- plotClinicalCohorts(res)
  plotted <- dromas_plot_data(p)
  expect_identical(plotted$sample, res$cohort_values$sample)
  expect_equal(plotted$value, res$cohort_values$value)
  expect_no_warning(ggplot2::ggplot_build(p))

  res$normalization <- "zscore"
  expect_match(plotClinicalCohorts(res)$labels$y, "z-score", fixed = TRUE)
})

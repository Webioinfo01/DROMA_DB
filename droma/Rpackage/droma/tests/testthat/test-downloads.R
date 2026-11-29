# Download surface: one figure renderer for PNG/SVG/PDF, and the table a
# figure was drawn from. The figures are the product; a download that could
# drift from them would be worse than no download.

test_that("droma_to_base64() writes the three delivery formats", {
  p <- ggplot2::ggplot(data.frame(x = 1:5, y = 1:5),
                       ggplot2::aes(.data$x, .data$y)) +
    ggplot2::geom_point()

  png <- droma_to_base64(p, format = "png", width = 4, height = 3, dpi = 72)
  svg <- droma_to_base64(p, format = "svg", width = 4, height = 3)
  pdf <- droma_to_base64(p, format = "pdf", width = 4, height = 3)

  expect_identical(base64enc::base64decode(png)[1:4],
                   as.raw(c(0x89, 0x50, 0x4e, 0x47)))
  expect_match(rawToChar(base64enc::base64decode(svg)), "^<\\?xml", perl = TRUE)
  expect_match(rawToChar(base64enc::base64decode(pdf)[1:8]), "^%PDF", perl = TRUE)
  expect_identical(droma_to_base64(NULL, format = "svg"), NULL)
  expect_error(droma_to_base64(p, format = "gif"), "should be one of")
})

test_that("the PNG wrapper still returns the same PNG", {
  p <- ggplot2::ggplot(data.frame(x = 1:3, y = 1:3),
                       ggplot2::aes(.data$x, .data$y)) +
    ggplot2::geom_point()
  raw <- base64enc::base64decode(
    droma_to_png_base64(p, width = 3, height = 2, dpi = 72)
  )
  expect_identical(raw[1:4], as.raw(c(0x89, 0x50, 0x4e, 0x47)))
})

test_that("plot data is the table behind the figure", {
  skip_if_no_db()
  con <- droma_connect(droma_test_db())
  on.exit(droma_disconnect(con), add = TRUE)

  # The coverage matrix states its full cell table, including the faint
  # "not collected" cells the figure draws.
  matrix <- droma_plot_data(plotInventoryMatrix(con))
  expect_s3_class(matrix, "data.frame")
  expect_true(all(c("project", "feature_type", "collected") %in%
                    names(matrix)))
  expect_true(any(!matrix$collected))
  expect_true(is.character(matrix$project))

  # The UpSet is a patchwork of hand-drawn panels; the intersection table is
  # attached explicitly because a patchwork does not expose one $data.
  upset <- droma_plot_data(plotSampleOverlap(con))
  expect_true(all(c("sets", "count", "n_sets") %in% names(upset)))
  expect_true(all(upset$n_sets >= 2L))
  expect_true(all(upset$count > 0L))
})

test_that("pair figures carry sample-labelled points", {
  skip_if_no_db()
  con <- droma_connect(droma_test_db())
  on.exit(droma_disconnect(con), add = TRUE)

  res <- analyzeDrugOmicPair(con, "CCLE", "CACNA1H", "Paclitaxel")
  scatter <- plotCorrelation(res$pairs[[1]], title = "CACNA1H vs Paclitaxel")
  data <- droma_plot_data(scatter)

  expect_true(all(c("sample", "feature", "drug") %in% names(data)))
  expect_equal(nrow(data), res$pairs[[1]]$n_samples)
  expect_true(all(data$sample %in% res$pairs[[1]]$samples))
})

test_that("inventory endpoints render every format and return their table", {
  skip_if_no_db()
  con <- droma_connect(droma_test_db())
  on.exit(droma_disconnect(con), add = TRUE)

  for (format in c("png", "svg", "pdf")) {
    out <- droma_api_inventory_plot(con, "matrix", format = format)
    expect_identical(out$format, format)
    expect_s3_class(out$plot_data, "data.frame")
    expect_gt(nrow(out$plot_data), 0L)
    raw <- base64enc::base64decode(out$plot)
    if (format == "png") {
      expect_identical(raw[1:4], as.raw(c(0x89, 0x50, 0x4e, 0x47)))
    } else if (format == "svg") {
      expect_match(rawToChar(raw), "^<\\?xml", perl = TRUE)
    } else {
      expect_match(rawToChar(raw[1:8]), "^%PDF", perl = TRUE)
    }
  }

  expect_error(droma_api_inventory_plot(con, "matrix", format = "gif"),
               "must be 'png', 'svg' or 'pdf'")
})

test_that("analysis endpoints accept a format and return plot data", {
  skip_if_no_db()
  con <- droma_connect(droma_test_db())
  on.exit(droma_disconnect(con), add = TRUE)

  pair <- droma_api_pair(con, list(
    project = "CCLE", drug = "Paclitaxel", feature = "CACNA1H",
    metric = "auc", format = "svg"
  ))
  expect_match(rawToChar(base64enc::base64decode(pair$plots$scatter)),
               "^<\\?xml", perl = TRUE)
  expect_true(is.data.frame(pair$plot_data$scatter))
  expect_true(all(c("sample", "feature", "drug") %in%
                    names(pair$plot_data$scatter)))

  # forest data is the per-dataset effect table the figure draws
  if (!is.null(pair$plot_data$forest)) {
    expect_true(all(c("study", "effect", "ci_lower", "ci_upper") %in%
                      names(pair$plot_data$forest)))
  }

  expect_error(droma_api_pair(con, list(
    project = "CCLE", drug = "Paclitaxel", feature = "CACNA1H",
    metric = "auc", format = "tiff"
  )), "must be 'png', 'svg' or 'pdf'")
})

test_that("drug feature endpoint returns the values behind the boxes", {
  skip_if_no_db()
  con <- droma_connect(droma_test_db())
  on.exit(droma_disconnect(con), add = TRUE)

  out <- droma_api_drug_feature_plot(con, "Paclitaxel", format = "pdf")
  expect_match(rawToChar(base64enc::base64decode(out$plot)[1:8]),
               "^%PDF", perl = TRUE)
  expect_s3_class(out$plot_data, "data.frame")
  expect_true(all(c("project", "value") %in% names(out$plot_data)))
  expect_true(any(is.finite(out$plot_data$value)))
})

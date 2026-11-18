test_that("plotCorrelation() returns a ggplot and renders a PNG", {
  skip_if_no_db()
  con <- dromas_connect(dromas_test_db())
  on.exit(dromas_disconnect(con), add = TRUE)

  res <- analyzeDrugOmicPair(con, "CCLE", "CACNA1H", "Paclitaxel")
  p <- plotCorrelation(res$pairs$CCLE, title = "CACNA1H vs Paclitaxel")
  expect_s3_class(p, "ggplot")

  b64 <- dromas_to_png_base64(p, width = 5, height = 4, dpi = 100)
  expect_type(b64, "character")
  expect_gt(nchar(b64), 1000)
  raw <- base64enc::base64decode(b64)
  expect_identical(raw[1:4], as.raw(c(0x89, 0x50, 0x4e, 0x47)))
})

test_that("createForestPlot() draws per-dataset effects and a pooled point", {
  skip_if_no_db()
  con <- dromas_connect(dromas_test_db())
  on.exit(dromas_disconnect(con), add = TRUE)

  res <- analyzeDrugOmicPair(con, c("CCLE", "GDSC2"), "CACNA1H",
                             "Paclitaxel")
  p <- createForestPlot(res)
  expect_s3_class(p, "ggplot")
  expect_s3_class(createForestPlot(res$data, meta = res$meta), "ggplot")
})

test_that("plotMetaVolcano() colours significant features", {
  skip_if_no_db()
  con <- dromas_connect(dromas_test_db())
  on.exit(dromas_disconnect(con), add = TRUE)

  screen <- batchFindSignificantFeatures(con, "CCLE", "Paclitaxel",
                                         max_features = 200)
  p <- plotMetaVolcano(screen, p_threshold = 0.05, effect_threshold = 0.2)
  expect_s3_class(p, "ggplot")
})

test_that("plotClinicalDrugResponseRoc() and plotGroupComparison() work", {
  skip_if_no_db()
  skip_if_no_ctrdb()
  con <- dromas_connect(dromas_test_db())
  ctrdb <- dromas_connect(dromas_ctrdb_db())
  on.exit({
    dromas_disconnect(con)
    dromas_disconnect(ctrdb)
  }, add = TRUE)

  res <- analyzeClinicalDrugResponse(
    con, ctrdb, "Paclitaxel", "CACNA1H", tumor_type = "breast cancer"
  )
  expect_s3_class(plotClinicalDrugResponseRoc(res), "ggplot")
  expect_s3_class(plotGroupComparison(res), "ggplot")
})

test_that("plotMultipleCorrelations() facets several datasets", {
  pairs <- list(
    A = list(expression = rnorm(30), drug = rnorm(30)),
    B = list(expression = rnorm(30), drug = rnorm(30))
  )
  expect_s3_class(plotMultipleCorrelations(pairs), "ggplot")
})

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

test_that("plotMetaVolcano() colours by direction and labels both tails", {
  skip_if_no_db()
  con <- dromas_connect(dromas_test_db())
  on.exit(dromas_disconnect(con), add = TRUE)

  screen <- batchFindSignificantFeatures(con, "CCLE", "Paclitaxel",
                                         max_features = 200)
  p <- plotMetaVolcano(screen, p_threshold = 0.05, effect_threshold = 0.2)
  expect_s3_class(p, "ggplot")
  expect_true(all(c("Up", "Down", "NS") %in% levels(p$data$group)))
  expect_match(p$labels$subtitle, "up, .* down")

  # the ggrepel layer holds the labelled points: at most label_top per tail
  repel <- vapply(p$layers, function(l) inherits(l$geom, "GeomTextRepel"),
                  logical(1))
  expect_equal(sum(repel), 1L)
  labelled <- p$layers[[which(repel)]]$data
  expect_lte(nrow(labelled), 10L)
  expect_true(all(labelled$p_value <= 0.05))

  # the extremes of each significant tail are labelled, not the smallest
  # p-values from the middle of the cloud
  sig <- p$data[p$data$group != "NS", ]
  expect_true(min(sig$effect_size) %in% labelled$effect_size)
  expect_true(max(sig$effect_size) %in% labelled$effect_size)

  # fewer significant points than label_top label them all
  tiny <- plotMetaVolcano(screen, p_threshold = 0.05, effect_threshold = 0.9,
                          label_top = 5)
  tiny_repel <- vapply(tiny$layers, function(l) {
    inherits(l$geom, "GeomTextRepel")
  }, logical(1))
  tiny_sig <- tiny$data[tiny$data$group != "NS", ]
  expect_lte(nrow(tiny$layers[[which(tiny_repel)]]$data), nrow(tiny_sig))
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

test_that("dark surface renders a transparent PNG with light marks", {
  # The front page hero sits on a deep green plate, so its figure must be
  # transparent with light marks; a white background would read as a pasted
  # sheet of paper.
  df <- data.frame(x = rnorm(40), y = rnorm(40))
  p <- ggplot2::ggplot(df, ggplot2::aes(x = .data$x, y = .data$y)) +
    ggplot2::geom_point(colour = "#9BC9B8") +
    DROMAS:::.dromas_theme(surface = "dark")
  b64 <- dromas_to_png_base64(p, width = 4, height = 3, dpi = 100,
                              bg = "transparent")
  raw <- base64enc::base64decode(b64)
  tmp <- tempfile(fileext = ".png")
  on.exit(unlink(tmp), add = TRUE)
  writeBin(raw, tmp)
  img <- png::readPNG(tmp)
  expect_equal(dim(img)[3], 4L)          # RGBA: an alpha channel exists
  expect_lt(min(img[, , 4]), 1)         # corners are transparent
})

test_that("surface = 'dark' changes marks but keeps the light default", {
  pairs <- list(A = list(expression = rnorm(30), drug = rnorm(30)))
  light <- plotCorrelation(pairs$A)
  dark <- plotCorrelation(pairs$A, surface = "dark")

  layer_colour <- function(p, geom) {
    hit <- Filter(function(l) inherits(l$geom, geom), p$layers)
    if (!length(hit)) return(NA_character_)
    hit[[1]]$aes_params$colour %||% NA_character_
  }
  expect_equal(layer_colour(light, "GeomPoint"), "#2C6E9B")
  # The dark figure is the card style: translucent tint marks and the KDE
  # drawn as nested filled bands with a thin contour at each band edge --
  # never a white line on the green plate.
  expect_match(layer_colour(dark, "GeomPoint"), "^#9BC9B8")
  expect_match(layer_colour(dark, "GeomDensity2d"), "^#9BC9B8")
  expect_true(any(vapply(dark$layers, function(l) {
    inherits(l$geom, "GeomPolygon")
  }, logical(1))))
})

test_that("the dark card keeps a thin draw as a plain scatter", {
  # Below the KDE's resolution the bands are noise; the hero path rejects
  # thin draws upstream, but plotCorrelation() must still draw something.
  thin <- list(A = list(expression = rnorm(6), drug = rnorm(6)))
  p <- plotCorrelation(thin$A, surface = "dark")
  expect_s3_class(p, "ggplot")
  expect_false(any(vapply(p$layers, function(l) {
    inherits(l$geom, "GeomPolygon")
  }, logical(1))))
  expect_length(Filter(function(l) inherits(l$geom, "GeomPoint"), p$layers), 1L)
})

test_that("the hero theme draws the card's grid and axis edges", {
  th <- DROMAS:::.dromas_hero_theme()
  expect_equal(th$panel.grid.major$colour, "#537263")
  expect_equal(th$axis.line.x$colour, "#668D7C")
  expect_equal(th$axis.line.y$colour, "#668D7C")
})

test_that("the pair API honours the surface parameter", {
  skip_if_no_db()
  con <- dromas_connect(dromas_test_db())
  on.exit(dromas_disconnect(con), add = TRUE)

  res <- dromas_api_pair(con, list(project = "CCLE", drug = "Paclitaxel",
                                   feature = "CACNA1H", surface = "dark"))
  raw <- base64enc::base64decode(res$plots$scatter)
  tmp <- tempfile(fileext = ".png")
  on.exit(unlink(tmp), add = TRUE)
  writeBin(raw, tmp)
  img <- png::readPNG(tmp)
  expect_equal(dim(img)[3], 4L)
  expect_lt(min(img[, , 4]), 1)
})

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

  # annotated points wear a hollow ring; the ring sits on the labelled rows
  ring <- Filter(function(l) {
    inherits(l$geom, "GeomPoint") && !is.null(l$data) &&
      identical(l$aes_params$shape, 21)
  }, p$layers)
  expect_length(ring, 1L)
  expect_identical(ring[[1]]$data$feature_id, labelled$feature_id)
  expect_true(is.na(ring[[1]]$aes_params$fill))
  expect_gt(ring[[1]]$aes_params$stroke, 0)
})

test_that("a single significant point is labelled once, not twice", {
  # Both tails of the label selection pick the same row when only one point
  # passes the thresholds; the old rbind drew two labels for it.
  screen <- data.frame(
    feature_id = c("AAAS", "A2M", "A2ML1", "B2M"),
    effect_size = c(-0.4, 0.1, 0.05, 0.02),
    p_value = c(0.001, 0.4, 0.6, 0.8),
    stringsAsFactors = FALSE
  )
  p <- plotMetaVolcano(screen, p_threshold = 0.05, effect_threshold = 0.2)
  repel <- vapply(p$layers, function(l) inherits(l$geom, "GeomTextRepel"),
                  logical(1))
  labelled <- p$layers[[which(repel)]]$data
  expect_equal(nrow(labelled), 1L)
  expect_identical(labelled$feature_id, "AAAS")
})

test_that("plotMetaVolcano() labels every significant gene once", {
  # The contract a reader relies on: a screen of ten genes labels ten
  # different genes, one label each -- never ten copies of one id.
  genes <- sprintf("G%02d", 1:10)
  screen <- data.frame(
    feature_id = genes,
    effect_size = c(-0.9, -0.8, -0.7, -0.6, -0.5, 0.5, 0.6, 0.7, 0.8, 0.9),
    p_value = c(1e-4, 2e-4, 3e-4, 4e-4, 5e-4, 1e-3, 2e-3, 3e-3, 4e-3, 5e-3),
    stringsAsFactors = FALSE
  )
  text_layer <- function(plot) {
    hit <- vapply(plot$layers, function(l) inherits(l$geom, "GeomTextRepel"),
                  logical(1))
    expect_equal(sum(hit), 1L)
    plot$layers[[which(hit)]]$data
  }
  labelled <- text_layer(plotMetaVolcano(screen, label_top = 5))
  expect_identical(nrow(labelled), 10L)
  expect_identical(anyDuplicated(labelled$feature_id), 0L)
  expect_setequal(labelled$feature_id, genes)
  expect_true(all(labelled$p_value <= 0.05))

  # the same gene listed twice (a duplicated measurement) still gets one
  # label and one ring: the ring is drawn from the label rows, so the two
  # cannot drift apart
  twice <- rbind(screen[1, , drop = FALSE], screen)
  dup <- plotMetaVolcano(twice, label_top = 5)
  dup_labelled <- text_layer(dup)
  expect_identical(anyDuplicated(dup_labelled$feature_id), 0L)
  expect_identical(sum(dup_labelled$feature_id == "G01"), 1L)
  ring <- Filter(function(l) {
    inherits(l$geom, "GeomPoint") && is.data.frame(l$data) &&
      identical(l$aes_params$shape, 21)
  }, dup$layers)
  expect_length(ring, 1L)
  expect_identical(ring[[1]]$data$feature_id, dup_labelled$feature_id)
})

test_that("createForestPlot() writes the pooled estimate at the bottom", {
  stats <- data.frame(
    study = c("A x B", "C x D", "E x F"),
    effect = c(0.30, 0.45, 0.20),
    p = c(0.01, 0.02, 0.20),
    n = c(100L, 80L, 60L),
    stringsAsFactors = FALSE
  )
  p <- createForestPlot(stats)
  expect_match(p$labels$caption, "^Pooled Spearman rho = ")
  expect_match(p$labels$caption, "95% CI")
  expect_match(p$labels$caption, "; p ")
  expect_false(grepl("pooled effect", p$labels$subtitle))

  # one dataset: no CI to quote, but the pooled number is still printed
  single <- createForestPlot(stats[1, , drop = FALSE])
  expect_match(single$labels$caption, "Pooled Spearman rho")
  expect_false(grepl("95% CI", single$labels$caption))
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

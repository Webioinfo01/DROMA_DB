# The marker a volcano puts on a labelled hit. The light figure draws it as
# a black-rimmed filled point; the dark plate and the card keep a hollow
# ring. Either way there is exactly one marker layer, built from the label
# rows, and it is the only point layer hidden from the legend.
labelled_markers <- function(plot) {
  Filter(function(l) {
    inherits(l$geom, "GeomPoint") && is.data.frame(l$data) &&
      isFALSE(l$show.legend)
  }, plot$layers)
}

test_that("plotCorrelation() returns a ggplot and renders a PNG", {  skip_if_no_db()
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

  # annotated points are marked once, on the labelled rows: the marker
  # layer is drawn from the label rows, so the two cannot drift apart
  ring <- labelled_markers(p)
  expect_length(ring, 1L)
  expect_identical(ring[[1]]$data$feature_id, labelled$feature_id)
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

test_that("one short tail does not grow the other past label_top", {
  # three labels per side, but only two points are significant on the left:
  # the right side keeps its quota of three instead of filling the gap.
  screen <- data.frame(
    feature_id = c("L1", "L2", "U1", "U2", "U3", "U4", "U5"),
    effect_size = c(-0.5, -0.4, 0.5, 0.4, 0.3, 0.25, 0.22),
    p_value = c(1e-4, 2e-4, 1e-5, 2e-5, 3e-5, 4e-5, 5e-5),
    stringsAsFactors = FALSE
  )
  p <- plotMetaVolcano(screen, p_threshold = 0.05, effect_threshold = 0.2,
                       label_top = 3)
  labelled <- p$data[p$data$labelled, ]
  expect_setequal(labelled$feature_id[labelled$group == "Down"],
                  c("L1", "L2"))
  expect_setequal(labelled$feature_id[labelled$group == "Up"],
                  c("U1", "U2", "U3"))
  expect_identical(nrow(labelled), 5L)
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
  # label and one marker: the marker is drawn from the label rows, so the
  # two cannot drift apart
  twice <- rbind(screen[1, , drop = FALSE], screen)
  dup <- plotMetaVolcano(twice, label_top = 5)
  dup_labelled <- text_layer(dup)
  expect_identical(anyDuplicated(dup_labelled$feature_id), 0L)
  expect_identical(sum(dup_labelled$feature_id == "G01"), 1L)
  ring <- labelled_markers(dup)
  expect_length(ring, 1L)
  expect_identical(ring[[1]]$data$feature_id, dup_labelled$feature_id)
})

test_that("the volcano uses q-values for its axis, hit colours and automatic labels", {
  screen <- data.frame(
    feature_id = c("A", "B", "C"), effect_size = c(0.3, -0.5, 0.4),
    p_value = c(0.001, 0.03, 0.3)
  )
  screen$q_value <- p.adjust(screen$p_value, method = "BH")
  plot <- plotMetaVolcano(screen, p_threshold = 0.04, use_q = TRUE)
  csv <- dromas_plot_data(plot)
  expect_identical(csv$group, c("Up", "NS", "NS"))
  expect_identical(csv$labelled, c(TRUE, FALSE, FALSE))
  expect_equal(csv$log_q, -log10(screen$q_value))
  expect_equal(csv$p_value, screen$p_value)
  expect_equal(csv$q_value, screen$q_value)
  expect_identical(plot$labels$y, expression(-log[10](q)))
  expect_match(plot$labels$subtitle, "pass q <= 0.04", fixed = TRUE)
  # every row the figure draws sits at its log q (the cloud is split into
  # a neutral and a hit layer, so read the point layers together), and the
  # horizontal rule is the q cut
  built <- ggplot2::ggplot_build(plot)
  point_layers <- which(vapply(plot$layers, function(l) {
    inherits(l$geom, "GeomPoint")
  }, logical(1)))
  drawn_y <- sort(unlist(lapply(point_layers, function(i) built$data[[i]]$y)))
  expect_setequal(drawn_y, csv$log_q)
  hline_layers <- which(vapply(plot$layers, function(l) {
    inherits(l$geom, "GeomHline")
  }, logical(1)))
  expect_length(hline_layers, 1L)
  expect_equal(built$data[[hline_layers]]$yintercept, -log10(0.04))
})

test_that("plotMetaVolcano() labels the features a reader names", {
  screen <- data.frame(
    feature_id = c("AGAP2", "SLC35F5", "PTTG1IP", "MMP24", "TRNP1", "GRAMD2B"),
    effect_size = c(-0.41, 0.40, 0.39, 0.38, 0.36, 0.05),
    p_value = c(1e-20, 1e-19, 1e-18, 1e-17, 1e-16, 0.40),
    q_value = c(1e-16, 1e-15, 1e-14, 1e-13, 1e-12, 0.35),
    stringsAsFactors = FALSE
  )
  p <- plotMetaVolcano(screen, p_threshold = 0.05, effect_threshold = 0.2,
                       labels = c("slc35f5", "AGAP2", "NOT_A_GENE"))
  repel <- vapply(p$layers, function(l) inherits(l$geom, "GeomTextRepel"),
                  logical(1))
  labelled <- p$layers[[which(repel)]]$data
  # the named genes win over the automatic tails, matched case-insensitively
  # against the table's own spelling
  expect_setequal(labelled$feature_id, c("SLC35F5", "AGAP2"))
  expect_identical(attr(p, "labels_unmatched"), "NOT_A_GENE")
  # the data behind the figure says which rows were annotated
  expect_setequal(p$data$feature_id[p$data$labelled],
                  c("SLC35F5", "AGAP2"))
  expect_equal(sum(p$data$labelled), 2L)
  # the FDR travels with the figure, so its CSV can be read without the screen
  expect_equal(p$data$q_value[p$data$feature_id == "AGAP2"], 1e-16)

  # a named gene that missed the thresholds is still labelled: the point
  # keeps the colour of its group, so the reader sees it is not a hit
  hitless <- plotMetaVolcano(screen, p_threshold = 0.05, effect_threshold = 0.2,
                             labels = "GRAMD2B")
  hitless_repel <- vapply(hitless$layers, function(l) {
    inherits(l$geom, "GeomTextRepel")
  }, logical(1))
  expect_identical(hitless$layers[[which(hitless_repel)]]$data$feature_id,
                   "GRAMD2B")
  expect_identical(as.character(
    hitless$data$group[hitless$data$feature_id == "GRAMD2B"]), "NS")
})

test_that("plotMetaVolcano() refuses more labels than a figure can carry", {
  screen <- data.frame(
    feature_id = sprintf("G%02d", 1:30),
    effect_size = seq(-0.9, 0.9, length.out = 30),
    p_value = 10^seq(-10, -1, length.out = 30),
    stringsAsFactors = FALSE
  )
  expect_error(
    plotMetaVolcano(screen, labels = sprintf("G%02d", 1:21)),
    "at most 20"
  )
  expect_error(plotMetaVolcano(screen, label_top = 11), "between 0 and 10")
  # the cap is on labels drawn, not on the table: ten per side is still legal
  p <- plotMetaVolcano(screen, label_top = 10)
  expect_equal(sum(p$data$labelled), 20L)
  # zero turns the annotation off without touching the colours
  plain <- plotMetaVolcano(screen, label_top = 0)
  expect_false(any(plain$data$labelled))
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

test_that("createForestPlot() puts the estimate and its p in one right column", {
  stats <- data.frame(
    study = c("A x B", "C x D", "E x F"),
    effect = c(0.30, 0.45, 0.20),
    p = c(0.01, 0.02, 0.20),
    n = c(100L, 80L, 60L),
    stringsAsFactors = FALSE
  )
  p <- createForestPlot(stats)

  # Pooled is the bottom row, and the only coral mark in the figure.
  b <- ggplot2::ggplot_build(p)
  expect_equal(b$layout$panel_params[[1]]$y$get_labels()[[1]], "Pooled")
  diamonds <- Filter(
    function(l) inherits(l$geom, "GeomPoint") &&
      identical(l$aes_params$shape, 23),
    p$layers
  )
  expect_length(diamonds, 1L)
  expect_equal(diamonds[[1]]$aes_params$fill,
               unname(DROMAS:::.dromas_paper()[["coral_dark"]]))

  # Two lines per row, sharing one centre: the interval above, its p below.
  text <- Filter(function(d) all(c("label", "x", "y") %in% names(d)), b$data)
  expect_length(text, 4L)  # estimate + p, for the studies and for Pooled
  expect_equal(unique(text[[1]]$x), unique(text[[2]]$x))
  expect_true(all(grepl("^p = ", text[[2]]$label)))
  expect_equal(unique(text[[3]]$x), unique(text[[4]]$x))

  # A pooled interval wider than every study's still has to fit in the panel;
  # otherwise the pooled bar is drawn outside the limits and silently dropped.
  wide <- createForestPlot(stats, meta = list(
    effect_size = 0.10, ci_lower = -0.90, ci_upper = 0.90,
    p_value = 0.50, i2 = 0, tau2 = 0
  ))
  x_range <- ggplot2::ggplot_build(wide)$layout$panel_params[[1]]$x.range
  expect_lte(x_range[[1]], -0.90)
  expect_gte(x_range[[2]], 0.90)
})

test_that("pair forest plots use the intervals returned with each estimate", {
  stats <- data.frame(
    study = c("A", "B"), effect = c(0.25, -0.2), p = c(0.1, 0.2),
    n = c(40L, 3L), ci_lower = c(-0.15, NA_real_),
    ci_upper = c(0.55, NA_real_)
  )
  plot <- createForestPlot(stats)
  expect_equal(plot$data$ci_lower, stats$ci_lower)
  expect_equal(plot$data$ci_upper, stats$ci_upper)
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
  # The light scatter is the manuscript panel: one hue for the points and the
  # fit, a white edge around each point, and an AUC = 1 dash only when the
  # response is an AUC.
  light_point <- Filter(function(l) inherits(l$geom, "GeomPoint"), light$layers)[[1]]
  expect_equal(light_point$aes_params$shape, 21)
  expect_equal(light_point$aes_params$fill,
               unname(DROMAS:::.dromas_paper()[["teal_dark"]]))
  expect_equal(light_point$aes_params$colour, "white")
  # A PDO pair is the amber series, so the two dataset types never share a hue.
  organoid <- list(expression = rnorm(30), drug = rnorm(30), dataset_type = "PDO")
  amber <- Filter(function(l) inherits(l$geom, "GeomPoint"),
                  plotCorrelation(organoid)$layers)[[1]]
  expect_equal(amber$aes_params$fill,
               unname(DROMAS:::.dromas_paper()[["amber_dark"]]))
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

test_that("the card surface keeps the card layout with dark marks", {
  # The front page card is a white plate on a warm band: same card layout as
  # the dark plate (no panel border, no ticks, KDE onion, big type), but the
  # marks have to be dark enough to read on white.
  pairs <- list(A = list(expression = rnorm(30), drug = rnorm(30)))
  p <- plotCorrelation(pairs$A, surface = "card")
  layer_colour <- function(p, geom) {
    hit <- Filter(function(l) inherits(l$geom, geom), p$layers)
    if (!length(hit)) return(NA_character_)
    hit[[1]]$aes_params$colour %||% NA_character_
  }
  expect_match(layer_colour(p, "GeomPoint"), "^#2E7FB0")
  expect_match(layer_colour(p, "GeomDensity2d"), "^#D9584E")
  expect_true(any(vapply(p$layers, function(l) {
    inherits(l$geom, "GeomPolygon")
  }, logical(1))))
  # transparent, like the dark card: the plate shows through.
  expect_equal(DROMAS:::.dromas_surface("card")$background, "transparent")
  th <- p$theme
  expect_false(is.null(th$panel.border))
  expect_true(inherits(th$panel.border, "element_blank"))
})

test_that("the card event figure uses the two card group colours", {
  pair <- list(no_values = rnorm(40), event_values = rnorm(12))
  p <- plotEventComparison(pair, surface = "card")
  points <- Filter(function(l) inherits(l$geom, "GeomPoint"), p$layers)
  colours <- vapply(points, function(l) l$aes_params$colour, character(1))
  expect_equal(sort(unique(colours)), sort(c("#2E7FB0", "#D9584E")))
})

test_that("the card theme draws warm grid and axis edges", {
  th <- DROMAS:::.dromas_hero_theme(surface = "card")
  expect_equal(th$panel.grid.major$colour, "#EFE6DD")
  expect_equal(th$axis.line.x$colour, "#D2C2B6")
  expect_equal(th$axis.title.y$colour, "#261E1B")
})

test_that("surface rejects values outside light, dark and card", {
  expect_error(plotCorrelation(list(expression = 1:5, drug = 1:5), surface = "neon"),
               "arg'")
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

test_that("the pair API renders the card surface", {
  skip_if_no_db()
  con <- dromas_connect(dromas_test_db())
  on.exit(dromas_disconnect(con), add = TRUE)

  res <- dromas_api_pair(con, list(project = "CCLE", drug = "Paclitaxel",
                                    feature = "CACNA1H", surface = "card"))
  raw <- base64enc::base64decode(res$plots$scatter)
  tmp <- tempfile(fileext = ".png")
  on.exit(unlink(tmp), add = TRUE)
  writeBin(raw, tmp)
  img <- png::readPNG(tmp)
  # the card plate shows through, and the card figure is the wide 8 x 4.05 in
  expect_equal(dim(img)[3], 4L)
  expect_lt(min(img[, , 4]), 1)
  expect_lte(abs(nrow(img) - 4.05 * 150), 1)

  event <- dromas_api_pair(con, list(project = "CTRP1", omic_project = "CCLE",
                                     drug = "BRD6368", feature = "PCBP2--MT-ND2",
                                     feature_type = "fusion", surface = "card"))
  expect_equal(event$data$n_event, 18L)
  expect_error(dromas_api_pair(con, list(project = "CCLE", drug = "Paclitaxel",
                                         feature = "CACNA1H", surface = "neon")),
               "'surface' must be")
})

test_that("the volcano carries the mark sizes a page needs", {
  # The browser draws at 7 x 5 in with the defaults; a manuscript panel at
  # 17 pt type asks for bigger marks. The two sizes are the only marks a
  # theme cannot reach, so they travel as arguments.
  screen <- data.frame(
    feature_id = c("EGFR", "CDH1", "ZEB1", "NS1"),
    effect_size = c(-0.41, -0.28, 0.29, 0.02),
    p_value = c(1e-6, 2e-4, 3e-4, 0.8),
    stringsAsFactors = FALSE
  )
  p <- plotMetaVolcano(screen, effect_threshold = 0.2,
                       point_size = 4.2, label_size = 4.6)
  # the two cloud layers scale from point_size (the manuscript's neutral
  # middle is a little lighter than the hits); the dark plate has one cloud
  # layer at the size itself
  cloud <- Filter(function(l) {
    inherits(l$geom, "GeomPoint") && !isFALSE(l$show.legend)
  }, p$layers)
  expect_length(cloud, 2L)
  hits <- Filter(function(l) {
    inherits(l$geom, "GeomPoint") && !isFALSE(l$show.legend) &&
      !is.null(l$data) && all(l$data$group != "NS")
  }, p$layers)
  expect_equal(hits[[1]]$aes_params$size, 4.2 * 0.9)
  dark <- plotMetaVolcano(screen, effect_threshold = 0.2, point_size = 4.2,
                          surface = "dark")
  dark_cloud <- Filter(function(l) {
    inherits(l$geom, "GeomPoint") && !isFALSE(l$show.legend)
  }, dark$layers)
  expect_length(dark_cloud, 1L)
  expect_equal(dark_cloud[[1]]$aes_params$size, 4.2)

  repel <- Filter(function(l) inherits(l$geom, "GeomTextRepel"), p$layers)
  expect_length(repel, 1L)
  expect_equal(repel[[1]]$aes_params$size, 4.6)

  # the marker on a labelled point grows with it, and the default keeps
  # the browser's 3.6 mm
  expect_equal(labelled_markers(p)[[1]]$aes_params$size, 6.3)
  plain <- plotMetaVolcano(screen)
  expect_equal(labelled_markers(plain)[[1]]$aes_params$size, 3.6)
})

test_that("the volcano wears the manuscript palette of Fig. 4a/b", {
  # Light surface only: the dark plate and the hero card keep their own marks.
  # Named genes: one hit on each side plus a named non-hit, so every mark
  # class is present.
  screen <- data.frame(
    feature_id = c("EGFR", "KRT7", "MDC1", "PSMC3IP", "NS1", "NS2"),
    effect_size = c(-0.41, -0.30, 0.40, 0.31, 0.05, -0.05),
    p_value = c(1e-7, 1e-5, 1e-6, 1e-5, 0.9, 1e-3),
    stringsAsFactors = FALSE
  )
  p <- plotMetaVolcano(screen, p_threshold = 0.05, effect_threshold = 0.2,
                       labels = c("EGFR", "MDC1", "NS2"))
  paper <- DROMAS:::.dromas_paper()
  points <- Filter(function(l) inherits(l$geom, "GeomPoint"), p$layers)
  # the cloud is two layers (neutral middle, then hits, so a hit is never
  # buried) and the labelled markers are a third: the manuscript draws one
  # black-rimmed filled marker per named hit
  expect_length(points, 3L)
  cloud <- points[1:2]
  expect_true(all(vapply(cloud, function(l) {
    identical(l$aes_params$shape, 21) && identical(l$aes_params$colour, "white")
  }, logical(1))))
  expect_identical(as.character(points[[1]]$data$group), rep("NS", 2L))
  expect_setequal(as.character(points[[2]]$data$group), c("Up", "Down"))
  fill_scale <- Filter(function(s) inherits(s, "ScaleDiscrete") &&
                         identical(s$aesthetics, "fill"), p$scales$scales)
  expect_length(fill_scale, 1L)
  expect_identical(unname(fill_scale[[1]]$palette(3)),
                   unname(paper[c("coral_dark", "cobalt", "neutral_fill")]))

  # the marker goes on the named genes only (KRT7 is a hit but was not
  # named), and a named non-hit keeps its neutral fill under the rim
  marked <- points[[3]]
  expect_identical(marked$aes_params$shape, 21)
  expect_identical(marked$aes_params$colour, "black")
  expect_identical(marked$data$feature_id, c("EGFR", "MDC1", "NS2"))

  repel <- Filter(function(l) inherits(l$geom, "GeomTextRepel"), p$layers)
  expect_length(repel, 1L)
  expect_identical(repel[[1]]$aes_params$fontface, "bold")

  # the threshold rules are the manuscript's warm dashes, and the p cut and
  # the two hit counts are written inside the panel as fixed annotations
  lines <- Filter(function(l) inherits(l$geom, c("GeomHline", "GeomVline")),
                  p$layers)
  expect_length(lines, 2L)
  expect_true(all(vapply(lines, function(l) {
    identical(l$aes_params$colour, paper[["ref"]])
  }, logical(1))))
  in_panel <- vapply(Filter(function(l) inherits(l$geom, "GeomText"),
                            p$layers), function(l) l$aes_params$label,
                    character(1))
  expect_setequal(in_panel, c("2 sensitivity", "2 resistance", "p = 0.05"))
  # no mapped colour, so the notes grow no legend and cannot be re-paired
  # with their colours by sort order
  expect_false("colour" %in% unlist(lapply(p$layers, function(l) names(l$mapping))))

  # the axis reads as the manuscript's, the negative sign is the
  # typographic minus, and the grid is horizontal only
  expect_identical(p$labels$x, "Spearman r")
  x_scale <- ggplot2::ggplot_build(p)$layout$panel_params[[1]]$x
  expect_true(any(grepl("\u22120\\.[0-9]", x_scale$get_labels())))
  expect_identical(p$theme$panel.grid.major.x, ggplot2::element_blank())

  # the dark plate keeps its own marks: one solid-colour cloud layer
  dark <- plotMetaVolcano(screen, surface = "dark")
  dark_cloud <- Filter(function(l) inherits(l$geom, "GeomPoint") &&
                         !isFALSE(l$show.legend), dark$layers)
  expect_length(dark_cloud, 1L)
  expect_false(identical(dark_cloud[[1]]$aes_params$colour, "white"))
  expect_true(is.null(dark_cloud[[1]]$aes_params$shape))
})

test_that("plotGroupComparison() draws the manuscript's two-group panel", {
  # The clinical response panel is the event panel (Fig. 3d) with clinical
  # labels: the same violin, box and swarm, cobalt then coral, and the test
  # with Cliff's delta on a bracket. It used to be the reference box + jitter
  # in the site's old colours, the one figure left off the manuscript palette.
  no <- c(2.1, 2.4, 2.9, 3.3, 3.6, 3.9, 4.2, 4.5)
  yes <- c(4.8, 5.1, 5.6, 6.0, 6.3)
  p <- plotGroupComparison(no, yes)
  expect_s3_class(p, "ggplot")

  geoms <- vapply(p$layers, function(l) class(l$geom)[1], character(1))
  expect_true(all(c("GeomViolin", "GeomBoxplot", "GeomPoint") %in% geoms))
  # the swarm is a point layer placed by a quasirandom position, not a jitter
  expect_true(any(vapply(p$layers, function(l) {
    inherits(l$position, "PositionQuasirandom")
  }, logical(1))))
  expect_false(any(vapply(p$layers, function(l) {
    inherits(l$position, "PositionJitter")
  }, logical(1))))

  # the bracket carries the test and the effect size of the two plotted groups
  labels <- unlist(lapply(p$layers, function(l) {
    if (!is.null(l$aes_params$label)) as.character(l$aes_params$label)
  }))
  expect_length(labels, 1L)
  expect_match(labels, "Wilcoxon")
  expect_match(labels, "\u03b4")
  # cliff.delta(response, non-response) of the two vectors above
  delta <- effsize::cliff.delta(yes, no)$estimate
  expect_match(labels, .dromas_fmt_num(delta), fixed = TRUE)

  # What the panel actually paints: cobalt for non-responders, coral for
  # responders (the manuscript's unmarked / marked order), on the warm frame.
  # Read from the built data, so the check does not lean on ggplot2's
  # internal scale class names.
  paper <- .dromas_paper()
  painted <- unique(ggplot2::ggplot_build(p)$data[[1]][, c("group", "fill")])
  expect_identical(unique(painted$fill[painted$group == 1]), paper[["cobalt"]])
  expect_identical(unique(painted$fill[painted$group == 2]), paper[["coral"]])
  expect_identical(p$theme$panel.border$colour, paper[["frame"]])
  # a log2 expression panel has no AUC = 1 reference line
  expect_false("GeomHline" %in% geoms)
  # no layer still carries a site colour
  params <- unlist(lapply(p$layers, function(l) c(l$aes_params, l$stat_params)))
  expect_false(any(grepl("#6C8EBF|#B23A48", params)))
})

test_that("plotGroupComparison() and plotEventComparison() share one drawing", {
  # One drawing for the two panels. Outside the response range neither draws
  # the AUC = 1 reference line, so the layer lists are the same.
  kinds <- function(p) vapply(p$layers, function(l) class(l$geom)[1], character(1))
  no <- c(2.1, 2.4, 2.9, 3.3, 3.6)
  event <- c(4.8, 5.1, 5.6)
  pair <- list(no_values = no, event_values = event, effect = -0.5,
               p_value = 0.05, n_event = 3L, n_no_event = 5L)
  expect_identical(kinds(plotGroupComparison(no, event)), kinds(plotEventComparison(pair)))

  # A response range earns the reference line, in both panels alike.
  resp_no <- c(0.7, 0.75, 0.8, 0.85, 0.9, 0.95, 1.0)
  resp_event <- c(0.8, 0.85, 0.9, 0.95)
  resp_pair <- list(no_values = resp_no, event_values = resp_event, effect = -0.5,
                    p_value = 0.05, n_event = 4L, n_no_event = 7L)
  group <- kinds(plotGroupComparison(resp_no, resp_event))
  expect_identical(group, kinds(plotEventComparison(resp_pair)))
  expect_true("GeomHline" %in% group)
})

test_that("the manuscript palette is one object", {
  # Every manuscript-styled figure reads .dromas_paper(). An earlier
  # generation (.dromas_paper_palette(), a list with its own key names)
  # sat unused at the top of plot.R while a second definition of the theme
  # shadowed the first; nothing else may grow a palette of its own again.
  pal <- .dromas_paper()
  expect_type(pal, "character")
  expect_equal(anyDuplicated(names(pal)), 0L)
  # every entry a 6-digit hex colour
  expect_true(all(grepl("^#[0-9A-F]{6}$", pal)))
  # the keys the figures read by name
  expect_true(all(c("frame", "grid", "ref", "ink", "stem", "neutral",
                    "neutral_fill", "slate", "coral", "coral_dark",
                    "cobalt", "cobalt_dark", "teal", "teal_dark", "amber",
                    "amber_dark", "lilac", "lilac_dark") %in% names(pal)))
  # direction is fixed: coral is the resistant end, cobalt the sensitive one
  expect_identical(pal[["coral"]], "#EE5D6C")
  expect_identical(pal[["cobalt"]], "#3272B8")
  # no second definition of the theme, and no second palette, in the
  # package. A helper that maps the palette's entries (such as
  # .dromas_paper_type_dark()) is fine; a function that owns colour values
  # is not. The working directory is tests/testthat/, so R/ is one level up.
  sources <- list.files(file.path("..", "..", "R"), pattern = "\\.R$",
                        full.names = TRUE)
  expect_gt(length(sources), 0L)
  defs <- unlist(lapply(sources, function(f) {
    lines <- readLines(f, warn = FALSE)
    sub(" <- function.*$", "",
        grep("^\\.dromas_paper(_theme)? <- function", lines, value = TRUE))
  }), use.names = FALSE)
  expect_identical(sort(defs), c(".dromas_paper", ".dromas_paper_theme"))

  # and no source outside plot.R writes a manuscript colour as a literal:
  # the figures read it from the palette, so a colour changes in one place.
  # (.dromas_surface() keeps the site's own colours for the hero cards and
  # is not the manuscript palette; it lives in plot.R.)
  hexes <- paste0("#", toupper(c("8A827C", "EDE6E0", "CEC5BC", "269990", "3DB5AC",
                                "C98910", "F6C245", "D94B5A", "EE5D6C", "204F85",
                                "3272B8", "7E62AD", "B79BE0", "E9A062", "B98A6B",
                                "9A938D", "9A8F8A", "D9D2CB")))
  owners <- vapply(sources, function(f) {
    lines <- readLines(f, warn = FALSE)
    code <- lines[!grepl("^\\s*#", lines)]
    any(vapply(hexes, function(h) any(grepl(h, code, fixed = TRUE)), logical(1)))
  }, logical(1))
  expect_identical(basename(sources)[owners], "plot.R")
})

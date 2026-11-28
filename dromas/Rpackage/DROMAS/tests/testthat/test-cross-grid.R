# The cross grid builds one panel per analysed combination, and every panel
# used to build the package theme from scratch (theme_bw() + theme(...) is
# ~12 ms, so 51 panels spent 0.6 s building 51 copies of one theme). The
# theme is now built once. What must not change is the picture: see
# test-cross-grid-figure.R, which compares rendered figures byte for byte.

# How many times a function in the package namespace is called while `expr`
# runs. The namespace binding is restored afterwards.
count_calls <- function(name, expr) {
  ns <- asNamespace("DROMAS")
  original <- get(name, envir = ns)
  counter <- new.env(parent = emptyenv()); counter$n <- 0L
  unlockBinding(name, ns)
  on.exit({
    assign(name, original, envir = ns); lockBinding(name, ns)
  }, add = TRUE)
  assign(name, function(...) {
    counter$n <- counter$n + 1L
    original(...)
  }, envir = ns)
  force(expr)
  counter$n
}

grid_result <- function(con) {
  analyzeDrugOmicCross(con, drug_projects = c("CCLE", "GDSC2"),
                       omic_projects = c("CCLE", "GDSC"),
                       feature = "CACNA1H", drug = "Paclitaxel")
}

test_that("plotCrossCombinationGrid() builds the theme once, whatever the number of panels", {
  skip_if_no_db()
  con <- dromas_connect(dromas_test_db())
  on.exit(dromas_disconnect(con), add = TRUE)
  res <- grid_result(con)
  expect_gt(length(res$pairs), 1L)

  n <- count_calls(".dromas_paper_theme", plotCrossCombinationGrid(res))
  expect_identical(n, 1L)
})

test_that("plotCrossCombinationGrid() shows every combination, by position", {
  skip_if_no_db()
  con <- dromas_connect(dromas_test_db())
  on.exit(dromas_disconnect(con), add = TRUE)
  res <- grid_result(con)

  p <- plotCrossCombinationGrid(res, x_label = "CACNA1H (mRNA)",
                                y_label = "Drug response", title = "the title")
  # patchwork keeps the last panel in the assembly itself and the others in
  # patches$plots, so the panels are those two together
  panels <- c(p$patches$plots, list(p))
  expect_identical(length(panels), length(res$pairs))
  expect_identical(p$patches$annotation$title, "the title")
  for (i in seq_along(res$pairs)) {
    panel <- panels[[i]]
    pair <- res$pairs[[i]]
    expect_identical(panel$data$x, as.numeric(pair$expression))
    expect_identical(panel$data$y, as.numeric(pair$drug))
    expect_identical(panel$labels$subtitle, sprintf("rho = %.3f, p = %.3g, n = %d",
                                                     pair$effect, pair$p_value, pair$n_samples))
    expect_identical(panel$labels$x, "CACNA1H (mRNA)")
    expect_identical(panel$labels$y, "Drug response")
    expect_identical(unname(vapply(panel$layers, function(l) class(l$geom)[[1]], character(1))),
                     c("GeomPoint", "GeomSmooth"))
    expect_true(identical(panel$theme, DROMAS:::.dromas_paper_theme(base_size = 8)))
  }
})

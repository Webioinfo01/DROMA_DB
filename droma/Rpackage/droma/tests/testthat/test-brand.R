test_that("droma is the package that exposes the public API", {
  loaded <- "droma" %in% loadedNamespaces()
  expect_true(loaded, info = "the package namespace must be named droma")
  if (!loaded) return()

  expect_true(all(c("droma_connect", "droma_load_matrix", "droma_api_health") %in%
                    getNamespaceExports("droma")))
})

test_that("both droma native routines are registered", {
  loaded <- "droma" %in% loadedNamespaces()
  expect_true(loaded, info = "the package namespace must be named droma")
  if (!loaded) return()

  ns <- asNamespace("droma")
  expect_false(is.null(get0("droma_row_spearman", envir = ns)))
  expect_false(is.null(get0("droma_row_event_ranks", envir = ns)))
})

test_that("the package states what droma stands for", {
  description <- readLines(test_path("../../DESCRIPTION"), warn = FALSE)
  description <- paste(description, collapse = " ")
  expect_match(description, "Drug Response Omics association MAp", fixed = TRUE)
  expect_false(grepl("Multi-omics Association Analysis", description, fixed = TRUE))
})

test_that("the web footer states what droma stands for", {
  page <- paste(readLines(test_path("../../inst/web/index.html"), warn = FALSE),
                collapse = " ")
  expect_match(page, "Drug Response Omics association MAp", fixed = TRUE)
  expect_false(grepl("Multi-omics Association Analysis", page, fixed = TRUE))
  expect_false(grepl("girl the site is named after", page, fixed = TRUE))
})

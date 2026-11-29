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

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

test_that("the About page is a routed page with its own heading", {
  page <- paste(readLines(test_path("../../inst/web/index.html"), warn = FALSE),
                collapse = " ")
  script <- paste(readLines(test_path("../../inst/web/site.js"), warn = FALSE),
                  collapse = "\n")
  # renderNavigation() focuses `<route.title>-title` on every hash change, so
  # a route whose heading id is missing would throw on #about.
  expect_match(script, "about:\\s*\\{\\s*page:\\s*\"about\",\\s*title:\\s*\"about\"\\s*\\}", perl = TRUE)
  expect_match(page, 'data-page="about"', fixed = TRUE)
  expect_match(page, 'id="about-title"', fixed = TRUE)
  expect_match(page, 'href="#about" data-page-link="about"', fixed = TRUE)
  # The page names the public entry points a reader cannot find elsewhere on
  # the site: the code, the archived data and the AI-agent endpoint.
  expect_match(page, "https://github.com/Webioinfo01/DROMA_DB", fixed = TRUE)
  expect_match(page, "https://doi.org/10.5281/zenodo.24709485", fixed = TRUE)
  expect_match(page, "https://droma.webioinfo.top/mcp", fixed = TRUE)
})

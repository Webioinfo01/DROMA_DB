# A batch screen is asked for three times by the page: once to show it, once
# for the table behind the figure (a CSV download) and once per export
# format. The second and third call must answer from the one before.

skip_if_no_db()
con <- dromas_connect(dromas_test_db())
on.exit(dromas_disconnect(con), add = TRUE)

screen <- function(...) {
  c(list(direction = "features", drug_project = "CCLE", omic_project = "CCLE",
         drug = "Paclitaxel", feature_type = "mRNA", metric = "auc",
         min_samples = 3, p_threshold = 0.05, effect_threshold = 0,
         top_n = 25, plot_data = FALSE), list(...))
}

# merge without the c(list(), list()) trap: c() keeps both same-named
# elements and `$` reads the first one, so a later override is invisible
variant <- function(params, ...) utils::modifyList(params, list(...))

test_that("a repeated screen is answered from the one before", {
  DROMAS:::.dromas_batch_keep_clear()
  params <- screen()
  first <- dromas_api_batch(con, params)
  expect_identical(DROMAS:::.dromas_batch_keep_stats()$miss, 1L)
  expect_identical(DROMAS:::.dromas_batch_keep_stats()$hit, 0L)
  expect_identical(DROMAS:::.dromas_batch_keep_stats()$held, 1L)
  # the same request again: no second screen
  again <- dromas_api_batch(con, params)
  expect_identical(again, first)
  expect_identical(DROMAS:::.dromas_batch_keep_stats()$hit, 1L)
  expect_identical(DROMAS:::.dromas_batch_keep_stats()$miss, 1L)
})

test_that("a download asks for the same screen and gets the one before", {
  DROMAS:::.dromas_batch_keep_clear()
  params <- screen()
  thin <- dromas_api_batch(con, params)
  expect_null(thin$plot_data)
  before <- DROMAS:::.dromas_batch_keep_stats()
  # the CSV download: the table behind the figure, same screen
  with_data <- dromas_api_batch(con, variant(params, plot_data = TRUE))
  expect_identical(with_data$data, thin$data)
  expect_true(is.list(with_data$plot_data$volcano))
  expect_gt(nrow(with_data$plot_data$volcano), 100L)
  # the export: another format of the same figure
  svg <- dromas_api_batch(con, variant(params, format = "svg"))
  expect_identical(svg$data, thin$data)
  expect_false(identical(svg$plots$volcano, thin$plots$volcano))
  decoded <- rawToChar(base64enc::base64decode(svg$plots$volcano))
  expect_match(decoded, "<svg", fixed = TRUE)
  # one screen ran, three responses came out of it
  stats <- DROMAS:::.dromas_batch_keep_stats()
  expect_identical(stats$miss, before$miss)
  expect_identical(stats$hit, before$hit + 2L)
})

test_that("a different screen is not answered from the keep", {
  DROMAS:::.dromas_batch_keep_clear()
  params <- screen()
  first <- dromas_api_batch(con, params)
  # a different cap is a different screen
  other <- dromas_api_batch(con, variant(params, max_features = 500L))
  expect_false(identical(other$n_features, first$n_features))
  expect_identical(DROMAS:::.dromas_batch_keep_stats()$miss, 2L)
  # top_n caps the rows of the answer, so it is part of the key too
  capped <- dromas_api_batch(con, variant(params, top_n = 5))
  expect_identical(nrow(capped$data), 5L)
  expect_identical(capped$data$feature_id, utils::head(first$data$feature_id, 5))
  expect_identical(DROMAS:::.dromas_batch_keep_stats()$miss, 3L)
})

test_that("the keep holds the last few screens", {
  DROMAS:::.dromas_batch_keep_clear()
  limit <- DROMAS:::.dromas_batch_keep_limit
  for (i in seq_len(limit + 2L)) {
    dromas_api_batch(con, variant(screen(), max_features = 50L + i))
  }
  expect_identical(DROMAS:::.dromas_batch_keep_stats()$held, limit)
  # the oldest one is gone, so it runs again
  before <- DROMAS:::.dromas_batch_keep_stats()$miss
  dromas_api_batch(con, variant(screen(), max_features = 51L))
  expect_identical(DROMAS:::.dromas_batch_keep_stats()$miss, before + 1L)
})

test_that("ids containing the key separator stay distinct", {
  DROMAS:::.dromas_batch_keep_clear()
  comma <- "1,3-Bis(2-chloroethyl)-1-nitrosourea"
  params <- variant(
    screen(), direction = "drugs", drug_project = "GDSC2",
    omic_project = "GDSC", feature = "TP53", features = list(comma)
  )
  first <- dromas_api_batch(con, params)
  expect_identical(first$n_features, 1L)
  # assign the list directly: utils::modifyList() merges unnamed lists
  # element by element, so it would not replace `features` here
  split <- params
  split$features <- as.list(strsplit(comma, ",", fixed = TRUE)[[1]])
  # "1" and "3-Bis..." are not drugs; before the key was hashed as a
  # structure, this request reused the first answer instead
  expect_error(dromas_api_batch(con, split),
               "None of the requested drugs")
})

test_that("the CSV request reuses the figure's bytes", {
  DROMAS:::.dromas_batch_keep_clear()
  params <- screen()
  invisible(dromas_api_batch(con, params))
  invisible(dromas_api_batch(con, variant(params, plot_data = TRUE)))
  expect_identical(DROMAS:::.dromas_batch_keep_stats()$renders, 1L)
  invisible(dromas_api_batch(con, variant(params, format = "svg")))
  expect_identical(DROMAS:::.dromas_batch_keep_stats()$renders, 2L)
  invisible(dromas_api_batch(con, variant(params, format = "svg")))
  expect_identical(DROMAS:::.dromas_batch_keep_stats()$renders, 2L)
})

test_that("the keep is per database", {
  DROMAS:::.dromas_batch_keep_clear()
  params <- screen()
  dromas_api_batch(con, params)
  con2 <- dromas_connect(dromas_test_db())
  on.exit(dromas_disconnect(con2), add = TRUE)
  # a second connection to the same file shares the keep
  expect_identical(dromas_api_batch(con2, params),
                   dromas_api_batch(con, params))
})

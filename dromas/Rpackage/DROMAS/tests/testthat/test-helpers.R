test_that("setup helpers are available under testthat", {
  expect_true(is.function(dromas_test_db))
  expect_true(is.function(dromas_ctrdb_db))
  expect_true(is.function(skip_if_no_db))
  expect_true(is.function(skip_if_no_ctrdb))

  for (path in c(dromas_test_db(), dromas_ctrdb_db())) {
    expect_type(path, "character")
    expect_length(path, 1L)
  }
})

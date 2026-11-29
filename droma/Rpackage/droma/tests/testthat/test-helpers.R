test_that("setup helpers are available under testthat", {
  expect_true(is.function(droma_test_db))
  expect_true(is.function(droma_ctrdb_db))
  expect_true(is.function(skip_if_no_db))
  expect_true(is.function(skip_if_no_ctrdb))

  for (path in c(droma_test_db(), droma_ctrdb_db())) {
    expect_type(path, "character")
    expect_length(path, 1L)
  }
})

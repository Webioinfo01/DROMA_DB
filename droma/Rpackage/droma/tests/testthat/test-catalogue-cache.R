# The catalogue endpoints answer the same thing for every caller as long as
# the database file is the same, so they are computed once per database.

skip_if_no_db()
con <- droma_connect(droma_test_db())
on.exit(droma_disconnect(con), add = TRUE)

test_that("the project inventory is built once per database", {
  a <- droma_api_projects(con)
  # the same object comes back, not a second build of the same answer
  expect_identical(droma_api_projects(con), a)
  expect_identical(droma_api_projects(con), a)
})

test_that("the project inventory depends on the database, not on the caller", {
  a <- droma_api_projects(con)
  # a second connection to the same file shares the answer
  con2 <- droma_connect(droma_test_db())
  on.exit(droma_disconnect(con2), add = TRUE)
  expect_identical(droma_api_projects(con2), a)
})

test_that("the project inventory with CTRDB is cached apart from the one without", {
  skip_if_no_ctrdb()
  ctrdb <- droma_connect(droma_ctrdb_db())
  on.exit(droma_disconnect(ctrdb), add = TRUE)
  plain <- droma_api_projects(con)
  with_ctrdb <- droma_api_projects(con, ctrdb)
  expect_false(identical(plain, with_ctrdb))
  expect_identical(droma_api_projects(con, ctrdb), with_ctrdb)
  expect_identical(droma_api_projects(con), plain)
})

test_that("coverage counts are built once per database", {
  a <- droma_api_coverage(con)
  expect_identical(droma_api_coverage(con), a)
})

test_that("the catalogues can be warmed in one call", {
  skip_if_no_ctrdb()
  ctrdb <- droma_connect(droma_ctrdb_db())
  on.exit(droma_disconnect(ctrdb), add = TRUE)
  # start from a cold process state for this database
  droma:::.droma_catalogue_forget(con)
  droma:::.droma_catalogue_forget(ctrdb)
  expect_false(any(unlist(droma:::.droma_catalogue_state(con, ctrdb))))
  droma:::.droma_catalogue_warm(con, ctrdb)
  # warm means every catalogue endpoint now answers from memory
  expect_true(all(unlist(droma:::.droma_catalogue_state(con, ctrdb))))
  # and the answers are the ones the endpoints give
  expect_identical(droma:::.droma_catalogue_take(con, "projects"),
                   droma_api_projects(con))
  expect_identical(droma:::.droma_catalogue_take(con, "coverage"),
                   droma_api_coverage(con))
})
# Resolve the test database path:
#   1. use DROMAS_TEST_DB when set;
#   2. otherwise walk up from the current working directory looking for
#      Input/droma.sqlite, returning the first match;
#   3. return NA_character_ when nothing is found.
dromas_test_db <- function() {
  env_db <- Sys.getenv("DROMAS_TEST_DB", unset = NA_character_)
  if (!is.na(env_db) && nzchar(env_db)) return(env_db)

  root <- getwd()
  repeat {
    candidate <- file.path(root, "Input", "droma.sqlite")
    if (file.exists(candidate)) return(candidate)
    parent <- dirname(root)
    if (identical(parent, root)) break
    root <- parent
  }
  NA_character_
}

# CTRDB expression database lives next to the main database
dromas_ctrdb_db <- function() {
  db <- dromas_test_db()
  if (is.na(db)) return(NA_character_)
  candidate <- file.path(dirname(db), "ctrdb.sqlite")
  if (file.exists(candidate)) candidate else NA_character_
}

skip_if_no_db <- function() {
  if (is.na(dromas_test_db())) testthat::skip("test database not available")
}

skip_if_no_ctrdb <- function() {
  if (is.na(dromas_ctrdb_db())) testthat::skip("CTRDB database not available")
}

skip_if_too_slow <- function() {
  if (!identical(Sys.getenv("DROMAS_SLOW_TESTS"), "1")) {
    testthat::skip("full-scale test; set DROMAS_SLOW_TESTS=1 to run")
  }
}

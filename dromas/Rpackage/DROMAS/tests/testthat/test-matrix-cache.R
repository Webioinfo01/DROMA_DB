# dromas_load_matrix() can keep the matrices it reads in a process-level
# cache, on the same terms as the other caches in the package (keyed by the
# database file, which is read-only for the life of a connection). It exists
# for the long-lived API process, where every request re-reads the same
# tables; it is off by default so a fresh R session, tests and R CMD check
# never see a cached matrix.

test_that("the matrix cache is off unless enabled", {
  DROMAS:::.dromas_matrix_cache_disable()
  con <- dromas_connect(dromas_test_db())
  on.exit(dromas_disconnect(con), add = TRUE)
  expect_false(DROMAS:::.dromas_matrix_cache_enabled())
  invisible(DROMAS:::.dromas_load_matrix_cached(con, "CCLE_mRNA",
    samples = head(DROMAS:::.dromas_sample_columns(con, "CCLE_mRNA"), 6)))
  expect_identical(DROMAS:::.dromas_matrix_cache_stats()[["miss"]], 0L)   # never consulted
  expect_identical(DROMAS:::.dromas_matrix_cache_size(), 0L)
})

test_that("a second read of the same table, features and samples is a hit", {
  skip_if_no_db()
  DROMAS:::.dromas_matrix_cache_enable(64)
  on.exit(DROMAS:::.dromas_matrix_cache_disable(), add = TRUE)
  con <- dromas_connect(dromas_test_db())
  on.exit(dromas_disconnect(con), add = TRUE)
  samples <- head(DROMAS:::.dromas_sample_columns(con, "CCLE_mRNA"), 12)
  features <- head(DROMAS:::.dromas_first_feature_ids(con, "CCLE_mRNA", 40), 5)

  first <- DROMAS:::.dromas_load_matrix_cached(con, "CCLE_mRNA", features, samples)
  expect_identical(DROMAS:::.dromas_matrix_cache_stats()[["miss"]], 1L)
  second <- DROMAS:::.dromas_load_matrix_cached(con, "CCLE_mRNA", features, samples)
  expect_identical(DROMAS:::.dromas_matrix_cache_stats()[["hit"]], 1L)
  expect_identical(second, first)
  # the caller gets its own copy: sub-assignment on a returned matrix must
  # not leak into the cached one
  second[1, 1] <- -999
  third <- DROMAS:::.dromas_load_matrix_cached(con, "CCLE_mRNA", features, samples)
  expect_identical(third, first)
})

test_that("the key covers the table, the features and the sample columns", {
  skip_if_no_db()
  DROMAS:::.dromas_matrix_cache_enable(64)
  on.exit(DROMAS:::.dromas_matrix_cache_disable(), add = TRUE)
  con <- dromas_connect(dromas_test_db())
  on.exit(dromas_disconnect(con), add = TRUE)
  samples <- head(DROMAS:::.dromas_sample_columns(con, "CCLE_mRNA"), 12)
  features <- head(DROMAS:::.dromas_first_feature_ids(con, "CCLE_mRNA", 40), 5)
  read <- function(table, cols, feats = features) {
    DROMAS:::.dromas_load_matrix_cached(con, table, feats, cols)
  }

  read("CCLE_mRNA", samples)
  read("CCLE_mRNA", samples[1:11])                    # other samples: miss
  read("CCLE_mRNA", samples, rev(features))           # same set, other order: hit
  read("CCLE_mRNA", samples, features[1:4])           # other features: miss
  read("CCLE_mRNA", samples, NULL)                    # every feature: miss
  read("GDSC_mRNA", head(DROMAS:::.dromas_sample_columns(con, "GDSC_mRNA"), 12))   # other table: miss
  expect_identical(DROMAS:::.dromas_matrix_cache_stats()[["miss"]], 5L)
  expect_identical(DROMAS:::.dromas_matrix_cache_stats()[["hit"]], 1L)
  read("CCLE_mRNA", samples[1:11])                    # seen as the second read
  expect_identical(DROMAS:::.dromas_matrix_cache_stats()[["hit"]], 2L)
})

test_that("different databases never share cached matrix values", {
  create_db <- function(value) {
    path <- tempfile(fileext = ".sqlite")
    con <- DBI::dbConnect(RSQLite::SQLite(), path)
    on.exit(DBI::dbDisconnect(con), add = TRUE)
    DBI::dbWriteTable(con, "Cache_mRNA",
                     data.frame(feature_id = "GENE1", S1 = value))
    path
  }
  paths <- vapply(c(1, 2), create_db, character(1))
  a <- dromas_connect(paths[[1]])
  b <- dromas_connect(paths[[2]])
  on.exit({
    dromas_disconnect(a)
    dromas_disconnect(b)
    unlink(paths)
  }, add = TRUE)
  DROMAS:::.dromas_matrix_cache_enable(64)
  on.exit(DROMAS:::.dromas_matrix_cache_disable(), add = TRUE)
  read <- function(con) {
    DROMAS:::.dromas_load_matrix_cached(con, "Cache_mRNA", "GENE1", "S1")
  }
  first <- read(a)
  second <- read(b)
  expect_identical(first["GENE1", "S1"], 1)
  expect_identical(second["GENE1", "S1"], 2)
  expect_identical(DROMAS:::.dromas_matrix_cache_stats()[["miss"]], 2L)
  expect_identical(read(a), first)
  expect_identical(read(b), second)
  expect_identical(DROMAS:::.dromas_matrix_cache_stats()[["hit"]], 2L)
})

test_that("the cache evicts its least recently used matrix over the limit", {
  skip_if_no_db()
  DROMAS:::.dromas_matrix_cache_enable(limit_mb = 2)
  on.exit(DROMAS:::.dromas_matrix_cache_disable(), add = TRUE)
  con <- dromas_connect(dromas_test_db())
  on.exit(dromas_disconnect(con), add = TRUE)
  samples <- head(DROMAS:::.dromas_sample_columns(con, "CCLE_mRNA"), 100)
  ids <- DROMAS:::.dromas_first_feature_ids(con, "CCLE_mRNA", 6000)
  # three disjoint blocks of 1,000 rows x 100 samples, ~0.8 MB each
  a <- ids[1:1000]
  b <- ids[2001:3000]
  c <- ids[5001:6000]
  read <- function(f) DROMAS:::.dromas_load_matrix_cached(con, "CCLE_mRNA", f, samples)

  read(a); read(b)
  expect_lte(DROMAS:::.dromas_matrix_cache_size(), 2)
  read(a)                                             # refreshes a
  read(c)                                             # over the limit: b goes
  expect_lte(DROMAS:::.dromas_matrix_cache_size(), 2)
  expect_identical(DROMAS:::.dromas_matrix_cache_stats()[["evicted"]], 1L)
  read(a)
  expect_identical(DROMAS:::.dromas_matrix_cache_stats()[["hit"]], 2L)
  read(b)
  expect_identical(DROMAS:::.dromas_matrix_cache_stats()[["miss"]], 4L)   # b was evicted
})

test_that("a matrix larger than the limit is not kept", {
  skip_if_no_db()
  # a 200 x 300 matrix is about 0.5 MB; the limit is half of that
  DROMAS:::.dromas_matrix_cache_enable(limit_mb = 0.25)
  on.exit(DROMAS:::.dromas_matrix_cache_disable(), add = TRUE)
  con <- dromas_connect(dromas_test_db())
  on.exit(dromas_disconnect(con), add = TRUE)
  DROMAS:::.dromas_load_matrix_cached(con, "CCLE_mRNA",
    head(DROMAS:::.dromas_first_feature_ids(con, "CCLE_mRNA", 200), 200),
    head(DROMAS:::.dromas_sample_columns(con, "CCLE_mRNA"), 300))
  expect_identical(DROMAS:::.dromas_matrix_cache_stats()[["miss"]], 1L)
  expect_identical(DROMAS:::.dromas_matrix_cache_size(), 0L)
})

test_that("a cached matrix equals the uncached one, feature for feature", {
  skip_if_no_db()
  con <- dromas_connect(dromas_test_db())
  on.exit(dromas_disconnect(con), add = TRUE)
  samples <- head(DROMAS:::.dromas_sample_columns(con, "GDSC_mRNA"), 30)
  plain <- dromas_load_matrix(con, "GDSC_mRNA", samples = samples)
  DROMAS:::.dromas_matrix_cache_enable(64)
  on.exit(DROMAS:::.dromas_matrix_cache_disable(), add = TRUE)
  cached <- dromas_load_matrix(con, "GDSC_mRNA", samples = samples)
  again <- dromas_load_matrix(con, "GDSC_mRNA", samples = samples)
  expect_identical(again, cached)
  expect_identical(cached, plain)
})

test_that("the cache limit stays under a cgroup memory limit", {
  # (limit bytes read from the cgroup, requested MB) -> MB the cache gets
  gb <- 1024^3
  expect_identical(DROMAS:::.dromas_matrix_cache_limit_mb(NA_real_, 800), 800)
  expect_identical(DROMAS:::.dromas_matrix_cache_limit_mb(4 * gb, 800), 800)
  expect_identical(DROMAS:::.dromas_matrix_cache_limit_mb(2 * gb, 800), 800)
  # a 512 MB container: 60% is 307 MB, under the default
  expect_identical(DROMAS:::.dromas_matrix_cache_limit_mb(512 * 1024^2, 800), 307)
  # "max" means no limit
  expect_identical(DROMAS:::.dromas_matrix_cache_limit_mb(Inf, 800), 800)
  # an explicit small value is honoured, never raised
  expect_identical(DROMAS:::.dromas_matrix_cache_limit_mb(512 * 1024^2, 100), 100)
  # off stays off
  expect_identical(DROMAS:::.dromas_matrix_cache_limit_mb(NA_real_, 0), 0)
  expect_identical(DROMAS:::.dromas_matrix_cache_limit_mb(512 * 1024^2, 0), 0)
})

# The part of every line that sits outside every {...}: a route body starts
# at "function(...) {" and runs to its closing brace.
top_level_code <- function(lines) {
  depth <- 0L; out <- character(length(lines))
  for (i in seq_along(lines)) {
    code <- sub("#.*$", "", lines[[i]])
    if (depth > 0L) {
      close <- regexpr("\\}", code)[[1]]
      if (close < 0) { out[[i]] <- ""; next }
      code <- substr(code, close + 1L, nchar(code)); depth <- depth - 1L
    }
    open <- regexpr("\\{", code)[[1]]
    if (open > 0) { out[[i]] <- substr(code, 1L, open - 1L); depth <- depth + 1L }
    else out[[i]] <- code
  }
  out[out != ""]
}

# Calls of the package's own internals that do not go through the namespace.
# Only names the package defines count: package-check.R, sourced next to the
# script, defines helpers with the same prefix in the global environment, and
# those are reached bare by design.
bare_internal_calls <- function(code, ns = asNamespace("DROMAS")) {
  out <- character(0)
  for (line in code) {
    # remove the calls that go through the namespace, then see what is left
    rest <- gsub("DROMAS:::\\.dromas_[a-z_0-9]+\\(", "", line)
    calls <- regmatches(rest, gregexpr("\\.dromas_[a-z_0-9]+\\(", rest, perl = TRUE))[[1]]
    names <- sub("\\($", "", calls)
    names <- names[vapply(names, exists, logical(1), envir = ns, inherits = FALSE)]
    if (length(names)) out <- c(out, trimws(line))
  }
  out
}

test_that("the API script reaches package internals only through :::", {
  # inst/api/plumber.R runs its top-level code under
  # pkgload::load_all(export_all = FALSE) in a source checkout, where bare
  # internal names do not resolve. The cache setup lives there, and its first
  # version stopped the API with "could not find function". Outside a route
  # body the namespace must be spelled out.
  script <- system.file("api", "plumber.R", package = "DROMAS")
  expect_true(nzchar(script))
  script_code <- top_level_code(readLines(script, warn = FALSE))
  expect_identical(bare_internal_calls(script_code), character(0))

  # the check sees what it is there for
  broken <- c("con <- dromas_connect(db)",
              ".dromas_matrix_cache_mb <- .dromas_matrix_cache_limit_mb(800)",
              "#* @get /api/x",
              "function() { .dromas_pair_inventory(con) }")
  expect_identical(bare_internal_calls(top_level_code(broken)),
                   ".dromas_matrix_cache_mb <- .dromas_matrix_cache_limit_mb(800)")
  # a script helper of the same prefix is not a package internal
  expect_identical(bare_internal_calls("x <- .dromas_not_in_the_package(1)"), character(0))
})

test_that("long feature lists still make a usable cache key", {
  skip_if_no_db()
  con <- dromas_connect(dromas_test_db())
  on.exit(dromas_disconnect(con), add = TRUE)
  features <- paste0("GENE_", sprintf("%05d", seq_len(3000)))
  samples <- paste0("S", seq_len(20))
  key <- DROMAS:::.dromas_matrix_cache_key(
    con, "CCLE_mRNA", features, "feature_id", samples
  )
  # R refuses variable names longer than 10,000 bytes; assign() is what the
  # cache uses, and a 1,500-feature screen once hit that wall.
  expect_lte(nchar(key), 64L)
  expect_silent(assign(key, 1, envir = new.env()))
})

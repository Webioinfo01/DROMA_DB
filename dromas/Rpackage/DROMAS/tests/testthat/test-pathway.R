# Pathway scores as a virtual feature type.

skip_if_no_genesets <- function() {
  if (!length(dromas_geneset_collections()$id)) {
    testthat::skip("no gene-set collections available")
  }
}

test_that("pathway table names round-trip", {
  key <- dromas_pathway_table("CCLE", "h.all.v2026.1.Hs")
  expect_equal(key, "CCLE__pathway__h.all.v2026.1.Hs")
  parsed <- dromas_pathway_parse(key)
  expect_equal(parsed$project, "CCLE")
  expect_equal(parsed$collection, "h.all.v2026.1.Hs")
  expect_null(dromas_pathway_parse("CCLE_mRNA"))
})

test_that("GSVA backend honours the worker override and the set count", {
  skip_if_not_installed("BiocParallel")
  old <- Sys.getenv("DROMAS_GSVA_WORKERS", unset = NA_character_)
  on.exit({
    if (is.na(old)) Sys.unsetenv("DROMAS_GSVA_WORKERS") else
      Sys.setenv(DROMAS_GSVA_WORKERS = old)
  }, add = TRUE)

  Sys.setenv(DROMAS_GSVA_WORKERS = "1")
  expect_s4_class(.dromas_gsva_bpparam(50), "SerialParam")

  Sys.setenv(DROMAS_GSVA_WORKERS = "3")
  backend <- .dromas_gsva_bpparam(50)
  if (.Platform$OS.type == "windows") {
    expect_s4_class(backend, "SerialParam")
  } else {
    expect_s4_class(backend, "MulticoreParam")
    expect_equal(BiocParallel::bpworkers(backend), 3L)
  }

  # a single set cannot use more than one worker
  expect_equal(BiocParallel::bpworkers(.dromas_gsva_bpparam(1)), 1L)

  # a matrix with missing values is never forked: GSVA degrades badly on one
  Sys.setenv(DROMAS_GSVA_WORKERS = "4")
  expect_s4_class(.dromas_gsva_bpparam(50, any_na = TRUE), "SerialParam")
})

test_that("GSVA scores have the matrix shape the loaders promise", {
  skip_if_no_db()
  skip_if_no_genesets()
  skip_if_not_installed("GSVA")
  con <- dromas_connect(dromas_test_db())
  on.exit(dromas_disconnect(con), add = TRUE)

  collection <- dromas_geneset_collections()$id[[1]]
  scores <- dromas_gsva_scores(con, "CCLE", collection)
  expect_true(is.matrix(scores$scores))
  expect_equal(length(rownames(scores$scores)),
               scores$meta$n_sets_used)
  expect_gt(ncol(scores$scores), 100L)
  expect_equal(scores$meta$project, "CCLE")
  expect_equal(scores$meta$collection, collection)
  expect_true(all(c("expression_scale", "n_sets_dropped", "elapsed_sec") %in%
                    names(scores$meta)))

  # the cache returns the same scores
  again <- dromas_gsva_scores(con, "CCLE", collection)
  expect_equal(again$scores, scores$scores)
})

test_that("a dataset with missing genes still scores every pathway", {
  skip_if_no_db()
  skip_if_no_genesets()
  skip_if_not_installed("GSVA")
  con <- dromas_connect(dromas_test_db())
  on.exit(dromas_disconnect(con), add = TRUE)
  # cmp_sanger has 22 genes with no value at all; GSVA's default use would
  # score every pathway holding one of them NA in every sample.
  if (!"cmp_sanger" %in% dromas_projects_with_pathway(con)) {
    testthat::skip("cmp_sanger is not in this database")
  }
  scores <- dromas_gsva_scores(con, "cmp_sanger", "h.all.v2026.1.Hs")
  expect_equal(scores$meta$na_use, "na.rm")
  expect_equal(sum(is.na(scores$scores)), 0L)
  expect_gt(nrow(scores$scores), 40L)
})

test_that("a gene with no value does not count toward a pathway's size", {
  expr <- rbind(A = c(1, 2), B = c(2, 3), C = c(3, 1), D = c(1, 3),
                E = c(2, 1), EMPTY = c(NA_real_, NA_real_))
  sets <- list(kept = c("A", "B", "C", "D", "E", "EMPTY"),
               small = c("A", "B", "C", "D", "EMPTY"))
  out <- .dromas_pathway_matched_sets(expr, sets)
  expect_equal(out$measured, c("A", "B", "C", "D", "E"))
  expect_equal(out$matched$kept, c("A", "B", "C", "D", "E"))
  # four measured genes and one empty one: the set is not five genes long
  expect_equal(out$matched$small, c("A", "B", "C", "D"))
})

test_that("a stored score table is served instead of recomputing", {
  skip_if_no_db()
  skip_if_no_genesets()
  skip_if_not_installed("GSVA")
  testthat::skip_if(is.null(dromas_pathway_db()), "no pathway.sqlite")
  con <- dromas_connect(dromas_test_db())
  on.exit(dromas_disconnect(con), add = TRUE)
  collection <- "h.all.v2026.1.Hs"
  pre <- tryCatch(dromas_gsva_scores(con, "UMPDO2", collection,
                                     source = "precomputed"),
                  error = function(e) NULL)
  testthat::skip_if(is.null(pre), "no table for UMPDO2 x HALLMARK")
  live <- dromas_gsva_scores(con, "UMPDO2", collection, source = "compute")
  expect_equal(pre$meta$source, "precomputed")
  expect_equal(pre$scores, live$scores)
  expect_identical(dimnames(pre$scores), dimnames(live$scores))
  # the default path sees the same numbers as the stored table
  expect_equal(dromas_gsva_scores(con, "UMPDO2", collection)$scores,
               live$scores)
})

test_that("dromas_load_matrix dispatches pathway tables", {
  skip_if_no_db()
  skip_if_no_genesets()
  skip_if_not_installed("GSVA")
  con <- dromas_connect(dromas_test_db())
  on.exit(dromas_disconnect(con), add = TRUE)

  collection <- dromas_geneset_collections()$id[[1]]
  table <- dromas_pathway_table("CCLE", collection)
  m <- dromas_load_matrix(con, table)
  expect_true(is.matrix(m))
  expect_equal(nrow(m), dromas_gsva_scores(con, "CCLE", collection)$meta$n_sets_used)
  one <- rownames(m)[[1]]
  sub <- dromas_load_matrix(con, table, features = one,
                            samples = colnames(m)[1:5])
  expect_equal(dim(sub), c(1L, 5L))
  expect_error(dromas_load_matrix(con, table, features = "NOT_A_SET"),
               "None of the requested gene sets")
})

test_that("a pathway pair equals manual GSVA + Spearman", {
  skip_if_no_db()
  skip_if_no_genesets()
  skip_if_not_installed("GSVA")
  con <- dromas_connect(dromas_test_db())
  on.exit(dromas_disconnect(con), add = TRUE)

  collection <- dromas_geneset_collections()$id[[1]]
  scores <- dromas_gsva_scores(con, "CCLE", collection)$scores
  set <- rownames(scores)[[1]]

  res <- analyzeDrugOmicPair(con, "CCLE", feature = set, drug = "Paclitaxel",
                             feature_type = "pathway",
                             geneset_collection = collection,
                             zscore = FALSE)
  expect_equal(res$feature_type, "pathway")
  expect_equal(nrow(res$data), 1L)

  drug_table <- dromas_resolve_table(con, "CCLE", type = "drug",
                                     metric = "auc")
  matched <- dromas_match_samples(con, dromas_pathway_table("CCLE", collection),
                                  drug_table)
  drug <- dromas_load_drug(con, "CCLE", "Paclitaxel", metric = "auc")
  x <- scores[set, matched$a]
  y <- drug[matched$b]
  keep <- is.finite(x) & is.finite(y)
  expected <- suppressWarnings(stats::cor(x[keep], y[keep],
                                          method = "spearman"))
  expect_equal(res$data$effect[[1]], unname(expected), tolerance = 1e-10)
  expect_equal(res$data$n[[1]], sum(keep))
})

test_that("pathway screens list gene sets and require an mRNA project", {
  skip_if_no_db()
  skip_if_no_genesets()
  skip_if_not_installed("GSVA")
  con <- dromas_connect(dromas_test_db())
  on.exit(dromas_disconnect(con), add = TRUE)

  collection <- dromas_geneset_collections()$id[[1]]
  expect_true("CCLE" %in% dromas_projects_with_feature_type(con, "pathway"))
  expect_error(.dromas_pathway_mrna_table(con, "CTRDB"), "no mRNA")

  listed <- dromas_api_features(con, "CCLE", type = "pathway",
                                limit = 5, geneset_collection = collection)
  expect_equal(listed$status, "ok")
  expect_equal(listed$n, 5L)
  catalog <- dromas_api_feature_catalog(con, "CCLE", feature_type = "pathway",
                                        limit = 3,
                                        geneset_collection = collection)
  expect_equal(length(catalog$features), 3L)
  expect_true(catalog$total > 3L)
})

test_that("pair selection accepts pathway sets without computing scores", {
  skip_if_no_db()
  skip_if_no_genesets()
  con <- dromas_connect(dromas_test_db())
  on.exit(dromas_disconnect(con), add = TRUE)
  collection <- dromas_geneset_collections()$id[[1]]
  set <- dromas_geneset_sets(collection, limit = 1)$set[[1]]
  res <- dromas_api_pair_selection(
    con, "CCLE", "CCLE", feature_type = "pathway", metric = "auc",
    drug = "Paclitaxel", feature = set,
    geneset_collection = collection
  )
  expect_equal(res$status, "ok")
  expect_equal(res$feature, set)
  expect_true(res$ready)
  expect_gt(res$n_samples, 100L)
  expect_null(dromas_api_pair_selection(
    con, "CCLE", "CCLE", feature_type = "pathway", metric = "auc",
    drug = "Paclitaxel", feature = "NOT_A_SET",
    geneset_collection = collection
  )$feature)
})

test_that("pair sides advertise pathway pairs only for measured-scale mRNA", {
  skip_if_no_db()
  con <- dromas_connect(dromas_test_db())
  on.exit(dromas_disconnect(con), add = TRUE)
  sides <- dromas_api_pair_sides(con, feature_type = "mRNA", metric = "auc")
  pathway <- Filter(function(p) p$feature_type == "pathway",
                    sides$compatible_pairs)
  expect_true(length(pathway) > 0L)
  # z-scored expression has no pathway twin
  expect_false(any(vapply(pathway, function(p) {
    p$omic_project %in% c("HKUPDO", "LICOB")
  }, logical(1))))

  # every measured-scale mRNA pair has a pathway twin with the same count
  eligible <- Filter(function(p) {
    identical(p$feature_type, "mRNA") &&
      p$omic_project %in% dromas_projects_with_pathway(con)
  }, sides$compatible_pairs)
  key <- function(p) paste(p$drug_project, p$metric, p$omic_project, sep = "|")
  expect_setequal(vapply(pathway, key, ""), vapply(eligible, key, ""))
  expect_equal(sort(vapply(pathway, `[[`, 0L, "n_matched")),
               sort(vapply(eligible, `[[`, 0L, "n_matched")))
})

test_that("a precomputed table is refused when the expression table changed", {
  skip_if_not_installed("withr")
  root <- withr::local_tempdir()
  builtin <- file.path(root, "msigdb")
  custom <- file.path(root, "custom")
  dir.create(builtin); dir.create(custom)
  writeLines(
    paste(c("SET_A", "fixture", paste0("G", 1:10)), collapse = "\t"),
    file.path(builtin, "fixture.gmt")
  )
  pathway_db <- file.path(root, "pathway.sqlite")
  withr::local_envvar(c(
    DROMAS_MSIGDB_DIR = builtin,
    DROMAS_GENESETS_DIR = custom,
    DROMAS_PATHWAY_DB = pathway_db
  ))

  # the analysis database has five samples under the project's table name
  analysis_path <- file.path(root, "analysis.sqlite")
  analysis <- DBI::dbConnect(RSQLite::SQLite(), analysis_path)
  expr <- data.frame(feature_id = paste0("G", 1:10),
                     matrix(stats::rnorm(50), nrow = 10))
  names(expr)[-1] <- paste0("s", 1:5)
  DBI::dbWriteTable(analysis, "UMPDO2_mRNA", expr)
  DBI::dbDisconnect(analysis)

  # the score database records a table built from 34 samples; the path is
  # the same shape as Input/pathway.sqlite, the expression is not
  p <- DBI::dbConnect(RSQLite::SQLite(), pathway_db)
  DBI::dbWriteTable(p, "pathway_meta", data.frame(
    project = "UMPDO2", collection = "fixture",
    expression_table = "UMPDO2_mRNA", n_sets_total = 1L, n_sets_kept = 1L,
    n_samples = 34L, n_na_scores = 0L, msigdb_version = "1.0",
    gsva_version = tryCatch(as.character(utils::packageVersion("GSVA")),
                            error = function(e) "0.0.0"),
    method = "gsva", kcdf = "Gaussian", na_use = "na.rm",
    min_size = 5L, max_size = 500L, built_at = "test", elapsed_sec = 0,
    stringsAsFactors = FALSE
  ))
  DBI::dbDisconnect(p)

  con <- dromas_connect(analysis_path)
  on.exit(dromas_disconnect(con), add = TRUE)
  expect_error(
    dromas_gsva_scores(con, "UMPDO2", "fixture", source = "precomputed"),
    "No precomputed pathway scores"
  )
})

test_that("a stored table is used whatever GSVA version built it", {
  skip_if_not_installed("withr")
  root <- withr::local_tempdir()
  builtin <- file.path(root, "msigdb")
  custom <- file.path(root, "custom")
  dir.create(builtin); dir.create(custom)
  writeLines(
    paste(c("SET_A", "fixture", paste0("G", 1:10)), collapse = "\t"),
    file.path(builtin, "fixture.gmt")
  )
  pathway_db <- file.path(root, "pathway.sqlite")
  withr::local_envvar(c(
    DROMAS_MSIGDB_DIR = builtin,
    DROMAS_GENESETS_DIR = custom,
    DROMAS_PATHWAY_DB = pathway_db
  ))

  analysis_path <- file.path(root, "analysis.sqlite")
  analysis <- DBI::dbConnect(RSQLite::SQLite(), analysis_path)
  expr <- data.frame(feature_id = paste0("G", 1:10),
                     matrix(stats::rnorm(50), nrow = 10))
  names(expr)[-1] <- paste0("s", 1:5)
  DBI::dbWriteTable(analysis, "UMPDO2_mRNA", expr)
  DBI::dbDisconnect(analysis)

  # built by an GSVA the machine does not have: the version is provenance,
  # and the scores are used as they are
  p <- DBI::dbConnect(RSQLite::SQLite(), pathway_db)
  DBI::dbWriteTable(p, "pathway_meta", data.frame(
    project = "UMPDO2", collection = "fixture",
    expression_table = "UMPDO2_mRNA", n_sets_total = 1L, n_sets_kept = 1L,
    n_samples = 5L, n_na_scores = 0L, msigdb_version = "1.0",
    gsva_version = "9.9.9",
    method = "gsva", kcdf = "Gaussian", na_use = "na.rm",
    min_size = 5L, max_size = 500L, built_at = "test", elapsed_sec = 0,
    stringsAsFactors = FALSE
  ))
  DBI::dbWriteTable(p, "UMPDO2__pathway__fixture",
                    data.frame(feature_id = "SET_A",
                               s1 = 1, s2 = 2, s3 = 3, s4 = 4, s5 = 5))
  DBI::dbDisconnect(p)

  con <- dromas_connect(analysis_path)
  on.exit(dromas_disconnect(con), add = TRUE)
  out <- dromas_gsva_scores(con, "UMPDO2", "fixture", source = "precomputed")
  expect_identical(out$meta$source, "precomputed")
  expect_identical(dim(out$scores), c(1L, 5L))
  expect_identical(as.numeric(out$scores), as.numeric(1:5))
  expect_identical(colnames(out$scores), paste0("s", 1:5))
})

test_that("pathway feature matching sees every set past the 5,000-name page", {
  skip_if_no_db()
  skip_if_no_genesets()
  collection <- "c5.go.bp.v2026.1.Hs"
  if (!collection %in% dromas_geneset_collections()$id) {
    testthat::skip("GO BP collection not available")
  }
  sets <- dromas_geneset_sets(collection, limit = 5000L)
  testthat::skip_if(sets$n_total[[1]] <= 5000L,
                    "collection fits in one page")
  late <- dromas_geneset_sets(collection, offset = 5000L, limit = 1L)$set[[1]]
  con <- dromas_connect(dromas_test_db())
  on.exit(dromas_disconnect(con), add = TRUE)
  table <- dromas_pathway_table("CCLE", collection)
  ids <- DROMAS:::.dromas_table_feature_ids(con, table)
  expect_true(late %in% ids)
  matched <- DROMAS:::.dromas_match_feature_ids(con, table, late)
  expect_identical(matched$matched, late)
})

test_that("a few gene sets are read by row, not through the whole table", {
  skip_if_no_db()
  skip_if_no_genesets()
  testthat::skip_if(is.null(dromas_pathway_db()), "no pathway.sqlite")
  con <- dromas_connect(dromas_test_db())
  on.exit(dromas_disconnect(con), add = TRUE)
  collection <- "c5.go.bp.v2026.1.Hs"
  pre <- tryCatch(dromas_gsva_scores(con, "CCLE", collection,
                                     source = "precomputed"),
                  error = function(e) NULL)
  testthat::skip_if(is.null(pre), "no table for CCLE x GO BP")

  whole <- pre
  # the request's order is not the table's
  asked <- rev(rownames(whole$scores))[1:3]
  clear <- function() {
    rm(list = ls(DROMAS:::.dromas_pathway_cache, all.names = TRUE),
       envir = DROMAS:::.dromas_pathway_cache)
  }

  clear()
  part <- dromas_gsva_scores(con, "CCLE", collection, rows = asked)
  expect_identical(part$scores, whole$scores[asked, , drop = FALSE])
  expect_identical(colnames(part$scores), colnames(whole$scores))
  expect_identical(part$meta$source, "precomputed")
  # a partial read is not the table and is not kept as one
  expect_length(ls(DROMAS:::.dromas_pathway_cache, all.names = TRUE), 0L)
  expect_identical(dromas_gsva_scores(con, "CCLE", collection)$scores,
                   whole$scores)

  # a warm whole-table cache serves the rows with the same numbers
  warm <- dromas_gsva_scores(con, "CCLE", collection, rows = asked)
  expect_identical(warm$scores, part$scores)
  clear()

  # through the matrix interface, the shape the analysis layer sees
  table <- dromas_pathway_table("CCLE", collection)
  samples <- head(colnames(whole$scores), 20)
  m <- dromas_load_matrix(con, table, features = asked, samples = samples)
  expect_identical(dim(m), c(3L, 20L))
  expect_identical(rownames(m), asked)
  expect_identical(unname(m), unname(whole$scores[asked, samples, drop = FALSE]))
  # one of the asked sets is not a pathway: reported, the others returned
  expect_warning(mixed <- dromas_load_matrix(
    con, table, features = c(asked, "NOT_A_SET"), samples = samples
  ), "NOT_A_SET")
  expect_identical(mixed, m)
})

test_that("a pathway screen keeps its matrix in the matrix cache like mRNA", {
  skip_if_no_db()
  skip_if_no_genesets()
  testthat::skip_if(is.null(dromas_pathway_db()), "no pathway.sqlite")
  con <- dromas_connect(dromas_test_db())
  on.exit(dromas_disconnect(con), add = TRUE)
  table <- dromas_pathway_table("UMPDO2", "h.all.v2026.1.Hs")
  have <- tryCatch(dromas_gsva_scores(con, "UMPDO2", "h.all.v2026.1.Hs",
                                      source = "precomputed"),
                   error = function(e) NULL)
  testthat::skip_if(is.null(have), "no table for UMPDO2 x HALLMARK")

  clear <- function() {
    rm(list = ls(DROMAS:::.dromas_pathway_cache, all.names = TRUE),
       envir = DROMAS:::.dromas_pathway_cache)
  }
  samples <- head(DROMAS:::.dromas_sample_columns(con, table), 12)

  DROMAS:::.dromas_matrix_cache_disable()
  on.exit(DROMAS:::.dromas_matrix_cache_disable(), add = TRUE)
  clear()
  plain <- DROMAS:::.dromas_load_matrix_cached(con, table, samples = samples)
  expect_identical(DROMAS:::.dromas_matrix_cache_size(), 0L)

  DROMAS:::.dromas_matrix_cache_enable(64)
  clear()
  first <- DROMAS:::.dromas_load_matrix_cached(con, table, samples = samples)
  second <- DROMAS:::.dromas_load_matrix_cached(con, table, samples = samples)
  stats <- DROMAS:::.dromas_matrix_cache_stats()
  expect_identical(stats[["miss"]], 1L)
  expect_identical(stats[["hit"]], 1L)
  expect_identical(stats[["held"]], 1L)
  expect_identical(first, plain)
  expect_identical(second, plain)
  # the caller owns what it gets
  second[1, 1] <- -999
  expect_identical(DROMAS:::.dromas_load_matrix_cached(con, table, samples = samples),
                   plain)

  # a few sets are not a matrix the cache keeps
  DROMAS:::.dromas_matrix_cache_disable()
  DROMAS:::.dromas_matrix_cache_enable(64)
  few <- DROMAS:::.dromas_load_matrix_cached(con, table,
                                             features = rownames(plain)[1:2],
                                             samples = samples)
  expect_identical(few, plain[1:2, , drop = FALSE])
  expect_identical(DROMAS:::.dromas_matrix_cache_size(), 0L)
})

test_that("the pathway inventory runs the checks a read runs", {
  skip_if_no_db()
  skip_if_no_genesets()
  testthat::skip_if(is.null(dromas_pathway_db()), "no pathway.sqlite")
  con <- dromas_connect(dromas_test_db())
  on.exit(dromas_disconnect(con), add = TRUE)

  inv <- dromas_pathway_inventory(con)
  expect_true(all(c("project", "collection", "usable", "built_at", "reason") %in%
                    names(inv)))
  # every pathway dataset against every collection, once each
  expect_identical(nrow(inv),
                   length(dromas_projects_with_pathway(con)) * nrow(dromas_geneset_collections()))
  expect_false(any(duplicated(paste(inv$project, inv$collection))))
  expect_true(is.logical(inv$usable))
  # a usable row has no reason, an unusable one names why
  expect_true(all(!nzchar(inv$reason[inv$usable])))
  expect_true(all(nzchar(inv$reason[!inv$usable])))

  # a row marked usable is one a read does not compute
  usable <- inv[inv$usable, , drop = FALSE]
  testthat::skip_if(!nrow(usable), "no usable table in this database")
  one <- usable[1, ]
  expect_identical(dromas_gsva_scores(con, one$project, one$collection)$meta$source,
                   "precomputed")

  # without the score database every row says so, and nothing is an error
  withr::with_envvar(c(DROMAS_PATHWAY_DB = tempfile(fileext = ".sqlite")),
                     expect_identical(unique(dromas_pathway_inventory(con)$reason),
                                      "no pathway.sqlite"))
})

test_that("z-scored mRNA datasets have no pathway feature", {
  skip_if_no_db()
  skip_if_no_genesets()
  con <- dromas_connect(dromas_test_db())
  on.exit(dromas_disconnect(con), add = TRUE)

  eligible <- dromas_projects_with_pathway(con)
  expect_true("CCLE" %in% eligible)
  expect_false(any(c("HKUPDO", "LICOB") %in% eligible))

  for (project in c("HKUPDO", "LICOB")) {
    expect_error(.dromas_pathway_mrna_table(con, project), "z-scores")
    expect_error(dromas_api_features(con, project, type = "pathway"),
                 "z-scores")
    expect_error(dromas_api_feature_catalog(con, project,
                                            feature_type = "pathway"),
                 "z-scores")
    expect_error(dromas_api_pair_selection(
      con, "CCLE", project, feature_type = "pathway", metric = "auc",
      drug = "Paclitaxel", feature = "HALLMARK_TNFA_SIGNALING_VIA_NFKB"
    ), "z-scores")
  }
})

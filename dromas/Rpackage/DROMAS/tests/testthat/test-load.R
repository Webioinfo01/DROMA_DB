test_that("dromas_load_matrix() projects rows and columns", {
  skip_if_no_db()
  con <- dromas_connect(dromas_test_db())
  on.exit(dromas_disconnect(con), add = TRUE)

  samples <- c("A549", "MCF7", "T47D", "BT474")
  m <- dromas_load_matrix(
    con, "CCLE_mRNA",
    features = c("TP53", "BRCA1"), samples = samples
  )
  expect_identical(dim(m), c(2L, 4L))
  expect_identical(colnames(m), samples)
  expect_identical(rownames(m), c("TP53", "BRCA1"))
})

test_that("dromas_load_matrix() warns about unknown features", {
  skip_if_no_db()
  con <- dromas_connect(dromas_test_db())
  on.exit(dromas_disconnect(con), add = TRUE)

  expect_warning(
    m <- dromas_load_matrix(
      con, "CCLE_mRNA",
      features = c("TP53", "NOT_A_GENE_XYZ"),
      samples = c("A549", "MCF7")
    ),
    "not found"
  )
  expect_identical(dim(m), c(1L, 2L))
  expect_identical(rownames(m), "TP53")

  expect_error(
    dromas_load_matrix(con, "CCLE_mRNA", features = "NOT_A_GENE_XYZ"),
    "None of the requested features"
  )
})

test_that("dromas_load_matrix() returns every sample column when samples = NULL", {
  skip_if_no_db()
  con <- dromas_connect(dromas_test_db())
  on.exit(dromas_disconnect(con), add = TRUE)

  m <- dromas_load_matrix(con, "CCLE_mRNA", features = "TP53")
  expect_identical(nrow(m), 1L)
  expect_identical(ncol(m), 1406L)
})

test_that("dromas_load_matrix() keeps a 1x1 result as a matrix", {
  skip_if_no_db()
  con <- dromas_connect(dromas_test_db())
  on.exit(dromas_disconnect(con), add = TRUE)

  m <- dromas_load_matrix(con, "CCLE_mRNA", "TP53", "A549")
  expect_true(is.matrix(m))
  expect_identical(dim(m), c(1L, 1L))
  expect_identical(colnames(m), "A549")
})

test_that("dromas_load_matrix() values match direct SQL", {
  skip_if_no_db()
  con <- dromas_connect(dromas_test_db())
  on.exit(dromas_disconnect(con), add = TRUE)

  m <- dromas_load_matrix(con, "CCLE_mRNA", "TP53", c("A549", "MCF7"))
  direct <- t(DBI::dbGetQuery(
    con, "SELECT \"A549\", \"MCF7\" FROM CCLE_mRNA WHERE feature_id = ?",
    params = list("TP53")
  ))
  expect_equal(unname(m[1, ]), unname(as.numeric(direct[, 1])),
               tolerance = 0)
})

test_that("dromas_load_matrix() errors on a missing table", {
  skip_if_no_db()
  con <- dromas_connect(dromas_test_db())
  on.exit(dromas_disconnect(con), add = TRUE)

  expect_error(dromas_load_matrix(con, "NOT_A_TABLE"), "Table not found")
})

test_that("dromas_load_drug() returns AUC values with metadata", {
  skip_if_no_db()
  con <- dromas_connect(dromas_test_db())
  on.exit(dromas_disconnect(con), add = TRUE)

  x <- dromas_load_drug(con, "CCLE", "Paclitaxel", metric = "auc")
  expect_true(is.numeric(x))
  expect_true(length(x) > 100L)
  expect_true(all(c("A549", "MCF7") %in% names(x)))
  expect_true(all(x >= 0 & x <= 1, na.rm = TRUE))
  expect_identical(attr(x, "metric"), "auc")
  expect_null(attr(x, "censor"))
  expect_identical(attr(x, "metric_info")$direction,
                   "lower_is_more_sensitive")
})

test_that("dromas_load_drug() resolves drug names case-insensitively", {
  skip_if_no_db()
  con <- dromas_connect(dromas_test_db())
  on.exit(dromas_disconnect(con), add = TRUE)

  stored <- dromas_load_drug(con, "CCLE", "Paclitaxel", metric = "auc")
  lower <- dromas_load_drug(con, "CCLE", "paclitaxel", metric = "auc")
  padded <- dromas_load_drug(con, "CCLE", "  Paclitaxel  ", metric = "auc")
  expect_identical(lower, stored)
  expect_identical(padded, stored)
})

test_that("dromas_load_drug() reads stored log10 IC50 without re-transforming", {
  skip_if_no_db()
  con <- dromas_connect(dromas_test_db())
  on.exit(dromas_disconnect(con), add = TRUE)

  x <- dromas_load_drug(con, "CCLE", "Paclitaxel", metric = "log10_ic50")
  expect_true(is.numeric(x))
  expect_true(all(abs(x) <= 5, na.rm = TRUE))
  expect_identical(attr(x, "metric"), "log10_ic50")
  cens <- attr(x, "censor")
  expect_false(is.null(cens))
  expect_identical(names(cens), names(x))
  expect_true(all(is.na(cens) | cens %in% c("none", "right", "left", "interp",
                                            "extrapolated_high", "conflict")))

  # value is exactly the stored log10 value, not log10(log10(x))
  direct <- DBI::dbGetQuery(
    con,
    "SELECT \"A549\" FROM CCLE_drug_ic50_log10 WHERE feature_id = ?",
    params = list("Paclitaxel")
  )[[1]]
  expect_equal(unname(x[["A549"]]), direct, tolerance = 0)
})

test_that("dromas_load_drug() censor_filter = 'measured' drops boundary values", {
  skip_if_no_db()
  con <- dromas_connect(dromas_test_db())
  on.exit(dromas_disconnect(con), add = TRUE)

  all_x <- dromas_load_drug(con, "CCLE", "Paclitaxel", metric = "log10_ic50")
  measured <- dromas_load_drug(con, "CCLE", "Paclitaxel",
                               metric = "log10_ic50",
                               censor_filter = "measured")
  expect_lte(length(measured), length(all_x))
  expect_true(all(attr(measured, "censor") %in% c("none", "interp")))
  expect_true(all(!is.na(measured)))
})

test_that("dromas_load_drug() rejects censor_filter for AUC", {
  skip_if_no_db()
  con <- dromas_connect(dromas_test_db())
  on.exit(dromas_disconnect(con), add = TRUE)

  expect_error(
    dromas_load_drug(con, "CCLE", "Paclitaxel", metric = "auc",
                     censor_filter = "measured"),
    "censor"
  )
})

test_that("metric direction is locked with a biological gold standard", {
  skip_if_no_db()
  con <- dromas_connect(dromas_test_db())
  on.exit(dromas_disconnect(con), add = TRUE)

  auc <- dromas_load_drug(con, "GDSC2", "Dabrafenib", metric = "auc")
  ic50 <- dromas_load_drug(con, "GDSC2", "Dabrafenib", metric = "log10_ic50")
  # A375 carries BRAF V600E and is sensitive; MCF7 is resistant
  expect_lt(unname(auc[["A375"]]), unname(auc[["MCF7"]]))
  expect_lt(unname(ic50[["A375"]]), unname(ic50[["MCF7"]]))
})

test_that("dromas_load_drug() reports available metrics for ic50-only projects", {
  skip_if_no_db()
  con <- dromas_connect(dromas_test_db())
  on.exit(dromas_disconnect(con), add = TRUE)

  expect_error(
    dromas_load_drug(con, "UMPDO1", "Cisplatin", metric = "auc"),
    "available"
  )
})

test_that("dromas_load_drug() errors on an unknown drug", {
  skip_if_no_db()
  con <- dromas_connect(dromas_test_db())
  on.exit(dromas_disconnect(con), add = TRUE)

  expect_error(
    dromas_load_drug(con, "CCLE", "NOT_A_DRUG", metric = "auc"),
    "Drug not found"
  )
})

test_that("dromas_matrix_table() reports available feature types", {
  skip_if_no_db()
  con <- dromas_connect(dromas_test_db())
  on.exit(dromas_disconnect(con), add = TRUE)

  expect_identical(dromas_matrix_table(con, "CCLE", "mRNA"), "CCLE_mRNA")
  expect_identical(dromas_matrix_table(con, "LICOB", "mRNA"),
                   "LICOB_mRNA_zscore")
  expect_identical(dromas_matrix_table(con, "CCLE", "drug", metric = "auc"),
                   "CCLE_drug_auc")
  expect_error(dromas_matrix_table(con, "GDSC2", "mRNA"),
               "screenable feature types")
})

test_that("dromas_resolve_omics_table() falls back to a shared project", {
  skip_if_no_db()
  con <- dromas_connect(dromas_test_db())
  on.exit(dromas_disconnect(con), add = TRUE)

  samples <- .dromas_sample_columns(con, "GDSC2_drug_auc")
  res <- dromas_resolve_omics_table(con, "GDSC2", "mRNA", samples = samples)
  expect_identical(res$table, "GDSC_mRNA")
  expect_identical(res$project, "GDSC")
  expect_gte(res$overlap, 3L)
})

test_that("CMP projects resolve through the generic table convention", {
  skip_if_no_db()
  con <- dromas_connect(dromas_test_db())
  on.exit(dromas_disconnect(con), add = TRUE)

  expect_identical(dromas_matrix_table(con, "cmp_broad", "mRNA"), "cmp_broad_mRNA")
  expect_identical(dromas_matrix_table(con, "cmp_sanger", "mRNA"), "cmp_sanger_mRNA")
  expect_identical(dromas_matrix_table(con, "cmp_pdo", "mRNA"), "cmp_pdo_mRNA")
  expect_identical(dromas_table_project(con, "cmp_pdo_mRNA"), "cmp_pdo")
  expect_identical(dromas_table_project(con, "cmp_pdo_drug_ic50_log10"), "cmp_pdo")

  # the deprecated helper still reports the three matrices
  subsets <- dromas_cmp_subsets(con)
  expect_identical(subsets$subset, c("cmp_broad", "cmp_pdo", "cmp_sanger"))
  expect_identical(subsets$dataset_type, c("CellLine", "PDO", "CellLine"))
  expect_identical(subsets$n_samples, c(1203L, 255L, 440L))
  expect_true(all(subsets$n_features == 40897L))
})

test_that("CMP matrices load and cmp_pdo carries the published IC50 panel", {
  skip_if_no_db()
  con <- dromas_connect(dromas_test_db())
  on.exit(dromas_disconnect(con), add = TRUE)

  pdo <- dromas_load_matrix(con, "cmp_pdo_mRNA", features = "TP53")
  expect_identical(nrow(pdo), 1L)
  expect_identical(ncol(pdo), 255L)

  broad <- dromas_load_matrix(con, "cmp_broad_mRNA",
                              features = "TP53", samples = "A375")
  expect_identical(dim(broad), c(1L, 1L))
  expect_true(is.finite(broad[1, 1]))

  anno <- DBI::dbGetQuery(con, "SELECT * FROM cmp_model_anno")
  expect_identical(nrow(anno), 1898L)
  expect_identical(sum(anno$model_type == "Organoid"), 255L)
  expect_true(all(c("cmp_source", "model_type", "cmp_mrna_column") %in%
                    names(anno)))

  # drug panel: 8 drugs x 21 organoids, log10 uM, NA = not tested
  ic50 <- dromas_load_drug(con, "cmp_pdo", "Afatinib", metric = "log10_ic50")
  expect_identical(length(ic50), 21L)
  expect_identical(sum(is.finite(ic50)), 21L)
  # error text differs: cmp_pdo only stores log10_ic50
  expect_error(dromas_load_drug(con, "cmp_pdo", "Paclitaxel",
                                metric = "log10_ic50"),
               "Drug not found")
})

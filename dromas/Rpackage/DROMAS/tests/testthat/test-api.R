test_that("dromas_api_projects() lists projects with metrics and feature types", {
  skip_if_no_db()
  con <- dromas_connect(dromas_test_db())
  on.exit(dromas_disconnect(con), add = TRUE)

  res <- dromas_api_projects(con)
  expect_identical(res$status, "ok")
  expect_gte(res$n, 20L)
  cc <- Filter(function(p) p$project_name == "CCLE", res$projects)[[1]]
  expect_identical(cc$dataset_type, "CellLine")
  expect_true("mRNA" %in% unlist(cc$feature_types))
  expect_identical(unlist(cc$metrics), c("auc", "log10_ic50"))
  # CTRDB appears in the API inventory (it is a project row) but is not
  # analysable: no drug-response tables, its cohorts live in ctrdb.sqlite.
  ctrdb <- Filter(function(p) p$project_name == "CTRDB", res$projects)[[1]]
  expect_false(ctrdb$analyzable)
  expect_identical(length(unlist(ctrdb$metrics)), 0L)
  expect_identical(length(unlist(ctrdb$feature_types)), 0L)
})

test_that("dromas_api_coverage() counts deduplicated samples, drugs and datasets", {
  skip_if_no_db()
  con <- dromas_connect(dromas_test_db())
  on.exit(dromas_disconnect(con), add = TRUE)

  res <- dromas_api_coverage(con)
  expect_identical(res$status, "ok")
  expect_identical(res$n_datasets, 25L)  # 23 + cmp_broad + cmp_sanger (+cmp_pdo replaces CMP)
  expect_gt(res$n_samples, 5000L)
  expect_gt(res$n_drugs, 50000L)
  expect_gt(res$n_response_samples, 1000L)
  # the response subset cannot exceed the sample pool
  expect_lte(res$n_response_samples, res$n_samples)
  expect_gte(res$n_response_datasets, 15L)
  expect_gte(res$n_omics_types, 5L)
  expect_gte(res$n_metrics, 1L)
  # CTRDB is excluded from the dataset inventory but its labelled clinical
  # samples are still reported
  expect_identical(res$n_clinical_samples, 2745L)
})

test_that("dromas_api_metrics() describes direction and unit", {
  skip_if_no_db()
  con <- dromas_connect(dromas_test_db())
  on.exit(dromas_disconnect(con), add = TRUE)

  res <- dromas_api_metrics(con, "CCLE")
  expect_identical(res$status, "ok")
  expect_length(res$metrics, 2L)
  expect_identical(res$metrics[[1]]$name, "auc")
  expect_identical(res$metrics[[1]]$direction, "lower_is_more_sensitive")
  expect_identical(res$metrics[[2]]$name, "log10_ic50")
  expect_identical(res$metrics[[2]]$unit, "log10(\u00b5M)")
  expect_identical(res$metrics[[2]]$table, "CCLE_drug_ic50_log10")
})

test_that("dromas_api_features() searches genes and drugs", {
  skip_if_no_db()
  con <- dromas_connect(dromas_test_db())
  on.exit(dromas_disconnect(con), add = TRUE)

  genes <- dromas_api_features(con, "CCLE", "mRNA", query = "TP53", limit = 5)
  expect_identical(genes$table, "CCLE_mRNA")
  expect_true("TP53" %in% unlist(genes$features))

  drugs <- dromas_api_features(con, "CCLE", "drug", query = "Pacli")
  expect_true("Paclitaxel" %in% unlist(drugs$features))
})

test_that("analysis suggestions use the omics table matched to the response data", {
  skip_if_no_db()
  con <- dromas_connect(dromas_test_db())
  on.exit(dromas_disconnect(con), add = TRUE)

  genes <- dromas_api_features(con, "GDSC2", query = "cacna1h",
                               match_response = TRUE)
  expect_identical(genes$table, "GDSC_mRNA")
  expect_identical(genes$features, list("CACNA1H"))
})

test_that("clinical gene suggestions come from the selected CTRDB cohorts", {
  skip_if_no_db()
  skip_if_no_ctrdb()
  con <- dromas_connect(dromas_test_db())
  ctrdb <- dromas_connect(dromas_ctrdb_db())
  on.exit({
    dromas_disconnect(con)
    dromas_disconnect(ctrdb)
  }, add = TRUE)

  search <- function(query, limit = 5L) {
    dromas_api_clinical_features(con, ctrdb, "Paclitaxel", "breast cancer",
                                 query = query, limit = limit)$features
  }
  expect_identical(search("a1bg-as1", 1L), list("A1BG-AS1"))
  expect_identical(search("ANKRD20A3P"), list())
  expect_identical(search("CACNA1H"), list("CACNA1H"))
  expect_length(search("", 5L), 5L)
})

test_that(".dromas_rows() gives what the per-row subset gave, for any column names", {
  df <- data.frame(a = 1:3, b = c("x", NA, "y"), d = c(TRUE, FALSE, NA),
                   stringsAsFactors = FALSE)
  rownames(df) <- c("r1", "r2", "r3")
  per_row <- lapply(seq_len(nrow(df)), function(i) as.list(df[i, , drop = FALSE]))
  expect_identical(DROMAS:::.dromas_rows(df), per_row)

  # the conversion must not go through Map()/mapply(): a column named like
  # one of their formal arguments (f, FUN, x, y, MoreArgs) would be matched
  # to it and fail
  named <- data.frame(f = 1:2, FUN = 2:1, x = 1:2, y = 2:1, MoreArgs = 1:2)
  expect_identical(DROMAS:::.dromas_rows(named),
                   lapply(seq_len(2L), function(i) as.list(named[i, , drop = FALSE])))
  expect_identical(names(DROMAS:::.dromas_rows(named)[[1]]), names(named))

  # shapes the table endpoints can hand it
  expect_identical(DROMAS:::.dromas_rows(df[0, ]), list())
  expect_identical(DROMAS:::.dromas_rows(df[1, , drop = FALSE]), per_row[1])
  expect_length(DROMAS:::.dromas_rows(df[, character(0)]), 3L)
  expect_identical(jsonlite::toJSON(DROMAS:::.dromas_rows(df), auto_unbox = TRUE),
                   jsonlite::toJSON(per_row, auto_unbox = TRUE))
})

test_that("dromas_api_pair() returns data, meta and figures", {
  skip_if_no_db()
  con <- dromas_connect(dromas_test_db())
  on.exit(dromas_disconnect(con), add = TRUE)

  res <- dromas_api_pair(con, list(
    project = "CCLE", drug = "Paclitaxel", feature = "CACNA1H"
  ))
  expect_identical(res$status, "ok")
  expect_identical(res$feature, "CACNA1H")
  expect_identical(nrow(res$data), 1L)
  expect_gt(nchar(res$plots$scatter), 1000)
  expect_null(res$plots$forest)

  multi <- dromas_api_pair(con, list(
    project = c("CCLE", "GDSC2"), drug = "Paclitaxel", feature = "CACNA1H"
  ))
  expect_identical(nrow(multi$data), 2L)
  expect_false(is.null(multi$plots$forest))
})

test_that("dromas_api_pair() validates required parameters", {
  skip_if_no_db()
  con <- dromas_connect(dromas_test_db())
  on.exit(dromas_disconnect(con), add = TRUE)

  expect_error(dromas_api_pair(con, list(project = "CCLE")),
               "required")
  expect_error(dromas_api_pair(con, list(drug = "Paclitaxel")),
               "required")
})

test_that("dromas_api_pair_selection() resolves event features in the omics project", {
  skip_if_no_db()
  con <- dromas_connect(dromas_test_db())
  on.exit(dromas_disconnect(con), add = TRUE)

  # CTRP1 carries no fusion table of its own: the event list lives in CCLE,
  # so the omics project must drive the resolution or every event pairing
  # across projects fails validation. The drawn combination is the one the
  # hero Surprise me button produced (8 recorded vs 226 not, 28 not profiled).
  res <- dromas_api_pair_selection(con, "CTRP1", "CCLE", "fusion",
                                   drug = "AC55649", feature = "CCDC88C--E2F2")
  expect_identical(res$status, "ok")
  expect_identical(res$drug, "AC55649")
  expect_identical(res$feature, "CCDC88C--E2F2")
  expect_identical(res$n_event, 8L)
  expect_identical(res$n_no_event, 226L)
  expect_identical(res$n_excluded, 7L)
  expect_true(res$ready)

  # A feature that exists only in another event table still misses.
  absent <- dromas_api_pair_selection(con, "CTRP1", "CCLE", "fusion",
                                      drug = "AC55649", feature = "NOT-A-FUSION")
  expect_null(absent$feature)
  expect_false(absent$ready)

  # Same family (GDSC2 drug side, GDSC event table) keeps working.
  same <- dromas_api_pair_selection(con, "GDSC2", "GDSC", "mutation_gene",
                                    drug = "Dabrafenib", feature = "BRAF")
  expect_identical(same$feature, "BRAF")
  expect_true(same$ready)
})

test_that("dromas_api_batch() caps rows and returns a volcano plot", {
  skip_if_no_db()
  con <- dromas_connect(dromas_test_db())
  on.exit(dromas_disconnect(con), add = TRUE)

  res <- dromas_api_batch(con, list(
    project = "CCLE", drug = "Paclitaxel",
    max_features = 150, top_n = 20
  ))
  expect_identical(res$status, "ok")
  expect_identical(res$omics_project, "CCLE")
  expect_lte(res$n_features, 150L)
  expect_lte(nrow(res$data), 20L)
  expect_gt(res$n_significant, 0L)
  expect_gte(res$n_significant_positive, 0L)
  expect_gte(res$n_significant_negative, 0L)
  expect_lte(res$n_significant_positive + res$n_significant_negative,
             res$n_significant)
  expect_gt(nchar(res$plots$volcano), 1000)
})

test_that("dromas_api_batch() labels the features a caller names", {
  skip_if_no_db()
  con <- dromas_connect(dromas_test_db())
  on.exit(dromas_disconnect(con), add = TRUE)

  res <- dromas_api_batch(con, list(
    project = "CCLE", drug = "Paclitaxel",
    features = list("AGAP2", "SLC35F5", "TRNP1", "MMP24"),
    labels = list("agap2", "SLC35F5", "NOT_A_FEATURE"),
    top_n = 10
  ))
  # the named genes replace the automatic tails, matched case-insensitively;
  # the one the screen did not test is reported, never drawn
  expect_identical(res$n_labelled, 2L)
  expect_identical(unlist(res$labels_unmatched), "NOT_A_FEATURE")
  rows <- res$plot_data$volcano
  expect_true(all(c("q_value", "labelled") %in% names(rows)))
  expect_setequal(rows$feature_id[rows$labelled], c("AGAP2", "SLC35F5"))

  # the cap protects the panel: 21 names is a refusal, not a quiet truncation
  expect_error(
    dromas_api_batch(con, list(
      project = "CCLE", drug = "Paclitaxel", max_features = 20,
      labels = sprintf("G%02d", 1:21)
    )),
    "at most 20"
  )
})

test_that("retuning a figure redraws the screen it was drawn from", {
  skip_if_no_db()
  con <- dromas_connect(dromas_test_db())
  on.exit(dromas_disconnect(con), add = TRUE)
  DROMAS:::.dromas_screen_cache_clear()

  params <- list(project = "CCLE", drug = "Paclitaxel",
                 features = list("AGAP2", "SLC35F5"), top_n = 10)
  base <- dromas_api_batch(con, params)
  key <- DROMAS:::.dromas_screen_key(con, params)
  cached <- DROMAS:::.dromas_screen_cache[[key]]
  expect_false(is.null(cached))
  # the cache holds the screen itself, not the sliced response
  expect_identical(cached$data, base$data)

  # a moved cut and a named gene are answered from that table
  tight <- dromas_api_batch(con, c(params, list(p_threshold = 1e-30)))
  expect_lt(tight$n_significant, base$n_significant)
  expect_identical(tight$data, base$data)
  named <- dromas_api_batch(con, c(params, list(labels = list("AGAP2"))))
  expect_identical(named$n_labelled, 1L)
  expect_identical(named$data, base$data)

  # At a cutoff between the smallest p and q, the two modes disagree.
  cutoff <- mean(c(min(base$data$p_value), min(base$data$q_value)))
  raw <- dromas_api_batch(con, c(params, list(p_threshold = cutoff)))
  adjusted <- dromas_api_batch(con, c(params, list(p_threshold = cutoff, use_q = TRUE)))
  expect_lt(adjusted$n_significant, raw$n_significant)
  expect_identical(adjusted$data, base$data)
  expect_equal(adjusted$plot_data$volcano$log_q, -log10(base$data$q_value))

  # everything that shapes the answer shares one screen; everything that
  # decides what is tested does not
  expect_identical(
    DROMAS:::.dromas_screen_key(con, c(params, list(
      p_threshold = 0.5, effect_threshold = 0.01, label_top = 2,
      labels = list("TP53"), format = "svg", top_n = 3, plot_data = TRUE
    ))),
    key
  )
  expect_false(identical(
    DROMAS:::.dromas_screen_key(con, c(params, list(max_features = 5))),
    key
  ))
})

test_that("dromas_api_batch_advanced() labels and returns the figure's marks", {
  skip_if_no_db()
  con <- dromas_connect(dromas_test_db())
  on.exit(dromas_disconnect(con), add = TRUE)

  res <- dromas_api_batch_advanced(con, list(
    direction = "features", drug_projects = list("CCLE", "GDSC2"),
    omic_projects = list("CCLE", "GDSC"), drug = "Paclitaxel",
    max_features = 80, top_n = 5, labels = list("NOT_A_FEATURE")
  ))
  expect_identical(res$n_labelled, 0L)
  expect_identical(unlist(res$labels_unmatched), "NOT_A_FEATURE")
  expect_true(all(c("q_value", "labelled") %in%
                    names(res$plot_data$volcano)))
})

test_that("dromas_api_clinical() returns forest, distributions and cohort ROC", {
  skip_if_no_db()
  skip_if_no_ctrdb()
  con <- dromas_connect(dromas_test_db())
  ctrdb <- dromas_connect(dromas_ctrdb_db())
  on.exit({
    dromas_disconnect(con)
    dromas_disconnect(ctrdb)
  }, add = TRUE)

  res <- dromas_api_clinical(con, ctrdb, list(
    drug = "Paclitaxel", feature = "CACNA1H",
    tumor_type = "breast cancer"
  ))
  expect_identical(res$status, "ok")
  # headline is the meta-pooled per-cohort AUC; the raw pool stays available
  # as merged_roc_auc and is cohort-confounded
  expect_lt(abs(res$roc_auc - 0.627), 0.02)
  expect_lt(abs(res$merged_roc_auc - 0.682), 0.01)
  expect_identical(res$roc_auc, res$auc_meta$effect_size)
  # Paclitaxel breast cohorts lose no labelled samples: the ledger is empty
  expect_identical(length(res$sample_ledger), 0L)
  # tab 1: forest of per-cohort AUROC + pooled estimate
  # tab 2: one expression panel per cohort
  # tab 3: ROC curves computed within each cohort
  expect_setequal(names(res$plots), c("forest", "cohorts", "roc"))
  expect_gt(nchar(res$plots$forest), 1000)
  expect_gt(nchar(res$plots$cohorts), 1000)
  expect_gt(nchar(res$plots$roc), 1000)
  expect_setequal(names(res$plot_data), c("forest", "cohorts", "roc"))
  expect_setequal(unique(res$plot_data$roc$cohort), res$data$cohort)
  expect_equal(nrow(res$plot_data$roc), sum(res$data$n_samples) + nrow(res$data))
  # sample-level rows are consumed by the figure and not shipped as JSON
  expect_null(res$cohort_values)
})

test_that("dromas_api_health() reports database facts", {
  skip_if_no_db()
  con <- dromas_connect(dromas_test_db())
  on.exit(dromas_disconnect(con), add = TRUE)

  res <- dromas_api_health(con, dromas_test_db())
  expect_identical(res$status, "ok")
  expect_gt(res$n_tables, 90L)
  expect_gt(res$n_projects, 20L)
  expect_identical(res$n_projects_auc, 17L)
  expect_identical(res$n_projects_log10_ic50, 10L)  # + cmp_pdo IC50 panel
})

test_that("dromas_api_projects() exposes the three CMP projects", {
  skip_if_no_db()
  con <- dromas_connect(dromas_test_db())
  on.exit(dromas_disconnect(con), add = TRUE)

  res <- dromas_api_projects(con)
  by_name <- function(name) {
    Filter(function(p) p$project_name == name, res$projects)[[1]]
  }
  expect_identical(vapply(res$projects, `[[`, "", "project_name") |>
                     (\(x) x[grepl("^cmp_", x)])(), c("cmp_broad", "cmp_pdo", "cmp_sanger"))

  broad <- by_name("cmp_broad")
  expect_identical(broad$dataset_type, "CellLine")
  expect_identical(broad$sample_count, 1203L)
  expect_true("mRNA" %in% unlist(broad$feature_types))
  expect_length(broad$metrics, 0L)
  expect_false(broad$analyzable)

  pdo <- by_name("cmp_pdo")
  expect_identical(pdo$dataset_type, "PDO")
  expect_identical(pdo$sample_count, 255L)
  expect_identical(unlist(pdo$metrics), "log10_ic50")
  expect_true(pdo$analyzable)

  cc <- by_name("CCLE")
  expect_true(cc$analyzable)
})

test_that("dromas_api_features() searches a CMP project matrix", {
  skip_if_no_db()
  con <- dromas_connect(dromas_test_db())
  on.exit(dromas_disconnect(con), add = TRUE)

  res <- dromas_api_features(con, "cmp_sanger", "mRNA",
                             query = "TP53", limit = 5)
  expect_identical(res$table, "cmp_sanger_mRNA")
  expect_true("TP53" %in% unlist(res$features))
})

test_that("dromas_api_tumor_types() lists a project's annotated tumor types", {
  skip_if_no_db()
  con <- dromas_connect(dromas_test_db())
  on.exit(dromas_disconnect(con), add = TRUE)

  res <- dromas_api_tumor_types(con, "CCLE")
  expect_identical(res$status, "ok")
  expect_gt(length(res$tumor_types), 0L)
  types <- vapply(res$tumor_types, `[[`, "", "tumor_type")
  expect_true(all(nzchar(types)))
  ns <- vapply(res$tumor_types, `[[`, 0L, "n")
  expect_true(all(ns > 0L))
  expect_true(!is.unsorted(rev(ns)))  # sorted by decreasing n

  expect_error(dromas_api_tumor_types(con, "NOSUCHPROJECT"), "Unknown project")
})

test_that("dromas_api_clinical_options() lists CTRDB drugs and tumor types", {
  skip_if_no_db()
  con <- dromas_connect(dromas_test_db())
  on.exit(dromas_disconnect(con), add = TRUE)

  res <- dromas_api_clinical_options(con)
  drugs <- vapply(res$drugs, `[[`, "", "value")
  tumors <- vapply(res$tumor_types, `[[`, "", "value")
  expect_true("Paclitaxel" %in% drugs)
  expect_true("breast cancer" %in% tumors)
  expect_true(all(nzchar(drugs)) && all(nzchar(tumors)))
})

test_that("dromas_api_feature_match() resolves pasted names case-insensitively", {
  skip_if_no_db()
  con <- dromas_connect(dromas_test_db())
  on.exit(dromas_disconnect(con), add = TRUE)

  res <- dromas_api_feature_match(con, list(
    names = list("tp53", "brca1", "NOT-A-GENE"),
    projects = list("CCLE", "GDSC"),
    feature_type = "mRNA"
  ))
  expect_identical(res$status, "ok")
  expect_setequal(res$matched, c("TP53", "BRCA1"))
  expect_identical(res$unmatched, list("NOT-A-GENE"))
  entry <- Filter(function(x) x$name == "tp53", res$names)[[1]]
  expect_identical(entry$match, "TP53")
  expect_identical(entry$n_datasets, 2L)
  expect_identical(vapply(res$datasets, `[[`, "", "project"),
                   c("CCLE", "GDSC"))
  expect_true(all(vapply(res$datasets, `[[`, 0L, "n_matched") == 2L))
})

test_that("dromas_api_batch() screens an explicit feature list", {
  skip_if_no_db()
  con <- dromas_connect(dromas_test_db())
  on.exit(dromas_disconnect(con), add = TRUE)

  res <- dromas_api_batch(con, list(
    project = "CCLE", drug = "Paclitaxel",
    features = list("tp53", "BRCA1", "NOT-A-GENE"),
    top_n = 20, plot_data = FALSE
  ))
  expect_identical(res$status, "ok")
  expect_identical(res$n_features, 2L)
  expect_setequal(res$data$feature_id, c("TP53", "BRCA1"))
  expect_identical(res$feature_match$unmatched, list("NOT-A-GENE"))
})

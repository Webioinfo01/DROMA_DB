# Tests for R/db.R ----

test_that("dromas_connect() opens a read-only connection and rejects bad paths", {
  skip_if_no_db()
  db <- dromas_test_db()

  expect_error(dromas_connect(file.path(db, "does_not_exist.sqlite")), "does_not_exist")

  con <- dromas_connect(db)
  on.exit(dromas_disconnect(con), add = TRUE)
  expect_s4_class(con, "SQLiteConnection")
  # immutable + SQLITE_RO => any write must fail
  expect_error(DBI::dbExecute(con, "CREATE TABLE x(a)"))
})

test_that("dromas_disconnect() returns invisible TRUE", {
  skip_if_no_db()
  con <- dromas_connect(dromas_test_db())
  expect_invisible(dromas_disconnect(con))
  expect_false(DBI::dbIsValid(con))
})

test_that("dromas_available_metrics() reports auc / log10_ic50 per project", {
  skip_if_no_db()
  con <- dromas_connect(dromas_test_db())
  on.exit(dromas_disconnect(con), add = TRUE)

  expect_identical(dromas_available_metrics(con, "CCLE"), c("auc", "log10_ic50"))
  expect_identical(dromas_available_metrics(con, "UMPDO1"), "log10_ic50")
  expect_identical(dromas_available_metrics(con, "CTRDB"), character(0))
  expect_error(dromas_available_metrics(con, "NOT_A_PROJECT"), "Unknown project")
})

test_that("dromas_resolve_table() maps group+metric to real tables", {
  skip_if_no_db()
  con <- dromas_connect(dromas_test_db())
  on.exit(dromas_disconnect(con), add = TRUE)

  expect_identical(dromas_resolve_table(con, "CCLE"), "CCLE_drug_auc")
  expect_identical(dromas_resolve_table(con, "CCLE", metric = "log10_ic50"),
                   "CCLE_drug_ic50_log10")
  err <- tryCatch(dromas_resolve_table(con, "UMPDO1", metric = "auc"),
                  error = function(e) conditionMessage(e))
  expect_true(grepl("available", err))
  expect_true(grepl("log10_ic50", err))
  expect_error(dromas_resolve_table(con, "CCLE", metric = "ic50"), "Unknown metric")
  expect_error(dromas_resolve_table(con, "CCLE", type = "genomic"), "Unsupported type")
})

test_that("dromas_metric_info() returns fixed metadata", {
  info <- dromas_metric_info("auc")
  expect_identical(info$name, "auc")
  expect_identical(info$label, "AUC")
  expect_identical(info$unit, "AUC (0-1)")
  expect_identical(info$direction, "lower_is_more_sensitive")
  expect_identical(info$transform, "identity")
  expect_identical(info$table_suffix, "_drug_auc")

  info <- dromas_metric_info("log10_ic50")
  expect_identical(info$name, "log10_ic50")
  expect_identical(info$label, "log10 IC50")
  expect_identical(info$unit, "log10(\u00b5M)")
  expect_identical(info$direction, "lower_is_more_sensitive")
  expect_identical(info$transform, "identity")
  expect_identical(info$table_suffix, "_drug_ic50_log10")

  expect_error(dromas_metric_info("viability"), "Unknown metric")
})

test_that("dromas_table_project() finds longest project prefix", {
  skip_if_no_db()
  con <- dromas_connect(dromas_test_db())
  on.exit(dromas_disconnect(con), add = TRUE)

  expect_identical(dromas_table_project(con, "CCLE_mRNA"), "CCLE")
  expect_identical(dromas_table_project(con, "GDSC2_drug_auc"), "GDSC2")
  expect_identical(dromas_table_project(con, "GSE280749_drug_auc"), "GSE280749")
  expect_identical(dromas_table_project(con, "foo_bar"), NA_character_)
})

test_that("dromas_project_info() returns projects metadata", {
  skip_if_no_db()
  con <- dromas_connect(dromas_test_db())
  on.exit(dromas_disconnect(con), add = TRUE)

  info <- dromas_project_info(con)
  expect_gte(nrow(info), 20)
  expect_identical(names(info), c("project_name", "dataset_type", "data_types",
                                  "sample_count", "drug_count"))
  expect_identical(info$project_name, sort(info$project_name))

  ccle <- dromas_project_info(con, project = "CCLE")
  expect_identical(nrow(ccle), 1L)
  expect_identical(ccle$dataset_type, "CellLine")

  expect_error(dromas_project_info(con, project = "NOT_A_PROJECT"), "Unknown project")
})

test_that("dromas_default_projects() excludes Overlay datasets (fixture db)", {
  tmp <- file.path(tempdir(), paste0("dromas_test_projects_",
                                     as.integer(Sys.time()), "_",
                                     paste0(sample(letters, 6), collapse = ""),
                                     ".sqlite"))
  on.exit(if (file.exists(tmp)) unlink(tmp), add = TRUE)
  con <- DBI::dbConnect(RSQLite::SQLite(), tmp)
  DBI::dbExecute(con, paste(
    "CREATE TABLE projects (",
    "  project_name TEXT, dataset_type TEXT, data_types TEXT,",
    "  sample_count REAL, drug_count REAL)"))
  DBI::dbExecute(con, paste(
    "INSERT INTO projects (project_name, dataset_type) VALUES",
    "  ('KEEP1', 'CellLine'),",
    "  ('KEEP2', 'PDO'),",
    "  ('DROPME', 'Overlay')"))
  DBI::dbDisconnect(con)
  # reconnect through the read-only helper
  con <- dromas_connect(tmp)
  on.exit(dromas_disconnect(con), add = TRUE)

  expect_identical(dromas_default_projects(con), c("KEEP1", "KEEP2"))
})

test_that("dromas_match_samples() pairs CCLE_mRNA with CCLE_drug_auc", {
  skip_if_no_db()
  con <- dromas_connect(dromas_test_db())
  on.exit(dromas_disconnect(con), add = TRUE)

  res <- dromas_match_samples(con, "CCLE_mRNA", "CCLE_drug_auc")
  expect_gte(nrow(res), 472)
  fields_a <- DBI::dbListFields(con, "CCLE_mRNA")
  fields_b <- DBI::dbListFields(con, "CCLE_drug_auc")
  expect_true(all(res$a %in% fields_a))
  expect_true(all(res$b %in% fields_b))
  expect_identical(anyDuplicated(res$a), 0L)
  expect_identical(anyDuplicated(res$b), 0L)
  expect_true("A549" %in% res$a)
  expect_true(all(res$match_type %in% c("name", "alias")))
  expect_identical(names(res), c("a", "b", "harmonized_id", "match_type"))
  # harmonized ids come from sample_anno, not just the column name
  expect_identical(res$harmonized_id[res$a == "A549"], "CVCL_0023")
})

test_that("dromas_match_samples() pairs GDSC_mRNA with GDSC2_drug_auc", {
  skip_if_no_db()
  con <- dromas_connect(dromas_test_db())
  on.exit(dromas_disconnect(con), add = TRUE)

  res <- dromas_match_samples(con, "GDSC_mRNA", "GDSC2_drug_auc")
  expect_gte(nrow(res), 801)
  expect_identical(anyDuplicated(res$a), 0L)
  expect_identical(anyDuplicated(res$b), 0L)
})

test_that("dromas_resolve_samples() resolves names, aliases and NULL", {
  skip_if_no_db()
  con <- dromas_connect(dromas_test_db())
  on.exit(dromas_disconnect(con), add = TRUE)

  expect_identical(dromas_resolve_samples(con, "CCLE_mRNA", c("A549", "MCF7")),
                   c("A549", "MCF7"))
  err <- tryCatch(dromas_resolve_samples(con, "CCLE_mRNA", c("A549", "NOT_A_CELL_LINE")),
                  error = function(e) conditionMessage(e))
  expect_true(grepl("Cannot resolve sample", err))
  expect_true(grepl("NOT_A_CELL_LINE", err))
  expect_gt(length(dromas_resolve_samples(con, "CCLE_mRNA", NULL)), 1000)
})

test_that("dromas_sample_aliases() returns a clean alias table", {
  skip_if_no_db()
  con <- dromas_connect(dromas_test_db())
  on.exit(dromas_disconnect(con), add = TRUE)

  al <- dromas_sample_aliases(con)
  expect_identical(names(al), c("alias", "harmonized"))
  expect_gte(nrow(al), 5000)
  expect_false(anyNA(al$alias))
  expect_false(anyNA(al$harmonized))
  expect_identical(anyDuplicated(al$alias), 0L)
  expect_true(all(nzchar(al$harmonized)))
})

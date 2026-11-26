test_that("drug catalog lists measured drugs with project and sample counts", {
  skip_if_no_db()
  con <- dromas_connect(dromas_test_db())
  on.exit(dromas_disconnect(con), add = TRUE)

  scoped <- dromas_api_drug_catalog(con, project = "CCLE", metric = "auc",
                                    query = "pacli", limit = 10)
  expect_identical(scoped$status, "ok")
  expect_identical(scoped$scope$project, "CCLE")
  expect_true(length(scoped$drugs) >= 1L)
  pac <- Filter(function(d) d$drug == "Paclitaxel", scoped$drugs)[[1]]
  expect_gt(pac$n_samples, 0L)
  expect_identical(pac$n_projects, 1L)

  all <- dromas_api_drug_catalog(con, query = "paclitaxel", limit = 50)
  pac_all <- Filter(function(d) d$drug == "Paclitaxel", all$drugs)[[1]]
  expect_gte(pac_all$n_projects, 2L)
})

test_that("drug catalog respects project and metric scope", {
  skip_if_no_db()
  con <- dromas_connect(dromas_test_db())
  on.exit(dromas_disconnect(con), add = TRUE)

  # Erlotinib is in both CCLE metrics; the two scopes report the same drug
  # but their table is metric specific.
  auc <- dromas_api_drug_catalog(con, project = "CCLE", metric = "auc",
                                 query = "erlotinib", limit = 10)
  ic <- dromas_api_drug_catalog(con, project = "CCLE", metric = "log10_ic50",
                                query = "erlotinib", limit = 10)
  expect_identical(auc$scope$metric, "auc")
  expect_identical(ic$scope$metric, "log10_ic50")
  expect_true("Erlotinib" %in% vapply(auc$drugs, function(d) d$drug, character(1)))
  expect_true("Erlotinib" %in% vapply(ic$drugs, function(d) d$drug, character(1)))

  expect_error(dromas_api_drug_catalog(con, project = "CCLE", metric = "nope"),
               "Unsupported metric")

  # The global scope follows the metric too: Sotorasib is measured only in
  # IC50 tables, so it must not surface while the metric is AUC.
  auc_only <- dromas_api_drug_catalog(con, metric = "auc", query = "sotorasib")
  ic50_only <- dromas_api_drug_catalog(con, metric = "log10_ic50",
                                       query = "sotorasib")
  expect_identical(auc_only$total, 0L)
  expect_gt(ic50_only$total, 0L)
  expect_true("Sotorasib" %in%
                vapply(ic50_only$drugs, function(d) d$drug, character(1)))
})

test_that("drug catalog can order an empty project scope by prevalence", {
  skip_if_no_db()
  con <- dromas_connect(dromas_test_db())
  on.exit(dromas_disconnect(con), add = TRUE)

  # An empty typeahead should suggest the drugs measured in the most samples,
  # not the alphabetically first ones.
  top <- dromas_api_drug_catalog(con, project = "CCLE", metric = "auc",
                                 limit = 8, sort = "prevalence")
  expect_identical(length(top$drugs), 8L)
  measured <- vapply(top$drugs, function(d) d$n_measured, integer(1))
  expect_true(all(diff(measured) <= 0L))
  names <- vapply(top$drugs, function(d) d$drug, character(1))
  alphabetical <- dromas_api_drug_catalog(con, project = "CCLE",
                                          metric = "auc", limit = 8)
  expect_false(identical(names, vapply(alphabetical$drugs,
                                       function(d) d$drug, character(1))))
  expect_true("Paclitaxel" %in% names)

  # A query is still a text search; prevalence must not override matches.
  filtered <- dromas_api_drug_catalog(con, project = "CCLE", metric = "auc",
                                      query = "pacli", limit = 8,
                                      sort = "prevalence")
  expect_identical(vapply(filtered$drugs, function(d) d$drug, character(1)),
                   "Paclitaxel")
})

test_that("event feature search can order an empty query by prevalence", {
  skip_if_no_db()
  con <- dromas_connect(dromas_test_db())
  on.exit(dromas_disconnect(con), add = TRUE)

  top <- dromas_api_features(con, "GDSC2", "mutation_gene", limit = 5,
                             sort = "prevalence")
  # TP53 is the most frequently mutated gene in the GDSC panel
  expect_identical(top$features[[1]], "TP53")
  # matrix features keep their alphabetical catalogue order
  mrna <- dromas_api_features(con, "CCLE", "mRNA", limit = 3,
                              sort = "prevalence")
  expect_identical(unlist(mrna$features), c("A1BG", "A1CF", "A2M"))
  # typing still ranks exact/prefix matches first
  typed <- dromas_api_features(con, "GDSC2", "mutation_gene", query = "BRAF",
                               limit = 5, sort = "prevalence")
  expect_identical(typed$features[[1]], "BRAF")
})

test_that("clinical feature search reports a catalogue total and pages", {
  skip_if_no_db()
  skip_if_no_ctrdb()
  con <- dromas_connect(dromas_test_db())
  ctrdb <- dromas_connect(dromas_ctrdb_db())
  on.exit({
    dromas_disconnect(con)
    dromas_disconnect(ctrdb)
  }, add = TRUE)

  first <- dromas_api_clinical_features(con, ctrdb, "Paclitaxel",
                                        limit = 5, offset = 0)
  second <- dromas_api_clinical_features(con, ctrdb, "Paclitaxel",
                                         limit = 5, offset = 5)
  expect_identical(first$status, "ok")
  expect_gt(first$total, 1000L)
  expect_identical(first$n, 5L)
  expect_false(any(unlist(first$features) %in% unlist(second$features)))

  hit <- dromas_api_clinical_features(con, ctrdb, "Paclitaxel",
                                      query = "CACNA1H", limit = 5)
  expect_identical(hit$features[[1]], "CACNA1H")
})

test_that("drug catalog can pool a selection of datasets", {
  skip_if_no_db()
  con <- dromas_connect(dromas_test_db())
  on.exit(dromas_disconnect(con), add = TRUE)

  pooled <- dromas_api_drug_catalog(con, projects = c("CCLE", "GDSC2"),
                                    metric = "auc", limit = 8)
  expect_identical(pooled$status, "ok")
  expect_identical(length(pooled$drugs), 8L)
  expect_identical(pooled$scope$projects, c("CCLE", "GDSC2"))
  n_projects <- vapply(pooled$drugs, function(d) d$n_projects, integer(1))
  expect_true(all(n_projects <= 2L))
  expect_true(all(diff(n_projects) <= 0L))
  expect_identical(pooled$total, as.integer(length(unique(unlist(lapply(
    c("CCLE", "GDSC2"), function(project) {
      vapply(dromas_api_drug_catalog(con, project = project, metric = "auc",
                                     limit = 500)$drugs,
             function(d) d$drug, character(1))
    }
  ))))))

  # a missing project is an error, not a silently smaller pool
  expect_error(dromas_api_drug_catalog(con, projects = c("CCLE", "nope")),
               "have no auc response table")
})

test_that("drug feature returns per-dataset response values and annotations", {
  skip_if_no_db()
  con <- dromas_connect(dromas_test_db())
  on.exit(dromas_disconnect(con), add = TRUE)

  res <- dromas_api_drug_feature(con, "Paclitaxel", metric = "auc",
                                 projects = c("CCLE", "GDSC2"))
  expect_identical(res$status, "ok")
  expect_identical(res$drug, "Paclitaxel")
  expect_identical(res$metric, "auc")
  expect_true(all(c("CCLE", "GDSC2") %in% vapply(res$datasets, function(d) d$project, character(1))))
  cc <- Filter(function(d) d$project == "CCLE", res$datasets)[[1]]
  expect_gt(cc$n_samples, 0L)
  expect_gt(cc$n_measured, 0L)
  expect_identical(length(cc$values), cc$n_samples)
  # annotation columns are present and match the sample names
  expect_true(all(c("sample", "value", "tumor_type", "model_type") %in% names(cc$values[[1]])))
  expect_true(any(nzchar(vapply(cc$values, function(v) v$tumor_type, character(1)))))
})

test_that("IC50 response values carry their detection-limit flag", {
  skip_if_no_db()
  con <- dromas_connect(dromas_test_db())
  on.exit(dromas_disconnect(con), add = TRUE)

  ic50 <- dromas_api_drug_feature(con, "Paclitaxel", metric = "log10_ic50")
  first <- ic50$datasets[[1]]
  expect_true(all(vapply(first$values, function(v) "censor" %in% names(v),
                         logical(1))))
  flags <- vapply(first$values, function(v) v$censor %in% c("none", "interp",
                                                            "right", "left",
                                                            "extrapolated_high",
                                                            "conflict", ""),
                  logical(1))
  expect_true(all(flags))
  # every value has an aligned flag, including the pinned bounds
  expect_true(any(vapply(first$values,
                         function(v) v$censor %in% c("right", "left"),
                         logical(1))))

  auc <- dromas_api_drug_feature(con, "Paclitaxel", metric = "auc")
  expect_false("censor" %in% names(auc$datasets[[1]]$values[[1]]))
})

test_that("drug feature accepts a drug name in any casing", {
  skip_if_no_db()
  con <- dromas_connect(dromas_test_db())
  on.exit(dromas_disconnect(con), add = TRUE)

  res <- dromas_api_drug_feature(con, "paclitaxel", metric = "auc",
                                 projects = "CCLE")
  expect_identical(res$status, "ok")
  expect_identical(res$drug, "Paclitaxel")
  expect_gt(res$n_datasets, 0L)
})

test_that("drug feature honours tumor type and model type filters", {
  skip_if_no_db()
  con <- dromas_connect(dromas_test_db())
  on.exit(dromas_disconnect(con), add = TRUE)

  res <- dromas_api_drug_feature(con, "Paclitaxel", metric = "auc",
                                 projects = "CCLE", tumor_type = "breast cancer")
  cc <- res$datasets[[1]]
  expect_gt(cc$n_samples, 0L)
  expect_true(all(tolower(vapply(cc$values, function(v) v$tumor_type, character(1))) == "breast cancer"))

  res2 <- dromas_api_drug_feature(con, "Paclitaxel", metric = "auc",
                                  projects = "CCLE", data_type = "PDX")
  expect_identical(res2$datasets, list())
})

test_that("drug feature rejects an unknown drug or metric", {
  skip_if_no_db()
  con <- dromas_connect(dromas_test_db())
  on.exit(dromas_disconnect(con), add = TRUE)

  expect_error(dromas_api_drug_feature(con, "NOT_A_DRUG_XYZ"),
               "No dataset measures")
  expect_error(dromas_api_drug_feature(con, "Paclitaxel", metric = "nope"),
               "Unsupported metric")
})

test_that("annotation search reaches the clinical columns of CTRDB samples", {
  skip_if_no_db()
  con <- dromas_connect(dromas_test_db())
  on.exit(dromas_disconnect(con), add = TRUE)

  # A CTRDB sample's useful facts are its cohort, its drug and its response;
  # none of them is a Cellosaurus ID or a subtype, so the generic search
  # columns would never match one.
  by_cohort <- dromas_api_annotations(con, "samples", project = "CTRDB",
                                      query = "GSE5122", limit = 5)
  expect_gt(by_cohort$total, 0L)
  expect_true(all(vapply(by_cohort$rows, function(r) r$PatientID, character(1))
                  == "GSE5122"))

  by_drug <- dromas_api_annotations(con, "samples", project = "CTRDB",
                                    query = "Tipifarnib", limit = 5)
  expect_gt(by_drug$total, 0L)
  expect_true(all(vapply(by_drug$rows, function(r) r$CliUsedDrug, character(1))
                  == "Tipifarnib"))

  # the search stays case-insensitive across every column
  expect_gt(dromas_api_annotations(con, "samples", project = "CTRDB",
                                   query = "tipifarnib", limit = 1)$total, 0L)
})

test_that("annotation tables can be searched and paged", {
  skip_if_no_db()
  con <- dromas_connect(dromas_test_db())
  on.exit(dromas_disconnect(con), add = TRUE)

  # Unfiltered browse: the "All datasets" default view must not trip DBI's
  # "Query does not require parameters" error on the placeholder-free SQL.
  unfiltered <- dromas_api_annotations(con, "samples", limit = 10)
  expect_identical(unfiltered$status, "ok")
  expect_gt(unfiltered$total, 0L)
  expect_identical(length(unfiltered$rows), 10L)

  samples <- dromas_api_annotations(con, "samples", project = "CCLE",
                                    query = "A549", limit = 10)
  expect_identical(samples$status, "ok")
  expect_gt(samples$total, 0L)
  expect_true(any(grepl("A549", vapply(samples$rows, function(r) r$SampleID, character(1)))))

  drugs <- dromas_api_annotations(con, "drugs", query = "paclitaxel", limit = 30)
  expect_gt(drugs$total, 0L)
  expect_true(all(grepl("paclitaxel", tolower(vapply(drugs$rows, function(r) r$DrugName, character(1))))))
  page2 <- dromas_api_annotations(con, "drugs", query = "paclitaxel",
                                  limit = 30, offset = 30)
  expect_identical(length(page2$rows), max(0L, min(30L, drugs$total - 30L)))
})

test_that("annotation tables sort by a whitelisted column and keep a stable default", {
  skip_if_no_db()
  con <- dromas_connect(dromas_test_db())
  on.exit(dromas_disconnect(con), add = TRUE)

  asc <- dromas_api_annotations(con, "samples", project = "CCLE",
                                order = "sample_id", limit = 40)
  ids <- vapply(asc$rows, function(row) row$SampleID, character(1))
  expect_identical(tolower(ids), sort(tolower(ids), method = "radix"))

  desc <- dromas_api_annotations(con, "samples", project = "CCLE",
                                 order = "sample_id", order_dir = "desc",
                                 limit = 40)
  desc_ids <- vapply(desc$rows, function(row) row$SampleID, character(1))
  expect_identical(tolower(desc_ids),
                   sort(tolower(desc_ids), decreasing = TRUE, method = "radix"))

  # Age is numeric and nulls stay at the end in both directions.
  ages <- dromas_api_annotations(con, "samples", project = "CCLE",
                                 order = "age", limit = 1000)
  age <- vapply(ages$rows, function(row) as.numeric(row$Age), numeric(1))
  expect_false(is.unsorted(age[!is.na(age)]))
  if (anyNA(age)) expect_true(all(is.na(tail(age, sum(is.na(age))))))

  drugs <- dromas_api_annotations(con, "drugs", order = "drug_name", limit = 40)
  drug_names <- vapply(drugs$rows, function(row) row$DrugName, character(1))
  expect_identical(tolower(drug_names),
                   sort(tolower(drug_names), method = "radix"))

  # The default order is a stable page order, not SQLite's natural order.
  first <- dromas_api_annotations(con, "samples", limit = 25)
  second <- dromas_api_annotations(con, "samples", limit = 25)
  expect_identical(first$rows, second$rows)

  expect_error(dromas_api_annotations(con, "samples", order = "nope"),
               "order")
  expect_error(dromas_api_annotations(con, "drugs", order = "sample_id"),
               "order")
  expect_error(dromas_api_annotations(con, "samples", order_dir = "sideways"),
               "arg")
})

test_that("feature catalog pages mRNA and sparse event features", {
  skip_if_no_db()
  con <- dromas_connect(dromas_test_db())
  on.exit(dromas_disconnect(con), add = TRUE)

  mrna <- dromas_api_feature_catalog(con, "CCLE", "mRNA", query = "TP53", limit = 5)
  expect_identical(mrna$status, "ok")
  expect_gte(mrna$total, 17L)
  expect_true("TP53" %in% unlist(mrna$features))
  expect_true(mrna$has_more)

  page <- dromas_api_feature_catalog(con, "CCLE", "mRNA", limit = 5, offset = 5)
  expect_identical(length(page$features), 5L)
  expect_true(page$has_more)

  event <- dromas_api_feature_catalog(con, "CCLE", "mutation_gene",
                                      query = "TP53", limit = 5)
  expect_true("TP53" %in% unlist(event$features))

  # The Browse all picker opens on the events that occur most often.
  event_top <- dromas_api_feature_catalog(con, "GDSC2", "mutation_gene",
                                          limit = 3, sort = "prevalence")
  expect_identical(event_top$features[[1]], "TP53")
})

test_that("feature catalog lists the requested gene-set collection", {
  skip_if_no_db()
  local_enrich_collection()
  collections <- dromas_geneset_collections()
  skip_if_not(nrow(collections) == 1L, "expected only the fixture collection")
  id <- collections$id[[1]]

  con <- dromas_connect(dromas_test_db())
  on.exit(dromas_disconnect(con), add = TRUE)

  res <- dromas_api_feature_catalog(con, "CCLE", "pathway",
                                    geneset_collection = id)
  expect_identical(res$status, "ok")
  expect_identical(res$table, paste0("geneset:", id))
  expect_setequal(unlist(res$features), c("SET_TOP", "SET_BOTTOM"))
  expect_identical(res$total, 2L)

  # Search stays inside the chosen collection.
  one <- dromas_api_feature_catalog(con, "CCLE", "pathway", query = "top",
                                    geneset_collection = id)
  expect_identical(unlist(one$features), "SET_TOP")
})

test_that("table preview resolves a project data type to rows", {
  skip_if_no_db()
  con <- dromas_connect(dromas_test_db())
  on.exit(dromas_disconnect(con), add = TRUE)

  res <- dromas_api_table_preview(con, "CCLE", "drug_auc", limit = 5)
  expect_identical(res$status, "ok")
  expect_identical(res$table, "CCLE_drug_auc")
  expect_identical(length(res$rows), 5L)
  expect_true("feature_id" %in% res$columns)

  # sparse long tables are disclosed rather than silently matrix-ized
  ev <- dromas_api_table_preview(con, "CCLE", "mutation_gene", limit = 5)
  expect_identical(ev$layout, "sparse")
  expect_true(nzchar(ev$note))
})

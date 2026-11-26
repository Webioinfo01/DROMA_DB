test_that("dromas_roc() returns a perfect curve for separable scores", {
  perfect <- dromas_roc(c(1, 2, 3), c(7, 8, 9))
  expect_equal(perfect$auc, 1)
  expect_identical(perfect$fpr[[1]], 0)
  expect_identical(perfect$tpr[[1]], 0)

  reversed <- dromas_roc(c(7, 8, 9), c(1, 2, 3)) # auto flips direction
  expect_equal(reversed$auc, 1)

  flat <- dromas_roc(c(5, 5), c(5, 5))
  expect_true(is.na(flat$auc) || (flat$auc >= 0 && flat$auc <= 1))
})

test_that("dromas_clinical_samples() finds Paclitaxel breast cohorts", {
  skip_if_no_db()
  con <- dromas_connect(dromas_test_db())
  on.exit(dromas_disconnect(con), add = TRUE)

  all_samples <- dromas_clinical_samples(con, "Paclitaxel")
  breast <- dromas_clinical_samples(con, "Paclitaxel",
                                    tumor_type = "breast cancer")
  expect_gt(nrow(all_samples), nrow(breast))
  expect_identical(sort(unique(breast$PatientID)),
                   c("GSE163882", "GSE194040"))
  expect_true(all(breast$Response %in% c("Response", "Non_response")))
})

test_that("dromas_clinical_samples() matches the whole drug name only", {
  skip_if_no_db()
  con <- dromas_connect(dromas_test_db())
  on.exit(dromas_disconnect(con), add = TRUE)

  # "nib" is a substring of seven CTRDB drugs (Imatinib, Tipifarnib,
  # ibrutinib, ...); pooling them as one drug is not a match.
  expect_error(dromas_clinical_samples(con, "nib"), "No CTRDB samples")
  lower <- dromas_clinical_samples(con, "paclitaxel")
  stored <- dromas_clinical_samples(con, "Paclitaxel")
  expect_equal(lower, stored)
})

test_that("analyzeClinicalDrugResponse() reproduces the manuscript gold standard", {
  skip_if_no_db()
  skip_if_no_ctrdb()
  con <- dromas_connect(dromas_test_db())
  ctrdb <- dromas_connect(dromas_ctrdb_db())
  on.exit({
    dromas_disconnect(con)
    dromas_disconnect(ctrdb)
  }, add = TRUE)

  res <- analyzeClinicalDrugResponse(
    con, ctrdb, "Paclitaxel", "CACNA1H", tumor_type = "breast cancer"
  )
  expect_identical(nrow(res$data), 2L)

  gse194040 <- res$data[res$data$cohort == "GSE194040", ]
  expect_lt(abs(gse194040$p_value - 0.002), 0.001)
  expect_lt(gse194040$effect_size, -0.3)
  # per-cohort AUC: discrimination in each cohort, independent of the other
  expect_gt(gse194040$auc, 0.6)
  expect_gt(res$data$auc[res$data$cohort == "GSE163882"], 0.5)

  # Per-cohort deltas are the manuscript's; the pooled interval uses the
  # validated rank variance now.  The 2026-11-26 depth normalisation changed
  # the RNA-seq branch (GSE163882 delta -0.135 -> -0.210); GSE194040 is
  # microarray and did not move.
  expect_lt(abs(res$meta$effect_size + 0.260), 0.01)
  expect_lt(res$meta$p_value, 0.001)
  expect_identical(res$meta$n_datasets, 2L)
  # headline discrimination: meta-pooled per-cohort AUC, not the raw pool.
  # The raw pool still partly ranks by cohort: the cohorts differ in both
  # response rate (36% vs 17%) and expression scale.
  expect_lt(abs(res$roc_auc - 0.627), 0.02)
  expect_identical(res$roc_auc, res$auc_meta$effect_size)
  expect_lt(abs(res$merged_roc_auc - 0.682), 0.01)
  expect_false(is.null(res$auc_meta$ci_lower))
  expect_null(res$plots)
})

test_that("analyzeClinicalDrugResponse() includes the ovarian cohort when unfiltered", {
  skip_if_no_db()
  skip_if_no_ctrdb()
  con <- dromas_connect(dromas_test_db())
  ctrdb <- dromas_connect(dromas_ctrdb_db())
  on.exit({
    dromas_disconnect(con)
    dromas_disconnect(ctrdb)
  }, add = TRUE)

  res <- analyzeClinicalDrugResponse(con, ctrdb, "Paclitaxel", "CACNA1H")
  expect_identical(nrow(res$data), 3L)
  expect_identical(res$meta$n_datasets, 3L)
  expect_true("GSE15622" %in% res$data$cohort)
})

test_that("batchFindClinicalSigResponse() screens several genes", {
  skip_if_no_db()
  skip_if_no_ctrdb()
  con <- dromas_connect(dromas_test_db())
  ctrdb <- dromas_connect(dromas_ctrdb_db())
  on.exit({
    dromas_disconnect(con)
    dromas_disconnect(ctrdb)
  }, add = TRUE)

  res <- batchFindClinicalSigResponse(
    con, ctrdb, c("CACNA1H", "TP53", "BRCA1"), "Paclitaxel",
    tumor_type = "breast cancer"
  )
  expect_identical(nrow(res), 3L)
  expect_true(all(c("feature_id", "effect_size", "p_value", "auc",
                    "n_cohorts", "direction", "q_value") %in% names(res)))
  cacna1h <- res[res$feature_id == "CACNA1H", ]
  expect_identical(cacna1h$n_cohorts, 2L)
  expect_identical(cacna1h$direction, "negative")
  expect_lt(cacna1h$p_value, 0.001)
  expect_gt(cacna1h$auc, 0.5)
  expect_lt(cacna1h$auc, 0.7)
})

test_that("clinical functions fail clearly without a drug match", {
  skip_if_no_db()
  con <- dromas_connect(dromas_test_db())
  on.exit(dromas_disconnect(con), add = TRUE)

  expect_error(dromas_clinical_samples(con, "NOT_A_DRUG"),
               "No CTRDB samples")
})

test_that("the CTRDB manifest covers every expression table", {
  skip_if_no_ctrdb()
  ctrdb <- dromas_connect(dromas_ctrdb_db())
  on.exit(dromas_disconnect(ctrdb), add = TRUE)

  manifest <- dromas_ctrdb_cohorts(ctrdb)
  # The file also carries its own provenance (ctrdb_meta, ctrdb_cohorts,
  # written by Input/scripts/ctrdb_log2.py); those are not cohorts.
  expression_tables <- setdiff(DBI::dbListTables(ctrdb),
                               c("ctrdb_meta", "ctrdb_cohorts"))
  expect_setequal(manifest$table_name, expression_tables)
  expect_true(all(manifest$present))
  expect_true(all(manifest$n_expression > 0L))
  # an unusable cohort has to say why
  expect_true(all(manifest$usable | nzchar(manifest$note)))
  expect_identical(sum(!manifest$usable), 1L)
})

test_that("every usable cohort comes back on the log2 scale", {
  skip_if_no_ctrdb()
  ctrdb <- dromas_connect(dromas_ctrdb_db())
  on.exit(dromas_disconnect(ctrdb), add = TRUE)

  manifest <- dromas_ctrdb_cohorts(ctrdb)
  for (i in which(manifest$usable)) {
    feature <- DBI::dbGetQuery(
      ctrdb,
      sprintf("SELECT feature_id FROM %s LIMIT 1",
              as.character(DBI::dbQuoteIdentifier(ctrdb, manifest$table_name[[i]])))
    )$feature_id[[1]]
    values <- dromas_load_patient_expression(ctrdb, manifest$cohort[[i]], feature)
    expect_gt(ncol(values), 0L)
    expect_gte(min(values, na.rm = TRUE), 0)
    expect_lt(max(values, na.rm = TRUE), 30)
  }
})

test_that("the manifest rule is fixed per cohort, not guessed per feature", {
  skip_if_no_ctrdb()
  ctrdb <- dromas_connect(dromas_ctrdb_db())
  on.exit(dromas_disconnect(ctrdb), add = TRUE)

  # A1CF in GSE163882 is low-expressed; under log2(CPM+1) its maximum is
  # 3.72, still below 4. The point is that the manifest rule applies to the
  # table, not to a per-feature guess: the old `max > 50` heuristic left this
  # gene on the count scale while other genes in the same table were logged.
  low <- dromas_load_patient_expression(ctrdb, "GSE163882", "A1CF")
  expect_lt(max(low), 4)
  expect_gt(max(low), 0)

  # The rule is a no-op on the log2 file: the stored values are returned
  # as they are, by both paths.
  raw <- dromas_load_patient_expression(ctrdb, "GSE163882", "A1CF",
                                        log_transform = FALSE)
  expect_identical(max(raw), unname(max(low)))
})

test_that("a degenerated cohort is refused instead of returning noise", {
  skip_if_no_ctrdb()
  ctrdb <- dromas_connect(dromas_ctrdb_db())
  on.exit(dromas_disconnect(ctrdb), add = TRUE)

  expect_error(dromas_load_patient_expression(ctrdb, "GSE59515", "ESR1"),
               "holds no usable signal")
})

test_that("ctrdb.sqlite stores every usable cohort on the log2 scale", {
  skip_if_no_ctrdb()
  ctrdb <- dromas_connect(dromas_ctrdb_db())
  on.exit(dromas_disconnect(ctrdb), add = TRUE)

  # The file is log2 by construction (Input/scripts/ctrdb_log2.py). The
  # read-time rule is therefore a no-op: the stored value is the analysed
  # value, which is what lets the database answer "is this logged?" alone.
  manifest <- dromas_ctrdb_cohorts(ctrdb)
  expect_true(all(manifest$log2_rule[manifest$usable] == "identity"))
  labels <- DROMAS:::.dromas_ctrdb_scale_label(
    manifest$source_scale[manifest$usable],
    manifest$applied_rule[manifest$usable]
  )
  expect_true(all(grepl("^log2", labels)))

  # and the values themselves agree: nothing left on the count scale
  for (i in which(manifest$usable)) {
    stored <- dromas_load_patient_expression(ctrdb, manifest$cohort[[i]],
                                             NULL, log_transform = FALSE)
    expect_gte(min(stored, na.rm = TRUE), 0)
    expect_lt(max(stored, na.rm = TRUE), 30)
  }
})

test_that("the file records where each cohort came from", {
  skip_if_no_ctrdb()
  ctrdb <- dromas_connect(dromas_ctrdb_db())
  on.exit(dromas_disconnect(ctrdb), add = TRUE)

  # The scale a cohort was stored on before conversion is provenance now:
  # it cannot be recovered from the values, so the file carries it.
  provenance <- DBI::dbReadTable(ctrdb, "ctrdb_cohorts")
  manifest <- dromas_ctrdb_cohorts(ctrdb)
  expect_setequal(provenance$table_name, manifest$table_name)
  # the 17 converted cohorts: 15 counts + 1 linear + 1 MAS5
  expect_identical(sum(provenance$converted), 17L)
  converted <- provenance[provenance$converted == 1L, ]
  tally <- table(converted$source_scale)
  expect_identical(names(tally), c("counts", "linear", "mas5"))
  expect_identical(unname(as.integer(tally)), c(15L, 1L, 1L))
  # log2cpm1, log2p1 and log2clamp1 are the rules that were applied
  expect_setequal(provenance$applied_rule[provenance$converted == 1L],
                  c("log2cpm1", "log2p1", "log2clamp1"))
  expect_true(all(provenance$log2_rule == "identity"))
  # the manifest repeats the same facts, so the two cannot drift apart
  m <- manifest[match(provenance$table_name, manifest$table_name), ]
  expect_identical(m$source_scale, provenance$source_scale)
  expect_identical(m$applied_rule, provenance$applied_rule)

  meta <- DBI::dbReadTable(ctrdb, "ctrdb_meta")
  expect_identical(meta$value[meta$key == "expression_scale"], "log2")
  expect_identical(meta$value[meta$key == "rna_seq_normalization"],
                   "log2(CPM+1)")
})

test_that("dromas_ctrdb_cohort_info() states one row of facts per cohort", {
  skip_if_no_ctrdb()
  con <- dromas_connect(dromas_test_db())
  ctrdb <- dromas_connect(dromas_ctrdb_db())
  on.exit({
    dromas_disconnect(con)
    dromas_disconnect(ctrdb)
  }, add = TRUE)

  info <- dromas_ctrdb_cohort_info(con, ctrdb)
  expect_identical(nrow(info), 46L)
  expect_identical(sum(info$usable), 45L)

  # The totals as measured 2026-11-24, so the web inventory and Table 2
  # cannot drift away from the databases.
  expect_identical(sum(info$samples), 2383L)
  expect_identical(sum(info$labelled), 2745L)
  expect_identical(sum(info$matched), 2383L)
  expect_identical(sum(info$responders), 997L)
  expect_identical(sum(info$non_responders), 1386L)
  expect_identical(length(unique(unlist(strsplit(
    info$tumor_type, "; ", fixed = TRUE)))), 11L)

  # every expression column matches exactly one response record today, but
  # labelled can exceed samples: a cohort's batches were only partly imported
  expect_true(all(info$matched == info$samples))
  expect_true(all(info$matched <= info$labelled))
  expect_identical(sum(info$labelled > info$samples), 10L)

  row <- function(id) info[info$cohort == id, , drop = FALSE]
  gse9782 <- row("GSE9782")
  expect_identical(gse9782$samples, 338L)
  expect_identical(gse9782$labelled, 478L)
  expect_identical(gse9782$responders, 170L)
  expect_identical(gse9782$non_responders, 168L)
  expect_identical(gse9782$drugs, "Bortezomib, Dexamethasone")

  # the scale label names the measure the way log2(TPM+1) does, so both
  # databases speak the same vocabulary
  expect_identical(row("TCGA_PAAD")$scale, "log2(CPM+1)")
  expect_identical(row("GSE5122")$scale, "log2(intensity+1)")
  expect_identical(row("GSE9782")$scale, "log2(max(MAS5,1))")
  expect_identical(row("E-MEXP-433")$scale, "log2 microarray")
  expect_identical(row("GSE59515")$scale, "constant")
  expect_false(row("GSE59515")$usable)
  expect_identical(row("GSE59515")$drugs, "Letrozole")

  # a scale the vocabulary does not know is refused, never guessed
  expect_error(DROMAS:::.dromas_ctrdb_scale_label("tpm", "log2p1"),
               "not in the vocabulary")
})

test_that("dromas_ctrdb_cohort_info() keeps the manifest's provenance", {
  skip_if_no_ctrdb()
  con <- dromas_connect(dromas_test_db())
  ctrdb <- dromas_connect(dromas_ctrdb_db())
  on.exit({
    dromas_disconnect(con)
    dromas_disconnect(ctrdb)
  }, add = TRUE)

  info <- dromas_ctrdb_cohort_info(con, ctrdb)
  manifest <- dromas_ctrdb_cohorts(ctrdb)
  m <- manifest[match(info$table_name, manifest$table_name), ]
  expect_identical(info$source_scale, m$source_scale)
  expect_identical(info$applied_rule, m$applied_rule)
  expect_identical(info$note, ifelse(is.na(m$note), "", m$note))
  # the 15 count cohorts carry their processing in the label
  counts <- info[info$source_scale == "counts", ]
  expect_identical(nrow(counts), 15L)
  expect_true(all(counts$scale == "log2(CPM+1)"))
})

test_that("dromas_ctrdb_matrix() mirrors dromas_load_matrix()", {
  skip_if_no_ctrdb()
  ctrdb <- dromas_connect(dromas_ctrdb_db())
  on.exit(dromas_disconnect(ctrdb), add = TRUE)

  mat <- dromas_ctrdb_matrix(ctrdb, "GSE194040", c("ESR1", "ERBB2"))
  expect_identical(dim(mat), c(2L, 179L))
  expect_setequal(rownames(mat), c("ESR1", "ERBB2"))
  expect_true(all(is.finite(mat)))
})

test_that("the sample ledger reports cohorts that lost labelled samples", {
  skip_if_no_db()
  skip_if_no_ctrdb()
  con <- dromas_connect(dromas_test_db())
  ctrdb <- dromas_connect(dromas_ctrdb_db())
  on.exit({
    dromas_disconnect(con)
    dromas_disconnect(ctrdb)
  }, add = TRUE)

  # Imatinib: E-MEXP-433 and GSE2535 carry more labels than the imported
  # expression batches cover. Both still enter the meta (n_datasets = 3); the
  # ledger records them as "partial", while GSE14671 (59/59) stays absent.
  res <- analyzeClinicalDrugResponse(con, ctrdb, "Imatinib", "ESR1")
  expect_identical(nrow(res$data), 3L)
  expect_identical(res$meta$n_datasets, 3L)
  expect_identical(res$sample_ledger$cohort, c("E-MEXP-433", "GSE2535"))
  expect_identical(res$sample_ledger$status, c("partial", "partial"))
  expect_false("GSE14671" %in% res$sample_ledger$cohort)

  # Letrozole: the degenerate cohort is excluded outright and recorded.
  res2 <- analyzeClinicalDrugResponse(con, ctrdb, "Letrozole", "ESR1")
  expect_identical(nrow(res2$data), 1L)
  expect_identical(res2$sample_ledger$cohort, "GSE59515")
  expect_identical(res2$sample_ledger$status, "excluded")
  expect_match(res2$sample_ledger$reason, "no usable expression")
  # single cohort: meta degenerates, AUC is that cohort's own
  expect_identical(res2$auc_meta$method, "single")
  expect_identical(res2$roc_auc, res2$data$auc[[1]])
})

test_that("clinical plots split into pooled and per-cohort views", {
  skip_if_no_db()
  skip_if_no_ctrdb()
  con <- dromas_connect(dromas_test_db())
  ctrdb <- dromas_connect(dromas_ctrdb_db())
  on.exit({
    dromas_disconnect(con)
    dromas_disconnect(ctrdb)
  }, add = TRUE)

  res <- analyzeClinicalDrugResponse(con, ctrdb, "Imatinib", "ESR1")
  expect_s3_class(plotClinicalAucForest(res), "ggplot")
  expect_s3_class(plotClinicalCohorts(res), "ggplot")
  # per-cohort panel data: one row per analysed sample, cohort-tagged
  expect_identical(nrow(res$cohort_values), sum(res$data$n_samples))
  expect_setequal(unique(res$cohort_values$cohort), res$data$cohort)

  # a single-cohort result still renders both views
  one <- analyzeClinicalDrugResponse(con, ctrdb, "Letrozole", "ESR1")
  expect_s3_class(plotClinicalAucForest(one), "ggplot")
  expect_s3_class(plotClinicalCohorts(one), "ggplot")
})

test_that("dromas_meta_auc() pools on the logit scale", {
  stats <- data.frame(
    study = c("A", "B", "C"),
    auc = c(0.60, 0.70, 0.65),
    n1 = c(20L, 30L, 25L),
    n0 = c(40L, 50L, 45L),
    stringsAsFactors = FALSE
  )
  m <- dromas_meta_auc(stats)
  expect_identical(m$n_datasets, 3L)
  expect_identical(m$method, "logit_auc_reml_hk")
  # pooled AUC inside the range of the inputs
  expect_gte(m$effect_size, min(stats$auc) - 0.01)
  expect_lte(m$effect_size, max(stats$auc) + 0.01)
  expect_gt(m$ci_lower, 0)
  expect_lt(m$ci_upper, 1)

  # single cohort: reported as-is with a Wald CI
  s <- dromas_meta_auc(stats[1, , drop = FALSE])
  expect_identical(s$method, "single")
  expect_equal(s$effect_size, 0.60)

  # AUC near 0/1 must not blow up the logit
  extreme <- dromas_meta_auc(data.frame(
    study = c("A", "B"), auc = c(1, 0.9), n1 = c(10L, 10L), n0 = c(10L, 10L)
  ))
  expect_true(is.finite(extreme$effect_size))
  expect_gt(extreme$effect_size, 0.8)
})

# The scale every omics table is stored on, as one lookup next to the loaders.
#
# The facts below were measured against Input/droma.sqlite on 2026-11-24; the
# tests pin both the declared scale and the value range that justifies it, so
# the table cannot drift away from the data the way prose once did.

test_that("dromas_feature_scale() names the scale of every stored table", {
  # log2(TPM+1): the cell-line and most patient-derived mRNA tables
  for (t in c("CCLE_mRNA", "GDSC_mRNA", "Xeva_mRNA", "cmp_pdo_mRNA", "UMPDO2_mRNA")) {
    expect_identical(dromas_feature_scale(t)$scale, "log2(TPM+1)", label = t)
  }
  # microarray: already log2, but not TPM. No inner brackets: the web and
  # Table 1 both print the scale inside brackets, so "log2 (microarray)"
  # would nest one pair inside another.
  expect_identical(dromas_feature_scale("NCI60_mRNA")$scale, "log2 microarray")
  expect_identical(dromas_feature_scale("Tavor_mRNA")$scale, "log2 microarray")

  # z-score tables: the suffix is what marks them, and they are irreversible
  for (t in c("LICOB_mRNA_zscore", "HKUPDO_mRNA_zscore", "LICOB_meth_zscore",
              "CCLE_proteinrppa_zscore", "LICOB_proteinms_zscore")) {
    expect_identical(dromas_feature_scale(t)$scale, "z-score", label = t)
  }
  # a 0-1 fraction, not a z-score and not log anything
  expect_identical(dromas_feature_scale("CCLE_meth")$scale, "0-1 fraction")

  # every CNV table shares one scale, including Xeva (log2(CN/2), not copies)
  for (t in c("CCLE_cnv", "GDSC_cnv", "gCSI_cnv", "LICOB_cnv", "UMPDO2_cnv", "Xeva_cnv")) {
    expect_identical(dromas_feature_scale(t)$scale, "log2 ratio", label = t)
  }

  # event lists carry categories, not numbers
  for (t in c("CCLE_mutation_gene", "CCLE_mutation_site", "HKUPDO_fusion")) {
    expect_identical(dromas_feature_scale(t)$scale, "categorical", label = t)
  }
})

test_that("dromas_feature_scale() splits the name and says what it came from", {
  s <- dromas_feature_scale("LICOB_meth_zscore")
  expect_identical(s$project, "LICOB")
  expect_identical(s$feature_type, "meth")
  expect_identical(s$table, "LICOB_meth_zscore")
  expect_identical(dromas_feature_scale("Xeva_cnv")$project, "Xeva")
})

test_that("dromas_feature_scale() says whether a scale can be undone", {
  # A log can be inverted; a z-score cannot, so the two must not be pooled.
  expect_true(dromas_feature_scale("CCLE_mRNA")$reversible)
  expect_false(dromas_feature_scale("LICOB_mRNA_zscore")$reversible)
  expect_false(dromas_feature_scale("CCLE_meth")$reversible)  # beta: 0/1 saturate
  expect_true(dromas_feature_scale("CCLE_cnv")$reversible)
  expect_true(dromas_feature_scale("CCLE_mutation_gene")$reversible)
})

test_that("dromas_feature_scale() refuses what it does not know", {
  expect_error(dromas_feature_scale("CCLE_genomic"), "Unknown feature type")
  # a drug table is a metric, not a feature scale: that is dromas_metric_info()
  expect_error(dromas_feature_scale("CCLE_drug_auc"), "Unknown feature type")
  expect_error(dromas_feature_scale("sample_anno"), "Unknown feature type")
})

test_that("the declared scales match the values in the database", {
  skip_if_no_db()
  con <- dromas_connect(dromas_test_db())
  on.exit(dromas_disconnect(con), add = TRUE)

  range_of <- function(table) {
    vals <- as.numeric(dromas_load_matrix(con, table))
    range(vals[is.finite(vals)])
  }
  # log2(TPM+1) of a real matrix sits in [0, ~20]. CCLE_mRNA is 200 MB, so
  # it is loaded once for both bounds, not once per expect_().
  ccle <- range_of("CCLE_mRNA")
  expect_gte(ccle[[1]], 0)
  expect_lte(ccle[[2]], 30)
  expect_lte(range_of("cmp_pdo_mRNA")[[2]], 30)
  # a 0-1 fraction stays inside [0, 1]
  expect_gte(range_of("CCLE_meth")[[1]], 0)
  expect_lte(range_of("CCLE_meth")[[2]], 1)
  # a z-score table is continuous and spends about half its mass below zero
  z <- as.numeric(dromas_load_matrix(con, "LICOB_mRNA_zscore"))
  expect_gt(sum(z < 0, na.rm = TRUE) / sum(!is.na(z)), 0.3)
})

test_that("HKUPDO mRNA is disclosed as mostly zero, not passed off as a z-score", {
  skip_if_no_db()
  con <- dromas_connect(dromas_test_db())
  on.exit(dromas_disconnect(con), add = TRUE)

  # Measured 2026-11-24: 95.1% of the 511,758 cells are exactly 0, and the
  # whole table holds only 7,046 distinct values (0.9% of the cells share
  # the single value -9.96578). A continuous z-score cannot look like this.
  # Each row still has mean ~0 and sd ~1, which is why the earlier check that
  # renamed the table to _zscore passed. Rank statistics here are dominated
  # by ties, so the scale table says so.
  s <- dromas_feature_scale("HKUPDO_mRNA_zscore")
  expect_identical(s$scale, "z-score")
  expect_match(s$note, "95% of its values are exactly 0")
  expect_false(s$reversible)

  vals <- as.numeric(dromas_load_matrix(con, "HKUPDO_mRNA_zscore"))
  share_zero <- mean(vals[!is.na(vals)] == 0)
  expect_gt(share_zero, 0.9)
  # keep the note honest if the table is ever rebuilt
  expect_identical(sprintf("%.0f%%", round(100 * share_zero)), "95%")
  expect_lt(length(unique(vals[!is.na(vals)])), 10000)
})

test_that("dromas_api_projects() carries the scale of every feature type", {
  skip_if_no_db()
  con <- dromas_connect(dromas_test_db())
  on.exit(dromas_disconnect(con), add = TRUE)

  res <- dromas_api_projects(con)
  by <- function(name) Filter(function(p) p$project_name == name, res$projects)[[1]]

  cc <- by("CCLE")
  expect_identical(cc$feature_scales$mRNA, "log2(TPM+1)")
  expect_identical(cc$feature_scales$meth, "0-1 fraction")
  expect_identical(cc$feature_scales$cnv, "log2 ratio")
  expect_identical(cc$feature_scales$proteinms, "z-score")
  # sparse event types are listed too: the browse table shows both columns
  expect_identical(cc$feature_scales$mutation_gene, "categorical")

  expect_identical(by("LICOB")$feature_scales$mRNA, "z-score")
  expect_identical(by("NCI60")$feature_scales$mRNA, "log2 microarray")

  # a project with no omics of its own has an empty map, not an error
  expect_length(by("CTRP1")$feature_scales, 0L)

  # Without a CTRDB connection the clinical row cannot describe its cohorts
  expect_length(by("CTRDB")$feature_scales, 0L)
})

test_that("dromas_api_projects() summarises the CTRDB cohort scales when given ctrdb", {
  skip_if_no_db()
  skip_if_no_ctrdb()
  con <- dromas_connect(dromas_test_db())
  ctrdb <- dromas_connect(dromas_ctrdb_db())
  on.exit({
    dromas_disconnect(con)
    dromas_disconnect(ctrdb)
  }, add = TRUE)

  res <- dromas_api_projects(con, ctrdb = ctrdb)
  row <- Filter(function(p) p$project_name == "CTRDB", res$projects)[[1]]

  # 45 usable cohorts are stored as log2, from three source scales
  expect_identical(row$feature_scales$mRNA, "log2")
  tally <- row$ctrdb_scales
  expect_identical(tally$stored, "log2")
  # counts only the usable cohorts, so it adds up to 45
  expect_identical(tally$source, list(counts = 15L, linear = 1L, log2 = 28L, mas5 = 1L))
  expect_identical(sum(unlist(tally$source)), sum(dromas_ctrdb_cohorts(ctrdb)$usable))
  # the one cohort that is not usable is named, so a reader can see it is
  # in the database on purpose and is not analysed
  expect_identical(unlist(tally$unusable), "GSE59515")
  # the note explains only what the other fields do not: why that cohort is
  # kept but not used. It must not repeat "the file is log2" -- `stored`
  # already says so, and the web cell prints both.
  expect_match(tally$note, "constant")
  expect_false(grepl("every usable cohort", tally$note, fixed = TRUE))

  # other projects are unaffected by the extra connection
  cc <- Filter(function(p) p$project_name == "CCLE", res$projects)[[1]]
  expect_identical(cc$feature_scales$mRNA, "log2(TPM+1)")
  expect_null(cc$ctrdb_scales)

  # the CTRDB row carries one entry per cohort, so the web can list the
  # cohorts alongside the model datasets from the same response
  expect_identical(length(row$cohorts), 46L)
  expect_identical(sum(vapply(row$cohorts, `[[`, TRUE, "usable")), 45L)
  first <- row$cohorts[[1]]
  expect_true(all(c("cohort", "tumor_type", "drugs", "samples", "labelled",
                    "responders", "non_responders", "scale", "usable")
                  %in% names(first)))
  gse9782 <- Filter(function(c) c$cohort == "GSE9782", row$cohorts)[[1]]
  expect_identical(gse9782$scale, "log2(max(MAS5,1))")
  expect_identical(gse9782$labelled, 478L)
})

# The three screening hot paths (batchFindSignificantFeatures, batchScreen and
# the per-combination statistics behind batchScreenAdvanced /
# analyzeDrugOmicCross) compute their Spearman statistics through
# .dromas_spearman_rows(). This file pins them to the route the engine used
# before that function existed — cor() for rho plus .dromas_any_ties() for the
# p-value branch — on real screens, value for value, p-values included.

# What the hot paths reported before: rho from cor(), the tie flag from the
# per-row R test, the p-value from the shared helper.
reference_stats <- function(sub, anchor) {
  ok <- is.finite(anchor)
  sub <- sub[, ok, drop = FALSE]
  anchor <- anchor[ok]
  sub[!is.finite(sub)] <- NA
  n <- rowSums(!is.na(sub))
  keep <- n >= 3L & n > 2L
  rho <- suppressWarnings(as.numeric(stats::cor(
    t(sub[keep, , drop = FALSE]), anchor, method = "spearman",
    use = "pairwise.complete.obs"
  )))
  n <- n[keep]
  sub <- sub[keep, , drop = FALSE]
  keep <- is.finite(rho)
  rho <- rho[keep]
  n <- n[keep]
  data.frame(
    feature_id = rownames(sub)[keep],
    effect = rho,
    p = DROMAS:::.dromas_spearman_p(rho, n, DROMAS:::.dromas_any_ties(sub[keep, , drop = FALSE], anchor)),
    n = as.integer(n),
    stringsAsFactors = FALSE
  )
}

expect_same_screen <- function(got, ref, min_rows = 18000L) {
  got <- got[order(got$feature_id), , drop = FALSE]
  ref <- ref[order(ref$feature_id), , drop = FALSE]
  expect_identical(got$feature_id, ref$feature_id)
  # the comparison covered the whole screen, not a handful of survivors
  expect_gte(nrow(ref), min_rows)
  expect_equal(got$effect, ref$effect, tolerance = 1e-12)
  expect_identical(got$n, ref$n)
  # the p-value inherits rho: 1e-12 on rho moves p by at most ~1e-12 relative
  expect_equal(got$p, ref$p, tolerance = 1e-10)
}

test_that("the per-combination statistics equal cor() + the R tie test", {
  skip_if_no_db()
  con <- dromas_connect(dromas_test_db())
  on.exit(dromas_disconnect(con), add = TRUE)
  setup <- DROMAS:::.dromas_cross_setup(
    con, "features", "CCLE", "CCLE", "Paclitaxel", feature_type = "mRNA",
    metric = "auc", min_samples = 3L
  )
  combo <- Filter(function(c) is.null(c$problem), setup$combos)[[1]]
  pairs <- DROMAS:::.dromas_combo_pairs(setup, combo)
  got <- DROMAS:::.dromas_cross_combo_stats(setup, combo)
  expect_same_screen(
    got[, c("feature_id", "effect", "p", "n")],
    reference_stats(pairs$sub, pairs$anchor_values)
  )
})

test_that("batchFindSignificantFeatures() equals cor() + the R tie test", {
  skip_if_no_db()
  con <- dromas_connect(dromas_test_db())
  on.exit(dromas_disconnect(con), add = TRUE)
  res <- batchFindSignificantFeatures(con, "CCLE", "Paclitaxel", metric = "auc")
  # rebuild the screened matrix exactly as the function does
  tab <- dromas_matrix_table(con, "CCLE", "mRNA")
  drug_tab <- DROMAS:::dromas_resolve_table(con, "CCLE", type = "drug", metric = "auc")
  matched <- DROMAS:::dromas_match_samples(con, tab, drug_tab)
  mat <- dromas_load_matrix(con, tab, samples = matched$a)
  y <- DROMAS:::dromas_load_drug(con, "CCLE", "Paclitaxel", metric = "auc")[matched$b]
  keep <- is.finite(y)
  ref <- reference_stats(mat[, keep, drop = FALSE], y[keep])
  expect_same_screen(
    data.frame(feature_id = res$data$feature_id, effect = res$data$effect_size,
               p = res$data$p_value, n = res$data$n_samples),
    ref
  )
})

test_that("batchScreen() equals cor() + the R tie test in both directions", {
  skip_if_no_db()
  con <- dromas_connect(dromas_test_db())
  on.exit(dromas_disconnect(con), add = TRUE)
  for (direction in c("features", "drugs")) {
    args <- if (identical(direction, "features")) {
      list(drug = "Paclitaxel")
    } else {
      list(feature = "CACNA1H")
    }
    res <- do.call(batchScreen, c(list(
      con, direction = direction, drug_project = "CCLE", omics_project = "CCLE",
      feature_type = "mRNA", metric = "auc"
    ), args))
    tab <- dromas_matrix_table(con, "CCLE", "mRNA")
    drug_tab <- DROMAS:::dromas_resolve_table(con, "CCLE", type = "drug", metric = "auc")
    matched <- DROMAS:::dromas_match_samples(con, tab, drug_tab)
    if (identical(direction, "features")) {
      screen <- dromas_load_matrix(con, tab, samples = matched$a)
      anchor <- DROMAS:::dromas_load_drug(
        con, "CCLE", "Paclitaxel", metric = "auc", samples = matched$b
      )
    } else {
      drug_mat <- dromas_load_matrix(con, drug_tab, samples = matched$b)
      screen <- drug_mat
      am <- dromas_load_matrix(con, tab, features = "CACNA1H", samples = matched$a)
      anchor <- as.numeric(am[1, ])
    }
    ref <- reference_stats(screen, unname(anchor))
    # the hot path is the feature direction (18,881 rows); the drug direction
    # screens the 24 CCLE drugs and covers the opposite orientation
    expect_same_screen(
      data.frame(feature_id = res$data$feature_id, effect = res$data$effect_size,
                 p = res$data$p_value, n = res$data$n_samples),
      ref,
      min_rows = if (identical(direction, "features")) 18000L else 20L
    )
  }
})

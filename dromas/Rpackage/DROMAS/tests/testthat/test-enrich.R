# Enrichment engine: ranking statistic, ORA universe, GSEA direction.

test_that("dromas_gsea_rank orders by signed significance and drops junk", {
  filler <- data.frame(
    feature_id = paste0("F", 1:10), effect_size = 0.1, p_value = 0.2
  )
  rank <- dromas_gsea_rank(rbind(data.frame(
    feature_id = c("A", "B", "C", "D", "junk", ""),
    effect_size = c(0.8, -0.8, 0.3, 0.3, NA, 0.1),
    p_value = c(1e-9, 1e-9, 1e-3, 1e-4, 0.01, 0.01)
  ), filler))
  expect_false(any(c("junk", "") %in% names(rank)))
  # Descending: positive end first, negative end last; equal scores keep the
  # stronger association first (D has p = 1e-4, C has p = 1e-3).
  expect_equal(names(rank)[1:3], c("A", "D", "C"))
  expect_equal(names(rank)[length(rank)], "B")
  expect_equal(unname(rank[["A"]]), 9)
  expect_equal(unname(rank[["B"]]), -9)
  expect_gt(rank[["D"]], rank[["C"]])
})

test_that("dromas_gsea_rank requires usable input", {
  expect_error(dromas_gsea_rank(data.frame(a = 1)), "ranking needs columns")
  small <- data.frame(feature_id = letters[1:5], effect_size = 1, p_value = 0.1)
  expect_error(dromas_gsea_rank(small), "fewer than 10")
})

test_that("GSEA reports the ranking's two ends with opposite signs", {
  skip_if_not_installed("clusterProfiler")
  genes <- local_enrich_collection()
  res <- dromas_enrich_gsea(local_ranking(genes), "test.v1.0")
  row <- setNames(res$data$nes, res$data$set)
  expect_gt(row[["SET_TOP"]], 0)
  expect_lt(row[["SET_BOTTOM"]], 0)
  expect_true(all(res$data$p_adjust < 0.05))
  expect_equal(res$meta$rank_statistic, "sign(rho) * -log10(p)")
  expect_equal(res$meta$n_ranked, 60L)
})

test_that("ORA uses the screen universe when one is given", {
  skip_if_not_installed("clusterProfiler")
  genes <- local_enrich_collection()
  res <- dromas_enrich_ora(genes$top, "test.v1.0",
                           universe = c(genes$top, paste0("N", 1:80)))
  expect_equal(res$meta$universe_source, "screen")
  expect_equal(res$meta$n_universe, 100L)
  expect_equal(res$data$n_overlap[res$data$set == "SET_TOP"], 20L)
  # clusterProfiler only reports sets with at least one overlapping gene
  expect_false("SET_BOTTOM" %in% res$data$set)
})

test_that("ORA falls back to the collection as universe and says so", {
  skip_if_not_installed("clusterProfiler")
  genes <- local_enrich_collection()
  res <- dromas_enrich_ora(head(genes$top, 5), "test.v1.0")
  expect_equal(res$meta$universe_source, "collection")
  expect_equal(res$meta$n_universe, 40L)
  expect_equal(res$meta$n_genes, 5L)
})

test_that("ORA rejects empty or out-of-universe input", {
  skip_if_not_installed("clusterProfiler")
  local_enrich_collection()
  expect_error(dromas_enrich_ora(character(0), "test.v1.0"), "no genes")
  expect_error(dromas_enrich_ora(c("A1", "ZZZ"), "test.v1.0",
                                 universe = paste0("N", 1:50)),
               "fewer than 3 genes")
})

test_that("dromas_enrich derives ORA hits from the thresholds", {
  skip_if_not_installed("clusterProfiler")
  genes <- local_enrich_collection()
  ranking <- local_ranking(genes)
  both <- dromas_enrich(ranking, collection = "test.v1.0",
                        p_threshold = 0.05, effect_threshold = 0.2)
  expect_true(all(c("ora", "gsea") %in% names(both)))
  # 20 top + 20 bottom pass both thresholds
  expect_equal(both$ora$meta$n_genes, 40L)
  expect_equal(both$ora$meta$universe_source, "screen")
  expect_equal(both$ora$meta$n_universe, 60L)
  only <- dromas_enrich(ranking, genes = genes$top, collection = "test.v1.0",
                        method = "ora")
  expect_null(only$gsea)
  expect_equal(only$ora$meta$n_genes, 20L)
})

test_that("dromas_enrich refuses GSEA without a ranking", {
  expect_error(dromas_enrich(collection = "x", method = "gsea"),
               "needs the full ranking")
  expect_error(dromas_enrich(collection = "x"), "give a screen ranking")
})

test_that("enrichment plots return ggplot objects", {
  skip_if_not_installed("clusterProfiler")
  genes <- local_enrich_collection()
  gsea <- dromas_enrich_gsea(local_ranking(genes), "test.v1.0")
  ora <- dromas_enrich_ora(genes$top, "test.v1.0")
  expect_s3_class(plotEnrichGsea(gsea), "ggplot")
  expect_s3_class(plotEnrichOra(ora), "ggplot")
  empty <- list(data = gsea$data[0, ])
  expect_s3_class(plotEnrichGsea(empty), "ggplot")
})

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

test_that("ORA splits hits by effect sign", {
  skip_if_not_installed("clusterProfiler")
  genes <- local_enrich_collection()
  ranking <- local_ranking(genes)

  up <- dromas_enrich(ranking, collection = "test.v1.0", method = "ora",
                      ora_direction = "positive",
                      p_threshold = 0.05, effect_threshold = 0.2)
  expect_true(all(up$ora$data$direction == "positive"))
  expect_equal(up$ora$meta$n_genes, 20L)
  expect_equal(up$ora$meta$n_genes_positive, 20L)
  expect_equal(up$ora$meta$n_genes_negative, 20L)
  expect_equal(up$ora$meta$p_adjust_scope, "within_direction")
  expect_equal(up$ora$data$n_overlap[up$ora$data$set == "SET_TOP"], 20L)
  expect_false("SET_BOTTOM" %in% up$ora$data$set)

  down <- dromas_enrich(ranking, collection = "test.v1.0", method = "ora",
                        ora_direction = "negative",
                        p_threshold = 0.05, effect_threshold = 0.2)
  expect_true(all(down$ora$data$direction == "negative"))
  expect_equal(down$ora$data$n_overlap[down$ora$data$set == "SET_BOTTOM"], 20L)
  expect_false("SET_TOP" %in% down$ora$data$set)
})

test_that("ORA both directions keeps one BH family per direction", {
  skip_if_not_installed("clusterProfiler")
  genes <- local_enrich_collection()
  ranking <- local_ranking(genes)
  both <- dromas_enrich(ranking, collection = "test.v1.0", method = "ora",
                        ora_direction = "both",
                        p_threshold = 0.05, effect_threshold = 0.2)
  expect_setequal(unique(both$ora$data$direction),
                  c("positive", "negative"))
  expect_equal(both$ora$meta$n_genes, 40L)
  key <- c("set", "n_overlap", "p_value", "p_adjust")
  up <- dromas_enrich(ranking, collection = "test.v1.0", method = "ora",
                      ora_direction = "positive",
                      p_threshold = 0.05, effect_threshold = 0.2)
  up_both <- both$ora$data[both$ora$data$direction == "positive", ]
  expect_equal(up_both[order(up_both$set), key],
               up$ora$data[order(up$ora$data$set), key])
})

test_that("ORA leaves zero-effect hits out of both directions", {
  skip_if_not_installed("clusterProfiler")
  genes <- local_enrich_collection()
  ranking <- local_ranking(genes)
  ranking$effect_size[ranking$feature_id == "A1"] <- 0
  up <- dromas_enrich(ranking, collection = "test.v1.0", method = "ora",
                      ora_direction = "positive",
                      p_threshold = 0.05, effect_threshold = 0.2)
  expect_equal(up$ora$meta$n_genes_positive, 19L)
  expect_equal(up$ora$meta$n_genes_negative, 20L)
  expect_equal(up$ora$data$n_overlap[up$ora$data$set == "SET_TOP"], 19L)
  # An explicit gene list has no sign to split on.
  expect_error(dromas_enrich(genes = genes$top[1:3],
                             collection = "test.v1.0", method = "ora",
                             ora_direction = "positive"),
               "only when a ranking is available")
})

test_that("ORA hits follow the screen's p-value rule unless use_q is set", {
  skip_if_not_installed("clusterProfiler")
  genes <- local_enrich_collection()
  ranking <- local_ranking(genes)
  # Small p, large q: a hit under the screen's p threshold, not under BH.
  ranking$p_value[ranking$feature_id == "A1"] <- 0.04
  ranking$q_value[ranking$feature_id == "A1"] <- 0.9
  by_p <- dromas_enrich(ranking, collection = "test.v1.0", method = "ora",
                        p_threshold = 0.05, effect_threshold = 0.2)
  expect_equal(by_p$ora$data$n_overlap[by_p$ora$data$set == "SET_TOP"], 20L)
  by_q <- dromas_enrich(ranking, collection = "test.v1.0", method = "ora",
                        p_threshold = 0.05, effect_threshold = 0.2,
                        use_q = TRUE)
  expect_equal(by_q$ora$data$n_overlap[by_q$ora$data$set == "SET_TOP"], 19L)
})

test_that("ORA skips a direction with fewer than three hits", {
  skip_if_not_installed("clusterProfiler")
  local_enrich_collection()
  ranking <- data.frame(
    feature_id = c("A1", "A2", "B1", "B2", "B3", paste0("N", 1:5)),
    effect_size = c(0.9, 0.8, -0.9, -0.8, -0.7, 0, 0, 0, 0, 0),
    p_value = c(rep(1e-5, 5), rep(0.5, 5)),
    stringsAsFactors = FALSE
  )
  both <- dromas_enrich(ranking, collection = "test.v1.0", method = "ora",
                        p_threshold = 0.05, effect_threshold = 0.2)
  expect_equal(both$ora$meta$directions_skipped, list("positive"))
  expect_true(all(both$ora$data$direction == "negative"))
  expect_error(
    dromas_enrich(ranking, collection = "test.v1.0", method = "ora",
                  ora_direction = "positive",
                  p_threshold = 0.05, effect_threshold = 0.2),
    "fewer than 3"
  )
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

point_layer <- function(p) {
  which(vapply(p$layers, function(layer) {
    inherits(layer$geom, "GeomPoint")
  }, logical(1)))[[1]]
}

test_that("enrichment subtitle keeps the counts off the collection line", {
  x <- list(
    data = data.frame(set = c("SET_A", "SET_B")),
    meta = list(collection = "c2.cp.kegg_legacy.v2026.1.Hs",
                direction = "both")
  )
  subtitle <- DROMAS:::.dromas_enrich_subtitle(x, 2)
  expect_match(subtitle, "\n", fixed = TRUE)
  expect_match(subtitle, "2 shown", fixed = TRUE)
})

test_that("ORA plots both directions in one panel, down left of zero", {
  skip_if_not_installed("clusterProfiler")
  genes <- local_enrich_collection()
  both <- dromas_enrich(local_ranking(genes), collection = "test.v1.0",
                        method = "ora", p_threshold = 0.05,
                        effect_threshold = 0.2)
  p <- plotEnrichOra(both$ora)
  expect_s3_class(p, "ggplot")
  expect_s3_class(p$facet, "FacetNull")
  drawn <- ggplot2::layer_data(p, point_layer(p))
  down <- p$data$direction == "negative"
  expect_true(all(drawn$x[down] < 0))
  expect_true(all(drawn$x[!down] > 0))
  expect_true(all(p$data$signed_ratio[down] < 0))
  expect_true(all(p$data$signed_ratio[!down] > 0))
  pal <- DROMAS:::.dromas_surface("light")
  expect_setequal(unique(drawn$colour), c(pal$up, pal$down))

  # one direction keeps its colour and stays a single panel
  one <- dromas_enrich(local_ranking(genes), collection = "test.v1.0",
                       method = "ora", ora_direction = "positive",
                       p_threshold = 0.05, effect_threshold = 0.2)
  single <- plotEnrichOra(one$ora)
  expect_s3_class(single$facet, "FacetNull")
  expect_equal(unique(ggplot2::layer_data(single, point_layer(single))$colour),
               pal$up)
})

test_that("GSEA colours sets by the sign of NES", {
  skip_if_not_installed("clusterProfiler")
  genes <- local_enrich_collection()
  gsea <- dromas_enrich_gsea(local_ranking(genes), "test.v1.0")
  p <- plotEnrichGsea(gsea)
  expect_s3_class(p$facet, "FacetNull")
  # Rows follow NES so the red and the blue block do not interleave.
  expect_equal(p$data$nes, sort(p$data$nes, decreasing = TRUE))
  drawn <- ggplot2::layer_data(p, point_layer(p))
  pal <- DROMAS:::.dromas_surface("light")
  expect_true(all(drawn$colour[drawn$x > 0] == pal$up))
  expect_true(all(drawn$colour[drawn$x < 0] == pal$down))
  expect_setequal(unique(drawn$colour), c(pal$up, pal$down))
})

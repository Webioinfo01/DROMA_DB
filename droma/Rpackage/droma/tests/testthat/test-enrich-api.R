# API handlers for the gene-set registry and the enrichment endpoint.

local_api_geneset_dirs <- function(env = parent.frame()) {
  builtin <- withr::local_tempdir(.local_envir = env)
  custom <- withr::local_tempdir(.local_envir = env)
  writeLines(c(
    "SET_A\tdescription\tTP53\tBRCA1\tEGFR\tKRAS\tMYC",
    "SET_B\tdescription\tCDH1\tVIM\tCDH2\tFN1\tZEB1"
  ), file.path(builtin, "test.v1.0.symbols.gmt"))
  withr::local_envvar(
    c(DROMA_MSIGDB_DIR = builtin, DROMA_GENESETS_DIR = custom),
    .local_envir = env
  )
  invisible(list(builtin = builtin, custom = custom))
}

test_that("GET /api/genesets lists collections, sets and genes", {
  local_api_geneset_dirs()
  res <- droma_api_genesets()
  expect_equal(res$status, "ok")
  expect_equal(nrow(res$collections), 1L)
  expect_equal(res$default, "test.v1.0")

  sets <- droma_api_genesets(collection = "test.v1.0")
  expect_equal(sets$n_total, 2L)
  expect_setequal(sets$sets$set, c("SET_A", "SET_B"))
  expect_equal(sets$sets$n_genes, c(5L, 5L))

  genes <- droma_api_genesets(collection = "test.v1.0", set = "SET_A")
  expect_setequal(unlist(genes$genes), c("TP53", "BRCA1", "EGFR", "KRAS", "MYC"))
})

test_that("POST and DELETE /api/genesets manage custom collections", {
  dirs <- local_api_geneset_dirs()
  created <- droma_api_geneset_create(list(
    mode = "single", name = "MY_SIG", genes = "cdh1, vim, cdh2"
  ))
  expect_equal(created$status, "ok")
  expect_equal(created$id, "MY_SIG")
  expect_equal(created$n_genes, 3L)

  multi <- droma_api_geneset_create(list(
    mode = "multi", collection = "MY_BATCH",
    gmt = "S1\td\tA1\tA2\tA3\tA4\tA5\nS2\td\tB1\tB2\tB3\tB4\tB5"
  ))
  expect_equal(multi$n_sets, 2L)

  cols <- droma_api_genesets()$collections
  expect_equal(sort(cols$id), c("MY_BATCH", "MY_SIG", "test.v1.0"))
  expect_equal(sort(cols$source[cols$id != "test.v1.0"]),
               c("custom", "custom"))

  removed <- droma_api_geneset_delete("MY_SIG")
  expect_equal(removed$status, "ok")
  expect_false(file.exists(file.path(dirs$custom, "MY_SIG.gmt")))
  expect_error(droma_api_geneset_delete("test.v1.0"), "cannot be deleted")
})

test_that("POST /api/genesets reports validation errors with context", {
  local_api_geneset_dirs()
  expect_error(droma_api_geneset_create(list(
    mode = "multi", collection = "BAD",
    gmt = "S1\td\nS1\td\tA"
  )), "line 1")
  expect_error(droma_api_geneset_create(list(
    mode = "single", name = "X", genes = " , "
  )), "no gene symbols")
})

test_that("POST /api/enrich supports the list source", {
  skip_if_not_installed("clusterProfiler")
  local_api_geneset_dirs()
  res <- droma_api_enrich(NULL, list(
    collection = "test.v1.0",
    method = "ora",
    source = list(
      kind = "list",
      ranking = lapply(c("TP53", "BRCA1", "EGFR", "KRAS", "MYC"), function(g) {
        list(feature_id = g, effect_size = 0.5, p_value = 1e-4)
      }),
      genes = c("TP53", "BRCA1", "EGFR")
    )
  ))
  expect_equal(res$status, "ok")
  expect_equal(res$collection, "test.v1.0")
  expect_true(nrow(res$data$ora) >= 1L)
  expect_true("SET_A" %in% res$data$ora$set)
  # GSEA needs 10 ranked features; five is an error
  expect_error(droma_api_enrich(NULL, list(
    collection = "test.v1.0", method = "gsea",
    source = list(kind = "list",
                  ranking = lapply(c("TP53", "BRCA1"), function(g) {
                    list(feature_id = g, effect_size = 0.5, p_value = 1e-4)
                  }))
  )), "fewer than 10")
})

test_that("POST /api/enrich splits ORA by direction and exports SVG", {
  skip_if_not_installed("clusterProfiler")
  local_api_geneset_dirs()
  rows <- function(ids, effect) lapply(ids, function(id) {
    list(feature_id = id, effect_size = effect, p_value = 1e-4)
  })
  ids <- list(top = c("TP53", "BRCA1", "EGFR", "KRAS", "MYC"),
              bottom = c("CDH1", "VIM", "CDH2", "FN1", "ZEB1"))
  source <- list(
    kind = "list",
    ranking = c(rows(ids$top, 0.8), rows(ids$bottom, -0.8)),
    universe = as.list(c(ids$top, ids$bottom))
  )
  res <- droma_api_enrich(NULL, list(
    collection = "test.v1.0", method = "ora", ora_direction = "both",
    format = "svg", source = source
  ))
  expect_equal(res$format, "svg")
  expect_setequal(unique(res$data$ora$direction),
                  c("positive", "negative"))
  expect_equal(nrow(res$plot_data$ora), 2L)
  svg <- rawToChar(base64enc::base64decode(res$plots$ora))
  expect_true(grepl("<svg", svg, fixed = TRUE))
  up <- droma_api_enrich(NULL, list(
    collection = "test.v1.0", method = "ora", ora_direction = "positive",
    source = source
  ))
  expect_true(all(up$data$ora$direction == "positive"))
  expect_error(droma_api_enrich(NULL, list(
    collection = "test.v1.0", method = "ora", ora_direction = "up",
    source = source
  )), "ora_direction")
})

test_that("POST /api/enrich enriches a pooled advanced screen", {
  skip_if_no_db()
  skip_if_no_genesets()
  skip_if_not_installed("clusterProfiler")
  con <- droma_connect(droma_test_db())
  on.exit(droma_disconnect(con), add = TRUE)
  collection <- droma_geneset_collections()$id[[1]]
  res <- droma_api_enrich(con, list(
    collection = collection, method = "ora", ora_direction = "both",
    source = list(
      kind = "advanced", direction = "features",
      drug_projects = c("CCLE", "GDSC2"),
      omic_projects = c("CCLE", "GDSC"),
      drug = "Paclitaxel", metric = "auc", feature_type = "mRNA",
      p_threshold = 0.05, effect_threshold = 0.2, min_samples = 3,
      # one study per shared response set leaves fewer hits than four
      # double-counted studies did; 1,000 features still fill the universe
      max_features = 1000
    )
  ))
  expect_equal(res$status, "ok")
  expect_equal(res$source_kind, "advanced")
  expect_gt(res$meta$ora$n_genes, 0L)
  expect_equal(res$meta$ora$n_genes,
               res$meta$ora$n_genes_positive + res$meta$ora$n_genes_negative)
  expect_true(all(unique(res$data$ora$direction) %in%
                    c("positive", "negative")))
})

test_that("advanced enrichment preserves the pooling rule and caches each mode separately", {
  skip_if_no_db()
  con <- droma_connect(droma_test_db())
  on.exit(droma_disconnect(con), add = TRUE)
  source <- list(
    kind = "advanced", direction = "features", drug = "Paclitaxel",
    drug_projects = c("CCLE", "GDSC2"), omic_projects = c("CCLE", "GDSC"),
    feature_type = "mRNA", metric = "auc", features = c("TP53", "BRCA1")
  )
  kept <- droma:::.droma_screen_ranking(con, source)$ranking
  free_source <- c(source, list(dedup = FALSE))
  full <- droma:::.droma_screen_ranking(con, free_source)$ranking
  expected <- batchScreenAdvanced(con, free_source)$data
  expect_true(all(kept$n_datasets == 2L))
  expect_true(all(full$n_datasets == 4L))
  expect_equal(full, expected)
  expect_identical(droma:::.droma_screen_ranking(con, source)$ranking, kept)
})

test_that("POST /api/enrich with a screen source matches the screen", {
  skip_if_no_db()
  skip_if_no_genesets()
  skip_if_not_installed("clusterProfiler")
  skip_if_not_installed("GSVA")
  con <- droma_connect(droma_test_db())
  on.exit(droma_disconnect(con), add = TRUE)

  collection <- droma_geneset_collections()$id[[1]]
  params <- list(
    collection = collection,
    method = "ora",
    source = list(
      kind = "screen", direction = "features",
      drug_project = "CCLE", omics_project = "CCLE",
      drug = "Paclitaxel", metric = "auc", feature_type = "mRNA",
      p_threshold = 0.05, effect_threshold = 0.2, min_samples = 3
    )
  )
  res <- droma_api_enrich(con, params)
  screen <- batchScreen(con, direction = "features", drug_project = "CCLE",
                        omics_project = "CCLE", drug = "Paclitaxel",
                        metric = "auc", feature_type = "mRNA",
                        p_threshold = 0.05, effect_threshold = 0.2,
                        geneset_collection = collection)
  expect_equal(res$status, "ok")
  expect_equal(res$meta$ora$n_genes, nrow(screen$significant))
  expect_equal(res$meta$ora$n_genes_positive,
               sum(screen$significant$effect_size > 0))
  expect_equal(res$meta$ora$n_genes_negative,
               sum(screen$significant$effect_size < 0))
  expect_equal(res$meta$ora$n_universe, nrow(screen$data))
  expect_true(all(unique(res$data$ora$direction) %in%
                    c("positive", "negative")))
  expect_true(!is.null(res$plot_data$ora))
  adjusted <- droma_api_enrich(con, modifyList(params, list(
    source = list(p_threshold = 1e-8, use_q = TRUE)
  )))
  hits <- getSignificantFeatures(screen, p_threshold = 1e-8,
                                 effect_threshold = 0.2, use_q = TRUE)
  expect_equal(adjusted$meta$ora$n_genes, nrow(hits))
  up <- droma_api_enrich(con, modifyList(params,
                                          list(ora_direction = "positive")))
  expect_true(all(up$data$ora$direction == "positive"))
  # repeat call is served from the ranking cache with identical numbers
  # (clusterProfiler does not promise a stable order inside `genes`)
  again <- droma_api_enrich(con, params)
  key <- c("set", "n_overlap", "p_value", "p_adjust", "direction")
  expect_equal(again$data$ora[key], res$data$ora[key])
})

test_that("POST /api/enrich refuses screens whose ranked unit is not a gene", {
  skip_if_no_db()
  skip_if_no_genesets()
  con <- droma_connect(droma_test_db())
  on.exit(droma_disconnect(con), add = TRUE)

  collection <- droma_geneset_collections()$id[[1]]
  base <- list(kind = "screen", drug_project = "CCLE", omics_project = "CCLE",
               drug = "Paclitaxel", metric = "auc", min_samples = 3)
  expect_error(
    droma_api_enrich(con, list(
      collection = collection, method = "ora",
      source = c(base, list(feature_type = "pathway")))),
    "gene-level")
  expect_error(
    droma_api_enrich(con, list(
      collection = collection, method = "ora",
      source = c(base, list(feature_type = "mRNA", direction = "drugs",
                            feature = "TP53")))),
    "ranked unit")
})

test_that("retuning a screen reuses its ranking", {
  skip_if_no_db()
  skip_if_no_genesets()
  con <- droma_connect(droma_test_db())
  on.exit(droma_disconnect(con), add = TRUE)

  source <- list(kind = "screen", direction = "features",
                 drug_project = "CCLE", omics_project = "CCLE",
                 drug = "Paclitaxel", feature_type = "mRNA", metric = "auc",
                 min_samples = 3,
                 features = list("AGAP2", "SLC35F5", "TRNP1"))
  wide <- droma:::.droma_screen_ranking(
    con, c(source, list(p_threshold = 0.05, effect_threshold = 0))
  )
  tight <- droma:::.droma_screen_ranking(
    con, c(source, list(p_threshold = 1e-30, effect_threshold = 0.5))
  )
  # one screen, two cuts: the ranking is the same table and each request keeps
  # its own thresholds (the cached entry never carries them)
  expect_identical(wide$ranking, tight$ranking)
  expect_identical(wide$p_threshold, 0.05)
  expect_identical(tight$p_threshold, 1e-30)
  expect_identical(tight$effect_threshold, 0.5)
})

test_that("the enrichment cache key stays short for long feature lists", {
  skip_if_no_db()
  con <- droma_connect(droma_test_db())
  on.exit(droma_disconnect(con), add = TRUE)
  features <- paste0("GENE_", sprintf("%05d", seq_len(3000)))
  key <- droma:::.droma_enrich_cache_key(
    con, list(kind = "screen", features = features, drug = "Paclitaxel")
  )
  expect_lte(nchar(key), 64L)
  expect_silent(assign(key, 1, envir = new.env()))
})

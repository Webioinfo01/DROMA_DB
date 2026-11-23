# API handlers for the gene-set registry and the enrichment endpoint.

local_api_geneset_dirs <- function(env = parent.frame()) {
  builtin <- withr::local_tempdir(.local_envir = env)
  custom <- withr::local_tempdir(.local_envir = env)
  writeLines(c(
    "SET_A\tdescription\tTP53\tBRCA1\tEGFR\tKRAS\tMYC",
    "SET_B\tdescription\tCDH1\tVIM\tCDH2\tFN1\tZEB1"
  ), file.path(builtin, "test.v1.0.symbols.gmt"))
  withr::local_envvar(
    c(DROMAS_MSIGDB_DIR = builtin, DROMAS_GENESETS_DIR = custom),
    .local_envir = env
  )
  invisible(list(builtin = builtin, custom = custom))
}

test_that("GET /api/genesets lists collections, sets and genes", {
  local_api_geneset_dirs()
  res <- dromas_api_genesets()
  expect_equal(res$status, "ok")
  expect_equal(nrow(res$collections), 1L)
  expect_equal(res$default, "test.v1.0")

  sets <- dromas_api_genesets(collection = "test.v1.0")
  expect_equal(sets$n_total, 2L)
  expect_setequal(sets$sets$set, c("SET_A", "SET_B"))
  expect_equal(sets$sets$n_genes, c(5L, 5L))

  genes <- dromas_api_genesets(collection = "test.v1.0", set = "SET_A")
  expect_setequal(unlist(genes$genes), c("TP53", "BRCA1", "EGFR", "KRAS", "MYC"))
})

test_that("POST and DELETE /api/genesets manage custom collections", {
  dirs <- local_api_geneset_dirs()
  created <- dromas_api_geneset_create(list(
    mode = "single", name = "MY_SIG", genes = "cdh1, vim, cdh2"
  ))
  expect_equal(created$status, "ok")
  expect_equal(created$id, "MY_SIG")
  expect_equal(created$n_genes, 3L)

  multi <- dromas_api_geneset_create(list(
    mode = "multi", collection = "MY_BATCH",
    gmt = "S1\td\tA1\tA2\tA3\tA4\tA5\nS2\td\tB1\tB2\tB3\tB4\tB5"
  ))
  expect_equal(multi$n_sets, 2L)

  cols <- dromas_api_genesets()$collections
  expect_equal(sort(cols$id), c("MY_BATCH", "MY_SIG", "test.v1.0"))
  expect_equal(sort(cols$source[cols$id != "test.v1.0"]),
               c("custom", "custom"))

  removed <- dromas_api_geneset_delete("MY_SIG")
  expect_equal(removed$status, "ok")
  expect_false(file.exists(file.path(dirs$custom, "MY_SIG.gmt")))
  expect_error(dromas_api_geneset_delete("test.v1.0"), "cannot be deleted")
})

test_that("POST /api/genesets reports validation errors with context", {
  local_api_geneset_dirs()
  expect_error(dromas_api_geneset_create(list(
    mode = "multi", collection = "BAD",
    gmt = "S1\td\nS1\td\tA"
  )), "line 1")
  expect_error(dromas_api_geneset_create(list(
    mode = "single", name = "X", genes = " , "
  )), "no gene symbols")
})

test_that("POST /api/enrich supports the list source", {
  skip_if_not_installed("clusterProfiler")
  local_api_geneset_dirs()
  res <- dromas_api_enrich(NULL, list(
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
  expect_error(dromas_api_enrich(NULL, list(
    collection = "test.v1.0", method = "gsea",
    source = list(kind = "list",
                  ranking = lapply(c("TP53", "BRCA1"), function(g) {
                    list(feature_id = g, effect_size = 0.5, p_value = 1e-4)
                  }))
  )), "fewer than 10")
})

test_that("POST /api/enrich with a screen source matches the screen", {
  skip_if_no_db()
  skip_if_no_genesets()
  skip_if_not_installed("clusterProfiler")
  skip_if_not_installed("GSVA")
  con <- dromas_connect(dromas_test_db())
  on.exit(dromas_disconnect(con), add = TRUE)

  collection <- dromas_geneset_collections()$id[[1]]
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
  res <- dromas_api_enrich(con, params)
  screen <- batchScreen(con, direction = "features", drug_project = "CCLE",
                        omics_project = "CCLE", drug = "Paclitaxel",
                        metric = "auc", feature_type = "mRNA",
                        p_threshold = 0.05, effect_threshold = 0.2,
                        geneset_collection = collection)
  expect_equal(res$status, "ok")
  expect_equal(res$meta$ora$n_genes, nrow(screen$significant))
  expect_equal(res$meta$ora$n_universe, nrow(screen$data))
  # repeat call is served from the ranking cache with identical numbers
  # (clusterProfiler does not promise a stable order inside `genes`)
  again <- dromas_api_enrich(con, params)
  key <- c("set", "n_overlap", "p_value", "p_adjust")
  expect_equal(again$data$ora[key], res$data$ora[key])
})

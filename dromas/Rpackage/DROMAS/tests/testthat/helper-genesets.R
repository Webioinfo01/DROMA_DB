# Shared helpers for gene-set / enrichment tests.

skip_if_no_genesets <- function() {
  if (!length(dromas_geneset_collections()$id)) {
    testthat::skip("no gene-set collections available")
  }
}

# A collection with two clearly separated sets, for enrichment tests.
local_enrich_collection <- function(env = parent.frame()) {
  builtin <- withr::local_tempdir(.local_envir = env)
  custom <- withr::local_tempdir(.local_envir = env)
  genes_a <- paste0("A", seq_len(20))
  genes_b <- paste0("B", seq_len(20))
  writeLines(c(
    paste(c("SET_TOP", "top of the ranking", genes_a), collapse = "\t"),
    paste(c("SET_BOTTOM", "bottom of the ranking", genes_b), collapse = "\t")
  ), file.path(builtin, "test.v1.0.symbols.gmt"))
  withr::local_envvar(
    c(DROMAS_MSIGDB_DIR = builtin, DROMAS_GENESETS_DIR = custom),
    .local_envir = env
  )
  invisible(list(top = genes_a, bottom = genes_b))
}

# 60 features: SET_TOP genes have the strongest positive effect, SET_BOTTOM
# the strongest negative, the rest are noise with weak, mixed effects.
local_ranking <- function(genes) {
  noise <- paste0("N", seq_len(20))
  data.frame(
    feature_id = c(genes$top, noise, genes$bottom),
    effect_size = c(seq(0.9, 0.5, length.out = 20),
                    rep(c(0.05, -0.05), 10),
                    seq(-0.5, -0.9, length.out = 20)),
    p_value = c(seq(1e-12, 1e-6, length.out = 20),
                rep(0.5, 20),
                seq(1e-6, 1e-12, length.out = 20)),
    q_value = c(seq(1e-11, 1e-5, length.out = 20),
                rep(0.6, 20),
                seq(1e-5, 1e-11, length.out = 20)),
    stringsAsFactors = FALSE
  )
}

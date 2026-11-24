# Gene-set registry: parsing, discovery and user collection CRUD.

test_that("dromas_parse_gmt parses valid GMT text", {
  sets <- dromas_parse_gmt(paste(
    "SET_A\tdescription a\tTP53\tBRCA1",
    "SET_B\tdescription b\tEGFR",
    "",
    sep = "\n"
  ))
  expect_equal(names(sets), c("SET_A", "SET_B"))
  expect_equal(sets$SET_A, c("TP53", "BRCA1"))
  expect_equal(attr(sets, "description")[["SET_B"]], "description b")
})

test_that("dromas_parse_gmt reports line numbers and rejects bad rows", {
  expect_error(dromas_parse_gmt("SET_A\tonly two fields"), "line 1")
  expect_error(dromas_parse_gmt("SET_A\tdesc\tTP53\nSET_A\tdesc\tTP53"),
               "duplicate set name")
  expect_error(dromas_parse_gmt("SET_A\tdesc\t  "), "line 1: empty gene set")
  expect_error(dromas_parse_gmt("bad name\tdesc\tTP53"), "line 1: invalid set")
  expect_error(dromas_parse_gmt("\n\n"), "no gene sets")
})

test_that("dromas_parse_gmt upper-cases and de-duplicates genes", {
  sets <- dromas_parse_gmt("S\td\tTp53\ttp53\tBRCA1\t")
  expect_equal(sets$S, c("TP53", "BRCA1"))
})

test_that("dromas_parse_gene_list accepts mixed separators", {
  genes <- dromas_parse_gene_list("Tp53, brca1\nEGFR;  kras ")
  expect_equal(genes, c("TP53", "BRCA1", "EGFR", "KRAS"))
  expect_error(dromas_parse_gene_list(" , \n"), "no gene symbols")
})

# CRUD against an isolated directory ---------------------------------------

local_geneset_dirs <- function(env = parent.frame()) {
  builtin <- withr::local_tempdir(.local_envir = env)
  custom <- withr::local_tempdir(.local_envir = env)
  writeLines(c(
    "BUILT_IN\tdesc\tTP53\tBRCA1",
    "BUILT_IN_2\tdesc\tEGFR"
  ), file.path(builtin, "h.all.v2026.1.Hs.symbols.gmt"))
  withr::local_envvar(
    c(DROMAS_MSIGDB_DIR = builtin, DROMAS_GENESETS_DIR = custom),
    .local_envir = env
  )
  list(builtin = builtin, custom = custom)
}

test_that("collections list built-in and user sets with counts", {
  dirs <- local_geneset_dirs()
  cols <- dromas_geneset_collections()
  expect_equal(cols$id, "h.all.v2026.1.Hs")
  expect_equal(cols$label, "HALLMARK")
  expect_equal(cols$source, "builtin")
  expect_equal(cols$version, "2026.1.Hs")
  expect_equal(cols$n_sets, 2L)
  expect_equal(cols$n_genes, 3L)

  created <- dromas_geneset_create(mode = "single", name = "MY_SIG",
                                   genes = "cdh2, VIM")
  expect_equal(created$n_genes, 2L)
  cols <- dromas_geneset_collections()
  expect_equal(cols$id, c("h.all.v2026.1.Hs", "MY_SIG"))
  expect_equal(cols$source[2], "custom")
  expect_equal(cols$label[2], "MY_SIG")

  # custom dir is the default writable location
  expect_true(file.exists(file.path(dirs$custom, "MY_SIG.gmt")))
})

test_that("sets and genes resolve from either source", {
  local_geneset_dirs()
  dromas_geneset_create(mode = "multi", collection = "MY_BATCH",
                        gmt = "SIG_1\td\tA1\tA2\nSIG_2\td\tB1")
  sets <- dromas_geneset_sets("MY_BATCH")
  expect_equal(sets$set, c("SIG_1", "SIG_2"))
  expect_equal(sets$n_genes, c(2L, 1L))
  expect_equal(unique(sets$n_total), 2L)

  narrow <- dromas_geneset_sets("MY_BATCH", query = "sig_2")
  expect_equal(narrow$set, "SIG_2")

  expect_equal(dromas_geneset_genes("h.all.v2026.1.Hs", "BUILT_IN"),
               c("TP53", "BRCA1"))
  expect_error(dromas_geneset_genes("MY_BATCH", "NOPE"), "gene set not found")

  t2g <- dromas_geneset_term2gene("MY_BATCH")
  expect_equal(nrow(t2g), 3L)
  expect_setequal(t2g$term, c("SIG_1", "SIG_2"))
})

test_that("create validates names, sizes and collisions", {
  local_geneset_dirs()
  expect_error(dromas_geneset_create(mode = "single", name = "bad name",
                                     genes = "TP53"), "invalid set name")
  expect_error(dromas_geneset_create(mode = "single", name = "EMPTY",
                                     genes = " , "), "no gene symbols")
  expect_error(dromas_geneset_create(mode = "multi", collection = "X"),
               "gmt text is required")
  expect_error(
    dromas_geneset_create(mode = "multi", collection = "h.all.v2026.1.Hs",
                          gmt = "S\td\tTP53"),
    "collides with a built-in"
  )
  expect_error(
    dromas_geneset_create(mode = "multi", collection = "X",
                          gmt = "S\td\tA\nS\td\tB"),
    "duplicate set name"
  )
})

test_that("delete removes user sets only", {
  local_geneset_dirs()
  dromas_geneset_create(mode = "single", name = "TEMP_SIG", genes = "TP53")
  expect_true(dromas_geneset_delete("TEMP_SIG"))
  expect_error(dromas_geneset_genes("TEMP_SIG", "TEMP_SIG"),
               "collection not found")
  expect_error(dromas_geneset_delete("h.all.v2026.1.Hs"),
               "cannot be deleted")
})

test_that("several releases of one collection list once, newest first", {
  builtin <- withr::local_tempdir()
  custom <- withr::local_tempdir()
  writeLines("OLD_SET\td\tTP53",
             file.path(builtin, "h.all.v2025.1.Hs.symbols.gmt"))
  writeLines(c("NEW_1\td\tTP53", "NEW_2\td\tBRCA1"),
             file.path(builtin, "h.all.v2026.1.Hs.symbols.gmt"))
  withr::local_envvar(
    c(DROMAS_MSIGDB_DIR = builtin, DROMAS_GENESETS_DIR = custom)
  )

  cols <- dromas_geneset_collections()
  expect_equal(cols$id, "h.all.v2026.1.Hs")
  expect_equal(cols$version, "2026.1.Hs")
  expect_equal(cols$n_sets, 2L)
  # the older release is hidden from pickers, not deleted
  expect_equal(dromas_geneset_sets("h.all.v2025.1.Hs")$set, "OLD_SET")
})

test_that("collections discovery is honest when directories are empty", {
  withr::local_envvar(c(
    DROMAS_MSIGDB_DIR = withr::local_tempdir(),
    DROMAS_GENESETS_DIR = withr::local_tempdir()
  ))
  cols <- dromas_geneset_collections()
  expect_equal(nrow(cols), 0L)
  expect_error(.dromas_geneset_resolve("nothing"), "collection not found")
})

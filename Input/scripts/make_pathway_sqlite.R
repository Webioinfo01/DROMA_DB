#!/usr/bin/env Rscript
# Build Input/pathway.sqlite: GSVA pathway scores for every expression matrix.
#
# The API used to compute these on first use, which cost 4-68 s per (dataset,
# collection) and again after every restart. The scores depend only on the
# expression matrix and the GMT files, so they are computed here once and read
# like any other feature table.
#
# One table per (dataset x collection), shaped like an mRNA table: one row per
# pathway, one column per sample, `feature_id` last. Table names are the
# virtual names the package already uses (<project>__pathway__<collection>).
#
# Skips z-score matrices: GSVA needs each sample's expression distribution,
# which z-scoring removes.
#
# Missing expression values are dropped gene by gene (`use = "na.rm"`), so a
# pathway keeps its score in a dataset with a few gaps. GSVA's default,
# "everything", scored the whole pathway NA in every sample as soon as one
# of its genes was missing (10 of the 186 KEGG pathways in cmp_sanger and
# cmp_pdo). Where nothing is missing the two settings agree exactly.
# dromas_gsva_scores() in the R package uses the same value; the two must
# move together or a precomputed table and a live score would differ.
#
# A run resumes: a table that exists with the right shape is not recomputed.
#
# Usage (from the repository root):
#   Rscript Input/scripts/make_pathway_sqlite.R                # five collections
#   Rscript Input/scripts/make_pathway_sqlite.R --go-bp        # GO BP alone
#   Rscript Input/scripts/make_pathway_sqlite.R --workers 8 --only CCLE
# Options:
#   --workers N   GSVA workers (default 4)
#   --only P[,...] build these datasets only
#   --force       recompute tables that already exist
#   --dry-run     list the work and exit

suppressPackageStartupMessages({
  library(DBI)
  library(RSQLite)
  library(GSVA)
  library(BiocParallel)
  library(rlang)
})

args <- commandArgs(trailingOnly = TRUE)
opt <- list(workers = 4L, only = NULL, go_bp = FALSE, force = FALSE,
            dry_run = FALSE)
i <- 1L
while (i <= length(args)) {
  a <- args[[i]]
  if (a == "--go-bp") opt$go_bp <- TRUE
  else if (a == "--force") opt$force <- TRUE
  else if (a == "--dry-run") opt$dry_run <- TRUE
  else if (a == "--workers") { i <- i + 1L; opt$workers <- as.integer(args[[i]]) }
  else if (a == "--only") { i <- i + 1L; opt$only <- trimws(strsplit(args[[i]], ",")[[1]]) }
  else stop("Unknown argument: ", a, call. = FALSE)
  i <- i + 1L
}
if (is.na(opt$workers) || opt$workers < 1L) stop("--workers must be a positive integer")

root <- normalizePath(file.path(dirname(sub("^--file=", "",
  grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)[[1]])), "..", ".."))
db_path <- file.path(root, "Input", "droma.sqlite")
out_path <- file.path(root, "Input", "pathway.sqlite")
msigdb_dir <- file.path(root, "Input", "others", "gene", "msigdb")

# Largest last, so the quick ones are all in place before the long run.
collections <- list(
  list(id = "h.all.v2026.1.Hs", file = "h.all.v2026.1.Hs.symbols.gmt"),
  list(id = "c2.cp.kegg_legacy.v2026.1.Hs", file = "c2.cp.kegg_legacy.v2026.1.Hs.symbols.gmt"),
  list(id = "c2.cp.reactome.v2026.1.Hs", file = "c2.cp.reactome.v2026.1.Hs.symbols.gmt"),
  list(id = "c5.go.cc.v2026.1.Hs", file = "c5.go.cc.v2026.1.Hs.symbols.gmt"),
  list(id = "c5.go.mf.v2026.1.Hs", file = "c5.go.mf.v2026.1.Hs.symbols.gmt"),
  list(id = "c5.go.bp.v2026.1.Hs", file = "c5.go.bp.v2026.1.Hs.symbols.gmt", go_bp = TRUE)
)
if (!opt$go_bp) {
  collections <- Filter(function(c) !isTRUE(c$go_bp), collections)
} else {
  collections <- Filter(function(c) isTRUE(c$go_bp), collections)
}

min_size <- 5L
max_size <- 500L
na_use <- "na.rm"

con <- dbConnect(RSQLite::SQLite(), db_path, immutable = TRUE)
on.exit(dbDisconnect(con), add = TRUE)

# Wide expression tables only, without the z-score ones (see the header).
mrna <- dbGetQuery(con, "SELECT name FROM sqlite_master WHERE type = 'table'")[["name"]]
mrna <- grep("^(.*)_(mRNA|mRNA_zscore)$", mrna, value = TRUE)
mrna <- mrna[!grepl("_zscore$", mrna)]
projects <- sub("_mRNA$", "", mrna)
if (!is.null(opt$only)) {
  unknown <- setdiff(opt$only, projects)
  if (length(unknown)) stop("Not an expression dataset: ", paste(unknown, collapse = ", "),
                            " (have: ", paste(projects, collapse = ", "), ")", call. = FALSE)
  keep <- projects %in% opt$only
  projects <- projects[keep]; mrna <- mrna[keep]
}

read_gmt <- function(file) {
  text <- readLines(file, warn = FALSE, encoding = "UTF-8")
  lapply(strsplit(text, "\t", fixed = TRUE), function(p) unique(toupper(p[-(1:2)])))
}
names_of <- function(file) {
  sub("\t.*$", "", readLines(file, warn = FALSE, encoding = "UTF-8"))
}
# The same fingerprint the package computes in .dromas_geneset_cache_key().
# A changed GMT invalidates the stored scores, because the gene sets are an
# input to GSVA, not just a label.
gmt_key <- function(file) {
  info <- file.info(file)
  paste(normalizePath(file), as.numeric(info$mtime), info$size, sep = "::")
}
sets <- lapply(collections, function(c) {
  s <- read_gmt(file.path(msigdb_dir, c$file))
  names(s) <- names_of(file.path(msigdb_dir, c$file))
  s
})
names(sets) <- vapply(collections, `[[`, "", "id")
gmt_keys <- setNames(
  lapply(collections, function(c) gmt_key(file.path(msigdb_dir, c$file))),
  vapply(collections, `[[`, "", "id")
)

cat(sprintf("GSVA %s | %d worker(s) | %d dataset(s) x %d collection(s)\n",
            packageVersion("GSVA"), opt$workers, length(projects), length(collections)))
work <- expand.grid(project = projects, collection = names(sets), stringsAsFactors = FALSE)
if (opt$dry_run) {
  for (k in seq_len(nrow(work))) {
    cat(sprintf("  %-12s x %-28s -> %s\n", work$project[[k]], work$collection[[k]],
                paste0(work$project[[k]], "__pathway__", work$collection[[k]])))
  }
  quit(save = "no")
}

dir.create(dirname(out_path), recursive = TRUE, showWarnings = FALSE)
out <- dbConnect(RSQLite::SQLite(), out_path)
on.exit(dbDisconnect(out), add = TRUE)
invisible(dbExecute(out, "PRAGMA journal_mode = WAL"))
invisible(dbExecute(out, "PRAGMA synchronous = NORMAL"))

# The provenance of every table, one row per table built.
invisible(dbExecute(out, "CREATE TABLE IF NOT EXISTS pathway_meta (
  project TEXT NOT NULL,
  collection TEXT NOT NULL,
  expression_table TEXT NOT NULL,
  n_sets_total INTEGER NOT NULL,
  n_sets_kept INTEGER NOT NULL,
  n_samples INTEGER NOT NULL,
  n_na_scores INTEGER NOT NULL,
  msigdb_version TEXT NOT NULL,
  gsva_version TEXT NOT NULL,
  method TEXT NOT NULL,
  kcdf TEXT NOT NULL,
  na_use TEXT NOT NULL,
  min_size INTEGER NOT NULL,
  max_size INTEGER NOT NULL,
  built_at TEXT NOT NULL,
  elapsed_sec REAL NOT NULL,
  expression_rows INTEGER NOT NULL DEFAULT 0,
  sample_fingerprint TEXT NOT NULL DEFAULT '',
  gmt_fingerprint TEXT NOT NULL DEFAULT '',
  PRIMARY KEY (project, collection)
)"))

# A database written by an older build lacks the provenance columns; add
# them in place so a resumed build can fill them without a full rebuild.
meta_fields <- dbListFields(out, "pathway_meta")
if (!"expression_rows" %in% meta_fields) {
  dbExecute(out, "ALTER TABLE pathway_meta ADD COLUMN expression_rows INTEGER NOT NULL DEFAULT 0")
}
if (!"sample_fingerprint" %in% meta_fields) {
  dbExecute(out, "ALTER TABLE pathway_meta ADD COLUMN sample_fingerprint TEXT NOT NULL DEFAULT ''")
}
if (!"gmt_fingerprint" %in% meta_fields) {
  dbExecute(out, "ALTER TABLE pathway_meta ADD COLUMN gmt_fingerprint TEXT NOT NULL DEFAULT ''")
}

table_name <- function(project, collection) paste0(project, "__pathway__", collection)
# A table is current when it exists, has one column per sample plus
# feature_id, its metadata row is present, and the inputs it was built from
# (the expression rows and the GMT) have not changed since. A metadata row
# from before the provenance columns is accepted as-is; --force rebuilds it.
is_built <- function(project, collection) {
  name <- table_name(project, collection)
  exists <- dbGetQuery(out, "SELECT COUNT(*) AS n FROM sqlite_master WHERE type = 'table' AND name = ?",
                       params = list(name))$n > 0
  if (!exists) return(FALSE)
  meta <- dbGetQuery(out,
    paste("SELECT n_samples, expression_rows, gmt_fingerprint",
          "FROM pathway_meta WHERE project = ? AND collection = ?"),
    params = list(project, collection))
  if (nrow(meta) != 1L) return(FALSE)
  fields <- dbListFields(out, name)
  if (!(length(fields) == meta$n_samples[[1]] + 1L && "feature_id" %in% fields)) {
    return(FALSE)
  }
  if (nzchar(meta$gmt_fingerprint[[1]]) &&
      !identical(meta$gmt_fingerprint[[1]], gmt_keys[[collection]])) {
    return(FALSE)
  }
  if (is.finite(meta$expression_rows[[1]]) && meta$expression_rows[[1]] > 0) {
    rows <- dbGetQuery(con, sprintf("SELECT COUNT(*) AS n FROM %s",
      DBI::dbQuoteIdentifier(con, paste0(project, "_mRNA"))))$n[[1]]
    if (!identical(as.integer(rows), as.integer(meta$expression_rows[[1]]))) {
      return(FALSE)
    }
  }
  TRUE
}
# The table and its metadata row are written in one transaction, so a run
# that dies in between leaves neither (and is resumed from scratch).
write_table <- function(project, collection, scores, row) {
  name <- table_name(project, collection)
  df <- as.data.frame(scores, check.names = FALSE, optional = TRUE)
  df$feature_id <- rownames(scores)
  invisible(dbBegin(out))
  on.exit(dbRollback(out), add = TRUE)
  dbExecute(out, sprintf("DROP TABLE IF EXISTS %s", DBI::dbQuoteIdentifier(out, name)))
  dbWriteTable(out, name, df, overwrite = TRUE)
  dbExecute(out, sprintf("CREATE INDEX %s ON %s (feature_id)",
                         DBI::dbQuoteIdentifier(out, paste0("idx_", name, "_feature_id")),
                         DBI::dbQuoteIdentifier(out, name)))
  dbExecute(out, paste(
    "INSERT OR REPLACE INTO pathway_meta VALUES",
    "(?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?)"),
    params = row)
  invisible(dbCommit(out))
  on.exit()
  invisible(name)
}

started_all <- proc.time()[["elapsed"]]
for (k in seq_len(nrow(work))) {
  project <- work$project[[k]]; collection <- work$collection[[k]]
  name <- table_name(project, collection)
  label <- sprintf("%-12s x %-26s", project, collection)
  if (!opt$force && is_built(project, collection)) {
    cat(sprintf("[%s] %s skipped (exists)\n", format(Sys.time(), "%H:%M:%S"), label))
    next
  }
  gene_sets <- sets[[collection]]
  df <- dbGetQuery(con, sprintf("SELECT * FROM %s",
                                DBI::dbQuoteIdentifier(con, paste0(project, "_mRNA"))))
  rn <- df[["feature_id"]]
  df[["feature_id"]] <- NULL
  expression_rows <- nrow(df)
  # drop = FALSE keeps one sample as a column; the matrix is numeric from
  # the start, so GSVA sees doubles and not a character matrix cast late
  expr <- as.matrix(df[, , drop = FALSE])
  storage.mode(expr) <- "double"
  rownames(expr) <- rn
  sample_fp <- rlang::hash(sort(colnames(expr)))

  # Same matching as the package: upper-case symbols, one row per symbol,
  # and a gene with no value at all is not measured. Counting it would make a
  # small set look large enough, and GSVA then scores the whole set NA:
  # GOMF_MRNA_CDS_BINDING has five genes, two of them empty in cmp_broad.
  rownames(expr) <- toupper(rownames(expr))
  expr <- expr[!duplicated(rownames(expr)), , drop = FALSE]
  measured <- rownames(expr)[rowSums(is.finite(expr)) > 0L]
  matched <- lapply(gene_sets, function(g) intersect(g, measured))
  sizes <- lengths(matched)
  keep <- sizes >= min_size & sizes <= max_size
  if (!any(keep)) stop(label, ": no gene set has ", min_size, "-", max_size,
                       " matched genes", call. = FALSE)

  param <- gsvaParam(expr, matched[keep], kcdf = "Gaussian",
                     minSize = min_size, maxSize = max_size, use = na_use)
  # Forking pays only on a matrix without missing values. With missing
  # values GSVA's per-chunk rank and walk code is pathological under
  # MulticoreParam: cmp_pdo x GO MF took 32 s serial but did not finish in
  # 20 min with 4 workers, and cmp_sanger x GO MF took 351 s with 4 workers
  # against ~56 s estimated serial. So the datasets with gaps run serial.
  parallel <- opt$workers > 1L && .Platform$OS.type != "windows" &&
    !anyNA(expr)
  bp <- if (parallel) MulticoreParam(workers = opt$workers) else SerialParam()
  t0 <- proc.time()[["elapsed"]]
  scores <- gsva(param, verbose = FALSE, BPPARAM = bp)
  elapsed <- proc.time()[["elapsed"]] - t0

  storage.mode(scores) <- "double"
  # "v2026.1" from "h.all.v2026.1.Hs"
  version <- sub(pattern = ".*\\.v([0-9.]+)\\.Hs$", replacement = "\\1", x = collection)
  write_table(project, collection, scores, list(
    project, collection, paste0(project, "_mRNA"),
    length(gene_sets), nrow(scores), ncol(scores), sum(is.na(scores)),
    version, as.character(packageVersion("GSVA")),
    "gsva", "Gaussian", na_use, min_size, max_size,
    format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"), round(elapsed, 3),
    expression_rows, sample_fp, gmt_keys[[collection]]))
  cat(sprintf("[%s] %s %5d pathways x %4d samples  NA %6d  %7.1f s\n",
              format(Sys.time(), "%H:%M:%S"), label, nrow(scores), ncol(scores),
              sum(is.na(scores)), elapsed))
  rm(expr, scores, matched, param); gc(verbose = FALSE)
}
invisible(dbExecute(out, "PRAGMA wal_checkpoint(TRUNCATE)"))
cat(sprintf("\nDone in %.1f min. %d tables, %.0f MB -> %s\n",
            (proc.time()[["elapsed"]] - started_all) / 60, nrow(work),
            file.size(out_path) / 1024^2, normalizePath(out_path)))

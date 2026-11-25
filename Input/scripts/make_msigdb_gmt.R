#!/usr/bin/env Rscript
# Generate MSigDB GMT files from the msigdbr package.
#
# Why not download the official GMT: gsea-msigdb.org requires a login, and the
# browser download is not reproducible. msigdbr ships the same gene sets and
# was verified to reproduce the official files byte-for-byte in membership and
# gene order (KEGG legacy 186/186, GO BP 7538/7538).
#
# Output format matches the official GMT: name, description (geneset URL),
# then one gene symbol per column.
#
# Usage:
#   Rscript Input/scripts/make_msigdb_gmt.R [output_dir]
#
# The msigdbr cache is downloaded once into
# ~/Library/Caches/org.R-project.R/R/msigdbr (or the platform equivalent).

suppressPackageStartupMessages(library(msigdbr))

OUT_DIR <- if (length(commandArgs(trailingOnly = TRUE)) > 0L) {
  commandArgs(trailingOnly = TRUE)[[1]]
} else {
  "Input/others/gene/msigdb"
}

dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

# name -> (collection, subcollection, official file stem)
COLLECTIONS <- list(
  list(name = "hallmark", collection = "H", subcollection = NULL,
       stem = "h.all"),
  list(name = "kegg_legacy", collection = "C2", subcollection = "CP:KEGG_LEGACY",
       stem = "c2.cp.kegg_legacy"),
  list(name = "reactome", collection = "C2", subcollection = "CP:REACTOME",
       stem = "c2.cp.reactome"),
  list(name = "go_bp", collection = "C5", subcollection = "GO:BP",
       stem = "c5.go.bp"),
  list(name = "go_cc", collection = "C5", subcollection = "GO:CC",
       stem = "c5.go.cc"),
  list(name = "go_mf", collection = "C5", subcollection = "GO:MF",
       stem = "c5.go.mf")
)

geneset_url <- function(name) {
  paste0("https://www.gsea-msigdb.org/gsea/msigdb/human/geneset/", name)
}

for (spec in COLLECTIONS) {
  args <- list(species = "Homo sapiens", collection = spec$collection)
  if (!is.null(spec$subcollection)) args$subcollection <- spec$subcollection
  db <- as.data.frame(do.call(msigdbr::msigdbr, args))

  version <- unique(db$db_version)
  stopifnot(length(version) == 1L)
  version <- version[[1]]

  # One row per gene set: genes in the order msigdbr returns them, which is
  # the official GMT order.
  db$gs_name <- factor(db$gs_name)
  split_genes <- split(db$gene_symbol, db$gs_name)

  file <- file.path(OUT_DIR, sprintf("%s.v%s.symbols.gmt", spec$stem, version))
  con <- file(file, open = "wb")
  on.exit(close(con), add = TRUE)
  for (name in names(split_genes)) {
    genes <- unique(split_genes[[name]])
    writeLines(
      paste(c(name, geneset_url(name), genes), collapse = "\t"),
      con
    )
  }
  close(con)
  on.exit()

  n_genes <- vapply(split_genes, function(g) length(unique(g)), integer(1))
  cat(sprintf("%-12s %-24s %5d sets  %8d genes  %s\n",
              spec$name, paste(c(spec$collection, spec$subcollection), collapse = ":"),
              length(split_genes), sum(n_genes), basename(file)))
}

cat("\nWrote GMT files to ", normalizePath(OUT_DIR), "\n", sep = "")
cat("License: MSigDB is CC BY 4.0; KEGG-derived sets carry extra conditions.\n")
cat("See https://www.gsea-msigdb.org/gsea/msigdb_license_terms.jsp\n")

# R/genesets.R — gene-set collections: built-in MSigDB GMTs and user sets
#
# A collection is one .gmt file. Built-in collections live under
# $DROMAS_MSIGDB_DIR (default: Input/others/gene/msigdb, regenerated with
# Input/scripts/make_msigdb_gmt.R); user collections live under
# $DROMAS_GENESETS_DIR (default: <msigdb>/custom). Parsed files are cached in
# process memory keyed by path + mtime + size.

.dromas_geneset_cache <- new.env(parent = emptyenv())

#' Directory holding the built-in MSigDB GMT files
#'
#' Resolution order: `DROMAS_MSIGDB_DIR`, then `Input/others/gene/msigdb`
#' found by walking up from the working directory, then the package
#' `extdata/msigdb` snapshot.
#'
#' @return Normalized directory path (the directory need not exist).
#' @export
dromas_geneset_builtin_dir <- function() {
  env <- Sys.getenv("DROMAS_MSIGDB_DIR", unset = "")
  if (nzchar(env)) return(normalizePath(env, mustWork = FALSE))
  root <- getwd()
  repeat {
    candidate <- file.path(root, "Input", "others", "gene", "msigdb")
    if (dir.exists(candidate)) return(normalizePath(candidate))
    parent <- dirname(root)
    if (identical(parent, root)) break
    root <- parent
  }
  normalizePath(system.file("extdata", "msigdb", package = "DROMAS"),
                mustWork = FALSE)
}

#' Directory holding user-created gene-set collections
#'
#' Resolution order: `DROMAS_GENESETS_DIR`, then `custom` inside
#' [dromas_geneset_builtin_dir()].
#'
#' @return Normalized directory path (created on first write).
#' @export
dromas_geneset_custom_dir <- function() {
  env <- Sys.getenv("DROMAS_GENESETS_DIR", unset = "")
  if (nzchar(env)) return(normalizePath(env, mustWork = FALSE))
  normalizePath(file.path(dromas_geneset_builtin_dir(), "custom"),
                mustWork = FALSE)
}

# Collection id from a GMT file name: strip ".gmt" and a trailing ".symbols",
# so h.all.v2026.1.Hs.symbols.gmt -> h.all.v2026.1.Hs.
.dromas_geneset_id <- function(file) {
  id <- sub("\\.gmt$", "", basename(file))
  sub("\\.symbols$", "", id)
}

.dromas_geneset_version <- function(id) {
  m <- regmatches(id, regexpr("\\.v[0-9][0-9A-Za-z.]*$", id))
  if (length(m) == 1L) sub("^\\.v", "", m) else NA_character_
}

.dromas_geneset_stem <- function(id) {
  sub("\\.v[0-9][0-9A-Za-z.]*$", "", id)
}

.dromas_geneset_label <- function(id) {
  stem <- .dromas_geneset_stem(id)
  known <- c(
    "h.all" = "HALLMARK",
    "c2.cp.reactome" = "REACTOME",
    "c2.cp.kegg_legacy" = "KEGG legacy",
    "c2.cp.kegg_medicus" = "KEGG MEDICUS",
    "c5.go.bp" = "GO BP",
    "c5.go.cc" = "GO CC",
    "c5.go.mf" = "GO MF"
  )
  if (stem %in% names(known)) unname(known[[stem]]) else id
}

.dromas_geneset_cache_key <- function(file) {
  info <- file.info(file)
  paste(normalizePath(file), as.numeric(info$mtime), info$size, sep = "::")
}

# Parse a GMT file with cache. Returns a named list of character vectors plus
# the per-set descriptions in attribute "description".
.dromas_read_gmt_file <- function(file) {
  key <- .dromas_geneset_cache_key(file)
  hit <- .dromas_geneset_cache[[key]]
  if (!is.null(hit)) return(hit)
  text <- readLines(file, warn = FALSE, encoding = "UTF-8")
  sets <- dromas_parse_gmt(paste(text, collapse = "\n"))
  .dromas_geneset_cache[[key]] <- sets
  sets
}

.dromas_forget_geneset_file <- function(file) {
  keys <- ls(.dromas_geneset_cache)
  prefix <- paste(normalizePath(file, mustWork = FALSE), "::", sep = "")
  for (key in keys[startsWith(keys, prefix)]) {
    rm(list = key, envir = .dromas_geneset_cache)
  }
}

#' Parse GMT text into named gene sets
#'
#' Every non-blank line must be `SET<TAB>description<TAB>gene...` with at
#' least one gene. Genes are upper-cased and de-duplicated; duplicate set
#' names are an error. Errors report line numbers.
#'
#' @param text GMT text.
#' @return Named list of character vectors; descriptions in
#'   `attr(,"description")`.
#' @export
dromas_parse_gmt <- function(text) {
  lines <- strsplit(paste(text, collapse = "\n"), "\n", fixed = TRUE)[[1]]
  sets <- list()
  descriptions <- character(0)
  origins <- integer(0)
  for (i in seq_along(lines)) {
    line <- sub("\r$", "", lines[[i]])
    if (!nzchar(trimws(line))) next
    fields <- strsplit(line, "\t", fixed = TRUE)[[1]]
    if (length(fields) < 3L) {
      stop("line ", i, ": expected SET<TAB>description<TAB>genes, got ",
           length(fields), " field(s)", call. = FALSE)
    }
    name <- trimws(fields[[1]])
    if (!grepl("^[A-Za-z0-9_.:-]+$", name)) {
      stop("line ", i, ": invalid set name '", name, "'",
           call. = FALSE)
    }
    genes <- unique(toupper(trimws(fields[-(1:2)])))
    genes <- genes[nzchar(genes)]
    if (!length(genes)) {
      stop("line ", i, ": empty gene set '", name, "'", call. = FALSE)
    }
    if (name %in% names(sets)) {
      stop("line ", i, ": duplicate set name '", name, "' (first seen on line ",
           origins[[match(name, names(sets))]], ")", call. = FALSE)
    }
    sets[[name]] <- genes
    descriptions[[name]] <- trimws(fields[[2]])
    origins[[name]] <- i
  }
  if (!length(sets)) stop("no gene sets found", call. = FALSE)
  attr(sets, "description") <- descriptions
  sets
}

#' Parse free-text gene names into a unique upper-case vector
#'
#' Accepts newline, comma, semicolon, tab or space separated symbols.
#'
#' @param text Gene text.
#' @return Character vector.
#' @export
dromas_parse_gene_list <- function(text) {
  parts <- strsplit(paste(text, collapse = ","), "[,;\n\r\t ]+", perl = TRUE)[[1]]
  genes <- unique(toupper(trimws(parts)))
  genes <- genes[nzchar(genes)]
  if (!length(genes)) stop("no gene symbols found", call. = FALSE)
  genes
}

.dromas_geneset_files <- function() {
  dirs <- c(builtin = dromas_geneset_builtin_dir(),
            custom = dromas_geneset_custom_dir())
  rows <- lapply(names(dirs), function(source) {
    dir <- dirs[[source]]
    files <- if (dir.exists(dir)) {
      list.files(dir, pattern = "\\.gmt$", full.names = TRUE)
    } else {
      character(0)
    }
    data.frame(id = vapply(files, .dromas_geneset_id, character(1)),
               file = files,
               source = rep(source, length(files)),
               stringsAsFactors = FALSE)
  })
  do.call(rbind, rows)
}

.dromas_geneset_resolve <- function(collection) {
  if (is.null(collection) || !nzchar(collection)) {
    stop("gene set collection is required", call. = FALSE)
  }
  files <- .dromas_geneset_files()
  hit <- files[files$id == collection, , drop = FALSE]
  if (!nrow(hit)) {
    stop("gene set collection not found: ", collection,
         if (nrow(files)) paste0(" (available: ",
                                 paste(utils::head(files$id, 8), collapse = ", "),
                                 ")") else "",
         call. = FALSE)
  }
  # custom wins only when ids do not collide; creation rejects collisions
  row <- hit[hit$source == "custom", , drop = FALSE]
  if (!nrow(row)) row <- hit[1, , drop = FALSE]
  list(id = row$id[[1]], file = row$file[[1]], source = row$source[[1]])
}

#' List available gene-set collections
#'
#' One row per collection. When several MSigDB releases of the same collection
#' sit side by side (say `h.all.v2025.1` and `h.all.v2026.1`), only the newest
#' is listed, so every picker shows one HALLMARK row; older files stay
#' resolvable by their full id.
#'
#' @param geneset_dir,custom_dir Override the built-in / user directories.
#' @return data.frame with `id`, `label`, `source`, `version`, `n_sets`,
#'   `n_genes`.
#' @export
dromas_geneset_collections <- function(geneset_dir = NULL, custom_dir = NULL) {
  if (!is.null(geneset_dir)) {
    withr_dir <- Sys.getenv("DROMAS_MSIGDB_DIR", unset = "")
    Sys.setenv(DROMAS_MSIGDB_DIR = geneset_dir)
    on.exit(if (nzchar(withr_dir)) Sys.setenv(DROMAS_MSIGDB_DIR = withr_dir) else
      Sys.unsetenv("DROMAS_MSIGDB_DIR"), add = TRUE)
  }
  if (!is.null(custom_dir)) {
    withr_custom <- Sys.getenv("DROMAS_GENESETS_DIR", unset = "")
    Sys.setenv(DROMAS_GENESETS_DIR = custom_dir)
    on.exit(if (nzchar(withr_custom)) Sys.setenv(DROMAS_GENESETS_DIR = withr_custom) else
      Sys.unsetenv("DROMAS_GENESETS_DIR"), add = TRUE)
  }
  files <- .dromas_geneset_files()
  if (!nrow(files)) {
    return(data.frame(id = character(0), label = character(0),
                      source = character(0), version = character(0),
                      n_sets = integer(0), n_genes = integer(0),
                      stringsAsFactors = FALSE))
  }
  # Several releases of one collection must not show up as identical rows in
  # a picker. Keep the newest release per collection; ordering ascending and
  # dropping all but the last row of each group does that, and gives an
  # unversioned file the oldest rank.
  files$stem <- vapply(files$id, .dromas_geneset_stem, character(1))
  files$version <- vapply(files$id, .dromas_geneset_version, character(1))
  files$rank <- ifelse(is.na(files$version), "", files$version)
  files <- files[order(files$source, files$stem, files$rank), , drop = FALSE]
  files <- files[!duplicated(paste(files$source, files$stem), fromLast = TRUE), ,
                 drop = FALSE]
  files <- files[order(files$source, files$id), , drop = FALSE]
  stats <- lapply(seq_len(nrow(files)), function(i) {
    sets <- .dromas_read_gmt_file(files$file[[i]])
    data.frame(n_sets = length(sets),
               n_genes = sum(lengths(sets)), stringsAsFactors = FALSE)
  })
  out <- cbind(files[, c("id", "source")],
               do.call(rbind, stats))
  out$label <- vapply(out$id, .dromas_geneset_label, character(1))
  out$version <- files$version
  out[, c("id", "label", "source", "version", "n_sets", "n_genes")]
}

#' List the gene sets inside one collection
#'
#' @param collection Collection id (see [dromas_geneset_collections()]).
#' @param query Optional case-insensitive substring filter on set names.
#' @param limit,offset Paging.
#' @return data.frame with `set`, `n_genes`, `description`, `n_total`.
#' @export
dromas_geneset_sets <- function(collection, query = NULL, limit = 500L,
                                offset = 0L) {
  resolved <- .dromas_geneset_resolve(collection)
  sets <- .dromas_read_gmt_file(resolved$file)
  names_all <- names(sets)
  if (!is.null(query) && nzchar(query)) {
    keep <- grepl(tolower(query), tolower(names_all), fixed = TRUE)
    names_all <- names_all[keep]
  }
  n_total <- length(names_all)
  offset <- max(0L, as.integer(offset))
  limit <- max(1L, min(5000L, as.integer(limit)))
  page <- if (offset < n_total) {
    names_all[seq.int(offset + 1L, min(offset + limit, n_total))]
  } else {
    character(0)
  }
  data.frame(
    set = page,
    n_genes = vapply(page, function(s) length(sets[[s]]), integer(1)),
    description = vapply(page, function(s) {
      d <- attr(sets, "description")
      if (!is.null(d)) unname(d[[s]]) else ""
    }, character(1)),
    n_total = rep.int(n_total, length(page)),
    stringsAsFactors = FALSE
  )
}

#' Member genes of one gene set
#'
#' @param collection Collection id.
#' @param set Set name.
#' @return Character vector of gene symbols.
#' @export
dromas_geneset_genes <- function(collection, set) {
  resolved <- .dromas_geneset_resolve(collection)
  sets <- .dromas_read_gmt_file(resolved$file)
  if (!set %in% names(sets)) {
    stop("gene set not found: ", set, " (collection ", collection, ")",
         call. = FALSE)
  }
  sets[[set]]
}

#' TERM2GENE table for clusterProfiler
#'
#' @param collection Collection id.
#' @return data.frame with `term` and `gene` columns.
#' @export
dromas_geneset_term2gene <- function(collection) {
  resolved <- .dromas_geneset_resolve(collection)
  sets <- .dromas_read_gmt_file(resolved$file)
  data.frame(
    term = rep(names(sets), lengths(sets)),
    gene = unlist(sets, use.names = FALSE),
    stringsAsFactors = FALSE
  )
}

# Atomic write of one .gmt file into the user directory.
.dromas_write_gmt <- function(collection, sets, description = "") {
  if (!grepl("^[A-Za-z0-9_.:-]+$", collection)) {
    stop("invalid collection name '", collection, "'", call. = FALSE)
  }
  builtin_ids <- .dromas_geneset_files()
  if (collection %in% builtin_ids$id) {
    stop("collection name '", collection,
         "' collides with a built-in collection", call. = FALSE)
  }
  dir <- dromas_geneset_custom_dir()
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  target <- file.path(dir, paste0(collection, ".gmt"))
  tmp <- tempfile(pattern = collection, tmpdir = dir, fileext = ".gmt")
  desc <- attr(sets, "description")
  on.exit(unlink(tmp), add = TRUE)
  con <- file(tmp, open = "wb")
  for (name in names(sets)) {
    d <- if (!is.null(desc) && nzchar(desc[[name]])) desc[[name]] else
      description
    writeLines(paste(c(name, d, sets[[name]]), collapse = "\t"), con)
  }
  close(con)
  if (!file.rename(tmp, target)) {
    stop("could not write ", target, call. = FALSE)
  }
  .dromas_forget_geneset_file(target)
  invisible(target)
}

#' Create a user gene-set collection
#'
#' `mode = "single"` writes one set named `name` from `genes` (text or
#' vector). `mode = "gmt"` / `"multi"` parses `gmt` text (multiple sets) into
#' a collection named `collection`.
#'
#' @param mode `"single"`, `"multi"` or `"gmt"` (the last two are aliases).
#' @param name Set name for `mode = "single"`.
#' @param genes Gene symbols for `mode = "single"`.
#' @param gmt GMT text for `mode = "multi"` / `"gmt"`.
#' @param collection Collection id for `mode = "multi"` / `"gmt"`.
#' @param description Optional description stored with the set(s).
#' @return List with `id`, `source`, `n_sets`, `n_genes`.
#' @export
dromas_geneset_create <- function(mode = c("single", "multi", "gmt"),
                                  name = NULL, genes = NULL, gmt = NULL,
                                  collection = NULL, description = "") {
  mode <- match.arg(mode)
  if (identical(mode, "single")) {
    if (is.null(name) || !nzchar(name)) {
      stop("name is required for a single gene set", call. = FALSE)
    }
    if (!grepl("^[A-Za-z0-9_.:-]+$", name)) {
      stop("invalid set name '", name, "'", call. = FALSE)
    }
    genes <- if (is.character(genes) && length(genes) == 1L &&
                 grepl("[,;\n\r\t ]", genes)) {
      dromas_parse_gene_list(genes)
    } else {
      unique(toupper(trimws(as.character(genes))))
    }
    genes <- genes[nzchar(genes)]
    if (!length(genes)) stop("no gene symbols found", call. = FALSE)
    sets <- list(genes)
    names(sets) <- name
    attr(sets, "description") <- setNames(description, name)
    id <- name
  } else {
    if (is.null(gmt) || !nzchar(gmt)) {
      stop("gmt text is required", call. = FALSE)
    }
    if (nchar(gmt) > 20e6) stop("gene set text exceeds 20 MB", call. = FALSE)
    sets <- dromas_parse_gmt(gmt)
    id <- collection
    if (is.null(id) || !nzchar(id)) {
      stop("collection is required for multiple gene sets", call. = FALSE)
    }
  }
  .dromas_write_gmt(id, sets, description = description)
  list(id = id, source = "custom", n_sets = length(sets),
       n_genes = sum(lengths(sets)))
}

#' Delete a user gene-set collection
#'
#' Built-in collections cannot be deleted.
#'
#' @param collection Collection id.
#' @return `TRUE` on success.
#' @export
dromas_geneset_delete <- function(collection) {
  resolved <- .dromas_geneset_resolve(collection)
  if (identical(resolved$source, "builtin")) {
    stop("built-in collection '", collection, "' cannot be deleted",
         call. = FALSE)
  }
  .dromas_forget_geneset_file(resolved$file)
  unlink(resolved$file)
  invisible(TRUE)
}

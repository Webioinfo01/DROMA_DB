# R/pathway.R — pathway scores as a virtual feature type
#
# A GSVA score matrix has the same shape as an mRNA matrix (features x
# samples), so the analysis layer should treat it as one. Instead of adding a
# pathway branch to every analysis, a pathway "table" is a virtual name that
# the two low-level entry points recognise:
#
#   .dromas_sample_columns()  -> the sample columns of the mRNA table
#   dromas_load_matrix()      -> cached GSVA scores, subset to the request
#
# Everything above them (sample matching, Spearman, pooling, screens) is
# untouched. Scores are computed once per (project, collection, method) and
# kept in a small in-process cache.

.dromas_pathway_marker <- "__pathway__"

.dromas_pathway_cache <- new.env(parent = emptyenv())
.dromas_pathway_lru <- new.env(parent = emptyenv())
.dromas_pathway_lru$order <- character(0)

.dromas_pathway_cache_size <- function() {
  size <- suppressWarnings(as.integer(Sys.getenv("DROMAS_GSVA_CACHE_SIZE",
                                                 "6")))
  if (is.na(size) || size < 0L) 0L else size
}

# How GSVA treats a missing expression value. "na.rm" drops the gene from
# the pathway in that sample and the pathway keeps a score. GSVA's own
# default, "everything", makes the whole pathway NA in every sample as soon
# as one of its genes is missing. Input/scripts/make_pathway_sqlite.R writes
# the precomputed tables with this same value.
.dromas_gsva_na_use <- "na.rm"

#' Is this the pathway feature type?
#' @noRd
.dromas_is_pathway_type <- function(feature_type) {
  identical(feature_type, "pathway")
}

#' Virtual table name for a project's pathway scores
#'
#' @param project Omics project.
#' @param collection Gene-set collection id.
#' @return `"<project>__pathway__<collection>"`.
#' @export
dromas_pathway_table <- function(project, collection) {
  paste0(project, .dromas_pathway_marker, collection)
}

#' Parse a virtual pathway table name
#'
#' Returns `NULL` for any other table name.
#'
#' @param table Table name.
#' @return List with `project` and `collection`, or `NULL`.
#' @export
dromas_pathway_parse <- function(table) {
  if (!is.character(table) || length(table) != 1L) return(NULL)
  parts <- strsplit(table, .dromas_pathway_marker, fixed = TRUE)[[1]]
  if (length(parts) != 2L) return(NULL)
  project <- parts[[1]]
  collection <- parts[[2]]
  if (!nzchar(project) || !nzchar(collection)) return(NULL)
  list(project = project, collection = collection)
}

#' Wide mRNA tables that can carry pathway scores
#'
#' GSVA estimates a kernel density over each sample's genes, so it needs
#' expression on its measured scale. A `_zscore` table has been standardised
#' per gene, which removes that distribution and is not reversible, so scores
#' computed on it are not comparable to the log2 datasets. HKUPDO and LICOB
#' store their mRNA only as z-scores and are therefore not pathway datasets.
#'
#' @param con A read-only DROMAS connection.
#' @param project Project name.
#' @return Character vector of wide, non-z-scored mRNA table names.
#' @keywords internal
#' @noRd
.dromas_pathway_expression_tables <- function(con, project) {
  tables <- .dromas_feature_type_tables(con, project, "mRNA")
  tables <- tables[vapply(tables, function(t) {
    identical(.dromas_table_layout(con, t), "wide")
  }, logical(1))]
  tables[!grepl("_zscore$", tables)]
}

#' Projects that can carry pathway scores
#'
#' Pathway scores need mRNA on its measured scale, so only projects with a
#' wide, non-z-scored mRNA table qualify. The z-scored expression datasets
#' (HKUPDO, LICOB) are excluded.
#'
#' @param con A read-only DROMAS connection.
#' @return Character vector of project names.
#' @export
dromas_projects_with_pathway <- function(con) {
  projects <- dromas_project_info(con)$project_name
  projects[vapply(projects, function(p) {
    length(.dromas_pathway_expression_tables(con, p)) > 0L
  }, logical(1))]
}

.dromas_pathway_mrna_table <- function(con, project) {
  tables <- .dromas_pathway_expression_tables(con, project)
  if (!length(tables)) {
    wide <- .dromas_feature_type_tables(con, project, "mRNA")
    wide <- wide[vapply(wide, function(t) {
      identical(.dromas_table_layout(con, t), "wide")
    }, logical(1))]
    if (length(wide)) {
      stop("Project ", project, " stores its mRNA as z-scores (", wide[[1]],
           "); pathway scores need log2 expression, so this dataset has no ",
           "pathway features", call. = FALSE)
    }
    stop("Project ", project, " has no mRNA expression table; pathway scores ",
         "cannot be computed", call. = FALSE)
  }
  tables[[1]]
}

.dromas_pathway_cache_get <- function(key) {
  .dromas_pathway_cache[[key]]
}

.dromas_pathway_cache_put <- function(key, value) {
  size <- .dromas_pathway_cache_size()
  if (size == 0L) return(invisible(NULL))
  order <- .dromas_pathway_lru$order
  if (!key %in% order) order <- c(order, key)
  while (length(order) > size) {
    old <- order[[1]]
    order <- order[-1]
    rm(list = old, envir = .dromas_pathway_cache)
  }
  .dromas_pathway_lru$order <- order
  assign(key, value, envir = .dromas_pathway_cache)
  invisible(NULL)
}

#' Genes with at least one measured value
#'
#' @param expr Expression matrix, features in the rows.
#' @return The row names that have a finite value somewhere.
#' @noRd
.dromas_measured_features <- function(expr) {
  rownames(expr)[rowSums(is.finite(expr)) > 0L]
}

#' Match gene sets to the genes a dataset actually measures
#'
#' A gene that has no value in any sample is not measured by this dataset.
#' Leaving it in the match makes a small set look large enough, and GSVA then
#' scores the whole set NA in every sample: `GOMF_MRNA_CDS_BINDING` has five
#' genes, two of them empty in cmp_broad, so `use = "na.rm"` left three and
#' the pathway came back all-NA. Sets that fall below `min_size` measured
#' genes are dropped by the caller instead.
#'
#' @param expr Expression matrix, features in the rows, symbols upper-cased.
#' @param sets Named list of gene symbol vectors.
#' @return `list(matched, measured)`: per-set measured symbols and the
#'   measured symbols of the matrix.
#' @noRd
.dromas_pathway_matched_sets <- function(expr, sets) {
  measured <- .dromas_measured_features(expr)
  matched <- lapply(sets, function(g) intersect(toupper(g), measured))
  list(matched = matched, measured = measured)
}

#' GSVA execution backend
#'
#' `GSVA::gsva()` is serial by default. Gene sets are scored independently, so
#' the one run a screen pays for parallelises across them; more workers than
#' kept sets cannot help and are not started. `DROMAS_GSVA_WORKERS` overrides
#' the automatic choice (`min(8, cores, sets)`); `1` forces serial. Forking is
#' unavailable on Windows, which also falls back to serial.
#' A matrix with missing values is never forked: GSVA's per-chunk rank and
#' walk code degrades badly on one. cmp_pdo x GO MF finished in 32 s serial
#' and did not finish in 20 min with 4 workers; cmp_sanger x GO MF took 351 s
#' with 4 workers against ~56 s serial. Without missing values forking is the
#' point of the option, so it is kept there.
#'
#' @param n_sets Number of gene sets that will be scored.
#' @param any_na Whether the expression matrix has missing values.
#' @return A `BiocParallelParam`.
#' @noRd
.dromas_gsva_bpparam <- function(n_sets, any_na = FALSE) {
  workers <- suppressWarnings(as.integer(Sys.getenv("DROMAS_GSVA_WORKERS", "")))
  if (is.na(workers)) {
    cores <- suppressWarnings(parallel::detectCores(logical = TRUE))
    if (is.na(cores) || cores < 1L) cores <- 1L
    workers <- min(8L, cores)
  }
  workers <- max(1L, min(workers, n_sets))
  if (workers <= 1L || isTRUE(any_na) || .Platform$OS.type == "windows") {
    BiocParallel::SerialParam(progressbar = FALSE)
  } else {
    BiocParallel::MulticoreParam(workers = workers, progressbar = FALSE)
  }
}

#' Path to the precomputed pathway score database
#'
#' Scores are computed once into `Input/pathway.sqlite` by
#' `Input/scripts/make_pathway_sqlite.R`. Resolution order:
#' `DROMAS_PATHWAY_DB`, the directory of `DROMAS_DB`, then
#' `Input/pathway.sqlite` found by walking up from the working directory.
#' `NULL` when there is none, in which case every score is computed on demand.
#'
#' @return A file path, or `NULL`.
#' @export
dromas_pathway_db <- function() {
  env <- Sys.getenv("DROMAS_PATHWAY_DB", unset = "")
  if (nzchar(env)) {
    return(if (file.exists(env)) normalizePath(env) else NULL)
  }
  main <- Sys.getenv("DROMAS_DB", unset = "")
  if (nzchar(main)) {
    candidate <- file.path(dirname(normalizePath(main, mustWork = FALSE)),
                          "pathway.sqlite")
    if (file.exists(candidate)) return(normalizePath(candidate))
  }
  root <- getwd()
  repeat {
    candidate <- file.path(root, "Input", "pathway.sqlite")
    if (file.exists(candidate)) return(normalizePath(candidate))
    parent <- dirname(root)
    if (identical(parent, root)) break
    root <- parent
  }
  NULL
}

# One connection per path. Unlike dromas_connect() this does not open with
# immutable=1: the build appends collections to the file, and an immutable
# reader would miss the -wal content and could read a torn snapshot. The
# connection is made read-only with PRAGMA query_only instead.
.dromas_pathway_connections <- new.env(parent = emptyenv())

.dromas_pathway_connection <- function(path) {
  key <- normalizePath(path, mustWork = FALSE)
  hit <- .dromas_pathway_connections[[key]]
  if (!is.null(hit)) return(hit)
  con <- DBI::dbConnect(RSQLite::SQLite(), key)
  DBI::dbExecute(con, "PRAGMA query_only = ON")
  .dromas_pathway_connections[[key]] <- con
  con
}

#' A stored score table, when the build script made one
#'
#' The table is used when it was built for the expression table the caller is
#' about to read, with the same sample count and the same missing-value rule.
#' The first check is provenance, not a formality: the score database is
#' resolved from a path, not from the connection, so pointing it at another
#' `droma.sqlite` with a table of the same name would otherwise return scores
#' for samples the analysis does not have. The GSVA version that built the
#' table is recorded in `pathway_meta` but is not enforced: the scores are
#' frozen data, like every other feature table, and refusing them over a
#' version difference would send a small server into a minutes-long recompute
#' of a table that is already there. The build records the expression row
#' count, a hash of the sample names and the GMT file fingerprint; a table
#' built before those columns existed is accepted as-is (the `n_samples`
#' check still applies). Anything that does not match falls back to
#' computing.
#' @param analysis_con The read-only connection of the analysis, which owns
#'   the expression table the scores must describe.
#' @param expression_table The mRNA table the caller will read.
#' @param gmt_key Fingerprint of the collection file, as
#'   [.dromas_geneset_cache_key()] returns it.
#' @param rows Gene sets to read; `NULL` reads the whole table.
#' @param probe `TRUE` runs every check and returns `TRUE` instead of the
#'   scores, so a caller can ask whether a table would be used without
#'   reading it.
#' @return `list(scores, meta)`, `TRUE` when `probe`, or `NULL`.
#' @noRd
.dromas_pathway_precomputed <- function(project, collection, method,
                                        min_size, max_size, source,
                                        analysis_con, expression_table,
                                        gmt_key, rows = NULL, probe = FALSE) {
  if (identical(source, "compute") || !identical(method, "gsva")) return(NULL)
  path <- dromas_pathway_db()
  if (is.null(path)) return(NULL)
  con <- tryCatch(.dromas_pathway_connection(path), error = function(e) NULL)
  if (is.null(con)) return(NULL)
  meta <- tryCatch(
    DBI::dbGetQuery(con, paste("SELECT * FROM pathway_meta",
                               "WHERE project = ? AND collection = ?"),
                    params = list(project, collection)),
    error = function(e) NULL
  )
  if (is.null(meta) || nrow(meta) != 1L) return(NULL)
  if (!identical(as.integer(meta$min_size[[1]]), as.integer(min_size)) ||
      !identical(as.integer(meta$max_size[[1]]), as.integer(max_size)) ||
      !identical(meta$na_use[[1]], .dromas_gsva_na_use)) {
    return(NULL)
  }
  # The GSVA version that built the table is provenance, not a gate: the
  # scores are frozen data, and a version difference must not turn a small
  # server's pathway request into a minutes-long recompute.
  if (!identical(meta$expression_table[[1]], expression_table) ||
      !.dromas_table_exists(analysis_con, expression_table)) {
    return(NULL)
  }
  current_samples <- .dromas_sample_columns(analysis_con, expression_table)
  if (!identical(as.integer(meta$n_samples[[1]]), length(current_samples))) {
    return(NULL)
  }
  if ("expression_rows" %in% names(meta) &&
      is.finite(meta$expression_rows[[1]]) && meta$expression_rows[[1]] > 0) {
    rows <- DBI::dbGetQuery(
      analysis_con,
      sprintf("SELECT COUNT(*) AS n FROM %s",
              as.character(DBI::dbQuoteIdentifier(analysis_con,
                                                  expression_table)))
    )$n[[1]]
    if (!identical(as.integer(rows), as.integer(meta$expression_rows[[1]]))) {
      return(NULL)
    }
  }
  if ("sample_fingerprint" %in% names(meta) &&
      nzchar(meta$sample_fingerprint[[1]]) &&
      !identical(meta$sample_fingerprint[[1]],
                 rlang::hash(sort(current_samples)))) {
    return(NULL)
  }
  if ("gmt_fingerprint" %in% names(meta) &&
      nzchar(meta$gmt_fingerprint[[1]]) &&
      !identical(meta$gmt_fingerprint[[1]], gmt_key)) {
    return(NULL)
  }
  table <- dromas_pathway_table(project, collection)
  if (!DBI::dbExistsTable(con, table)) return(NULL)
  if (probe) return(TRUE)
  sql_table <- as.character(DBI::dbQuoteIdentifier(con, table))
  rows <- if (is.null(rows)) character(0) else unique(as.character(rows))
  df <- if (length(rows)) {
    # Only the asked-for sets, through the feature_id index the build makes.
    # A set the dataset dropped is left out; the caller reports it.
    .dromas_read_rows(con, sql_table, rows)
  } else {
    DBI::dbGetQuery(con, sprintf("SELECT * FROM %s", sql_table))
  }
  feature_id <- df[["feature_id"]]
  df[["feature_id"]] <- NULL
  scores <- as.matrix(df)
  storage.mode(scores) <- "double"
  rownames(scores) <- feature_id
  list(
    scores = scores,
    meta = list(
      project = project, collection = collection, source = "precomputed",
      expression_table = meta$expression_table[[1]],
      expression_scale = "log2tpm",
      method = meta$method[[1]],
      min_size = as.integer(meta$min_size[[1]]),
      max_size = as.integer(meta$max_size[[1]]),
      na_use = meta$na_use[[1]],
      n_sets_used = nrow(scores),
      n_sets_dropped = as.integer(meta$n_sets_total[[1]]) - nrow(scores),
      workers = NA_integer_, elapsed_sec = NA_real_,
      built_at = meta$built_at[[1]], pathway_db = path
    )
  )
}

#' Which precomputed pathway score tables a request would use
#'
#' Runs the checks [dromas_gsva_scores()] makes before it reads a stored
#' table (GSVA version, size window, expression table, sample and GMT
#' fingerprints) for every dataset that can carry pathway scores and every
#' gene-set collection, without reading a score. A table that fails one of
#' them is not an error: the score is computed on demand, which costs
#' seconds to minutes. This makes that visible, at start-up or from a
#' prompt, instead of leaving it to be noticed as a slow request.
#'
#' @param con A read-only DROMAS connection.
#' @return A data.frame with `project`, `collection`, `usable` (logical),
#'   `built_at` (when the table was built, `NA` when there is none) and
#'   `reason` (why it would not be used, empty when it would).
#' @export
dromas_pathway_inventory <- function(con) {
  path <- dromas_pathway_db()
  collections <- tryCatch(dromas_geneset_collections()$id, error = function(e) character(0))
  projects <- tryCatch(dromas_projects_with_pathway(con), error = function(e) character(0))
  if (!length(projects) || !length(collections)) {
    return(data.frame(project = character(0), collection = character(0),
                      usable = logical(0), built_at = character(0),
                      reason = character(0), stringsAsFactors = FALSE))
  }
  meta <- NULL
  if (!is.null(path)) {
    pcon <- tryCatch(.dromas_pathway_connection(path), error = function(e) NULL)
    if (!is.null(pcon)) {
      meta <- tryCatch(DBI::dbGetQuery(pcon, "SELECT * FROM pathway_meta"),
                       error = function(e) NULL)
    }
  }
  rows <- lapply(projects, function(project) {
    mrna <- tryCatch(.dromas_pathway_mrna_table(con, project),
                     error = function(e) NULL)
    lapply(collections, function(collection) {
      resolved <- tryCatch(.dromas_geneset_resolve(collection), error = function(e) NULL)
      m <- if (is.null(meta)) NULL else
        meta[meta$project == project & meta$collection == collection, , drop = FALSE]
      built <- if (!is.null(m) && nrow(m) == 1L) m$built_at[[1]] else NA_character_
      reason <- character(0)
      if (is.null(path)) {
        reason <- "no pathway.sqlite"
      } else if (is.null(meta)) {
        reason <- "pathway.sqlite cannot be read"
      } else if (is.null(m) || nrow(m) != 1L) {
        reason <- "no table built"
      } else if (is.null(mrna)) {
        reason <- "no measured-scale mRNA table"
      } else if (is.null(resolved)) {
        reason <- "gene-set collection not found"
      } else {
        usable <- !is.null(.dromas_pathway_precomputed(
          project, collection, "gsva", 5L, 500L, "auto",
          analysis_con = con, expression_table = mrna,
          gmt_key = .dromas_geneset_cache_key(resolved$file), probe = TRUE
        ))
        if (!usable) reason <- "inputs changed since it was built (rebuild)"
      }
      data.frame(project = project, collection = collection,
                 usable = length(reason) == 0L, built_at = built,
                 reason = paste(reason, collapse = "; "),
                 stringsAsFactors = FALSE)
    })
  })
  out <- do.call(rbind, unlist(rows, recursive = FALSE))
  rownames(out) <- NULL
  out
}

#' Rows of a table by feature id, in the order asked for
#'
#' Reads through the `feature_id` index in chunks, so SQLite's bound-parameter
#' limit is never met, and returns the rows in the request's order. A feature
#' that is not in the table is left out; no row matching gives the table's
#' shape with no rows in it.
#'
#' @param con A connection.
#' @param sql_table Quoted table name.
#' @param rows Feature ids.
#' @return A data.frame with a `feature_id` column.
#' @noRd
.dromas_read_rows <- function(con, sql_table, rows) {
  chunks <- split(rows, ceiling(seq_along(rows) / 500L))
  parts <- lapply(chunks, function(chunk) {
    DBI::dbGetQuery(
      con,
      sprintf("SELECT * FROM %s WHERE feature_id IN (%s)", sql_table,
              paste(rep("?", length(chunk)), collapse = ", ")),
      params = as.list(chunk)
    )
  })
  df <- do.call(rbind, parts)
  if (is.null(df)) {
    df <- DBI::dbGetQuery(con, sprintf("SELECT * FROM %s LIMIT 0", sql_table))
    return(df)
  }
  found <- as.character(df[["feature_id"]])
  df[match(intersect(rows, found), found), , drop = FALSE]
}

#' Restrict a cached score matrix to the asked-for gene sets
#'
#' A cache hit is a whole matrix; a request for a few sets takes its rows.
#' `NULL` returns it as it is.
#' @param x Output of [.dromas_pathway_precomputed()] or of a computation.
#' @param rows Gene sets, or `NULL`.
#' @return `x`, with `scores` reduced to `rows` when they are given.
#' @noRd
.dromas_pathway_rows <- function(x, rows) {
  if (is.null(rows)) return(x)
  keep <- intersect(unique(as.character(rows)), rownames(x$scores))
  x$scores <- x$scores[keep, , drop = FALSE]
  x
}

#' GSVA pathway scores for one project
#'
#' Computes GSVA scores from the project's mRNA matrix against a gene-set
#' collection and caches the result in process memory. Gene symbols are
#' matched case-insensitively; sets with fewer than `min_size` matched genes
#' are dropped and reported in `meta`.
#'
#' @param con A read-only DROMAS connection.
#' @param project Omics project with an mRNA table.
#' @param collection Gene-set collection id.
#' @param method Passed to `GSVA::gsva()`: `"gsva"`, `"ssgsea"`, `"plage"`,
#'   `"zscore"`.
#' @param min_size,max_size Set-size window after matching to the matrix.
#' @param use_cache Reuse a cached matrix when available.
#' @param source `"auto"` reads the precomputed table in
#'   [dromas_pathway_db()] when one exists and computes otherwise;
#'   `"precomputed"` requires the table; `"compute"` always computes and
#'   neither reads nor fills the cache.
#' @param rows Gene sets to read from a precomputed table. `NULL` reads the
#'   whole table. A request for a few sets does not move the whole matrix
#'   into R: the largest table (CCLE x GO BP, 7,196 x 1,406) takes about 5 s
#'   to read whole and 4 ms per row through its index. It only applies to
#'   a precomputed table; a score that has to be computed is computed whole.
#' @return list with `scores` (sets x samples matrix) and `meta`.
#' @export
#' @details A missing expression value drops that gene from the pathway in
#'   that sample (`use = "na.rm"`), so the pathway keeps a score. The default
#'   of GSVA, `"everything"`, scores the whole pathway `NA` in every sample as
#'   soon as one of its genes is missing, which emptied 10 of the 186 KEGG
#'   pathways in cmp_sanger and cmp_pdo. Where nothing is missing the two
#'   settings give the same scores.
dromas_gsva_scores <- function(con, project, collection,
                               method = c("gsva", "ssgsea", "plage", "zscore"),
                               min_size = 5L, max_size = 500L,
                               use_cache = TRUE,
                               source = c("auto", "precomputed", "compute"),
                               rows = NULL) {
  method <- match.arg(method)
  source <- match.arg(source)
  resolved <- .dromas_geneset_resolve(collection)
  mrna <- .dromas_pathway_mrna_table(con, project)
  key <- paste(.dromas_connection_key(con), project, collection,
               .dromas_geneset_cache_key(resolved$file), method, min_size,
               max_size, .dromas_gsva_na_use, sep = "::")
  # "compute" is the escape hatch for tests and for a caller that wants a
  # fresh number: it neither reads nor fills the cache.
  use_cache <- isTRUE(use_cache) && !identical(source, "compute")
  if (use_cache) {
    hit <- .dromas_pathway_cache_get(key)
    if (!is.null(hit)) return(.dromas_pathway_rows(hit, rows))
  }
  stored <- .dromas_pathway_precomputed(
    project, collection, method, min_size, max_size, source,
    analysis_con = con, expression_table = mrna,
    gmt_key = .dromas_geneset_cache_key(resolved$file),
    rows = rows
  )
  if (!is.null(stored)) {
    # A few rows read through the index are not the table: keeping them as
    # if they were would serve a whole-table request from a partial matrix.
    if (is.null(rows)) .dromas_pathway_cache_put(key, stored)
    return(stored)
  }
  if (identical(source, "precomputed")) {
    stop("No precomputed pathway scores for ", project, " x ", collection,
         call. = FALSE)
  }
  if (!requireNamespace("GSVA", quietly = TRUE)) {
    stop("Pathway scores need the GSVA package: ",
         "BiocManager::install(\"GSVA\")", call. = FALSE)
  }

  expr <- dromas_load_matrix(con, mrna)
  sets <- .dromas_read_gmt_file(resolved$file)
  rownames(expr) <- toupper(rownames(expr))
  expr <- expr[!duplicated(rownames(expr)), , drop = FALSE]
  matched <- .dromas_pathway_matched_sets(expr, sets)
  matched <- matched$matched
  sizes <- lengths(matched)
  keep <- sizes >= min_size & sizes <= max_size
  if (!any(keep)) {
    stop("No gene set in '", collection, "' has between ", min_size,
         " and ", max_size, " genes measured in ", project, call. = FALSE)
  }
  if (any(keep)) {
    # GSVA >= 2.0 takes a parameter object; the constructor applies the same
    # size window, so its gene-set count agrees with `keep`.
    param <- switch(
      method,
      gsva = GSVA::gsvaParam(expr, matched[keep], kcdf = "Gaussian",
                             minSize = min_size, maxSize = max_size,
                             use = .dromas_gsva_na_use),
      plage = GSVA::plageParam(expr, matched[keep],
                               minSize = min_size, maxSize = max_size),
      ssgsea = GSVA::ssgseaParam(expr, matched[keep],
                                 minSize = min_size, maxSize = max_size),
      zscore = GSVA::zscoreParam(expr, matched[keep],
                                 minSize = min_size, maxSize = max_size)
    )
    started <- proc.time()[["elapsed"]]
    backend <- .dromas_gsva_bpparam(sum(keep), any_na = anyNA(expr))
    scores <- GSVA::gsva(param, verbose = FALSE, BPPARAM = backend)
    elapsed <- proc.time()[["elapsed"]] - started
  }
  storage.mode(scores) <- "double"
  # GSVA attaches a `geneSets` index-to-name list that nothing here reads;
  # dropping it keeps the computed and the stored result the same object.
  attr(scores, "geneSets") <- NULL
  # `.dromas_pathway_mrna_table()` only returns a measured-scale table, so the
  # expression here is always log2; a z-scored dataset is refused above.
  out <- list(
    scores = scores,
    meta = list(
      project = project, collection = collection, source = "computed",
      collection_source = resolved$source,
      expression_table = mrna, expression_scale = "log2tpm",
      method = method, min_size = min_size, max_size = max_size,
      na_use = if (identical(method, "gsva")) .dromas_gsva_na_use else NULL,
      n_sets_used = sum(keep), n_sets_dropped = sum(!keep),
      dropped_sets = names(sets)[!keep],
      workers = BiocParallel::bpworkers(backend),
      elapsed_sec = round(elapsed, 3)
    )
  )
  .dromas_pathway_cache_put(key, out)
  # A computed score is always the whole matrix (and is cached as one); the
  # caller still only gets the sets it asked for.
  .dromas_pathway_rows(out, rows)
}

#' Load pathway scores through the matrix interface
#'
#' @inheritParams dromas_load_matrix
#' @param parsed Output of [dromas_pathway_parse()].
#' @return Matrix like [dromas_load_matrix()].
#' @noRd
.dromas_load_pathway <- function(con, parsed, features = NULL, samples = NULL) {
  # A request for a few sets reads those rows of the precomputed table and
  # not the whole matrix (the largest is 7,196 x 1,406).
  scores <- dromas_gsva_scores(con, parsed$project, parsed$collection,
                               rows = features)$scores
  samples <- if (is.null(samples)) colnames(scores) else samples
  samples <- intersect(samples, colnames(scores))
  if (!length(samples)) {
    stop("No matched sample has a pathway score", call. = FALSE)
  }
  if (is.null(features)) return(scores[, samples, drop = FALSE])
  features <- unique(as.character(features))
  found <- intersect(features, rownames(scores))
  if (!length(found)) {
    stop("None of the requested gene sets were found in ", parsed$collection,
         call. = FALSE)
  }
  missing <- setdiff(features, found)
  if (length(missing)) {
    warning("Gene set(s) not found or too small: ",
            paste(utils::head(missing, 10), collapse = ", "),
            call. = FALSE)
  }
  scores[found, samples, drop = FALSE]
}

# API-facing helpers ----------------------------------------------------------

#' Resolve a pathway request into analysis parameters
#'
#' @param feature_type,geneset_collection Request fields.
#' @return List with `is_pathway` and the normalised collection (or `NULL`).
#' @noRd
.dromas_pathway_params <- function(feature_type, geneset_collection = NULL) {
  if (!.dromas_is_pathway_type(feature_type)) {
    if (!is.null(geneset_collection) && nzchar(geneset_collection)) {
      stop("gene_set_collection is only valid with feature_type = \"pathway\"",
           call. = FALSE)
    }
    return(list(is_pathway = FALSE, collection = NULL))
  }
  if (is.null(geneset_collection) || !nzchar(geneset_collection)) {
    geneset_collection <- .dromas_geneset_default()
  }
  list(is_pathway = TRUE, collection = geneset_collection)
}

.dromas_geneset_default <- function() {
  cols <- dromas_geneset_collections()
  hallmark <- cols$id[cols$label == "HALLMARK" & cols$source == "builtin"]
  if (length(hallmark)) {
    return(sort(hallmark, decreasing = TRUE)[[1]])
  }
  if (nrow(cols)) return(cols$id[[1]])
  stop("No gene set collection is available. Add one under ",
       dromas_geneset_custom_dir(), call. = FALSE)
}

.dromas_geneset_default_if_null <- function(collection) {
  if (is.null(collection) || !nzchar(collection)) .dromas_geneset_default() else
    collection
}

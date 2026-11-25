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
                               use_cache = TRUE) {
  method <- match.arg(method)
  if (!requireNamespace("GSVA", quietly = TRUE)) {
    stop("Pathway scores need the GSVA package: ",
         "BiocManager::install(\"GSVA\")", call. = FALSE)
  }
  resolved <- .dromas_geneset_resolve(collection)
  mrna <- .dromas_pathway_mrna_table(con, project)
  key <- paste(.dromas_connection_key(con), project, collection,
               .dromas_geneset_cache_key(resolved$file), method, min_size,
               max_size, .dromas_gsva_na_use, sep = "::")
  if (use_cache) {
    hit <- .dromas_pathway_cache_get(key)
    if (!is.null(hit)) return(hit)
  }

  expr <- dromas_load_matrix(con, mrna)
  sets <- .dromas_read_gmt_file(resolved$file)
  rownames(expr) <- toupper(rownames(expr))
  expr <- expr[!duplicated(rownames(expr)), , drop = FALSE]
  matched <- lapply(sets, function(g) intersect(toupper(g), rownames(expr)))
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
  # `.dromas_pathway_mrna_table()` only returns a measured-scale table, so the
  # expression here is always log2; a z-scored dataset is refused above.
  out <- list(
    scores = scores,
    meta = list(
      project = project, collection = collection,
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
  out
}

#' Load pathway scores through the matrix interface
#'
#' @inheritParams dromas_load_matrix
#' @param parsed Output of [dromas_pathway_parse()].
#' @return Matrix like [dromas_load_matrix()].
#' @noRd
.dromas_load_pathway <- function(con, parsed, features = NULL, samples = NULL) {
  scores <- dromas_gsva_scores(con, parsed$project, parsed$collection)$scores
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

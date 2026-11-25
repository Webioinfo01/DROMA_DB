# R/api-enrich.R — gene-set registry and enrichment endpoints
#
# The enrichment endpoints never recompute a screen's statistics from a
# truncated table: a screen-sourced request carries the screen parameters and
# the engine's own ranking is regenerated (and cached for repeat clicks).

.dromas_enrich_rank_cache <- new.env(parent = emptyenv())
.dromas_enrich_rank_lru <- new.env(parent = emptyenv())
.dromas_enrich_rank_lru$order <- character(0)

.dromas_enrich_cache_key <- function(con, source) {
  fields <- sort(names(source))
  paste(c(.dromas_connection_key(con),
          paste(vapply(fields, function(f) paste(source[[f]], collapse = ","),
                       character(1)),
                fields, sep = "=", collapse = "|")),
        collapse = "::")
}

.dromas_enrich_cache_put <- function(key, value) {
  order <- .dromas_enrich_rank_lru$order
  if (!key %in% order) order <- c(order, key)
  while (length(order) > 2L) {
    old <- order[[1]]
    order <- order[-1]
    rm(list = old, envir = .dromas_enrich_rank_cache)
  }
  .dromas_enrich_rank_lru$order <- order
  assign(key, value, envir = .dromas_enrich_rank_cache)
  invisible(NULL)
}

# Recompute (or reuse) the ranking of a screen described by `source`.
.dromas_screen_ranking <- function(con, source) {
  kind <- .dromas_param_chr(source, "kind", "single")
  p_threshold <- .dromas_param_num(source, "p_threshold", 0.05)
  effect_threshold <- .dromas_param_num(source, "effect_threshold", 0)
  key <- .dromas_enrich_cache_key(con, source)
  hit <- .dromas_enrich_rank_cache[[key]]
  if (!is.null(hit)) return(hit)

  if (identical(kind, "advanced")) {
    params <- source[c("direction", "drug_projects", "omic_projects", "drug",
                       "feature", "feature_type", "metric", "min_samples",
                       "max_features", "features", "censor_filter",
                       "geneset_collection")]
    params <- params[!vapply(params, is.null, logical(1))]
    res <- batchScreenAdvanced(con, params)
    if (!nrow(res$data)) {
      stop("The screen produced no ranked features to enrich", call. = FALSE)
    }
    ranking <- res$data
  } else {
    direction <- .dromas_param_chr(source, "direction", "features")
    drug_project <- .dromas_param_chr(source, "drug_project")
    omics_project <- .dromas_param_chr(source, "omics_project")
    if (is.null(drug_project)) {
      stop("screen source needs 'drug_project'", call. = FALSE)
    }
    if (is.null(omics_project)) omics_project <- drug_project
    features <- .dromas_param(source, "features", NULL)
    if (!is.null(features)) {
      features <- as.character(unlist(features, use.names = FALSE))
    }
    res <- batchScreen(
      con, direction = direction, drug_project = drug_project,
      omics_project = omics_project,
      drug = .dromas_param_chr(source, "drug"),
      feature = .dromas_param_chr(source, "feature"),
      feature_type = .dromas_param_chr(source, "feature_type", "mRNA"),
      metric = .dromas_param_chr(source, "metric", "auc"),
      min_samples = .dromas_param_num(source, "min_samples", 3L),
      p_threshold = p_threshold, effect_threshold = effect_threshold,
      max_features = .dromas_param_int(source, "max_features", NULL),
      censor_filter = .dromas_param_chr(source, "censor_filter", "all"),
      geneset_collection = .dromas_param_chr(source, "geneset_collection", NULL),
      features = features
    )
    if (!nrow(res$data)) {
      stop("The screen produced no ranked features to enrich", call. = FALSE)
    }
    ranking <- res$data
  }

  significant <- getSignificantFeatures(
    ranking, p_threshold = p_threshold, effect_threshold = effect_threshold
  )
  out <- list(ranking = ranking,
              genes = if (is.null(significant)) character(0) else
                significant$feature_id,
              p_threshold = p_threshold,
              effect_threshold = effect_threshold)
  .dromas_enrich_cache_put(key, out)
  out
}

#' GET /api/genesets handler
#'
#' Without arguments: the collection list (built-in and custom) plus the
#' default collection. With `collection`: the sets inside it. With
#' `collection` and `set`: the member genes.
#'
#' @param collection Collection id.
#' @param set Set name.
#' @param query Case-insensitive filter on set names.
#' @param limit,offset Paging for set lists.
#' @return A list with `status` and one of `collections`, `sets` or `genes`.
#' @export
dromas_api_genesets <- function(collection = NULL, set = NULL, query = NULL,
                                limit = 500L, offset = 0L) {
  if (!is.null(collection) && !is.null(set) && nzchar(set)) {
    return(list(status = "ok", collection = collection, set = set,
                genes = as.list(dromas_geneset_genes(collection, set))))
  }
  if (!is.null(collection) && nzchar(collection)) {
    sets <- dromas_geneset_sets(collection, query = query, limit = limit,
                                offset = offset)
    return(list(status = "ok", collection = collection, sets = sets,
                n_total = if (nrow(sets)) sets$n_total[[1]] else 0L))
  }
  cols <- dromas_geneset_collections()
  default <- tryCatch(.dromas_geneset_default(), error = function(e) NULL)
  list(status = "ok", collections = cols, default = default)
}

#' POST /api/genesets handler
#'
#' @param params Decoded JSON body: `mode` (`"single"`, `"multi"` or
#'   `"gmt"`), `name` + `genes` for a single set, or `collection` + `gmt`
#'   text for several sets; optional `description`.
#' @return The created collection summary.
#' @export
dromas_api_geneset_create <- function(params) {
  created <- dromas_geneset_create(
    mode = .dromas_param_chr(params, "mode", "single"),
    name = .dromas_param_chr(params, "name", NULL),
    genes = .dromas_param(params, "genes", NULL),
    gmt = .dromas_param_chr(params, "gmt", NULL),
    collection = .dromas_param_chr(params, "collection", NULL),
    description = .dromas_param_chr(params, "description", "")
  )
  c(list(status = "ok"), created)
}

#' DELETE /api/genesets handler
#'
#' @param collection Collection id (custom collections only).
#' @return `status = "ok"` when removed.
#' @export
dromas_api_geneset_delete <- function(collection) {
  dromas_geneset_delete(collection)
  list(status = "ok", message = paste0("deleted ", collection))
}

#' POST /api/enrich handler
#'
#' @param con A read-only DROMAS connection.
#' @param params Decoded JSON body: `collection`, `method` (`"gsea"`,
#'   `"ora"` or `"both"`), and `source`:
#'   - `{"kind": "screen", ...}`: the screen parameters (see the design doc);
#'     the ranking is regenerated with the engine and ORA hits follow the
#'     screen thresholds.
#'   - `{"kind": "list", ranking = [...], genes = [...], universe = [...]}`:
#'     a pasted ranking or gene list.
#' @return A list with `status`, `data` (`gsea` and/or `ora` tables), `meta`
#'   and `plots` (base64 PNGs).
#' @export
dromas_api_enrich <- function(con, params) {
  collection <- .dromas_param_chr(params, "collection", NULL)
  collection <- .dromas_geneset_default_if_null(collection)
  method <- .dromas_param_chr(params, "method", "both")
  if (!method %in% c("gsea", "ora", "both")) {
    stop("'method' must be one of gsea, ora, both", call. = FALSE)
  }
  source <- .dromas_param(params, "source", NULL)
  if (is.null(source) || !is.list(source)) {
    stop("'source' is required", call. = FALSE)
  }
  kind <- .dromas_param_chr(source, "kind", "list")

  ranking <- NULL
  genes <- NULL
  universe <- NULL
  p_threshold <- .dromas_param_num(source, "p_threshold", 0.05)
  effect_threshold <- .dromas_param_num(source, "effect_threshold", 0)

  if (identical(kind, "screen")) {
    screen <- .dromas_screen_ranking(con, source)
    ranking <- screen$ranking
    genes <- screen$genes
    # A screen always has a tested-feature background; the collection fallback
    # is for pasted lists only.
    universe <- if (is.null(universe)) ranking$feature_id else universe
    p_threshold <- screen$p_threshold
    effect_threshold <- screen$effect_threshold
  } else {
    ranking_raw <- .dromas_param(source, "ranking", NULL)
    if (!is.null(ranking_raw)) {
      ranking <- if (is.data.frame(ranking_raw)) ranking_raw else
        do.call(rbind, lapply(ranking_raw, function(row) {
          data.frame(feature_id = as.character(row$feature_id),
                     effect_size = as.numeric(row$effect_size),
                     p_value = as.numeric(row$p_value),
                     stringsAsFactors = FALSE)
        }))
    }
    genes <- as.character(unlist(.dromas_param(source, "genes", NULL)))
    universe <- as.character(unlist(.dromas_param(source, "universe", NULL)))
    if (!length(genes)) genes <- NULL
    if (!length(universe)) universe <- NULL
  }

  res <- dromas_enrich(ranking = ranking, genes = genes, universe = universe,
                       collection = collection, method = method,
                       p_threshold = p_threshold,
                       effect_threshold = effect_threshold)

  plots <- list()
  if (!is.null(res$gsea) && nrow(res$gsea$data)) {
    plots$gsea <- dromas_to_base64(plotEnrichGsea(res$gsea))
  }
  if (!is.null(res$ora) && nrow(res$ora$data)) {
    plots$ora <- dromas_to_base64(plotEnrichOra(res$ora))
  }
  list(
    status = "ok",
    collection = collection,
    method = method,
    source_kind = kind,
    data = list(
      gsea = if (is.null(res$gsea)) NULL else res$gsea$data,
      ora = if (is.null(res$ora)) NULL else res$ora$data
    ),
    meta = list(
      p_threshold = p_threshold,
      effect_threshold = effect_threshold,
      rank_statistic = "sign(effect) * -log10(p)",
      gsea = if (is.null(res$gsea)) NULL else res$gsea$meta,
      ora = if (is.null(res$ora)) NULL else res$ora$meta
    ),
    plots = plots
  )
}

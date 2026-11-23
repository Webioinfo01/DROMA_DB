# R/enrich.R — ORA and pre-ranked GSEA on a screening ranking
#
# Both tests share one entry point and one gene-set registry. The only
# difference is what goes in: ORA takes the features that passed the screen's
# thresholds, GSEA takes the full ranking. Nothing here recomputes a screen;
# callers pass the ranking data.frame of the screen they want explained.

.dromas_require_clusterprofiler <- function() {
  if (!requireNamespace("clusterProfiler", quietly = TRUE)) {
    stop("Enrichment needs the clusterProfiler package: ",
         "BiocManager::install(\"clusterProfiler\")", call. = FALSE)
  }
  invisible(TRUE)
}

#' Build the GSEA ranking statistic
#'
#' `sign(effect) * -log10(p)`: positive scores mark features whose high values
#' go with high drug response. Ties break on `abs(effect)`. Non-finite rows are
#' dropped, duplicate features keep their first occurrence.
#'
#' @param ranking data.frame with `feature_id`, `effect_size`, `p_value`.
#' @return Named numeric vector, sorted descending.
#' @export
dromas_gsea_rank <- function(ranking) {
  needed <- c("feature_id", "effect_size", "p_value")
  missing <- setdiff(needed, names(ranking))
  if (length(missing)) {
    stop("ranking needs columns ", paste(needed, collapse = ", "),
         call. = FALSE)
  }
  feature <- toupper(trimws(as.character(ranking$feature_id)))
  effect <- as.numeric(ranking$effect_size)
  p <- as.numeric(ranking$p_value)
  keep <- !is.na(feature) & nzchar(feature) & is.finite(effect) &
    is.finite(p) & p > 0
  feature <- feature[keep]
  effect <- effect[keep]
  p <- p[keep]
  if (length(feature) < 10L) {
    stop("ranking has fewer than 10 usable features (", length(feature), ")",
         call. = FALSE)
  }
  score <- sign(effect) * -log10(p)
  # Equal scores keep the stronger association first; then the name for a
  # reproducible order.
  ord <- order(-score, -abs(effect), feature)
  out <- setNames(score[ord], feature[ord])
  out[!duplicated(names(out))]
}

#' Over-representation analysis (ORA)
#'
#' Fisher's exact test per gene set, as `clusterProfiler::enricher()`.
#'
#' @param genes Character vector of gene symbols.
#' @param collection Gene-set collection id.
#' @param universe Background genes; `NULL` uses every gene in the collection.
#' @param p_adjust BH by default.
#' @param min_size,max_size Gene-set size window after intersecting with the
#'   universe.
#' @return list with `data` (one row per set) and `meta`.
#' @export
dromas_enrich_ora <- function(genes, collection, universe = NULL,
                              p_adjust = "BH", min_size = 5L, max_size = 500L) {
  .dromas_require_clusterprofiler()
  genes <- unique(toupper(trimws(as.character(genes))))
  genes <- genes[nzchar(genes)]
  if (!length(genes)) stop("no genes to enrich", call. = FALSE)
  universe_source <- if (is.null(universe) || !length(universe)) {
    "collection"
  } else {
    "screen"
  }
  t2g <- dromas_geneset_term2gene(collection)
  if (identical(universe_source, "collection")) {
    universe <- unique(t2g$gene)
  } else {
    universe <- unique(toupper(trimws(as.character(universe))))
    universe <- universe[nzchar(universe)]
    genes <- intersect(genes, universe)
  }
  if (length(genes) < 3L) {
    stop("fewer than 3 genes fall inside the universe (", length(genes), ")",
         call. = FALSE)
  }
  result <- clusterProfiler::enricher(
    gene = genes, universe = universe, TERM2GENE = t2g,
    pAdjustMethod = p_adjust, minGSSize = min_size, maxGSSize = max_size,
    pvalueCutoff = 1, qvalueCutoff = 1
  )
  if (is.null(result)) {
    data <- data.frame(
      set = character(0), n_overlap = integer(0), set_size = integer(0),
      gene_ratio = character(0), bg_ratio = character(0),
      p_value = numeric(0), p_adjust = numeric(0), genes = character(0),
      stringsAsFactors = FALSE
    )
  } else {
    df <- as.data.frame(result)
    # clusterProfiler's ORA table has no setSize column; take it from the registry
    set_size <- vapply(df$ID, function(s) sum(t2g$term == s), integer(1))
    data <- data.frame(
      set = df$ID,
      n_overlap = df$Count,
      set_size = set_size,
      gene_ratio = df$GeneRatio,
      bg_ratio = df$BgRatio,
      p_value = df$pvalue,
      p_adjust = df$p.adjust,
      genes = df$geneID,
      stringsAsFactors = FALSE
    )
  }
  list(
    data = data,
    meta = list(
      method = "ora", collection = collection,
      n_genes = length(genes), universe_source = universe_source,
      n_universe = length(universe), p_adjust = p_adjust,
      min_size = min_size, max_size = max_size
    )
  )
}

#' Pre-ranked GSEA
#'
#' `clusterProfiler::GSEA()` with the fgsea multilevel estimator.
#'
#' @param ranking data.frame with `feature_id`, `effect_size`, `p_value`, or a
#'   named numeric vector from [dromas_gsea_rank()].
#' @param collection Gene-set collection id.
#' @param p_adjust BH by default.
#' @param min_size,max_size Gene-set size window.
#' @return list with `data` (one row per set) and `meta`.
#' @export
dromas_enrich_gsea <- function(ranking, collection, p_adjust = "BH",
                               min_size = 5L, max_size = 500L) {
  .dromas_require_clusterprofiler()
  rank <- if (is.data.frame(ranking)) dromas_gsea_rank(ranking) else ranking
  rank <- rank[is.finite(rank)]
  if (length(rank) < 10L) {
    stop("ranking has fewer than 10 usable features", call. = FALSE)
  }
  t2g <- dromas_geneset_term2gene(collection)
  result <- clusterProfiler::GSEA(
    geneList = rank, TERM2GENE = t2g, pAdjustMethod = p_adjust,
    minGSSize = min_size, maxGSSize = max_size, pvalueCutoff = 1,
    eps = 0, seed = TRUE, verbose = FALSE
  )
  if (is.null(result)) {
    data <- data.frame(
      set = character(0), set_size = integer(0), nes = numeric(0),
      p_value = numeric(0), p_adjust = numeric(0), leading_edge = character(0),
      stringsAsFactors = FALSE
    )
  } else {
    df <- as.data.frame(result)
    data <- data.frame(
      set = df$ID,
      set_size = as.integer(df$setSize),
      nes = df$NES,
      p_value = df$pvalue,
      p_adjust = df$p.adjust,
      leading_edge = df$core_enrichment,
      stringsAsFactors = FALSE
    )
  }
  list(
    data = data,
    meta = list(
      method = "gsea", collection = collection,
      n_ranked = length(rank), p_adjust = p_adjust,
      min_size = min_size, max_size = max_size,
      rank_statistic = "sign(rho) * -log10(p)"
    )
  )
}

#' Enrich a screen result or a gene list against a gene-set collection
#'
#' One entry point for ORA and GSEA. `method = "both"` runs the two tests on
#' the same collection.
#'
#' @param ranking Full ranking data.frame (`feature_id`, `effect_size`,
#'   `p_value`) from a screen; required for GSEA and for screen-sourced ORA.
#' @param genes Gene symbols for list-sourced ORA.
#' @param universe Background genes; `NULL` means the collection's own genes
#'   for list-sourced ORA, and the ranked features for screen-sourced ORA.
#' @param collection Gene-set collection id.
#' @param method `"ora"`, `"gsea"` or `"both"`.
#' @param p_threshold,effect_threshold Screen thresholds that define ORA hits
#'   when `genes` is not given.
#' @return list with `ora` and/or `gsea` (each `list(data, meta)`).
#' @export
dromas_enrich <- function(ranking = NULL, genes = NULL, universe = NULL,
                          collection, method = c("both", "ora", "gsea"),
                          p_threshold = 0.05, effect_threshold = 0) {
  method <- match.arg(method)
  if (identical(method, "gsea") && is.null(ranking)) {
    stop("GSEA needs the full ranking of a screen", call. = FALSE)
  }
  if (is.null(ranking) && is.null(genes)) {
    stop("give a screen ranking or a gene list", call. = FALSE)
  }
  out <- list()
  if (method %in% c("both", "ora")) {
    if (is.null(genes)) {
      sig <- ranking$is_significant
      if (is.null(sig)) {
        sig <- ranking$q_value <= p_threshold &
          abs(ranking$effect_size) >= effect_threshold
      }
      genes <- ranking$feature_id[which(sig)]
      universe <- if (is.null(universe)) ranking$feature_id else universe
    }
    out$ora <- dromas_enrich_ora(genes, collection, universe = universe)
  }
  if (method %in% c("both", "gsea")) {
    out$gsea <- dromas_enrich_gsea(ranking, collection)
  }
  out
}

# Render an enrichment table as base64 PNG ---------------------------------

#' Lollipop of GSEA normalized enrichment scores
#'
#' @param x Result of [dromas_enrich_gsea()].
#' @param max_sets Rows to draw.
#' @return ggplot.
#' @export
plotEnrichGsea <- function(x, max_sets = 20L) {
  df <- x$data
  if (!nrow(df)) {
    return(ggplot2::ggplot() + ggplot2::theme_void() +
             ggplot2::labs(title = "No gene set passed the size filter"))
  }
  df <- df[order(df$p_adjust), , drop = FALSE][seq_len(min(max_sets, nrow(df))), ]
  df$set <- factor(df$set, levels = rev(unique(df$set)))
  ggplot2::ggplot(df, ggplot2::aes(x = nes, y = set)) +
    ggplot2::geom_vline(xintercept = 0, colour = "grey75") +
    ggplot2::geom_segment(ggplot2::aes(x = 0, xend = nes, yend = set),
                          colour = "grey55") +
    ggplot2::geom_point(ggplot2::aes(size = set_size,
                                     colour = p_adjust)) +
    ggplot2::scale_colour_gradient(low = "#B2182B", high = "#2166AC",
                                   name = "FDR") +
    ggplot2::scale_size_area(max_size = 5, name = "Set size") +
    ggplot2::labs(x = "Normalized enrichment score (NES)",
                  y = NULL,
                  title = "GSEA",
                  subtitle = paste0(nrow(x$data), " gene sets tested")) +
    ggplot2::theme_minimal(base_size = 11) +
    ggplot2::theme(panel.grid.minor = ggplot2::element_blank())
}

#' Dot plot of ORA results
#'
#' @param x Result of [dromas_enrich_ora()].
#' @param max_sets Rows to draw.
#' @return ggplot.
#' @export
plotEnrichOra <- function(x, max_sets = 20L) {
  df <- x$data
  if (!nrow(df)) {
    return(ggplot2::ggplot() + ggplot2::theme_void() +
             ggplot2::labs(title = "No gene set passed the size filter"))
  }
  df <- df[order(df$p_adjust), , drop = FALSE][seq_len(min(max_sets, nrow(df))), ]
  df$ratio <- df$n_overlap / pmax(df$set_size, 1L)
  df$set <- factor(df$set, levels = rev(unique(df$set)))
  ggplot2::ggplot(df, ggplot2::aes(x = ratio, y = set)) +
    ggplot2::geom_point(ggplot2::aes(size = n_overlap, colour = p_adjust)) +
    ggplot2::scale_colour_gradient(low = "#B2182B", high = "#2166AC",
                                   name = "FDR") +
    ggplot2::scale_size_area(max_size = 5, name = "Genes") +
    ggplot2::labs(x = "Gene ratio", y = NULL, title = "ORA",
                  subtitle = paste0(nrow(x$data), " gene sets tested")) +
    ggplot2::theme_minimal(base_size = 11) +
    ggplot2::theme(panel.grid.minor = ggplot2::element_blank())
}

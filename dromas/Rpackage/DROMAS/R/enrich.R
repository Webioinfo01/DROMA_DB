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
#' @param direction Optional label (`"positive"` or `"negative"`) written to
#'   the table and the meta; the test itself is unchanged.
#' @return list with `data` (one row per set) and `meta`.
#' @export
dromas_enrich_ora <- function(genes, collection, universe = NULL,
                              p_adjust = "BH", min_size = 5L, max_size = 500L,
                              direction = NULL) {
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
  if (!is.null(direction)) {
    data$direction <- rep(direction, nrow(data))
  }
  # clusterProfiler keeps zero-overlap sets when the p-value cutoff is 1;
  # they cannot be enriched and only clutter the table and the figure.
  data <- data[data$n_overlap > 0, , drop = FALSE]
  list(
    data = data,
    meta = list(
      method = "ora", collection = collection,
      n_genes = length(genes), universe_source = universe_source,
      n_universe = length(universe), p_adjust = p_adjust,
      min_size = min_size, max_size = max_size,
      direction = direction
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
#' the same collection. ORA can be split by the sign of the screen's effect:
#' `ora_direction = "positive"` keeps features whose high values go with high
#' response (the resistant end), `"negative"` the sensitive end, `"both"`
#' (default) reports each direction separately.
#'
#' @param ranking Full ranking data.frame (`feature_id`, `effect_size`,
#'   `p_value`) from a screen; required for GSEA and for screen-sourced ORA.
#' @param genes Gene symbols for list-sourced ORA. Explicit genes win over the
#'   ranking; `ora_direction` only applies when the hits come from a ranking.
#' @param universe Background genes; `NULL` means the collection's own genes
#'   for list-sourced ORA, and the ranked features for screen-sourced ORA.
#' @param collection Gene-set collection id.
#' @param method `"ora"`, `"gsea"` or `"both"`.
#' @param ora_direction Split ORA hits by the sign of `effect_size`:
#'   `"both"` (default; one BH family per direction), `"positive"` or
#'   `"negative"`.
#' @param p_threshold,effect_threshold Screen thresholds that define ORA hits
#'   when `genes` is not given.
#' @param use_q Use the BH-adjusted `q_value` instead of `p_value` when
#'   deriving hits from a ranking (default `FALSE`, matching the screen).
#' @return list with `ora` and/or `gsea` (each `list(data, meta)`).
#' @export
dromas_enrich <- function(ranking = NULL, genes = NULL, universe = NULL,
                          collection, method = c("both", "ora", "gsea"),
                          ora_direction = c("both", "positive", "negative"),
                          p_threshold = 0.05, effect_threshold = 0,
                          use_q = FALSE) {
  method <- match.arg(method)
  ora_direction <- match.arg(ora_direction)
  if (identical(method, "gsea") && is.null(ranking)) {
    stop("GSEA needs the full ranking of a screen", call. = FALSE)
  }
  if (is.null(ranking) && is.null(genes)) {
    stop("give a screen ranking or a gene list", call. = FALSE)
  }
  if (!is.null(genes) && !identical(ora_direction, "both")) {
    stop("ora_direction applies only when a ranking is available",
         call. = FALSE)
  }
  if (isTRUE(use_q) && is.data.frame(ranking) && !"q_value" %in% names(ranking)) {
    stop("use_q = TRUE needs a ranking with a q_value column", call. = FALSE)
  }
  out <- list()
  if (method %in% c("both", "ora")) {
    if (is.null(genes)) {
      if (!is.data.frame(ranking)) {
        stop("ORA needs a ranking data.frame with feature_id, effect_size ",
             "and p_value", call. = FALSE)
      }
      # The ranking has already been screened: its sample floor is the
      # screen's min_samples, and every row met it, so do not apply it twice.
      hits <- getSignificantFeatures(
        ranking, p_threshold = p_threshold,
        effect_threshold = effect_threshold, use_q = use_q,
        n_samples_min = NULL
      )
      if (is.null(hits) || !nrow(hits)) {
        stop("no feature passed the screen thresholds", call. = FALSE)
      }
      universe <- if (is.null(universe)) ranking$feature_id else universe
      out$ora <- .dromas_enrich_ora_directions(
        hits, collection, universe, ora_direction
      )
    } else {
      out$ora <- dromas_enrich_ora(genes, collection, universe = universe)
    }
  }
  if (method %in% c("both", "gsea")) {
    out$gsea <- dromas_enrich_gsea(ranking, collection)
  }
  out
}

# Run ORA on one or both effect directions and merge the tables. FDR stays a
# within-direction family: the two directions are read, and corrected,
# separately.
.dromas_enrich_ora_directions <- function(hits, collection, universe,
                                          ora_direction = "both") {
  directions <- if (identical(ora_direction, "both")) {
    c("positive", "negative")
  } else {
    ora_direction
  }
  run_one <- function(direction) {
    keep <- if (identical(direction, "positive")) {
      hits$effect_size > 0
    } else {
      hits$effect_size < 0
    }
    genes <- hits$feature_id[!is.na(keep) & keep]
    if (length(genes) < 3L) return(NULL)
    tryCatch(
      dromas_enrich_ora(genes, collection, universe = universe,
                        direction = direction),
      error = function(e) {
        if (grepl("fewer than 3 genes", conditionMessage(e), fixed = TRUE)) {
          NULL
        } else {
          stop(e)
        }
      }
    )
  }
  results <- lapply(directions, run_one)
  names(results) <- directions
  skipped <- directions[vapply(results, is.null, logical(1))]
  results <- results[!vapply(results, is.null, logical(1))]
  if (!length(results)) {
    if (identical(ora_direction, "both")) {
      stop("fewer than 3 hit genes fall inside the universe in either ",
           "direction", call. = FALSE)
    }
    stop("fewer than 3 hit genes fall inside the universe (", ora_direction,
         ")", call. = FALSE)
  }
  data <- do.call(rbind, lapply(results, `[[`, "data"))
  rownames(data) <- NULL
  meta <- results[[1]]$meta
  meta$direction <- ora_direction
  meta$n_genes_positive <- sum(hits$effect_size > 0, na.rm = TRUE)
  meta$n_genes_negative <- sum(hits$effect_size < 0, na.rm = TRUE)
  meta$n_genes <- if (identical(ora_direction, "positive")) {
    meta$n_genes_positive
  } else if (identical(ora_direction, "negative")) {
    meta$n_genes_negative
  } else {
    meta$n_genes_positive + meta$n_genes_negative
  }
  meta$p_adjust_scope <- "within_direction"
  meta$directions_skipped <- as.list(skipped)
  list(data = data, meta = meta)
}

# Figures ------------------------------------------------------------------

# Set ids are long and underscore-joined; the axis needs a readable label,
# the tables keep the raw id.
.dromas_enrich_short_set <- function(x, width = 42L) {
  x <- gsub("_", " ", x, fixed = TRUE)
  too_long <- nchar(x) > width
  x[too_long] <- paste0(substr(x[too_long], 1L, width - 1L), "\u2026")
  x
}

# The rows a figure draws: top `max_sets` per direction by FDR, with the
# sequential significance scale and a display label. NULL when nothing is
# left to draw.
.dromas_enrich_plot_frame <- function(x, max_sets) {
  df <- x$data
  if (is.null(df) || !nrow(df)) return(NULL)
  df$significance <- -log10(pmax(as.numeric(df$p_adjust), 1e-300))
  df <- df[is.finite(df$significance), , drop = FALSE]
  if (!nrow(df)) return(NULL)

  has_direction <- "direction" %in% names(df) &&
    any(!is.na(df$direction))
  multi <- has_direction &&
    length(unique(df$direction[!is.na(df$direction)])) > 1L
  if (multi) {
    parts <- lapply(split(df, df$direction), function(part) {
      utils::head(part[order(part$p_adjust), , drop = FALSE], max_sets)
    })
    df <- do.call(rbind, parts)
    df$direction_label <- factor(
      ifelse(df$direction == "positive", "Up", "Down"),
      levels = c("Up", "Down")
    )
    df$label <- .dromas_enrich_short_set(df$set)
    # The unit separator keeps the direction prefix out of the visible label.
    df$row <- paste(df$direction_label, df$label, sep = "\u001f")
    ord <- order(df$direction_label, df$p_adjust)
    df$row <- factor(df$row, levels = rev(unique(df$row[ord])))
  } else {
    df <- utils::head(df[order(df$p_adjust), , drop = FALSE], max_sets)
    label <- .dromas_enrich_short_set(df$set)
    df$row <- factor(label, levels = rev(unique(label)))
    if (has_direction) {
      # A single-direction table still carries its sign, so the figure can
      # keep the up/down colour of the full comparison.
      df$direction_label <- factor(
        ifelse(df$direction == "positive", "Up", "Down"),
        levels = c("Up", "Down")
      )
    }
  }
  df
}

.dromas_enrich_row_labels <- function(v) {
  vapply(strsplit(v, "\u001f", fixed = TRUE), function(part) part[[2]],
         character(1))
}

.dromas_enrich_subtitle <- function(x, shown) {
  meta <- x$meta
  if (is.null(meta)) meta <- list()
  tested <- if (!is.null(x$data)) nrow(x$data) else 0L
  counts <- paste0(tested, " gene sets tested")
  if (identical(meta$direction, "both")) {
    counts <- paste0(counts, " \u00b7 ", shown, " shown")
  }
  # Collection ids are long; keeping the counts on their own line stops the
  # subtitle from running past the panel on a 7-inch figure.
  if (is.null(meta$collection)) {
    counts
  } else {
    paste(meta$collection, counts, sep = "\n")
  }
}

.dromas_enrich_empty <- function() {
  ggplot2::ggplot() + ggplot2::theme_void() +
    ggplot2::labs(title = "No gene set passed the size filter")
}

#' Lollipop of GSEA normalized enrichment scores
#'
#' Sets with a positive NES are red (resistance end), negative NES blue
#' (sensitivity end).
#'
#' @param x Result of [dromas_enrich_gsea()].
#' @param max_sets Rows to draw.
#' @return ggplot.
#' @export
plotEnrichGsea <- function(x, max_sets = 20L) {
  df <- .dromas_enrich_plot_frame(x, max_sets)
  if (is.null(df) || !any(is.finite(df$nes))) {
    return(.dromas_enrich_empty())
  }
  df <- df[is.finite(df$nes), , drop = FALSE]
  # Rank by NES so the positive and the negative block stay together; the
  # colour then reads as one block each instead of an interleaved mix.
  df <- df[order(-df$nes), , drop = FALSE]
  df$row <- factor(as.character(df$row),
                   levels = rev(as.character(df$row)))
  df$direction_label <- factor(
    ifelse(df$nes >= 0, "Up", "Down"),
    levels = c("Up", "Down")
  )
  pal <- .dromas_surface("light")
  directions <- unique(as.character(df$direction_label))
  ggplot2::ggplot(df, ggplot2::aes(x = nes, y = row)) +
    ggplot2::geom_vline(xintercept = 0, colour = pal$grid) +
    ggplot2::geom_segment(ggplot2::aes(x = 0, xend = nes, yend = row),
                          colour = "grey65") +
    ggplot2::geom_point(ggplot2::aes(size = set_size,
                                     colour = direction_label,
                                     alpha = significance)) +
    ggplot2::scale_colour_manual(
      values = c(Up = pal$up, Down = pal$down),
      breaks = intersect(c("Up", "Down"), directions),
      name = NULL,
      guide = if (length(directions) > 1L) "legend" else "none"
    ) +
    ggplot2::scale_alpha_continuous(range = c(0.4, 1), guide = "none") +
    ggplot2::scale_size_area(max_size = 5, name = "Set size") +
    ggplot2::labs(
      x = "Normalized enrichment score (NES)",
      y = NULL,
      title = "GSEA",
      subtitle = .dromas_enrich_subtitle(x, nrow(df)),
      caption = paste("Positive NES = enriched at the resistant end",
                      "(higher response).\nOpacity = -log10 FDR.")
    ) +
    .dromas_theme()
}

#' Dot plot of ORA results
#'
#' When the table carries both effect directions the plot draws them in one
#' panel: down sets get negative gene ratios on the left (blue), up sets
#' positive ratios on the right (red). Each direction is corrected on its
#' own, so FDR is comparable only within a direction.
#'
#' @param x Result of [dromas_enrich_ora()].
#' @param max_sets Rows to draw per direction.
#' @return ggplot.
#' @export
plotEnrichOra <- function(x, max_sets = 20L) {
  df <- .dromas_enrich_plot_frame(x, max_sets)
  if (is.null(df)) return(.dromas_enrich_empty())
  df$ratio <- df$n_overlap / pmax(df$set_size, 1L)
  df <- df[is.finite(df$ratio), , drop = FALSE]
  if (!nrow(df)) return(.dromas_enrich_empty())
  has_direction <- "direction_label" %in% names(df)
  if (has_direction) {
    df$signed_ratio <- ifelse(df$direction == "negative",
                              -df$ratio, df$ratio)
  } else {
    df$signed_ratio <- df$ratio
    df$direction_label <- factor("All")
  }
  pal <- .dromas_surface("light")
  directions <- intersect(c("Up", "Down"),
                          as.character(df$direction_label))
  multi <- length(directions) > 1L
  p <- ggplot2::ggplot(df, ggplot2::aes(x = signed_ratio, y = row)) +
    ggplot2::geom_vline(xintercept = 0, colour = pal$grid) +
    ggplot2::geom_point(ggplot2::aes(size = n_overlap,
                                     colour = direction_label,
                                     alpha = significance)) +
    ggplot2::scale_colour_manual(
      values = c(Up = pal$up, Down = pal$down, All = pal$accent),
      breaks = directions,
      name = NULL,
      guide = if (multi) "legend" else "none"
    ) +
    ggplot2::scale_alpha_continuous(range = c(0.4, 1), guide = "none") +
    ggplot2::scale_size_area(max_size = 5, name = "Genes") +
    ggplot2::labs(
      x = if (has_direction) "Gene ratio (- down / + up)" else "Gene ratio",
      y = NULL,
      title = "ORA",
      subtitle = .dromas_enrich_subtitle(x, nrow(df)),
      caption = if (has_direction) {
        paste0(
          "Up = higher feature goes with higher response (resistance);\n",
          "down = sensitivity. FDR is Benjamini-Hochberg\n",
          "within each direction; opacity = -log10 FDR."
        )
      } else {
        "FDR is Benjamini-Hochberg; opacity = -log10 FDR."
      }
    ) +
    .dromas_theme()
  if (multi) {
    # Keep the two directions in separate blocks; the separator marks where
    # one ends and the other begins.
    n_down <- sum(df$direction == "negative")
    p <- p +
      ggplot2::geom_hline(yintercept = n_down + 0.5, colour = "grey70",
                          linewidth = 0.3, linetype = "dashed") +
      ggplot2::scale_y_discrete(labels = .dromas_enrich_row_labels)
  }
  p
}

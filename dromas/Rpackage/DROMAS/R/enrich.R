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
      enrichment_score = df$enrichmentScore,
      nes = df$NES,
      p_value = df$pvalue,
      p_adjust = df$p.adjust,
      leading_edge = df$core_enrichment,
      stringsAsFactors = FALSE
    )
  }
  # The running enrichment score of every set, for the mountain plot. It is
  # kept beside the table, not inside it: the API hands `data` to the web
  # result table as its columns.
  sets <- dromas_geneset_term2gene(collection)
  curves <- lapply(data$set, function(id) {
    .dromas_gsea_curve(rank, sets$gene[sets$term == id])
  })
  names(curves) <- data$set
  list(
    data = data,
    curves = curves,
    # The ranking statistic by gene, for the mountain plot's bottom track.
    rank_stat = rank,
    meta = list(
      method = "gsea", collection = collection,
      n_ranked = length(rank), p_adjust = p_adjust,
      min_size = min_size, max_size = max_size,
      rank_statistic = "sign(rho) * -log10(p)"
    )
  )
}

#' Running enrichment score
#'
#' The classic Kolmogorov-Smirnov walk: each member of the set raises the
#' score by `|x| / sum(|x| over members)`, every other feature lowers it by
#' `1 / (n - members)`, so the walk returns to zero. The value at the
#' largest excursion is the set's enrichment score.
#'
#' @param gene_list Named, sorted ranking statistic.
#' @param gene_set Gene ids of one set; members absent from the ranking
#'   are ignored, as `clusterProfiler::GSEA()` does.
#' @return A numeric vector as long as `gene_list`.
#' @noRd
.dromas_running_es <- function(gene_list, gene_set) {
  hits <- names(gene_list) %in% gene_set
  n <- length(gene_list)
  nh <- sum(hits)
  if (nh == 0L || nh == n) return(rep(0, n))
  increment <- rep(-1 / (n - nh), n)
  increment[hits] <- abs(gene_list[hits])
  increment[hits] <- increment[hits] / sum(increment[hits])
  cumsum(increment)
}

#' One set's curve, in the frame the mountain plot draws
#'
#' @inheritParams .dromas_running_es
#' @return data.frame with `x` (rank, 1 to n), `running_score`, `hit`
#'   (logical) and `gene` (the ranked feature at that position).
#' @noRd
.dromas_gsea_curve <- function(gene_list, gene_set) {
  data.frame(
    x = seq_along(gene_list),
    running_score = .dromas_running_es(gene_list, gene_set),
    hit = names(gene_list) %in% gene_set,
    gene = names(gene_list),
    stringsAsFactors = FALSE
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
# the tables keep the raw id. Truncation keeps a very long name from
# pushing the panel off a 7-inch figure.
.dromas_enrich_short_set <- function(x, width = 44L) {
  label <- .dromas_set_label(x)
  too_long <- nchar(label) > width
  label[too_long] <- paste0(substr(label[too_long], 1L, width - 1L), "\u2026")
  label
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

#' GSEA figure: mountain plot or NES lollipop
#'
#' The default is the article's mountain plot (Fig. 4d): the running
#' enrichment score of a few sets, their hit barcode, the ranked statistic,
#' and under all three a compact NES strip of every significant set so the
#' overview the lollipop gave is not lost. The drawn sets are the most
#' significant of each direction (smallest FDR, then the larger `|NES|`),
#' `per_direction` per direction, unless `sets` names them.
#'
#' `view = "lollipop"` keeps the per-set NES overview, one row per set.
#' A result without curves (made before the curves existed) falls back to
#' it whatever `view` says.
#'
#' @param x Result of [dromas_enrich_gsea()].
#' @param view `"mountain"` (default) or `"lollipop"`.
#' @param sets Optional set ids to draw; the default picks from the table.
#' @param per_direction Sets per direction to draw when `sets` is `NULL`.
#' @param max_sets Rows to draw in the lollipop view.
#' @return A patchwork object for the mountain view, a ggplot otherwise.
#' @export
plotEnrichGsea <- function(x, view = c("mountain", "lollipop"), sets = NULL,
                           per_direction = 3L, max_sets = 20L) {
  view <- match.arg(view)
  has_curves <- !is.null(x$curves) && length(x$curves) &&
    all(c("data", "meta") %in% names(x))
  if (view == "mountain" && has_curves) {
    return(.dromas_gsea_mountain(x, sets = sets, per_direction = per_direction))
  }
  .dromas_gsea_lollipop(x, max_sets)
}

#' The sets the mountain plot draws
#'
#' `sets` when given: every id must be in the table, so a misspelled id is
#' an error rather than an empty curve. Otherwise the `per_direction` most
#' significant sets of each sign of NES, by FDR and then by `|NES|`.
#'
#' @param x Result of [dromas_enrich_gsea()].
#' @inheritParams plotEnrichGsea
#' @return Character vector of set ids, positive NES first.
#' @noRd
.dromas_gsea_pick <- function(x, sets = NULL, per_direction = 3L) {
  df <- x$data
  if (!is.null(sets)) {
    sets <- unique(as.character(sets))
    missing <- setdiff(sets, df$set)
    if (length(missing)) {
      stop("gene set(s) not in the GSEA result: ",
           paste(missing, collapse = ", "), call. = FALSE)
    }
    return(sets)
  }
  df <- df[is.finite(df$nes), , drop = FALSE]
  if (!nrow(df)) return(character(0))
  per_direction <- max(as.integer(per_direction), 0L)
  if (per_direction == 0L) return(character(0))
  pick <- function(part) {
    ord <- order(is.finite(part$p_adjust), part$p_adjust, -abs(part$nes))
    utils::head(part$set[ord], per_direction)
  }
  c(pick(df[df$nes > 0, , drop = FALSE]), pick(df[df$nes < 0, , drop = FALSE]))
}

#' Set id as a readable label
#'
#' `HALLMARK_TNFA_SIGNALING_VIA_NFKB` becomes `TNFA signaling via NFKB`:
#' the collection's id prefix is dropped (KEGG, REACTOME, GOBP, GOCC, GOMF
#' and HALLMARK are all in the registry), the rest is lower-cased, the first
#' word capitalised and the acronyms a reader knows put back in upper case.
#' @param ids Set ids.
#' @return Character vector of labels.
#' @noRd
.dromas_set_label <- function(ids) {
  out <- sub("^(KEGG|REACTOME|GOBP|GOCC|GOMF|HALLMARK)_", "", ids)
  out <- tolower(gsub("_", " ", out, fixed = TRUE))
  acronyms <- c("nfkb", "pi3k", "akt", "mtorc1", "mtor", "il2", "il6", "jak",
                "stat3", "stat5", "tgf", "kras", "p53", "p38", "myc", "e2f",
                "g2m", "uv", "dna", "rna", "tnfa", "egfr", "erbb2", "erbb",
                "wnt", "bmp", "hif1", "apex1", "fas", "ecm", "mhc", "igf1",
                "nfat", "hiv1", "htlv1")
  fix <- function(label) {
    words <- strsplit(label, " ", fixed = TRUE)[[1]]
    hit <- tolower(words) %in% acronyms
    words[hit] <- toupper(words[hit])
    paste(words, collapse = " ")
  }
  out <- vapply(out, fix, character(1), USE.NAMES = FALSE)
  sub("^([a-z])", "\\U\\1", out, perl = TRUE)
}

#' GSEA NES lollipop
#' @inheritParams plotEnrichGsea
#' @return ggplot.
#' @noRd
.dromas_gsea_lollipop <- function(x, max_sets) {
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
    ifelse(df$nes >= 0, "Resistance", "Sensitivity"),
    levels = c("Resistance", "Sensitivity")
  )
  pal <- .dromas_paper()
  directions <- unique(as.character(df$direction_label))
  ggplot2::ggplot(df, ggplot2::aes(x = nes, y = row)) +
    ggplot2::geom_vline(xintercept = 0, colour = pal[["ref"]],
                        linewidth = 0.3) +
    ggplot2::geom_segment(ggplot2::aes(x = 0, xend = nes, yend = row),
                          colour = pal[["stem"]], linewidth = 0.4) +
    ggplot2::geom_point(ggplot2::aes(size = set_size,
                                     colour = direction_label,
                                     alpha = significance)) +
    ggplot2::scale_colour_manual(
      values = c(Resistance = pal[["coral_dark"]], Sensitivity = pal[["cobalt"]]),
      breaks = intersect(c("Resistance", "Sensitivity"), directions),
      name = NULL,
      guide = if (length(directions) > 1L) "legend" else "none"
    ) +
    ggplot2::scale_alpha_continuous(range = c(0.55, 1), guide = "none") +
    ggplot2::scale_size_area(max_size = 5, name = "Set size") +
    ggplot2::scale_x_continuous(labels = .dromas_minus_labels()) +
    ggplot2::labs(
      x = "Normalized enrichment score (NES)",
      y = NULL,
      title = "GSEA",
      subtitle = .dromas_enrich_subtitle(x, nrow(df)),
      caption = paste("Positive NES = enriched at the resistant end",
                      "(higher response).\nOpacity = -log10 FDR.")
    ) +
    .dromas_paper_theme()
}

#' GSEA mountain plot
#'
#' Four stacked tracks sharing the gene-rank axis: the running enrichment
#' score of the drawn sets, their hit barcode, the ranked statistic, and the
#' NES strip of every set that passed the FDR cutoff with the drawn ones
#' marked. Curve colours follow the direction so a reader never has to
#' learn four new hues: coral for a positive NES, cobalt for a negative
#' one, lighter and darker shades telling sets of one direction apart.
#'
#' @param x Result of [dromas_enrich_gsea()].
#' @inheritParams plotEnrichGsea
#' @return A patchwork object carrying the plotted data as its attribute.
#' @noRd
.dromas_gsea_mountain <- function(x, sets = NULL, per_direction = 3L) {
  df <- x$data
  picked <- .dromas_gsea_pick(x, sets = sets, per_direction = per_direction)
  if (!length(picked)) return(.dromas_enrich_empty())
  curves <- x$curves[picked]
  n_rank <- x$meta$n_ranked
  if (is.null(n_rank)) n_rank <- nrow(curves[[1]])
  pal <- .dromas_paper()

  # Shade ladder: the first set of a direction is the paper colour and
  # each next one a step lighter, so the number, the shade and the curve
  # rise together and three curves of one direction still read as three.
  shades <- function(base, k) {
    if (k <= 1L) return(base)
    rgb <- grDevices::col2rgb(base)[, 1] / 255
    # How far each step moves towards white: 0, 0.42, 0.62, 0.76, 0.86.
    steps <- c(0, 0.42, 0.62, 0.76, 0.86)[seq_len(k)]
    vapply(steps, function(s) {
      ch <- round((rgb + (1 - rgb) * s) * 255)
      grDevices::rgb(ch[1], ch[2], ch[3], maxColorValue = 255)
    }, character(1))
  }
  table_rows <- df[match(picked, df$set), , drop = FALSE]
  n_pos <- sum(table_rows$nes > 0)
  n_neg <- sum(table_rows$nes < 0)
  set_col <- c(shades(pal[["coral_dark"]], n_pos), shades(pal[["cobalt"]], n_neg))
  names(set_col) <- picked
  # Legend text: "1  Spliceosome (+2.73)". The label is trimmed to a fixed
  # total width per entry, so three entries always fit one row of a 7-inch
  # figure whatever the NES or the set name; the full name is in the table.
  label <- .dromas_set_label(picked)
  head_txt <- sprintf("%d  ", seq_along(picked))
  tail_txt <- sprintf(" (%s%.2f)", ifelse(table_rows$nes > 0, "+", "\u2212"),
                      abs(table_rows$nes))
  room <- 30L - nchar(head_txt) - nchar(tail_txt)
  label <- ifelse(nchar(label) > room,
                  paste0(substr(label, 1, room - 1L), "\u2026"), label)
  legend_text <- setNames(paste0(head_txt, label, tail_txt), picked)

  curve_df <- do.call(rbind, lapply(picked, function(id) {
    cbind(set = id, curves[[id]][, c("x", "running_score", "hit", "gene")])
  }))
  curve_df$set <- factor(curve_df$set, levels = picked)
  hit_df <- do.call(rbind, lapply(picked, function(id) {
    part <- curves[[id]]
    part <- part[part$hit, , drop = FALSE]
    if (!nrow(part)) return(NULL)
    data.frame(set = id, x = part$x, stringsAsFactors = FALSE)
  }))
  hit_df$set <- factor(hit_df$set, levels = picked)
  # One barcode row per set, the first drawn set at the top.
  hit_df$y <- length(picked) + 1L - as.integer(hit_df$set)

  # The ranking statistic, thinned to keep the area layer small.
  rank_df <- curves[[1]][, c("x", "gene")]
  rank_df$stat <- unname(x$rank_stat[rank_df$gene])
  rank_df <- rank_df[is.finite(rank_df$stat), , drop = FALSE]
  keep <- unique(c(seq(1L, nrow(rank_df), by = 20L), nrow(rank_df)))
  rank_df <- rank_df[keep, , drop = FALSE]
  rank_df$side <- ifelse(rank_df$stat >= 0, "Resistance", "Sensitivity")
  zero_cross <- rank_df$x[which(rank_df$stat <= 0)[1]]

  # Running score. Limits leave the curves' ends visible above and below.
  ylim <- range(curve_df$running_score, na.rm = TRUE)
  ylim <- ylim + c(-1, 1) * 0.12 * diff(ylim)
  p_es <- ggplot2::ggplot(curve_df,
                          ggplot2::aes(x = x, y = running_score,
                                       colour = set)) +
    ggplot2::geom_hline(yintercept = 0, colour = pal[["ref"]],
                        linetype = "dashed", linewidth = 0.25) +
    ggplot2::geom_line(linewidth = 0.6) +
    ggplot2::scale_colour_manual(values = set_col, breaks = picked,
                                 labels = legend_text, name = NULL) +
    ggplot2::scale_x_continuous(expand = ggplot2::expansion(0)) +
    ggplot2::scale_y_continuous(labels = .dromas_minus_labels(0.1),
                                limits = ylim) +
    ggplot2::labs(x = NULL, y = "Enrichment score") +
    .dromas_paper_theme() +
    ggplot2::theme(
      axis.ticks.x = ggplot2::element_blank(),
      axis.text.x = ggplot2::element_blank(),
      axis.title.x = ggplot2::element_blank(),
      panel.grid.major.x = ggplot2::element_blank(),
      legend.position = "top",
      legend.justification = "left",
      legend.text = ggplot2::element_text(size = 8.5),
      legend.key.width = ggplot2::unit(1.0, "lines"),
      legend.key.height = ggplot2::unit(0.7, "lines"),
      legend.spacing.y = ggplot2::unit(0.1, "lines"),
      plot.margin = ggplot2::margin(6, 6, 2, 6)
    ) +
    ggplot2::guides(colour = ggplot2::guide_legend(
      ncol = min(3L, length(picked)), byrow = TRUE,
      override.aes = list(linewidth = 0.9)
    ))

  # Hit barcode: one tick per member of the set, at its rank.
  p_hits <- ggplot2::ggplot(hit_df, ggplot2::aes(x = x, y = y, colour = set)) +
    ggplot2::geom_segment(ggplot2::aes(xend = x, y = y - 0.36,
                                       yend = y + 0.36),
                          linewidth = 0.3, alpha = 0.85, show.legend = FALSE) +
    ggplot2::scale_colour_manual(values = set_col) +
    ggplot2::scale_x_continuous(expand = ggplot2::expansion(0)) +
    ggplot2::scale_y_continuous(limits = c(0.5, length(picked) + 0.5),
                                expand = ggplot2::expansion(0)) +
    ggplot2::labs(x = NULL, y = NULL) +
    .dromas_paper_theme() +
    ggplot2::theme(
      axis.ticks = ggplot2::element_blank(),
      axis.text = ggplot2::element_blank(),
      panel.grid = ggplot2::element_blank(),
      plot.margin = ggplot2::margin(0, 6, 0, 6)
    )

  # Ranked statistic: coral above zero (resistance end), cobalt below.
  p_rank <- ggplot2::ggplot(rank_df, ggplot2::aes(x = x, y = stat)) +
    ggplot2::geom_hline(yintercept = 0, colour = pal[["ref"]],
                        linewidth = 0.25) +
    ggplot2::geom_vline(xintercept = zero_cross, colour = pal[["ref"]],
                        linetype = "dashed", linewidth = 0.25) +
    ggplot2::geom_area(data = rank_df[rank_df$stat >= 0, , drop = FALSE],
                       fill = pal[["coral_dark"]], alpha = 0.35) +
    ggplot2::geom_area(data = rank_df[rank_df$stat <= 0, , drop = FALSE],
                       fill = pal[["cobalt"]], alpha = 0.35) +
    ggplot2::annotate("text", x = n_rank * 0.02, y = 0,
                      label = "Resistance", hjust = 0, vjust = -0.6,
                      size = 3.2, fontface = "bold", colour = pal[["coral_dark"]]) +
    ggplot2::annotate("text", x = n_rank * 0.98, y = 0,
                      label = "Sensitivity", hjust = 1, vjust = 1.6,
                      size = 3.2, fontface = "bold", colour = pal[["cobalt"]]) +
    ggplot2::scale_x_continuous(labels = scales::label_comma(),
                                expand = ggplot2::expansion(0)) +
    ggplot2::scale_y_continuous(labels = .dromas_minus_labels()) +
    ggplot2::labs(x = sprintf("Gene rank (1 to %s)",
                              scales::label_comma()(n_rank)),
                  y = "Rank\nmetric") +
    .dromas_paper_theme() +
    ggplot2::theme(
      panel.grid = ggplot2::element_blank(),
      plot.margin = ggplot2::margin(0, 6, 6, 6)
    )

  plot <- patchwork::wrap_plots(list(p_es, p_hits, p_rank), ncol = 1,
                                heights = c(2.2, 0.6, 0.9))

  # NES strip: every set under the FDR cutoff, one bar each; the drawn
  # sets take their curve colour and a number that matches the legend.
  # The overview the lollipop view gives, in one line.
  strip <- .dromas_gsea_strip(df, picked, set_col, pal)
  if (!is.null(strip)) {
    plot <- patchwork::wrap_plots(list(plot, strip), ncol = 1,
                                  heights = c(10, 1.6))
  }
  plot <- plot + patchwork::plot_annotation(
    title = "GSEA",
    subtitle = .dromas_enrich_subtitle(x, length(picked)),
    theme = ggplot2::theme(
      plot.title = ggplot2::element_text(face = "bold", size = 12),
      plot.subtitle = ggplot2::element_text(size = 9, colour = "grey30"),
      plot.margin = ggplot2::margin(6, 6, 2, 6)
    )
  )
  # The download is the curves as drawn: the picked sets' running score at
  # every rank, so a reader can redraw a curve or find its peak.
  .dromas_with_data(plot, data.frame(
    set = as.character(curve_df$set),
    label = .dromas_set_label(as.character(curve_df$set)),
    x = curve_df$x,
    gene = curve_df$gene,
    running_score = curve_df$running_score,
    hit = curve_df$hit,
    stringsAsFactors = FALSE
  ))
}

#' The NES strip under the mountain plot
#'
#' One bar per set with `p_adjust` under 0.05, sorted by NES, its height
#' the NES; warm grey unless it is one of the drawn sets, which take their
#' curve colour and a number that matches the legend. A bar per set means
#' sixty sets still read as sixty, where dots at their NES would pile up.
#' `NULL` when nothing passes.
#' @param df The GSEA table.
#' @param picked Ids of the drawn sets.
#' @param set_col Curve colour per drawn set.
#' @param pal The manuscript palette.
#' @return A ggplot, or `NULL`.
#' @noRd
.dromas_gsea_strip <- function(df, picked, set_col, pal) {
  sig <- df[is.finite(df$p_adjust) & df$p_adjust < 0.05 &
              is.finite(df$nes), , drop = FALSE]
  if (!nrow(sig)) return(NULL)
  sig <- sig[order(sig$nes), , drop = FALSE]
  ymax <- max(abs(sig$nes))
  sig$i <- seq_len(nrow(sig))
  sig$drawn <- sig$set %in% picked
  sig$fill <- ifelse(sig$drawn, set_col[sig$set], pal[["neutral_fill"]])
  sig$tag <- ifelse(sig$drawn, match(sig$set, picked), NA_integer_)
  ggplot2::ggplot(sig, ggplot2::aes(x = i, y = nes)) +
    ggplot2::geom_hline(yintercept = 0, colour = pal[["ref"]],
                        linewidth = 0.25) +
    ggplot2::geom_col(ggplot2::aes(fill = fill), width = 0.8,
                      show.legend = FALSE) +
    ggplot2::geom_text(data = sig[sig$drawn, , drop = FALSE],
                       ggplot2::aes(label = tag, colour = fill,
                                    y = nes + ifelse(nes > 0, 1, -1) *
                                      (0.14 * ymax + 0.07 * ymax * (i %% 2L))),
                       size = 2.8, fontface = "bold", show.legend = FALSE) +
    ggplot2::scale_fill_identity() +
    ggplot2::scale_colour_identity() +
    ggplot2::scale_x_continuous(expand = ggplot2::expansion(add = 0.6)) +
    ggplot2::scale_y_continuous(labels = .dromas_minus_labels(),
                                limits = c(-1.35, 1.35) * ymax,
                                expand = ggplot2::expansion(0)) +
    ggplot2::labs(x = sprintf("%d sets with FDR < 0.05, ordered by NES; numbered = drawn",
                              nrow(sig)),
                  y = "NES") +
    .dromas_paper_theme(base_size = 9) +
    ggplot2::theme(
      axis.text.x = ggplot2::element_blank(),
      axis.ticks.x = ggplot2::element_blank(),
      panel.grid.major.x = ggplot2::element_blank(),
      axis.title.x = ggplot2::element_text(size = 8, colour = "grey30",
                                           margin = ggplot2::margin(t = 2)),
      plot.margin = ggplot2::margin(2, 6, 6, 6)
    )
}

#' Directional ORA lollipop
#'
#' The article's form (Fig. 4c): a stem from zero under every dot, set
#' names as words, coral for the resistance end and cobalt for the
#' sensitivity end. When the table carries both effect directions the two
#' are drawn in one panel: down sets get negative gene ratios on the left,
#' up sets positive ratios on the right, `max_sets` rows each. Each
#' direction is corrected on its own, so FDR is comparable only within a
#' direction.
#'
#' @param x Result of [dromas_enrich_ora()].
#' @param max_sets Rows to draw per direction.
#' @return ggplot.
#' @export
plotEnrichOra <- function(x, max_sets = 10L) {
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
  pal <- .dromas_paper()
  df$side <- factor(
    ifelse(df$signed_ratio < 0, "Sensitivity", "Resistance"),
    levels = c("Resistance", "Sensitivity")
  )
  multi <- length(unique(as.character(df$side))) > 1L
  # Labels as words: the id prefix is the collection's, not the set's name.
  df$label <- .dromas_set_label(df$set)
  p <- ggplot2::ggplot(df, ggplot2::aes(x = signed_ratio, y = row)) +
    ggplot2::geom_vline(xintercept = 0, colour = pal[["ref"]],
                        linewidth = 0.3) +
    ggplot2::geom_segment(ggplot2::aes(x = 0, xend = signed_ratio, yend = row),
                          colour = pal[["stem"]], linewidth = 0.4) +
    ggplot2::geom_point(ggplot2::aes(size = n_overlap, colour = side,
                                     alpha = significance)) +
    ggplot2::scale_colour_manual(
      values = c(Resistance = pal[["coral_dark"]], Sensitivity = pal[["cobalt"]],
                 All = pal[["coral_dark"]]),
      breaks = c("Resistance", "Sensitivity"),
      name = NULL,
      guide = if (multi) "legend" else "none"
    ) +
    ggplot2::scale_alpha_continuous(range = c(0.55, 1), guide = "none") +
    ggplot2::scale_size_area(max_size = 4.5, name = "Genes") +
    ggplot2::scale_x_continuous(labels = .dromas_minus_labels()) +
    ggplot2::labs(
      x = if (has_direction) {
        "Gene ratio (\u2212 sensitivity / + resistance)"
      } else {
        "Gene ratio"
      },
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
    .dromas_paper_theme() +
    ggplot2::theme(
      panel.grid.major.y = ggplot2::element_blank(),
      legend.position = "right",
      legend.box = "vertical",
      legend.spacing.y = ggplot2::unit(0.4, "lines"),
      legend.key.size = ggplot2::unit(0.9, "lines"),
      legend.margin = ggplot2::margin(0, 0, 0, 0)
    ) +
    ggplot2::guides(
      colour = ggplot2::guide_legend(order = 1,
                                     override.aes = list(size = 3, alpha = 1)),
      size = ggplot2::guide_legend(order = 2)
    )
  if (multi) {
    # Keep the two directions in separate blocks; the separator marks where
    # one ends and the other begins.
    n_down <- sum(df$signed_ratio < 0)
    p <- p +
      ggplot2::geom_hline(yintercept = n_down + 0.5, colour = pal[["ref"]],
                          linewidth = 0.3, linetype = "dashed") +
      ggplot2::scale_y_discrete(labels = .dromas_enrich_row_labels)
  }
  p
}

# R/inventory.R — whole-library shape figures for the Browse Data views
#
# These functions answer "what does the library look like" from the same
# loaders the analysis layer uses, so a filled dot in the coverage matrix
# is omics the library actually holds (matrix or event list, both
# analysable). Every function returns a ggplot object; the API layer
# converts to base64 PNG.

# Dataset-type colours
#
# One colour per model type, shared by library overview figures, read from
# the manuscript palette so a model type is the same colour in every figure
# (Fig. 2's type legend, the drug feature boxes, the forest). Shapes
# provide a second cue in the coverage matrix.
#
# @return A named character vector.
# @noRd
.dromas_dataset_type_colors <- function() {
  pal <- .dromas_paper()
  c(CellLine = pal[["teal"]], PDC = pal[["cobalt"]], PDO = pal[["amber"]],
    PDX = pal[["lilac"]], Clinical = pal[["coral"]])
}

# Feature-type display labels
#
# The tables are named after what they store (mutation_gene); the
# figures speak the paper's language (Gene mutation).
#
# @return A named character vector.
# @noRd
.dromas_feature_type_labels <- function() {
  c(drug = "Drug response", mRNA = "Gene expression", cnv = "Copy number",
    mutation_gene = "Gene mutation", mutation_site = "Site mutation",
    fusion = "Gene fusion", meth = "DNA methylation",
    proteinrppa = "Protein RPPA", proteinms = "Protein MS")
}

#' Display labels for the dataset types
#'
#' The ids are the storage keys; a reader sees the words. Shared by the
#' coverage matrix legend and the by-dataset figure legend so the two never
#' disagree.
#'
#' @return A named character vector.
#' @noRd
.dromas_dataset_type_labels <- function() {
  c(CellLine = "Cell line", PDC = "PDC", PDO = "PDO", PDX = "PDX",
    Clinical = "Clinical")
}

#' Organ-system colours for the tumor type bubble
#'
#' Eight muted hues read from the manuscript palette: the five model-type
#' colours, two warm ones (`clay`, `umber`) that sit in the same range, and
#' the neutral grey. Keyed by system name, so a collapsed system keeps its
#' colour.
#'
#' @return A named character vector.
#' @noRd
.dromas_system_colors <- function() {
  pal <- .dromas_paper()
  c(`Blood & Lymphatic` = pal[["coral"]], `Reproductive - Female` = pal[["clay"]],
    Digestive = pal[["amber"]], `Nervous System` = pal[["cobalt"]],
    Respiratory = pal[["teal"]], Urinary = pal[["lilac"]],
    `Reproductive - Male` = pal[["umber"]], Other = pal[["neutral"]])
}

#' Map tumor types onto organ systems
#'
#' Same coarse grouping the reference app uses (keyword match on the tumor
#' type), case-insensitive and vectorised.
#'
#' @param tumor_type Character vector of lower-case tumor types.
#' @return Character vector of systems.
#' @noRd
.dromas_tumor_system <- function(tumor_type) {
  tt <- tolower(tumor_type)
  system <- rep("Other", length(tt))
  system[grepl("lung|aerodigestive|nasopharyngeal", tt)] <- "Respiratory"
  system[grepl("gastrointestinal|stomach|liver|pancreatic|colon", tt)] <-
    "Digestive"
  system[grepl("breast|ovarian|cervical|endometrial|uterine|vulvar|choriocarcinoma",
               tt)] <- "Reproductive - Female"
  system[grepl("prostate|testicular", tt)] <- "Reproductive - Male"
  system[grepl("haematopoietic|lymphoid", tt)] <- "Blood & Lymphatic"
  system[grepl("kidney|bladder", tt)] <- "Urinary"
  system[grepl("nervous system|retinoblastoma", tt)] <- "Nervous System"
  system
}

#' Project x feature-type coverage dot matrix
#'
#' One column per project (grouped by dataset type, the richest project
#' first inside a group), one row per feature type (ordered by how many
#' projects carry it, rarest at the top, drug response at the bottom).
#' Every cell carries a dot:
#'
#' * a filled dot in the dataset-type colour means the data is collected --
#'   as a screenable matrix or as a sparse event table, both are analysable
#'   (the storage layout is an implementation detail, surfaced in the
#'   Datasets table, not in this library-level figure);
#' * a faint grey dot means the project never collected that type.
#'
#' CTRDB expression is declared in the project catalogue and stored in the
#' separate clinical database; response labels are stored in CTRDB_raw.
#'
#' @param con A read-only connection created by [dromas_connect()].
#' @return A ggplot object.
#' @export
plotInventoryMatrix <- function(con) {
  projects <- dromas_project_info(con)
  if (nrow(projects) == 0L) {
    stop("No projects found", call. = FALSE)
  }

  screenable <- lapply(projects$project_name, function(p) {
    tryCatch(.dromas_screenable_feature_types(con, p),
             error = function(e) character(0))
  })
  sparse <- lapply(projects$project_name, function(p) {
    tryCatch(.dromas_long_table_feature_types(con, p),
             error = function(e) character(0))
  })

  # The response tables are always wide matrices, so the drug row needs no
  # layout probe: table presence is the whole answer.
  drug_projects <- unique(sub("_drug_(auc|ic50_log10)$", "",
                              grep("_drug_(auc|ic50_log10)$",
                                   .dromas_table_names(con), value = TRUE)))

  # CTRDB expression is stored in the separate clinical database; the
  # projects catalogue records its availability, while responses live here.
  clinical <- which(projects$project_name == "CTRDB")
  if (length(clinical) && "CTRDB_raw" %in% .dromas_table_names(con)) {
    for (i in clinical) {
      declared <- trimws(strsplit(projects$data_types[[i]], ",", fixed = TRUE)[[1]])
      if ("mRNA" %in% declared) screenable[[i]] <- union(screenable[[i]], "mRNA")
    }
    drug_projects <- union(drug_projects, "CTRDB")
  }
  types <- unique(unlist(c(screenable, sparse), use.names = FALSE))
  types <- sort(setdiff(types, "drug"))
  if (!length(types) && !length(drug_projects)) {
    stop("No feature types found", call. = FALSE)
  }

  dataset_type <- ifelse(is.na(projects$dataset_type), "Other",
                         projects$dataset_type)
  cells <- do.call(rbind, lapply(seq_len(nrow(projects)), function(i) {
    rbind(
      data.frame(
        project = projects$project_name[[i]],
        dataset_type = dataset_type[[i]],
        feature_type = types,
        state = vapply(types, function(t) {
          if (t %in% screenable[[i]]) "screenable"
          else if (t %in% sparse[[i]]) "sparse"
          else "none"
        }, character(1)),
        stringsAsFactors = FALSE
      ),
      data.frame(
        project = projects$project_name[[i]],
        dataset_type = dataset_type[[i]],
        feature_type = "drug",
        state = if (projects$project_name[[i]] %in% drug_projects) {
          "screenable"
        } else {
          "none"
        },
        stringsAsFactors = FALSE
      )
    )
  }))

  # Rows: feature types by coverage, rarest first (factor level 1 sits at
  # the bottom, so the near-universal drug response lands last).
  labels <- .dromas_feature_type_labels()
  cells$label <- ifelse(cells$feature_type %in% names(labels),
                        labels[cells$feature_type], cells$feature_type)
  covered <- cells$state != "none"
  row_cov <- vapply(unique(cells$label), function(lab) {
    sum(cells$label == lab & covered)
  }, integer(1))
  row_order <- names(sort(row_cov, decreasing = TRUE))

  # Columns: dataset-type groups in the library's hierarchy, the project
  # with the most feature types first inside a group.
  group_order <- intersect(c("CellLine", "PDC", "PDO", "PDX", "Clinical"),
                            unique(dataset_type))
  group_order <- union(group_order, sort(unique(dataset_type)))
  col_cov <- vapply(projects$project_name, function(p) {
    sum(cells$project == p & covered)
  }, integer(1))
  col_order <- unlist(lapply(group_order, function(g) {
    idx <- which(dataset_type == g)
    projects$project_name[idx][order(-col_cov[idx],
                                     projects$project_name[idx])]
  }))

  labels <- .dromas_feature_type_labels()
  cells$label <- factor(cells$label, levels = row_order)
  # The axis carries the display label (CMP (Broad)); the table underneath
  # keeps the dataset id, which is what a caller sends back.
  cells$project_label <- dromas_project_label(as.character(cells$project))
  cells$project_label <- factor(cells$project_label,
                                 levels = dromas_project_label(col_order))
  cells$project <- factor(cells$project, levels = col_order)

  type_colors <- .dromas_dataset_type_colors()
  missing <- setdiff(unique(cells$dataset_type), names(type_colors))
  if (length(missing)) {
    type_colors <- c(type_colors,
                     setNames(rep("#4d645b", length(missing)), missing))
  }

  # The figure draws every cell (filled and faint); the CSV is that same
  # table, so a reader can filter "collected" without retyping the matrix.
  plot <- ggplot2::ggplot(cells, ggplot2::aes(.data$project_label, .data$label)) +
    ggplot2::geom_point(data = cells[cells$state == "none", , drop = FALSE],
                        colour = "#E6DED5", size = 1.5) +
    ggplot2::geom_point(data = cells[cells$state != "none", , drop = FALSE],
                        ggplot2::aes(fill = .data$dataset_type, shape = .data$dataset_type),
                        size = 3.4, colour = "white", stroke = 0.25) +
    ggplot2::scale_fill_manual(values = type_colors, name = "Dataset type",
                               breaks = names(.dromas_dataset_type_colors()),
                               labels = .dromas_dataset_type_labels()) +
    ggplot2::scale_shape_manual(values = c(CellLine = 21, PDC = 22, PDO = 24,
                                          PDX = 23, Clinical = 25),
                                name = "Dataset type", breaks = names(.dromas_dataset_type_colors()),
                                labels = .dromas_dataset_type_labels()) +
    ggplot2::scale_x_discrete(limits = dromas_project_label(col_order),
                              expand = ggplot2::expansion(mult = c(0.02, 0.02))) +
    ggplot2::scale_y_discrete(limits = row_order) +
    ggplot2::labs(x = NULL, y = NULL, caption = paste0(
      "Filled dot = data collected; faint dot = not collected. ",
      "Rows ordered by coverage, rarest first."
    )) +
    .dromas_theme() +
    ggplot2::theme(
      axis.text.x = ggplot2::element_text(angle = 45, hjust = 1, vjust = 1,
                                          size = 9),
      axis.text.y = ggplot2::element_text(size = 9.5),
      panel.grid.major = ggplot2::element_line(colour = "#EFEAE4", linewidth = 0.25),
      panel.grid.minor = ggplot2::element_blank(),
      panel.border = ggplot2::element_rect(colour = .dromas_paper()[["frame"]], fill = NA, linewidth = 0.4),
      legend.position = "top",
      legend.key.size = ggplot2::unit(0.9, "cm") * 0.22,
      plot.caption = ggplot2::element_text(size = 7.5, colour = "grey30",
                                           hjust = 0,
                                           margin = ggplot2::margin(t = 8))
    )
  .dromas_with_data(plot, data.frame(
    project = as.character(cells$project),
    project_label = as.character(cells$project_label),
    dataset_type = cells$dataset_type,
    feature_type = cells$feature_type,
    label = as.character(cells$label),
    collected = cells$state != "none",
    stringsAsFactors = FALSE
  ))
}

#' Per-dataset sample and drug counts
#'
#' Dataset entries are grouped by model type. A broken axis accommodates an
#' exceptionally large count; labels and the exported data retain exact values.
#' @param con A read-only connection created by [dromas_connect()].
#' @return A ggplot object.
#' @export
plotInventoryCounts <- function(con) {
  pal <- .dromas_paper()
  projects <- dromas_project_info(con)
  if (!nrow(projects)) stop("No projects found", call. = FALSE)
  projects$dataset_type[is.na(projects$dataset_type)] <- "Other"
  groups <- intersect(c("CellLine", "PDC", "PDO", "PDX", "Clinical", "Other"),
                      unique(projects$dataset_type))
  projects <- projects[order(match(projects$dataset_type, groups),
                             projects$sample_count + projects$drug_count,
                             projects$project_name, na.last = TRUE), ]
  df <- data.frame(project = rep(projects$project_name, 2),
                   dataset_type = rep(projects$dataset_type, 2),
                   count = c(projects$drug_count, projects$sample_count),
                   what = rep(c("Drug names", "Samples"), each = nrow(projects)))
  df$count[is.na(df$count)] <- 0
  df$project_label <- factor(dromas_project_label(df$project),
                              levels = dromas_project_label(projects$project_name))
  # Compress only the gap between the largest value and all remaining values.
  vals <- sort(unique(df$count), decreasing = TRUE)
  has_gap <- length(vals) > 1 && vals[1] > vals[2] * 4 && vals[2] > 0
  lower <- if (has_gap) ceiling(vals[2] * 1.15 / 500) * 500 else 0
  upper <- if (has_gap) floor(vals[1] * 0.98 / 1000) * 1000 else 0
  has_gap <- has_gap && upper > lower
  gap_height <- if (has_gap) lower * 0.12 else 0
  df$height <- if (has_gap) ifelse(df$count > upper,
                                    df$count - upper + lower + gap_height,
                                    df$count) else df$count
  ticks <- pretty(c(0, if (has_gap) lower else max(df$count)), n = 6)
  ticks <- ticks[ticks <= if (has_gap) lower else max(df$count) * 1.1]
  labels <- format(ticks, big.mark = ",", trim = TRUE)
  if (has_gap) {
    high_ticks <- pretty(c(upper, vals[1]), n = 3)
    high_ticks <- high_ticks[high_ticks >= upper & high_ticks <= vals[1] * 1.02]
    ticks <- c(ticks, high_ticks - upper + lower + gap_height)
    labels <- c(labels, format(high_ticks, big.mark = ",", trim = TRUE))
  }
  bands <- data.frame(x = seq_len(nrow(projects)),
                      group = match(projects$dataset_type, groups))
  spans <- aggregate(x ~ group, bands, function(x) mean(range(x)))
  spans$label <- c(CellLine = "Cell line", PDC = "PDC", PDO = "PDO",
                   PDX = "PDX", Clinical = "Clinical", Other = "Other")[groups[spans$group]]
  spans$y <- max(df$height) * 1.07
  p <- ggplot2::ggplot(df, ggplot2::aes(.data$project_label, .data$height,
                                         fill = .data$what)) +
    ggplot2::geom_rect(data = bands[bands$group %% 2 == 1, , drop = FALSE],
      ggplot2::aes(xmin = .data$x - 0.5, xmax = .data$x + 0.5,
                   ymin = -Inf, ymax = Inf), inherit.aes = FALSE,
      fill = "#F6EFE6", alpha = 0.45) +
    ggplot2::geom_col(position = ggplot2::position_dodge(width = 0.85), width = 0.8) +
    ggplot2::geom_text(data = spans, ggplot2::aes(x = .data$x, y = .data$y,
      label = .data$label), inherit.aes = FALSE, size = 3, fontface = "bold") +
    ggplot2::geom_text(ggplot2::aes(label = format(.data$count, big.mark = ",", trim = TRUE)),
                       position = ggplot2::position_dodge(width = 0.85),
                       vjust = -0.4, size = 2.6, check_overlap = TRUE) +
    ggplot2::scale_fill_manual(values = c(`Drug names` = pal[["coral"]], Samples = pal[["cobalt"]]), name = NULL) +
    ggplot2::scale_y_continuous(breaks = ticks, labels = labels,
                                expand = ggplot2::expansion(mult = c(0, 0.10))) +
    # ASCII only: the graphics device escapes a non-ASCII character it cannot
    # encode as "<U+2013>" and draws that literal into the PNG, so a dash
    # typed here reaches the browser as mojibake. The API pins a UTF-8
    # locale as well, but the label must not depend on it.
    ggplot2::labs(x = NULL, y = "Count", subtitle = paste0(
      format(sum(projects$drug_count, na.rm = TRUE), big.mark = ","), " drug-dataset entries; ",
      format(sum(projects$sample_count, na.rm = TRUE), big.mark = ","), " sample-dataset entries. ",
      if (has_gap) paste0("Axis break: ", format(lower, big.mark = ","), " to ",
                          format(upper, big.mark = ","), ". ") else "",
      if ("NCI60" %in% projects$project_name) "NCI60 includes compound names." else "")) +
    .dromas_theme() + ggplot2::theme(legend.position = "top",
      axis.text.x = ggplot2::element_text(angle = 90, hjust = 1, vjust = 0.5),
      panel.grid.major.x = ggplot2::element_blank())
  if (has_gap) p <- p +
    ggplot2::annotate("rect", xmin = -Inf, xmax = Inf, ymin = lower,
                      ymax = lower + gap_height, fill = "white") +
    ggplot2::annotate("text", x = 0.55, y = lower + gap_height / 2,
                      label = "//", size = 4, colour = "grey30")
  .dromas_with_data(p, df[, c("project", "project_label", "dataset_type", "what", "count")])
}

#' Sample overlap between datasets (self-drawn UpSet)
#'
#' Identity is the Cellosaurus ID (`sample_anno.HarmonizedIdentifier`),
#' falling back to `SampleID`, matching [dromas_api_coverage()]. Only the
#' `top` largest intersections are drawn; with 20+ datasets the full UpSet
#' is unreadable and the long tail is singletons.
#'
#' @param con A read-only connection created by [dromas_connect()].
#' @param top Number of intersections to show.
#' @return A ggplot object.
#' @export
plotSampleOverlap <- function(con, top = 15L) {
  membership <- .dromas_sample_membership(con)
  .dromas_upset(membership, top = top,
                title = "Sample overlap across datasets",
                unit = "samples",
                colour = .dromas_paper()[["cobalt"]],
                identity = "Sample identity is the Cellosaurus ID, falling back to the sample ID.")
}

#' Drug overlap between datasets (self-drawn UpSet)
#'
#' Counts distinct drug names per dataset from the response tables. By
#' default only drugs measured by at least `min_projects` datasets enter:
#' 95.9% of the 56,489 names exist in NCI60 only, and plotting them would
#' collapse the panel into one unreadable bar.
#'
#' @param con A read-only connection created by [dromas_connect()].
#' @param top Number of intersections to show.
#' @param min_projects Only drugs measured by at least this many datasets
#'   are counted.
#' @return A ggplot object.
#' @export
plotDrugOverlap <- function(con, top = 15L, min_projects = 2L) {
  stats <- .dromas_drug_overlap_stats(con, min_projects = min_projects)
  plot <- .dromas_upset(stats$membership, top = top,
                        title = "Drug overlap across datasets",
                        unit = "drugs",
                        colour = .dromas_paper()[["coral"]],
                        identity = "Drug identity is the harmonized drug name.")
  plot + patchwork::plot_annotation(caption = paste0(
    "Top ", nrow(dromas_plot_data(plot)), " exact intersections; each bar counts drugs in exactly the connected datasets.\n",
    stats$subtitle, ". Drug identity is the harmonized drug name."
  ))
}

#' Mechanism-of-action coverage lollipop chart
#'
#' Top-N MOA categories by distinct drug name. Annotation coverage is
#' disclosed in the subtitle; one drug may contribute to multiple mechanisms.
#'
#' @param con A read-only connection created by [dromas_connect()].
#' @param top Number of categories to show.
#' @return A ggplot object.
#' @export
plotDrugMoa <- function(con, top = 15L) {
  anno <- DBI::dbGetQuery(con, "SELECT DrugName, MOA FROM drug_anno")
  # drug_anno is row-level (one row per drug x project). Collapse to one row
  # per distinct drug name; a name counts as annotated when any project row
  # carries an MOA (the same drug can be annotated in one source, not another)
  has_moa <- !is.na(anno$MOA) & nzchar(trimws(anno$MOA)) &
    trimws(anno$MOA) != "0"
  annotated <- anno[has_moa, , drop = FALSE]
  annotated <- annotated[!duplicated(annotated$DrugName), , drop = FALSE]
  total <- length(unique(anno$DrugName))
  anno <- annotated

  # composite entries such as "EGFR inhibitor|PI3K inhibitor" are split so a
  # drug can count towards each of its mechanisms (reference: DROMA_R
  # generateDrugMOAPlot)
  parts <- strsplit(anno$MOA, "[;,|]")
  entries <- data.frame(
    drug = rep(anno$DrugName, vapply(parts, length, integer(1))),
    moa = trimws(unlist(parts, use.names = FALSE)),
    stringsAsFactors = FALSE
  )
  entries <- entries[nzchar(entries$moa) & entries$moa != "0", , drop = FALSE]
  counts <- aggregate(drug ~ moa, entries,
                      FUN = function(x) length(unique(x)))
  counts <- counts[order(-counts$drug), , drop = FALSE]
  counts <- utils::head(counts, max(1L, as.integer(top)))

  coverage <- if (total > 0L) {
    paste0(format(nrow(anno), big.mark = ","), " of ",
           format(total, big.mark = ","), " drug names (",
           round(100 * nrow(anno) / total, 1), "%)")
  } else {
    "no annotations"
  }

  counts$moa <- factor(counts$moa, levels = rev(counts$moa))
  ggplot2::ggplot(counts, ggplot2::aes(.data$drug, .data$moa)) +
    ggplot2::geom_segment(ggplot2::aes(x = 0, xend = .data$drug,
                                       yend = .data$moa),
                           colour = .dromas_paper()[["clay"]], linewidth = 1.1) +
    ggplot2::geom_point(colour = .dromas_paper()[["clay"]], size = 3.5) +
    ggplot2::geom_text(ggplot2::aes(label = .data$drug),
                       nudge_x = max(counts$drug) * 0.025,
                       hjust = 0, size = 3.2, colour = "grey25") +
    ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = c(0, 0.14))) +
    ggplot2::labs(x = "Drug names", y = NULL,
                  title = "Mechanism of action",
                  subtitle = paste0("MOA available for ", coverage,
                                   "; annotated drugs only"),
                  caption = "A drug with multiple mechanisms can contribute to more than one category.") +
    .dromas_theme() +
    ggplot2::theme(panel.grid.major.y = ggplot2::element_blank(),
      panel.grid.major.x = ggplot2::element_line(colour = "#EFEAE4", linewidth = 0.3),
      panel.border = ggplot2::element_rect(colour = .dromas_paper()[["frame"]], fill = NA, linewidth = 0.4))
}

#' Tumor types by organ system, unique samples per type
#'
#' One bubble per tumor type, grouped on the x axis by organ system and
#' ordered by how many samples the library holds. Size and height both
#' encode the sample count, so the biggest populations read first. Sample
#' identity is deduplicated the same way as the coverage endpoint (Cellosaurus
#' ID, falling back to the sample ID), so a model shared by several datasets
#' counts once -- the reference app's row count would inflate each shared
#' line.
#'
#' @param con A read-only connection created by [dromas_connect()].
#' @return A ggplot object.
#' @export
plotInventoryTumorTypes <- function(con) {
  anno <- DBI::dbGetQuery(
    con, "SELECT SampleID, HarmonizedIdentifier, TumorType FROM sample_anno")
  identity <- trimws(anno$HarmonizedIdentifier)
  empty <- is.na(identity) | !nzchar(identity)
  identity[empty] <- anno$SampleID[empty]
  tt <- trimws(anno$TumorType)
  keep <- !is.na(tt) & nzchar(tt) & tt != "Unknown"

  samples <- data.frame(ident = identity[keep], tumor_type = tt[keep],
                        stringsAsFactors = FALSE)
  if (nrow(samples) == 0L) {
    stop("No tumor type annotations found", call. = FALSE)
  }
  samples <- samples[!duplicated(samples$ident), , drop = FALSE]
  samples$tumor_type <- gsub(" cancer", "", tolower(samples$tumor_type))

  counts <- as.data.frame(table(samples$tumor_type), stringsAsFactors = FALSE)
  names(counts) <- c("tumor_type", "n")
  counts$system <- .dromas_tumor_system(counts$tumor_type)
  if (!nrow(counts)) {
    stop("No tumor type annotations found", call. = FALSE)
  }

  system_order <- names(sort(tapply(counts$n, counts$system, sum),
                             decreasing = TRUE))
  system_order <- c(setdiff(system_order, "Other"),
                    intersect("Other", system_order))
  counts$system <- factor(counts$system, levels = system_order)
  counts <- counts[order(counts$system, -counts$n), , drop = FALSE]

  system_colors <- .dromas_system_colors()
  missing <- setdiff(levels(counts$system), names(system_colors))
  if (length(missing)) {
    system_colors <- c(system_colors,
                       setNames(rep("#5c6b73", length(missing)), missing))
  }

  # Keep the original counts for CSV; the following coordinates only place
  # labels so closely spaced tumor types remain legible.
  source_data <- counts
  counts$x <- as.integer(counts$system)
  counts <- counts[order(counts$system, counts$n), ]
  max_count <- max(counts$n)
  counts$label_y <- ave(counts$n, counts$system, FUN = function(n) {
    spacing <- (seq_along(n) - 1) * 0.048 * max_count
    pmax(stats::isoreg(n - spacing)$yf, -0.015 * max_count) + spacing
  })
  counts$leader_start <- 0.006 + 0.09 * sqrt(counts$n / max_count)
  counts$label <- paste0(sub("^([a-z])", "\\U\\1", counts$tumor_type, perl = TRUE),
                         " (", format(counts$n, big.mark = ",", trim = TRUE), ")")
  systems <- levels(counts$system)
  axis_labels <- c("Reproductive - Female" = "Female\nreproductive",
                   "Blood & Lymphatic" = "Blood &\nlymphatic",
                   "Nervous System" = "Nervous\nsystem",
                   "Reproductive - Male" = "Male\nreproductive")
  display <- systems
  display[systems %in% names(axis_labels)] <- axis_labels[systems[systems %in% names(axis_labels)]]
  p <- ggplot2::ggplot(counts, ggplot2::aes(.data$x, .data$n)) +
    ggplot2::geom_segment(ggplot2::aes(x = .data$x + .data$leader_start,
      y = .data$n + (.data$label_y - .data$n) * .data$leader_start / 0.145,
      xend = .data$x + 0.145, yend = .data$label_y), colour = "grey57", linewidth = 0.25) +
    ggplot2::geom_point(ggplot2::aes(colour = .data$system, size = .data$n), alpha = 0.8) +
    ggplot2::geom_text(ggplot2::aes(x = .data$x + 0.165, y = .data$label_y,
                                    label = .data$label), hjust = 0, size = 3) +
    ggplot2::scale_size_area(max_size = 8, guide = "none") +
    ggplot2::scale_colour_manual(values = system_colors, guide = "none") +
    ggplot2::scale_x_continuous(breaks = seq_along(systems), labels = display,
      limits = c(0.64, length(systems) + 1.06), expand = ggplot2::expansion(mult = 0)) +
    ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0.035, 0.09))) +
    ggplot2::labs(x = NULL, y = "Unique samples", caption = paste0(
      "Known tumor types; sample identity is the Cellosaurus ID, falling back to the sample ID.")) +
    .dromas_theme() + ggplot2::theme(panel.grid.major.x = ggplot2::element_blank(),
      plot.caption = ggplot2::element_text(size = 7.5, colour = "grey30", hjust = 0,
                                           margin = ggplot2::margin(t = 8)))
  .dromas_with_data(p, source_data)
}

# ---- shared internals ------------------------------------------------------

#' Project membership per identity, for overlap plots
#' @noRd
.dromas_sample_membership <- function(con) {
  anno <- DBI::dbGetQuery(
    con,
    "SELECT SampleID, ProjectID, HarmonizedIdentifier FROM sample_anno"
  )
  identity <- trimws(anno$HarmonizedIdentifier)
  empty <- is.na(identity) | !nzchar(identity)
  identity[empty] <- anno$SampleID[empty]

  membership <- split(anno$ProjectID, identity)
  lapply(membership, function(p) sort(unique(p)))
}

#' Distinct-drug-name membership per project plus the disclosure subtitle
#' @noRd
.dromas_drug_overlap_stats <- function(con, min_projects = 2L) {
  tables <- grep("_(drug_auc|drug_ic50_log10)$", .dromas_table_names(con),
                 value = TRUE)
  if (!length(tables)) {
    stop("No drug response tables found", call. = FALSE)
  }
  # long form (drug, project) first, then invert to drug -> projects so the
  # UpSet helper sees the same identity -> set-membership shape as samples.
  # Deduplicate to distinct (drug, project): a project with both AUC and
  # IC50 tables lists its drugs twice, and counting those occurrences would
  # let single-dataset drugs pass the min_projects filter.
  pairs <- do.call(rbind, lapply(tables, function(table) {
    project <- sub("_(drug_auc|drug_ic50_log10)$", "", table)
    ids <- DBI::dbGetQuery(
      con,
      sprintf("SELECT DISTINCT feature_id FROM %s",
              as.character(DBI::dbQuoteIdentifier(con, table)))
    )$feature_id
    data.frame(drug = ids, project = project,
               stringsAsFactors = FALSE)
  }))
  pairs <- unique(pairs[nzchar(pairs$drug), , drop = FALSE])
  n_total <- length(unique(pairs$drug))

  kept <- pairs
  if (min_projects > 1L) {
    freq <- table(pairs$drug)
    shared <- names(freq)[freq >= min_projects]
    kept <- pairs[pairs$drug %in% shared, , drop = FALSE]
  }
  membership <- lapply(split(kept$project, kept$drug),
                       function(p) sort(unique(p)))
  membership <- membership[vapply(membership, length, integer(1)) > 0L]
  n_kept <- length(membership)
  subtitle <- paste0(
    format(n_kept, big.mark = ","), " of ", format(n_total, big.mark = ","),
    " drug names are measured by at least ", min_projects, " datasets; ",
    "single-dataset names are excluded (most are NCI60 compounds)"
  )
  list(membership = membership, subtitle = subtitle, n_total = n_total,
       n_kept = n_kept)
}

#' Self-drawn UpSet: intersection bars + set-membership dots
#'
#' Avoids the UpSetR dependency and keeps the house theme. Only the `top`
#' largest intersections are laid out; the set axis is trimmed to the sets
#' that actually appear in those intersections. Intersections of a single
#' set (ordinary per-dataset counts, not overlaps) are dropped.
#' @param unit Label for the counted items ("samples" or "drugs").
#' @param identity Note describing how items are identified across datasets.
#' @param colour Colour shared by the bars, membership dots and connectors.
#' @noRd
.dromas_upset <- function(membership, top = 15L, title = NULL, unit = "items",
                          identity = NULL, colour = .dromas_paper()[["cobalt"]]) {
  if (length(membership) < 2L) {
    stop("Need at least two identities to plot overlap", call. = FALSE)
  }
  combos <- table(vapply(membership, function(x) paste(x, collapse = ";"),
                         character(1)))
  # singleton rows (one dataset, nothing to overlap) are not intersections;
  # a plain logical mask avoids the named-which() pitfall
  n_sets <- vapply(strsplit(names(combos), ";", fixed = TRUE),
                   length, integer(1))
  combos <- combos[n_sets > 1L]
  if (!length(combos)) {
    stop("No identity appears in more than one dataset", call. = FALSE)
  }
  combos <- sort(combos, decreasing = TRUE)
  combos <- utils::head(combos, max(1L, as.integer(top)))

  sets <- unique(unlist(strsplit(names(combos), ";"), use.names = FALSE))
  set_order <- sets[order(-vapply(sets, function(s) {
    sum(grepl(paste0("(^|;)", s, "(;|$)"), names(combos)))
  }, integer(1)))]

  bars <- data.frame(
    combo = factor(rep(seq_along(combos), 1L), levels = seq_along(combos)),
    count = as.integer(combos),
    label = names(combos),
    stringsAsFactors = FALSE
  )
  dots <- do.call(rbind, lapply(seq_along(combos), function(i) {
    members <- strsplit(names(combos)[[i]], ";")[[1]]
    data.frame(combo = i, set = set_order,
               present = set_order %in% members,
               stringsAsFactors = FALSE)
  }))
  # The set axis shows the dataset label (CMP (Broad)); the table underneath
  # keeps the dataset ids.
  dots$set <- factor(dromas_project_label(as.character(dots$set)),
                     levels = rev(dromas_project_label(set_order)))
  dots$combo <- factor(dots$combo, levels = seq_along(combos))

  row_bands <- data.frame(y = seq(1, length(set_order), by = 2))
  upper <- ggplot2::ggplot(bars, ggplot2::aes(.data$combo, .data$count)) +
    ggplot2::geom_col(fill = colour, width = 0.62) +
    ggplot2::geom_text(ggplot2::aes(label = .data$count),
                       vjust = -0.35, size = 3.1, colour = "grey25") +
    ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0, 0.16))) +
    ggplot2::scale_x_discrete(drop = FALSE, expand = ggplot2::expansion(add = 0.6)) +
    ggplot2::labs(x = NULL, y = paste0("Shared ", unit)) +
    .dromas_theme() +
    ggplot2::theme(axis.text.x = ggplot2::element_blank(),
                   axis.ticks.x = ggplot2::element_blank(),
                   panel.grid.major.x = ggplot2::element_blank(),
                   panel.grid.major.y = ggplot2::element_line(colour = "#EFEAE4", linewidth = 0.3),
                   panel.border = ggplot2::element_rect(colour = .dromas_paper()[["frame"]], fill = NA, linewidth = 0.4))
  lower <- ggplot2::ggplot(dots, ggplot2::aes(.data$combo, .data$set)) +
    ggplot2::geom_rect(data = row_bands,
      ggplot2::aes(xmin = -Inf, xmax = Inf, ymin = .data$y - 0.5,
                   ymax = .data$y + 0.5), inherit.aes = FALSE, fill = "#F6EFE6", alpha = 0.6) +
    ggplot2::geom_line(data = dots[dots$present, , drop = FALSE],
                       ggplot2::aes(group = .data$combo),
                       colour = colour, linewidth = 0.65) +
    ggplot2::geom_point(data = dots[!dots$present, , drop = FALSE],
                        size = 2, colour = "#E6DED5") +
    ggplot2::geom_point(data = dots[dots$present, , drop = FALSE],
                        size = 2.8, colour = colour) +
    ggplot2::scale_x_discrete(drop = FALSE, expand = ggplot2::expansion(add = 0.6)) +
    ggplot2::scale_y_discrete(expand = ggplot2::expansion(add = 0.6)) +
    ggplot2::labs(x = NULL, y = NULL) +
    .dromas_theme() +
    ggplot2::theme(axis.text.x = ggplot2::element_blank(),
                   axis.ticks = ggplot2::element_blank(),
                   panel.grid = ggplot2::element_blank(),
                   panel.border = ggplot2::element_blank())
  plot <- patchwork::wrap_plots(list(upper, lower), ncol = 1,
                                heights = c(1, max(1, length(set_order) / 8))) +
    patchwork::plot_annotation(title = title, caption = paste0(
      "Top ", length(combos), " exact intersections; each bar counts ", unit,
      " in exactly the connected datasets.\n", identity
    ), theme = ggplot2::theme(
      plot.title = ggplot2::element_text(face = "bold", size = 13),
      plot.caption = ggplot2::element_text(size = 9, colour = "grey30", hjust = 0)))
  .dromas_with_data(plot, data.frame(
    sets = names(combos),
    count = as.integer(combos),
    n_sets = vapply(strsplit(names(combos), ";", fixed = TRUE),
                    length, integer(1)),
    stringsAsFactors = FALSE
  ))
}

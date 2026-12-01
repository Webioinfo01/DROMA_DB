# R/cross.R — E+ group: drug x omic dataset cross pairing
#
# The advanced pair workflow: every combination of the selected drug-response
# datasets and omics datasets is analysed with the same statistics as
# analyzeDrugOmicPair() (Spearman per combination, Fisher-z pooling across
# combinations). Combinations with too few matched samples are collected in
# a `skipped` table instead of aborting the run.
#
# The work is split in two so the advanced batch screen can share it:
#   .droma_cross_setup()  loads what does not depend on the screened items
#                          (the anchor vector, the screen matrix, the sample
#                          matching of every combination) once;
#   .droma_cross_stats()  computes the per-combination Spearman statistics
#                          for one or many rows with one vectorised cor() per
#                          combination.
# One association therefore costs the same whether it reaches the statistics
# through analyzeDrugOmicCross() or through the batch screen, and a screen
# over 18k features costs one cor() per combination, not one query per
# feature.
#
# Roles, not sides: each combination pairs an *anchor* vector (the fixed drug
# or feature) with a *screen* matrix (whose rows are what is being
# screened). For a feature screen the anchor is a drug vector and the screen
# is an omics matrix; for a drug screen it is the other way round. The
# combinations keep their `drug_project` / `omic_project` labels either way.

#' Per-project sample annotation used for tumor-type filtering
#' @noRd
.droma_project_anno <- function(con, project) {
  DBI::dbGetQuery(
    con,
    paste0("SELECT SampleID, HarmonizedIdentifier, TumorType ",
           "FROM sample_anno WHERE ProjectID = ?"),
    params = list(.droma_project_id(project))
  )
}

#' Keep only samples whose annotated tumor type is requested
#' @noRd
.droma_filter_tumor_type <- function(con, project, samples, tumor_type) {
  if (is.null(tumor_type) || length(tumor_type) == 0L ||
      identical(tumor_type, "all")) {
    return(samples)
  }
  anno <- .droma_project_anno(con, project)
  .droma_tumor_samples(anno, samples, tumor_type)
}

.droma_tumor_samples <- function(anno, samples, tumor_type) {
  harmonized <- anno$HarmonizedIdentifier[match(samples, anno$SampleID)]
  harmonized[is.na(harmonized)] <- samples[is.na(harmonized)]

  keep <- anno$TumorType %in% tumor_type
  keep_ids <- unique(c(
    anno$HarmonizedIdentifier[keep],
    anno$SampleID[keep]
  ))
  keep_ids <- keep_ids[!is.na(keep_ids) & nzchar(keep_ids)]
  samples[harmonized %in% keep_ids]
}

.droma_filter_pair_samples <- function(con, project, matched, tumor_type) {
  keep <- .droma_filter_tumor_type(con, project, matched$b, tumor_type)
  matched[matched$b %in% keep, , drop = FALSE]
}

.droma_pair_values <- function(expr, drug_all, matched) {
  x <- stats::setNames(as.numeric(expr[1, matched$a]), matched$a)
  y <- drug_all[matched$b]
  keep <- is.finite(x) & is.finite(y)
  censor <- attr(drug_all, "censor")
  list(expression = x[keep], drug = y[keep], samples = matched$a[keep],
       censor = censor[matched$b[keep]])
}

.droma_pair_varies <- function(values) {
  length(unique(values$expression)) > 1L && length(unique(values$drug)) > 1L
}

.droma_pair_result <- function(values, project, dataset_type, omics,
                                 metric, zscore) {
  x <- values$expression
  y <- values$drug
  if (isTRUE(zscore)) {
    s <- stats::sd(x)
    x <- if (is.finite(s) && s > 0) (x - mean(x)) / s else rep(0, length(x))
  }
  test <- suppressWarnings(stats::cor.test(x, y, method = "spearman"))
  list(project = project, dataset_type = dataset_type, table = omics$table,
       omics_project = omics$project, effect = unname(test$estimate),
       p_value = test$p.value, n_samples = length(x), expression = x, drug = y,
       samples = values$samples, censor = values$censor, drug_metric = metric)
}

#' Resolve one side of a cross run: table, sample columns and (optionally) values
#'
#' `features` names the rows to keep on the screen side; `NULL` loads every
#' row, a character vector is used for every project, and a named list gives
#' each project its own rows (a name that is missing loads every row). A
#' single-id cross run reads one row, a batch screen reads its feature subset
#' once and tests every row out of memory.
#'
#' `samples` restricts a matrix to the sample columns a run actually uses. It
#' is a named list indexed by project (or a plain vector for every project),
#' and only the matrix kinds read it. Calling with `load = FALSE` stops after
#' the table and its column names, which is all the sample matching needs;
#' [.droma_cross_setup()] uses that to avoid reading a wide matrix for
#' combinations it is about to skip.
#' @noRd
.droma_cross_sources <- function(con, projects, kind = c("drug_vector",
                                                          "drug_matrix",
                                                          "omic_vector",
                                                          "omic_matrix"),
                                  anchor, feature_type, metric,
                                  censor_filter = "all", features = NULL,
                                  samples = NULL, load = TRUE,
                                  geneset_collection = NULL) {
  kind <- match.arg(kind)
  event <- feature_type %in% .droma_event_types
  drug_source <- kind %in% c("drug_vector", "drug_matrix")
  per_project <- function(project) {
    if (is.list(features)) features[[project]] else features
  }
  per_samples <- function(project) {
    if (is.list(samples)) samples[[project]] else samples
  }
  stats::setNames(lapply(projects, function(project) {
    tryCatch({
      if (drug_source) {
        table <- droma_resolve_table(con, project, metric = metric)
        dataset_type <- droma_project_info(con, project)$dataset_type[[1]]
      } else {
        table <- .droma_screen_table(con, project, "features", feature_type,
                                      geneset_collection = geneset_collection)
        dataset_type <- NULL
      }
      columns <- if (event && !drug_source) droma_event_samples(con, table) else
        .droma_sample_columns(con, table)
      values <- NULL
      if (isTRUE(load)) {
        if (kind == "drug_vector") {
          values <- droma_load_drug(con, project, anchor, metric = metric,
                                     censor_filter = censor_filter)
        } else if (kind == "omic_vector") {
          m <- if (event) .droma_load_event_matrix(con, table, anchor, columns) else
            droma_load_matrix(con, table, features = anchor)
          if (nrow(m) == 0L) stop("Feature not found: ", anchor, call. = FALSE)
          values <- stats::setNames(as.numeric(m[1, ]), colnames(m))
        } else {
          selected <- per_samples(project)
          # An empty character vector means "no combination of this project
          # survived", so there is nothing to read. droma_load_matrix()
          # treats length zero as NULL (every column); short-circuit instead.
          values <- if (is.character(selected) && length(selected) == 0L) {
            matrix(numeric(0), nrow = 0L, ncol = 0L,
                   dimnames = list(character(0), character(0)))
          } else if (event && !drug_source) {
            .droma_load_event_matrix(con, table, per_project(project), selected)
          } else {
            .droma_load_matrix_cached(con, table, features = per_project(project),
                                        samples = selected)
          }
          if (event && drug_source && identical(censor_filter, "measured")) {
            values <- .droma_mask_censored_drugs(con, project, values)
          }
        }
      }
      list(project = project, table = table, columns = columns,
           dataset_type = dataset_type, values = values)
    }, error = identity)
  }), projects)
}

#' Sample columns the resolved combinations actually read
#'
#' One character vector per screen project: the union of the matched sample
#' columns of its combinations. A project whose combinations were all skipped
#' maps to `character(0)`.
#' @noRd
.droma_cross_screen_samples <- function(combos, screen_projects) {
  out <- lapply(screen_projects, function(project) {
    used <- unlist(lapply(combos, function(combo) {
      if (identical(combo$screen_project, project)) combo[["a"]]
    }), use.names = FALSE)
    unique(as.character(used))
  })
  stats::setNames(out, screen_projects)
}


#' Resolve the sample matching of every drug x omics combination
#'
#' Nothing here depends on the screened rows, so a batch screen pays it
#' once. A combination that cannot be analysed keeps `problem` and drops its
#' matched columns. The tumor filter always applies to the drug side's
#' samples, whichever role the drug side has.
#' @noRd
.droma_cross_matched <- function(con, direction, drug_projects,
                                  omic_projects, anchor_sources,
                                  screen_sources, tumor_type, min_samples,
                                  event = FALSE) {
  aliases <- droma_sample_aliases(con)
  combos <- expand.grid(
    drug_project = drug_projects,
    omic_project = omic_projects,
    stringsAsFactors = FALSE
  )
  lapply(seq_len(nrow(combos)), function(i) {
    dp <- combos$drug_project[[i]]
    op <- combos$omic_project[[i]]
    key <- paste(dp, op, sep = " \u00d7 ")
    if (identical(direction, "features")) {
      anchor_project <- dp
      screen_project <- op
    } else {
      anchor_project <- op
      screen_project <- dp
    }
    anchor <- anchor_sources[[anchor_project]]
    screen <- screen_sources[[screen_project]]
    drug_source <- if (identical(direction, "features")) anchor else screen
    problem <- NULL
    n_matched <- NA_integer_
    matched <- NULL
    if (inherits(anchor, "error")) {
      problem <- conditionMessage(anchor)
    } else if (inherits(screen, "error")) {
      problem <- conditionMessage(screen)
    } else {
      # Match events to drugs in the same order in both screen directions.
      matched <- if (event && direction == "drugs") {
        pair <- .droma_match_sample_columns(anchor$columns, screen$columns, aliases)
        pair[c("a", "b")] <- pair[c("b", "a")]
        pair
      } else {
        .droma_match_sample_columns(screen$columns, anchor$columns, aliases)
      }
      # the tumor filter reads the drug project's annotation, so it always
      # applies to the drug side's sample names
      if (identical(direction, "features")) {
        matched <- .droma_filter_pair_samples(con, dp, matched, tumor_type)
      } else {
        keep <- .droma_filter_tumor_type(con, dp, matched$a, tumor_type)
        matched <- matched[matched$a %in% keep, , drop = FALSE]
      }
      n_matched <- nrow(matched)
      if (n_matched < min_samples) {
        problem <- paste0("Only ", n_matched, " matched samples")
        matched <- NULL
      }
    }
    list(key = key, drug_project = dp, omic_project = op,
         anchor_project = anchor_project, screen_project = screen_project,
         dataset_type = if (inherits(drug_source, "error")) NULL else
           drug_source$dataset_type,
         table = if (inherits(screen, "error")) NULL else screen$table,
         n_matched = n_matched,
         a = if (is.null(matched)) NULL else matched$a,
         b = if (is.null(matched)) NULL else matched$b,
         # the harmonized ids of the paired samples, one set per
         # combination. Two combinations that share one are not independent
         # studies: the same response observation would be pooled twice.
         sample_ids = if (is.null(matched)) NULL else {
           ids <- as.character(matched$harmonized_id)
           unique(ids[!is.na(ids) & nzchar(ids)])
         },
         problem = problem)
  })
}

#' Everything a cross run needs before any row is tested
#'
#' A plan (which combinations exist and which columns each table is read
#' with: cheap, only column names) followed by the values.
#' @inheritParams .droma_cross_plan
#' @return A list with the anchor and screen sources, the resolved
#'   combinations and the run's settings.
#' @noRd
.droma_cross_setup <- function(con, direction = c("features", "drugs"),
                                drug_projects, omic_projects, anchor,
                                feature_type = "mRNA", metric = "auc",
                                censor_filter = "all", tumor_type = "all",
                                min_samples = 3L, features = NULL,
                                geneset_collection = NULL) {
  plan <- .droma_cross_plan(
    con, direction, drug_projects, omic_projects, anchor, feature_type,
    metric, censor_filter, tumor_type, min_samples, features = features,
    geneset_collection = geneset_collection
  )
  .droma_cross_load(plan)
}

#' The combinations of a cross run and the columns each table is read with
#'
#' Nothing here reads a value: matching needs only the column names, so no
#' matrix is read before it is known which combinations survive.
#' @param direction `"features"` (fix a drug, screen omics features) or
#'   `"drugs"` (fix a feature, screen drugs).
#' @param anchor The fixed drug name or feature id.
#' @param features Screen rows to keep per screen project: `NULL` loads
#'   every row, a character vector is used for every screen project, and a
#'   named list gives each project its own rows.
#' @return The arguments of the run, the combinations, and per screen
#'   project the sample columns its combinations read.
#' @noRd
.droma_cross_plan <- function(con, direction = c("features", "drugs"),
                               drug_projects, omic_projects, anchor,
                               feature_type = "mRNA", metric = "auc",
                               censor_filter = "all", tumor_type = "all",
                               min_samples = 3L, features = NULL,
                               geneset_collection = NULL) {
  direction <- match.arg(direction)
  event <- feature_type %in% .droma_event_types
  if (event) {
    if (length(min_samples) != 1L || !is.finite(min_samples) ||
        min_samples < 3L || min_samples != floor(min_samples)) {
      stop("Event analysis needs an integer 'min_samples' of at least 3 per group", call. = FALSE)
    }
    censor_filter <- match.arg(censor_filter, c("all", "measured"))
    if (censor_filter == "measured" && metric != "log10_ic50") {
      stop("censor_filter = 'measured' is only available for metric 'log10_ic50'", call. = FALSE)
    }
  }
  if (identical(direction, "features")) {
    anchor_kind <- "drug_vector"
    screen_kind <- "omic_matrix"
    anchor_projects <- drug_projects
    screen_projects <- omic_projects
  } else {
    anchor_kind <- "omic_vector"
    screen_kind <- "drug_matrix"
    anchor_projects <- omic_projects
    screen_projects <- drug_projects
  }

  # Pass 1: tables and their sample columns.
  anchor_sources <- .droma_cross_sources(
    con, anchor_projects, anchor_kind, anchor, feature_type, metric,
    censor_filter, load = FALSE, geneset_collection = geneset_collection
  )
  screen_sources <- .droma_cross_sources(
    con, screen_projects, screen_kind, anchor, feature_type, metric,
    censor_filter, features = features, load = FALSE,
    geneset_collection = geneset_collection
  )
  combos <- .droma_cross_matched(
    con, direction, drug_projects, omic_projects, anchor_sources,
    screen_sources, tumor_type, min_samples, event = event
  )

  list(con = con, direction = direction, anchor = anchor, metric = metric,
       feature_type = feature_type, event = event, censor_filter = censor_filter,
       geneset_collection = geneset_collection,
       anchor_projects = anchor_projects, anchor_kind = anchor_kind,
       screen_projects = screen_projects, screen_kind = screen_kind,
       features = features, min_samples = min_samples, tumor_type = tumor_type,
       combos = combos,
       screen_samples = .droma_cross_screen_samples(combos, screen_projects))
}

#' The values of a cross plan
#'
#' The anchor is one row per project, so it is loaded in full; every screen
#' matrix is read with only the sample columns its combinations use
#' (CCLE_mRNA stores 1,406 columns, one combination reads about 467 of them).
#'
#' @param plan A plan from [.droma_cross_plan()].
#' @param preloaded Screen matrices a caller has read already, by project.
#'   A task reads one table per slice and hands the matrices back here
#'   (R/tasks.R), so that assembling the setup is written once.
#' @return A list with the anchor and screen sources, the resolved
#'   combinations and the run's settings, as [.droma_cross_setup()].
#' @noRd
.droma_cross_load <- function(plan, preloaded = NULL) {
  con <- plan$con
  # Pass 2: values.
  anchor_sources <- .droma_cross_sources(
    con, plan$anchor_projects, plan$anchor_kind, plan$anchor, plan$feature_type,
    plan$metric, plan$censor_filter, load = TRUE,
    geneset_collection = plan$geneset_collection
  )
  todo <- setdiff(plan$screen_projects, names(preloaded))
  screen_sources <- .droma_cross_sources(
    con, todo, plan$screen_kind, plan$anchor, plan$feature_type,
    plan$metric, plan$censor_filter, features = plan$features,
    samples = plan$screen_samples,
    load = TRUE, geneset_collection = plan$geneset_collection
  )
  # in the order of the plan, whatever was read where
  screen_sources <- c(screen_sources, preloaded)[plan$screen_projects]

  # A table that fails to load now invalidates its combinations exactly like a
  # resolution failure did in pass 1.
  failed_anchor <- Filter(function(source) inherits(source, "error"), anchor_sources)
  failed_screen <- Filter(function(source) inherits(source, "error"), screen_sources)
  if (length(failed_anchor) || length(failed_screen)) {
    plan$combos <- lapply(plan$combos, function(combo) {
      failure <- failed_anchor[[combo$anchor_project]]
      if (is.null(failure)) failure <- failed_screen[[combo$screen_project]]
      if (is.null(failure)) return(combo)
      combo$problem <- conditionMessage(failure)
      combo$n_matched <- NA_integer_
      # removes both elements (a NULL assigned to a list field deletes it).
      # The column lists are therefore read by exact name everywhere
      # (`combo[["a"]]`): a bare `combo$a` on this combination would
      # partial-match `anchor_project` and hand a project name to
      # droma_load_matrix() as a sample column.
      combo$a <- NULL
      combo$b <- NULL
      combo
    })
  }

  list(direction = plan$direction, anchor = plan$anchor, metric = plan$metric,
       anchor_sources = anchor_sources, screen_sources = screen_sources,
       combos = plan$combos, min_samples = plan$min_samples, event = plan$event,
       con = con, tumor_type = plan$tumor_type)
}

# One screen table of a plan, read the way .droma_cross_load() reads it.
# A task calls this once per slice (R/tasks.R).
.droma_cross_read_screen <- function(plan, project) {
  .droma_cross_sources(
    plan$con, project, plan$screen_kind, plan$anchor, plan$feature_type,
    plan$metric, plan$censor_filter, features = plan$features,
    samples = plan$screen_samples[project],
    load = TRUE, geneset_collection = plan$geneset_collection
  )[[1]]
}

#' Complete pairs per screen row for one combination
#'
#' Restricts the combination's screen sub-matrix and anchor vector to the
#' samples with a finite anchor value, then counts, per row, the samples
#' that also have a finite screen value. Non-finite screen values are set to
#' NA so `cor(use = "pairwise.complete.obs")` skips exactly those pairs.
#' @return A list with `sub` (rows x samples, NA where missing),
#'   `anchor_values` and `n` (complete pairs per row).
#' @noRd
.droma_combo_pairs <- function(setup, combo) {
  anchor <- setup$anchor_sources[[combo$anchor_project]]$values
  screen <- setup$screen_sources[[combo$screen_project]]$values
  anchor_values <- anchor[combo[["b"]]]
  sub <- screen[, combo[["a"]], drop = FALSE]
  keep <- is.finite(anchor_values)
  sub <- sub[, keep, drop = FALSE]
  anchor_values <- anchor_values[keep]
  sub[!is.finite(sub)] <- NA
  list(sub = sub, anchor_values = anchor_values, n = rowSums(!is.na(sub)))
}

#' Spearman statistics of every loaded row against the anchor
#'
#' One pass per block of rows computes the whole row axis (see
#' [spearman-rows.R]), which is the vectorised route batchFindSignificantFeatures()
#' takes. The p-value reproduces cor.test()'s own branch (exact for tie-free
#' ranks, t approximation otherwise) via [.droma_spearman_p()]. A row is dropped
#' from a combination when it has fewer than `min_samples` complete pairs,
#' is constant there (no correlation), or when the anchor itself is constant
#' across the kept samples.
#'
#' @param setup A setup from [.droma_cross_setup()].
#' @param combos The combinations to test; defaults to every combination of
#'   the setup that could be matched.
#' @param progress Optional `function(done, total)`, called after every block
#'   with the screen cells finished so far and the total. Cells (rows x
#'   matched columns) are known before anything runs and track the elapsed
#'   time far better than a count of combinations, whose sizes differ by
#'   about fortyfold.
#' @param cancel Optional `function()` returning `TRUE` to stop. Checked
#'   before every block; the statistics finished so far are returned with
#'   the attributes below instead of an error.
#' @param block_rows Rows of the screen matrix per pass. The default keeps a
#'   pass near 0.1 s on the heaviest combination (40,897 x 750), which is the
#'   longest anyone else waits when this runs inside the API process
#'   (see R/tasks.R). Blocks do not change the result.
#' @return A data.frame with one row per testable (combination, screen row):
#'   `study`, `drug_project`, `omics_project`, `dataset_type`, `feature_id`,
#'   `effect`, `p`, `n`. When `cancel()` stopped it, the frame also carries
#'   `cancelled` (`TRUE`), `finished` (the keys of the combinations that were
#'   computed completely) and `pending` (the keys that were not).
#' @noRd
.droma_cross_stats <- function(setup, combos = NULL, progress = NULL,
                                cancel = NULL, block_rows = 4000L) {
  if (is.null(combos)) combos <- setup$combos
  stopifnot(length(block_rows) == 1L, block_rows >= 1L)
  testable <- Filter(function(combo) is.null(combo$problem), combos)
  # work is known up front: every testable row against its matched columns
  work <- vapply(testable, function(combo) {
    screen <- setup$screen_sources[[combo$screen_project]]$values
    as.numeric(nrow(screen)) * length(combo[["a"]])
  }, numeric(1))
  total <- sum(work)
  done <- 0
  parts <- list()
  finished <- character(0)
  stopped <- FALSE
  for (i in seq_along(testable)) {
    if (!is.null(cancel) && isTRUE(cancel())) { stopped <- TRUE; break }
    combo <- testable[[i]]
    part <- .droma_cross_combo_stats(
      setup, combo, block_rows = block_rows,
      progress = if (is.null(progress)) NULL else function(done_in_combo) {
        progress(done + done_in_combo, total)
      },
      cancel = cancel
    )
    if (!is.null(part)) parts[[length(parts) + 1L]] <- part
    if (isTRUE(attr(part, "cancelled")) ||
        (is.null(part) && !is.null(cancel) && isTRUE(cancel()))) {
      # stopped inside this combination: keep the rows it finished
      stopped <- TRUE
      break
    }
    done <- done + work[[i]]
    finished <- c(finished, combo$key)
  }
  out <- if (length(parts)) {
    do.call(rbind, parts)
  } else {
    data.frame(
      study = character(0), drug_project = character(0),
      omics_project = character(0), dataset_type = character(0),
      feature_id = character(0), effect = numeric(0), p = numeric(0),
      n = integer(0), stringsAsFactors = FALSE
    )
  }
  if (!isTRUE(stopped)) return(out)
  keys <- vapply(testable, function(combo) combo$key, character(1))
  attr(out, "cancelled") <- TRUE
  attr(out, "finished") <- finished
  attr(out, "pending") <- setdiff(keys, finished)
  out
}

#' Spearman statistics of every row in one combination
#'
#' Returns `NULL` when the combination has a `problem`, or when nothing in
#' it can be tested (a constant anchor, or no row with enough complete
#' pairs or a varying vector).
#'
#' @param block_rows The screen rows are taken in blocks of this many; each
#'   block is one call of `.droma_spearman_rows()` and one chance to report
#'   progress or to stop.
#' @param progress Optional `function(done_cells)` called after each block.
#' @param cancel Optional `function()`; when it returns `TRUE` before a
#'   block, the rows finished so far are returned with the attribute
#'   `cancelled`.
#' @inheritParams .droma_cross_stats
#' @noRd
.droma_cross_combo_stats <- function(setup, combo, block_rows = 4000L,
                                      progress = NULL, cancel = NULL) {
  prep <- .droma_cross_combo_prepare(setup, combo, block_rows)
  if (is.null(prep)) return(NULL)
  parts <- vector("list", length(prep$blocks))
  done <- 0
  for (b in seq_along(prep$blocks)) {
    if (!is.null(cancel) && isTRUE(cancel())) {
      out <- do.call(rbind, Filter(Negate(is.null), parts[seq_len(b - 1L)]))
      attr(out, "cancelled") <- TRUE
      return(out)
    }
    part <- .droma_cross_block_stats(combo, prep, prep$blocks[[b]])
    if (!is.null(part)) parts[[b]] <- part
    # the same unit as the total: matched columns, before the anchor's
    # missing samples are dropped
    done <- done + length(prep$blocks[[b]]) * length(combo[["a"]])
    if (!is.null(progress)) progress(done)
  }
  out <- do.call(rbind, Filter(Negate(is.null), parts))
  if (is.null(out)) NULL else out
}

# Everything a combination needs before a block of its rows can be tested:
# the complete pairs of every row, which rows the pair count keeps, and the
# rows in blocks. Preparing is the expensive part of a block (it takes the
# whole sub-matrix and scans it), so it is done once per combination, here
# and by a task that takes the blocks one per slice (R/tasks.R).
#
# Blocks cover every row of the matrix, so that the progress reported adds
# up to the total .droma_cross_stats() announced (rows x matched columns).
# The pair count is a per-row number, so a row is testable whichever block
# it is taken in; rows it rules out are over with their block.
#' @return `NULL` when nothing in the combination can be tested; otherwise a
#'   list with `pairs`, `ok` and `blocks`.
#' @noRd
.droma_cross_combo_prepare <- function(setup, combo, block_rows = 4000L) {
  if (!is.null(combo$problem)) return(NULL)
  if (isTRUE(setup$event)) return(.droma_event_screen_prepare(setup, combo, block_rows))
  pairs <- .droma_combo_pairs(setup, combo)
  # the anchor must vary; the pair workflow skips a constant one
  if (length(unique(pairs$anchor_values)) < 2L) return(NULL)
  ok <- pairs$n >= setup$min_samples & pairs$n > 2
  if (!any(ok)) return(NULL)
  rows <- seq_len(nrow(pairs$sub))
  list(pairs = pairs, ok = ok, blocks = split(rows, ceiling(rows / block_rows)))
}

# The statistics of one block of screen rows in one combination: the rows
# of the block that the pair count keeps, against the anchor.
#' @noRd
.droma_cross_block_stats <- function(combo, prep, rows) {
  if (isTRUE(prep$event)) return(.droma_event_block_stats(combo, prep, rows))
  take <- rows[prep$ok[rows]]
  if (!length(take)) return(NULL)
  pairs <- prep$pairs
  block <- pairs$sub[take, , drop = FALSE]
  # rho and the per-row tie flag in one pass (see spearman-rows.R)
  stats_ <- .droma_spearman_rows(block, pairs$anchor_values)
  rho <- stats_$rho
  # rho is NA for a constant row; the pair workflow rejects a constant
  # vector, so drop the NA rows here too
  keep <- is.finite(rho)
  if (!any(keep)) return(NULL)
  data.frame(
    study = combo$key,
    drug_project = combo$drug_project,
    omics_project = combo$omic_project,
    dataset_type = combo$dataset_type,
    feature_id = rownames(block)[keep],
    effect = rho[keep],
    p = .droma_spearman_p(rho[keep], pairs$n[take][keep], stats_$tied[keep]),
    n = as.integer(pairs$n[take][keep]),
    stringsAsFactors = FALSE
  )
}

#' The single-row statistics of one combination, as a one-row list
#' @noRd
.droma_cross_one <- function(setup, combo) {
  stat <- .droma_cross_combo_stats(setup, combo)
  if (is.null(stat) || !nrow(stat)) return(NULL)
  lapply(stat[1, ], function(column) column[[1]])
}

#' Empty skipped-combinations table
#' @noRd
.droma_skipped_frame <- function() {
  data.frame(
    drug_project = character(0), omic_project = character(0),
    n_matched = integer(0), reason = character(0), stringsAsFactors = FALSE
  )
}

#' Analyse every drug-dataset x omic-dataset combination
#'
#' Continuous features use Spearman correlation. Event features compare drug
#' response by recorded event status using Wilcoxon rank sum and Cliff's delta.
#' Samples are matched through harmonized identifiers. Event comparisons
#' use samples present in the selected event table.
#'
#' @param con A read-only connection created by [droma_connect()].
#' @param drug_projects,omic_projects Character vectors of project names. Both
#'   accept `"auto"`: drug side then uses every project with the requested
#'   metric, omic side every project with the requested feature type.
#' @inheritParams analyzeDrugOmicPair
#' @param feature_type Omics type. Event types are `"mutation_gene"`,
#'   `"mutation_site"` and `"fusion"`.
#' @param min_samples Minimum complete pairs for continuous features, or
#'   minimum samples per group for event features (at least three).
#' @param zscore Z-score continuous omics values within each combination.
#' @param dedup Logical, default `TRUE`. Within each response dataset,
#'   prefer combinations with the most matched samples and exclude those
#'   overlapping a retained combination. Disjoint combinations can both be
#'   retained. `FALSE` pools all eligible combinations; shared response values
#'   then count more than once, so the pooled CI and p-value are nominal.
#'   `overlap` is reported either way.
#' @return A list with `feature`, `drug`, `feature_type`, `metric`,
#'   `n_combinations` (every analysed combination), `data` (one row per study
#'   that entered the pooled estimate), `meta` (pooled effect across those
#'   studies), `overlap` (pairs of combinations that shared response samples;
#'   with `dedup = TRUE` at most one of each pair was pooled), `dedup`,
#'   `skipped` (combinations with too few matched samples and the reason)
#'   and `plots` (filled by the API
#'   layer). `pairs` carries every analysed combination for the figure grid.
#'   In `data`, `q` is the BH adjustment of `p` across the studies used for
#'   pooling. Event rows include `n_event`, `n_no_event` and `n_excluded`.
#' @export
analyzeDrugOmicCross <- function(con, drug_projects = "auto",
                                 omic_projects = "auto", feature, drug,
                                 feature_type = "mRNA", metric = "auc",
                                 zscore = TRUE, min_samples = 3L,
                                 censor_filter = c("all", "measured"),
                                 tumor_type = "all",
                                 geneset_collection = NULL,
                                 dedup = TRUE) {
  censor_filter <- match.arg(censor_filter)
  if (length(drug) != 1L || length(feature) != 1L) {
    stop("analyzeDrugOmicCross() analyses one drug and one feature at a time",
         call. = FALSE)
  }
  if (identical(feature_type, "pathway")) {
    geneset_collection <- .droma_geneset_default_if_null(geneset_collection)
  }

  if (identical(drug_projects, "auto")) {
    drug_projects <- droma_projects_with_metric(con, metric)
  }
  if (identical(omic_projects, "auto")) {
    omic_projects <- droma_projects_with_feature_type(con, feature_type)
  }
  drug_projects <- unique(as.character(drug_projects))
  omic_projects <- unique(as.character(omic_projects))
  if (!length(drug_projects) || !length(omic_projects)) {
    stop("analyzeDrugOmicCross() needs at least one drug and one omic project",
         call. = FALSE)
  }

  setup <- .droma_cross_setup(
    con, "features", drug_projects, omic_projects, drug,
    feature_type, metric, censor_filter, tumor_type, min_samples,
    features = feature, geneset_collection = geneset_collection
  )

  rows <- list()
  pairs <- list()
  skipped <- .droma_skipped_frame()
  event <- setup$event
  for (combo in setup$combos) {
    reason <- combo$problem
    n_matched <- combo$n_matched
    if (is.null(reason)) {
      stat <- .droma_cross_one(setup, combo)
      if (event || !is.null(stat)) {
        values <- .droma_pair_values(
          setup$screen_sources[[combo$screen_project]]$values,
          setup$anchor_sources[[combo$anchor_project]]$values,
          data.frame(a = combo[["a"]], b = combo[["b"]])
        )
      }
      if (is.null(stat)) {
        reason <- "One measurement is constant across samples"
        if (event) {
          n_matched <- length(values$drug)
          n_event <- sum(values$expression == 1)
          n_no_event <- n_matched - n_event
          if (min(n_event, n_no_event) < min_samples) {
            reason <- sprintf("Only %d event and %d no-record samples", n_event, n_no_event)
          }
        }
      }
    }
    if (!is.null(reason)) {
      skipped <- rbind(skipped, data.frame(
        drug_project = combo$drug_project, omic_project = combo$omic_project,
        n_matched = as.integer(n_matched), reason = reason,
        stringsAsFactors = FALSE
      ))
      next
    }
    rows[[combo$key]] <- data.frame(
      study = combo$key, dataset_type = combo$dataset_type,
      effect = stat$effect, p = stat$p, n = stat$n,
      stringsAsFactors = FALSE
    )
    if (event) {
      recorded <- values$expression == 1
      rows[[combo$key]]$n1 <- rows[[combo$key]]$n_event <- stat$n1
      rows[[combo$key]]$n2 <- rows[[combo$key]]$n_no_event <- stat$n2
      rows[[combo$key]]$n_excluded <- stat$excluded
      rows[[combo$key]]$ties <- stat$ties
      pairs[[combo$key]] <- list(
        project = combo$drug_project, omics_project = combo$omic_project,
        dataset_type = combo$dataset_type, table = combo$table,
        effect = stat$effect, p_value = stat$p,
        n_event = stat$n1, n_no_event = stat$n2, n_excluded = stat$excluded,
        event_values = unname(values$drug[recorded]), no_values = unname(values$drug[!recorded]),
        event_samples = values$samples[recorded], no_samples = values$samples[!recorded]
      )
      next
    }
    # Spearman is rank-based, so z-scoring only changes the plotted axis.
    if (isTRUE(zscore)) {
      s <- stats::sd(values$expression)
      values$expression <- if (is.finite(s) && s > 0) {
        (values$expression - mean(values$expression)) / s
      } else rep(0, length(values$expression))
    }
    pairs[[combo$key]] <- list(
      project = combo$drug_project, dataset_type = combo$dataset_type,
      table = combo$table, omics_project = combo$omic_project,
      effect = stat$effect, p_value = stat$p, n_samples = stat$n,
      expression = values$expression, drug = values$drug,
      samples = values$samples, censor = values$censor, drug_metric = metric
    )
  }

  data <- if (length(rows)) do.call(rbind, rows) else data.frame(
    study = character(0), dataset_type = character(0),
    effect = numeric(0), p = numeric(0), n = integer(0),
    stringsAsFactors = FALSE
  )
  n_combinations <- nrow(data)
  if (event && !n_combinations) {
    for (field in c("n1", "n2", "n_event", "n_no_event", "n_excluded")) data[[field]] <- integer(0)
  }
  # The four combinations of CCLE/GDSC2 x CCLE/GDSC are not four independent
  # studies: the two omics tables paired with the same response dataset share
  # response samples. Keep one study per shared sample set before pooling,
  # and report the pairs that overlapped. The pairs table still carries every
  # combination for the grid; the forest and `data` carry the pooled ones.
  # With `dedup = FALSE` every study enters the pool and `overlap` only says
  # which pairs shared response samples.
  probe <- data
  probe$feature_id <- rep(feature, nrow(probe))
  independent <- .droma_advanced_independent(setup$combos, probe, by_response = event)
  if (!dedup) independent$used <- rep(TRUE, length(independent$used))
  used <- which(independent$used)
  if (event) used <- used[.droma_condis_pool_rows(probe[used, , drop = FALSE])]
  data <- data[used, , drop = FALSE]
  data$q <- stats::p.adjust(data$p, method = "BH")
  rownames(data) <- NULL

  list(
    feature = feature,
    drug = drug,
    feature_type = feature_type,
    metric = metric,
    metric_info = droma_metric_info(metric),
    n_combinations = n_combinations,
    data = data,
    pairs = pairs,
    meta = if (event) droma_meta_condis(data) else droma_meta_concon(data),
    overlap = independent$overlap,
    dedup = dedup,
    skipped = skipped,
    plots = NULL
  )
}

#' Projects that store the requested drug metric
#'
#' @param con A read-only droma connection.
#' @param metric `"auc"` or `"log10_ic50"`.
#' @return A character vector of project names.
#' @export
droma_projects_with_metric <- function(con, metric) {
  suffix <- droma_metric_info(metric)$table_suffix
  tables <- .droma_table_names(con)
  drug_tables <- tables[endsWith(tables, suffix)]
  substr(drug_tables, 1L, nchar(drug_tables) - nchar(suffix))
}

#' Projects that store the requested omics feature type
#'
#' @param con A read-only droma connection.
#' @param feature_type Omics feature type, e.g. `"mRNA"`.
#' @return A character vector of project names.
#' @export
droma_projects_with_feature_type <- function(con, feature_type) {
  if (identical(feature_type, "pathway")) {
    return(droma_projects_with_pathway(con))
  }
  info <- tryCatch(droma_project_info(con), error = function(e) NULL)
  if (is.null(info)) return(character(0))
  info$project_name[
    vapply(info$project_name, function(p) {
      feature_type %in% .droma_available_feature_types(con, p)
    }, logical(1))
  ]
}

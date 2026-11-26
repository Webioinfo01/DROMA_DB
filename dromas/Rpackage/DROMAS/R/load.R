# R/load.R — projected matrix loading and drug sensitivity loading
#
# All matrix reads go through dromas_load_matrix(), which selects only the
# requested feature rows and sample columns. Full-table `SELECT *` is never
# used: it is both slow (10s vs 0.2s on CCLE) and unsafe, because SQLite
# silently turns a double-quoted unknown identifier into a string constant.
#
# IC50 values in the database are already on the log10 scale
# (`<project>_drug_ic50_log10`). The loading layer must not transform them
# again; metric metadata declares `transform = "identity"`.

#' Layout of a physical table
#'
#' DROMAS stores two different table shapes side by side:
#'
#' - `"wide"`: a feature-by-sample matrix with a `feature_id` column and one
#'   column per sample. Every omics and drug table the analysis layer reads
#'   has this shape.
#' - `"sparse"`: an event list with one row per observed event (a mutation, a
#'   fusion). It is identified by a `samples` column; the feature column is
#'   named `features` in most tables and `feature_id` in a few, so the
#'   `samples` column is the reliable discriminator.
#' - `"other"`: anything else (annotation tables, raw dose tables, ...).
#'
#' @param con A read-only connection created by [dromas_connect()].
#' @param table Table name.
#' @return One of `"wide"`, `"sparse"` or `"other"`.
#' @keywords internal
#' @noRd
.dromas_table_layout <- function(con, table) {
  key <- paste(.dromas_connection_key(con), table, sep = "::")
  cached <- .dromas_table_layout_cache[[key]]
  if (!is.null(cached)) return(cached)
  layout <- if (!.dromas_table_exists(con, table)) {
    "other"
  } else {
    fields <- DBI::dbListFields(con, table)
    if ("samples" %in% fields) {
      "sparse"
    } else if ("feature_id" %in% fields) {
      "wide"
    } else {
      "other"
    }
  }
  # Schema is fixed for the lifetime of a read-only connection, and
  # dromas_event_table() asks for the same layouts once per drug project.
  .dromas_table_layout_cache[[key]] <- layout
  layout
}

.dromas_table_layout_cache <- new.env(parent = emptyenv())

#' Measured response samples per row of a drug table
#'
#' `n_excluded` in an event screen counts the response samples an event table
#' never profiled. A screen reads only the sample columns its combinations
#' match, so that count needs each row's measurements over **every** column of
#' the drug table. One pass over the wide table in SQL gives it. Drug values
#' are finite by construction (a missing cell is NULL), so a non-null cell is
#' a measured one. Cached per connection: the database is read-only.
#'
#' @return Named numeric vector, feature id to measured sample count.
#' @keywords internal
#' @noRd
.dromas_drug_measured_counts <- function(con, table) {
  key <- paste(.dromas_connection_key(con), table, sep = "::")
  cached <- .dromas_measured_cache[[key]]
  if (!is.null(cached)) return(cached)
  cols <- .dromas_sample_columns(con, table)
  terms <- vapply(cols, function(col) {
    paste0("(", as.character(DBI::dbQuoteIdentifier(con, col)), " IS NOT NULL)")
  }, character(1))
  out <- DBI::dbGetQuery(
    con,
    sprintf("SELECT %s AS feature_id, %s AS n FROM %s",
            as.character(DBI::dbQuoteIdentifier(con, "feature_id")),
            paste(terms, collapse = " + "),
            as.character(DBI::dbQuoteIdentifier(con, table)))
  )
  counts <- stats::setNames(as.numeric(out$n), as.character(out$feature_id))
  .dromas_measured_cache[[key]] <- counts
  counts
}

.dromas_measured_cache <- new.env(parent = emptyenv())

#' Physical tables backing a feature type for a project
#'
#' @param con A read-only connection created by [dromas_connect()].
#' @param project Project name.
#' @param feature_type Omics feature type.
#' @return Character vector of table names (empty when the type is absent).
#' @keywords internal
#' @noRd
.dromas_feature_type_tables <- function(con, project, feature_type) {
  project <- .dromas_project_id(project)
  tables <- .dromas_table_names(con)
  hits <- c(paste0(project, "_", feature_type),
            paste0(project, "_", feature_type, "_zscore"))
  hits[hits %in% tables]
}

#' Available omics feature types for a project
#'
#' @param con A read-only connection created by [dromas_connect()].
#' @param project Project name.
#' @return Character vector of feature types that have a physical table
#'   (`<project>_<type>` or `<project>_<type>_zscore`).
#' @keywords internal
#' @noRd
.dromas_available_feature_types <- function(con, project) {
  project <- .dromas_project_id(project)
  types <- c("mRNA", "cnv", "meth", "proteinrppa", "proteinms",
             "mutation_gene", "mutation_site", "fusion")
  tables <- .dromas_table_names(con)
  types[vapply(types, function(t) {
    any(tables %in% c(paste0(project, "_", t),
                      paste0(project, "_", t, "_zscore")))
  }, logical(1))]
}

#' Feature types that are stored as wide feature-by-sample matrices
#'
#' The mutation and fusion tables hold sparse event lists, not matrices, so
#' the analysis layer cannot load them. This returns the subset of
#' [`.dromas_available_feature_types()`] that the loaders can read.
#'
#' @param con A read-only connection created by [dromas_connect()].
#' @param project Project name.
#' @return Character vector of screenable feature types.
#' @keywords internal
#' @noRd
.dromas_screenable_feature_types <- function(con, project) {
  types <- .dromas_available_feature_types(con, project)
  keep <- vapply(types, function(t) {
    tables <- .dromas_feature_type_tables(con, project, t)
    length(tables) > 0L &&
      any(vapply(tables, function(x) {
        identical(.dromas_table_layout(con, x), "wide")
      }, logical(1)))
  }, logical(1))
  types[keep]
}

#' Feature types stored as sparse long tables
#'
#' @inheritParams .dromas_screenable_feature_types
#' @return Character vector of feature types that exist but cannot be loaded
#'   as a matrix.
#' @keywords internal
#' @noRd
.dromas_long_table_feature_types <- function(con, project) {
  all_types <- .dromas_available_feature_types(con, project)
  setdiff(all_types, .dromas_screenable_feature_types(con, project))
}

#' Error message for a feature type that cannot be read as a matrix
#'
#' @param con A read-only connection created by [dromas_connect()].
#' @param project Project name.
#' @param feature_type Omics feature type.
#' @return A single string.
#' @keywords internal
#' @noRd
.dromas_sparse_feature_message <- function(con, project, feature_type) {
  tables <- .dromas_feature_type_tables(con, project, feature_type)
  table <- if (length(tables) > 0L) tables[[1]] else paste0(project, "_", feature_type)
  screenable <- .dromas_screenable_feature_types(con, project)
  paste0(
    "Feature type '", feature_type, "' is stored as a sparse event list (",
    table, ") with one row per event, not as a feature-by-sample matrix, ",
    "so it cannot be read by the matrix loaders. ",
    "Screenable feature types for ", project, ": ",
    if (length(screenable) == 0L) "(none)" else paste(screenable, collapse = ", "),
    "."
  )
}

#' CMP mRNA subsets
#'
#' Deprecated: CMP used to be stored as three subset tables behind one project
#' row. Since the split into `cmp_broad` / `cmp_sanger` / `cmp_pdo` every
#' subset is an ordinary project and this helper is no longer needed. It now
#' derives its answer from the `cmp_*_mRNA` tables for backwards compatibility
#' and will be removed in a future release.
#'
#' @param con A read-only connection created by [dromas_connect()].
#' @return A data.frame with `subset`, `table_name`, `dataset_type`,
#'   `n_samples` and `n_features`, sorted by `subset`.
#' @export
dromas_cmp_subsets <- function(con) {
  tables <- .dromas_table_names(con)
  hits <- tables[grepl("^cmp_(broad|sanger|pdo)_mRNA$", tables)]
  if (!length(hits)) {
    hits <- tables[grepl("^cmp_mrna_", tables)]
  }
  project <- sub("_mRNA$", "", hits)
  info <- dromas_project_info(con)
  out <- do.call(rbind, lapply(seq_along(hits), function(i) {
    p <- project[[i]]
    data.frame(
      subset = p,
      table_name = hits[[i]],
      dataset_type = info$dataset_type[info$project_name == p][[1]],
      n_samples = length(.dromas_sample_columns(con, hits[[i]])),
      n_features = as.integer(DBI::dbGetQuery(
        con, paste0("SELECT COUNT(*) n FROM ",
                    as.character(DBI::dbQuoteIdentifier(con, hits[[i]])))
      )$n),
      stringsAsFactors = FALSE
    )
  }))
  out[order(out$subset), , drop = FALSE]
}

#' Physical table for an omics feature type
#'
#' Resolves `<project>_<feature_type>`, falling back to the z-scored variant
#' `<project>_<feature_type>_zscore`. `feature_type = "drug"` is delegated to
#' [dromas_resolve_table()] and therefore needs a `metric`.
#'
#' @param con A read-only connection created by [dromas_connect()].
#' @param project Project name.
#' @param feature_type One of `"mRNA"`, `"cnv"`, `"meth"`, `"proteinrppa"`,
#'   `"proteinms"`, `"mutation_gene"`, `"mutation_site"`, `"fusion"`, `"drug"`.
#' @param metric Drug metric when `feature_type = "drug"`.
#' @return Table name.
#' @export
dromas_matrix_table <- function(con, project, feature_type, metric = "auc",
                                geneset_collection = NULL) {
  project <- .dromas_project_id(project)
  if (.dromas_is_pathway_type(feature_type)) {
    parsed <- .dromas_pathway_params(feature_type, geneset_collection)
    .dromas_geneset_resolve(parsed$collection)
    .dromas_pathway_mrna_table(con, project)
    return(dromas_pathway_table(project, parsed$collection))
  }
  supported <- c("mRNA", "cnv", "meth", "proteinrppa", "proteinms",
                 "mutation_gene", "mutation_site", "fusion", "drug")
  if (!feature_type %in% supported) {
    stop("Unsupported feature type: ", feature_type,
         " (supported: ", paste(supported, collapse = ", "), ")",
         call. = FALSE)
  }
  if (identical(feature_type, "drug")) {
    return(dromas_resolve_table(con, project, type = "drug", metric = metric))
  }

  candidates <- c(paste0(project, "_", feature_type),
                  paste0(project, "_", feature_type, "_zscore"))
  hits <- candidates[vapply(candidates, .dromas_table_exists,
                            logical(1), con = con)]
  if (length(hits) > 0L) {
    if (!identical(.dromas_table_layout(con, hits[[1]]), "wide")) {
      stop(.dromas_sparse_feature_message(con, project, feature_type),
           call. = FALSE)
    }
    return(hits[[1]])
  }

  available <- .dromas_screenable_feature_types(con, project)
  stop("No ", feature_type, " table for project ", project,
       "; screenable feature types: ",
       if (length(available) == 0L) "(none)" else paste(available, collapse = ", "),
       call. = FALSE)
}

#' Convert a feature-by-sample data.frame into a numeric matrix
#'
#' @param df A data.frame whose first column holds feature ids.
#' @param feature_col Name of the feature id column.
#' @return Numeric matrix with feature ids as row names.
#' @keywords internal
#' @noRd
.dromas_matrix_from_df <- function(df, feature_col = "feature_id") {
  sample_cols <- setdiff(names(df), feature_col)
  ids <- as.character(df[[feature_col]])
  out <- matrix(NA_real_, nrow = length(ids), ncol = length(sample_cols),
                dimnames = list(ids, sample_cols))
  for (j in seq_along(sample_cols)) {
    x <- df[[sample_cols[[j]]]]
    if (is.numeric(x) || is.logical(x)) {
      out[, j] <- as.numeric(x)
    } else {
      out[, j] <- suppressWarnings(as.numeric(x))
    }
  }
  out
}

#' Load a feature-by-sample matrix with column projection
#'
#' Reads only the requested feature rows and sample columns from a wide
#' DROMAS table. Sample names supplied by the user are first resolved to real
#' column names through [dromas_resolve_samples()].
#'
#' @param con A read-only connection created by [dromas_connect()].
#' @param table Table name, e.g. `"CCLE_mRNA"`.
#' @param features Feature ids to load; `NULL` loads every row.
#' @param samples Sample names to load; `NULL` loads every sample column.
#' @param feature_col Name of the feature id column (default `"feature_id"`).
#' @return Numeric matrix with feature ids as row names and real sample column
#'   names as column names. Requested features that do not exist are dropped
#'   with a warning; requesting only unknown features is an error.
#' @export
dromas_load_matrix <- function(con, table, features = NULL, samples = NULL,
                               feature_col = "feature_id") {
  .dromas_load_matrix(con, table, features = features, samples = samples,
                      feature_col = feature_col)
}

#' dromas_load_matrix() with a table read in batches of rows
#'
#' The same result as [dromas_load_matrix()]. Without `features`, a table is
#' read in batches of `batch_rows` rows (`ORDER BY rowid`), and every batch
#' is one chance to report progress or to stop. A table that cannot be
#' ordered by rowid (`WITHOUT ROWID`) is read at once.
#'
#' @param batch_rows Rows per batch for a whole-table read.
#' @param progress Optional `function(done_rows, total_rows)`, called after
#'   every batch.
#' @param cancel Optional `function()` returning `TRUE` to stop before the
#'   next batch; the rows read so far are returned with the attribute
#'   `cancelled`.
#' @inheritParams dromas_load_matrix
#' @return A numeric matrix, as [dromas_load_matrix()].
#' @keywords internal
#' @noRd
.dromas_load_matrix <- function(con, table, features = NULL, samples = NULL,
                                feature_col = "feature_id", batch_rows = 10000L,
                                progress = NULL, cancel = NULL) {
  parsed <- dromas_pathway_parse(table)
  if (!is.null(parsed)) {
    return(.dromas_load_pathway(con, parsed, features = features,
                                samples = samples))
  }
  if (!.dromas_table_exists(con, table)) {
    stop("Table not found: ", table, call. = FALSE)
  }
  fields <- DBI::dbListFields(con, table)
  if (!feature_col %in% fields) {
    stop("Feature column not found in ", table, ": ", feature_col,
         call. = FALSE)
  }

  samples <- dromas_resolve_samples(con, table, samples)
  select_cols <- c(feature_col, samples)
  sql_cols <- paste(as.character(DBI::dbQuoteIdentifier(con, select_cols)),
                    collapse = ", ")
  sql_table <- as.character(DBI::dbQuoteIdentifier(con, table))
  fq <- as.character(DBI::dbQuoteIdentifier(con, feature_col))

  if (is.null(features)) {
    m <- .dromas_read_whole_table(
      con, sql_cols, sql_table, feature_col,
      batch_rows = batch_rows, progress = progress, cancel = cancel
    )
    stopped <- isTRUE(attr(m, "cancelled"))
    out <- m[, samples, drop = FALSE]
    # taking the columns makes a new matrix; the mark of a stopped read
    # travels with the rows
    if (stopped) attr(out, "cancelled") <- TRUE
    return(out)
  }

  features <- unique(as.character(features))
  if (length(features) == 0L) {
    return(matrix(numeric(0), nrow = 0L, ncol = length(samples),
                  dimnames = list(character(0), samples)))
  }

  chunk_size <- 500L
  chunks <- split(features, ceiling(seq_along(features) / chunk_size))
  parts <- lapply(chunks, function(chunk) {
    placeholders <- paste(rep("?", length(chunk)), collapse = ", ")
    DBI::dbGetQuery(
      con,
      sprintf("SELECT %s FROM %s WHERE %s IN (%s)",
              sql_cols, sql_table, fq, placeholders),
      params = as.list(chunk)
    )
  })
  df <- do.call(rbind, parts)
  if (is.null(df)) {
    df <- data.frame(feature_id = character(0),
                     stringsAsFactors = FALSE)
    for (s in samples) df[[s]] <- numeric(0)
  }

  found <- as.character(df[[feature_col]])
  missing <- setdiff(features, found)
  if (length(found) == 0L) {
    stop("None of the requested features were found in ", table,
         call. = FALSE)
  }
  if (length(missing) > 0L) {
    warning("Feature(s) not found in ", table, ": ",
            paste(utils::head(missing, 10), collapse = ", "),
            if (length(missing) > 10) ", ..." else "",
            call. = FALSE)
  }

  df <- df[match(features[features %in% found], found), , drop = FALSE]
  m <- .dromas_matrix_from_df(df, feature_col)
  m[, samples, drop = FALSE]
}

#' Feature ids a screen table offers
#'
#' @param con A read-only connection created by [dromas_connect()].
#' @param table A wide omics table, a drug table or a virtual pathway table.
#' @return Character vector of distinct ids (the set names for a pathway
#'   table), in table order.
#' @noRd
.dromas_table_feature_ids <- function(con, table) {
  parsed <- dromas_pathway_parse(table)
  if (!is.null(parsed)) {
    # Set names live in the collection file; matching must not trigger GSVA.
    # Read the file itself: dromas_geneset_sets() pages at 5,000 names, and
    # GO BP has 7,538, so a set beyond the page could not be selected even
    # though its precomputed scores exist.
    resolved <- .dromas_geneset_resolve(parsed$collection)
    return(names(.dromas_read_gmt_file(resolved$file)))
  }
  if (!.dromas_table_exists(con, table)) return(character(0))
  col <- if (identical(.dromas_table_layout(con, table), "sparse")) {
    .dromas_event_column(con, table)
  } else "feature_id"
  ids <- DBI::dbGetQuery(
    con,
    sprintf("SELECT DISTINCT %s AS feature_id FROM %s",
            as.character(DBI::dbQuoteIdentifier(con, col)),
            as.character(DBI::dbQuoteIdentifier(con, table)))
  )$feature_id
  as.character(ids[!is.na(ids) & nzchar(ids)])
}

#' Match requested feature names against what a table measures
#'
#' Users type or paste gene symbols in whatever case they have at hand, while a
#' table stores one canonical spelling per id. Exact spellings win; otherwise
#' the match is case-insensitive. Duplicates collapse to their first
#' occurrence, so the returned `matched` vector is safe to hand to
#' [dromas_load_matrix()] (which matches exactly).
#'
#' @param con A read-only connection created by [dromas_connect()].
#' @param table Table whose ids are the valid values.
#' @param names Character vector of requested names.
#' @return A list with `requested` (unique non-empty names as typed),
#'   `matched` (canonical ids in request order), `unmatched` (names no id
#'   matches) and `map` (one row per requested name: `name`, `match`,
#'   `matched`).
#' @noRd
.dromas_match_feature_ids <- function(con, table, names) {
  .dromas_match_ids(.dromas_table_feature_ids(con, table), names)
}

.dromas_match_ids <- function(ids, names) {
  requested <- unique(trimws(as.character(names)))
  requested <- requested[!is.na(requested) & nzchar(requested)]
  canonical <- ids[match(requested, ids)]
  missing <- is.na(canonical)
  canonical[missing] <- ids[match(tolower(requested[missing]), tolower(ids))]
  map <- data.frame(
    name = requested,
    match = unname(canonical),
    matched = !is.na(canonical),
    stringsAsFactors = FALSE
  )
  list(
    requested = requested,
    matched = unique(unname(canonical[!is.na(canonical)])),
    unmatched = requested[is.na(canonical)],
    map = map
  )
}

# Every row of a table, in batches when the table has a rowid. Reading a wide
# table is seconds of RSQLite building R vectors, and a screen that changes
# drug always reads cold (its sample columns differ), so this is the first
# long step of the API's advanced screen; in batches it can report progress
# and be stopped like the statistics.
#
# @param sql_cols,sql_table Quoted column list and table name.
# @return A numeric matrix with the feature ids as row names and the other
#   selected columns in their selected order; `cancelled` when stopped.
.dromas_read_whole_table <- function(con, sql_cols, sql_table, feature_col,
                                      batch_rows, progress = NULL,
                                      cancel = NULL) {
  stopifnot(length(batch_rows) == 1L, batch_rows >= 1L)
  as_matrix <- function(df) {
    m <- .dromas_matrix_from_df(df, feature_col)
    m[, setdiff(names(df), feature_col), drop = FALSE]
  }
  at_once <- function() {
    as_matrix(DBI::dbGetQuery(
      con, sprintf("SELECT %s FROM %s", sql_cols, sql_table)
    ))
  }
  if (!is.finite(batch_rows)) return(at_once())
  # rowid orders the batches. A WITHOUT ROWID table has none: the probe
  # fails, and the table is read at once.
  probe <- tryCatch(
    DBI::dbGetQuery(
      con, sprintf("SELECT COUNT(*) AS n FROM %s ORDER BY rowid", sql_table)
    ),
    error = identity
  )
  if (inherits(probe, "error")) return(at_once())
  total <- as.numeric(probe$n[[1]])
  if (is.null(progress) && is.null(cancel) && total <= batch_rows) return(at_once())
  # the selected columns, for a result that stopped before reading any
  unbatch_cols <- DBI::dbGetQuery(
    con, sprintf("SELECT %s FROM %s LIMIT 0", sql_cols, sql_table)
  ) |> names() |> setdiff(feature_col)
  parts <- list()
  offset <- 0L
  repeat {
    if (!is.null(cancel) && isTRUE(cancel())) {
      # stopped: the rows read so far, or a matrix with the selected columns
      # and no rows when it stopped before the first batch
      m <- if (length(parts)) as_matrix(do.call(rbind, parts)) else
        matrix(numeric(0), nrow = 0L,
               ncol = length(unbatch_cols),
               dimnames = list(character(0), unbatch_cols))
      attr(m, "cancelled") <- TRUE
      return(m)
    }
    part <- DBI::dbGetQuery(
      con,
      sprintf("SELECT %s FROM %s ORDER BY rowid LIMIT %d OFFSET %d",
              sql_cols, sql_table, as.integer(batch_rows), offset)
    )
    if (!nrow(part)) break
    parts[[length(parts) + 1L]] <- part
    offset <- offset + nrow(part)
    if (!is.null(progress)) progress(offset, total)
    if (offset >= total) break
  }
  if (!length(parts)) {
    # an empty table: a 0 x k matrix with the selected columns
    df <- DBI::dbGetQuery(con, sprintf("SELECT %s FROM %s", sql_cols, sql_table))
    return(as_matrix(df))
  }
  as_matrix(do.call(rbind, parts))
}

#' Load drug sensitivity values for one drug
#'
#' @param con A read-only connection created by [dromas_connect()].
#' @param project Project name.
#' @param drug Drug name (`feature_id` of the drug table); matched
#'   case-insensitively with surrounding whitespace trimmed.
#' @param metric `"auc"` (default) or `"log10_ic50"`.
#' @param samples Optional sample subset; `NULL` keeps every profiled sample.
#' @param censor_filter `"all"` keeps every sample; `"measured"` keeps only
#'   samples whose IC50 is measured or interpolated (`censor` in
#'   `"none"`/`"interp"`), which is only defined for `metric = "log10_ic50"`.
#' @return Named numeric vector (names are real sample column names) with
#'   attributes `metric`, `metric_info` and `censor` (the latter only for
#'   `log10_ic50`).
#' @export
dromas_load_drug <- function(con, project, drug, metric = "auc",
                             samples = NULL,
                             censor_filter = c("all", "measured")) {
  censor_filter <- match.arg(censor_filter)
  info <- dromas_metric_info(metric)
  table <- dromas_resolve_table(con, project, type = "drug", metric = metric)

  if (identical(censor_filter, "measured") &&
      !identical(metric, "log10_ic50")) {
    stop("censor_filter = 'measured' is only available for metric ",
         "'log10_ic50' (censor data describes IC50 boundaries)",
         call. = FALSE)
  }

  exists <- DBI::dbGetQuery(
    con,
    sprintf("SELECT 1 FROM %s WHERE feature_id = ? LIMIT 1",
            as.character(DBI::dbQuoteIdentifier(con, table))),
    params = list(drug)
  )
  if (nrow(exists) == 0L) {
    # Callers may type any casing for a stored drug name. Resolve it once
    # here so the matrix row and the censor lookup below both use the stored
    # spelling; an unknown name still fails with the examples list.
    resolved <- .dromas_exact_feature_id(con, table, drug)
    if (is.null(resolved)) {
      available <- DBI::dbGetQuery(
        con,
        sprintf("SELECT feature_id FROM %s LIMIT 5",
                as.character(DBI::dbQuoteIdentifier(con, table)))
      )$feature_id
      stop("Drug not found in ", table, ": ", drug,
           " (examples: ", paste(available, collapse = ", "), ")",
           call. = FALSE)
    }
    drug <- resolved
  }

  m <- dromas_load_matrix(con, table, features = drug, samples = samples)
  if (nrow(m) == 0L) {
    stop("Drug not found in ", table, ": ", drug, call. = FALSE)
  }

  x <- as.numeric(m[1, ])
  names(x) <- colnames(m)

  censor <- NULL
  if (identical(metric, "log10_ic50")) {
    raw_censor <- dromas_load_drug_censor(con, project, drug, metric = metric)
    if (!is.null(raw_censor)) {
      # align to the loaded samples; samples absent from the censor table
      # keep NA rather than dropping out of alignment
      censor <- rep(NA_character_, length(x))
      names(censor) <- names(x)
      hit <- match(names(x), names(raw_censor))
      censor[!is.na(hit)] <- unname(raw_censor[hit[!is.na(hit)]])
    }
    if (identical(censor_filter, "measured")) {
      if (is.null(censor)) {
        warning("No censor data for ", project, " / ", drug,
                "; returning all samples", call. = FALSE)
      } else {
        keep <- !is.na(censor) & censor %in% c("none", "interp")
        x <- x[keep]
        censor <- censor[keep]
      }
    }
  }

  attr(x, "metric") <- metric
  attr(x, "metric_info") <- info
  attr(x, "censor") <- censor
  x
}

#' Load IC50 censoring flags for one drug
#'
#' @param con A read-only connection created by [dromas_connect()].
#' @param project Project name.
#' @param drug Drug name.
#' @param metric Only `"log10_ic50"` has censor information.
#' @return Named character vector (`names` = cell line) or `NULL` when no
#'   censor table exists / no rows for this drug.
#' @export
dromas_load_drug_censor <- function(con, project, drug,
                                    metric = "log10_ic50") {
  if (!identical(metric, "log10_ic50")) {
    return(NULL)
  }
  table <- paste0(project, "_drug_ic50_censor")
  if (!.dromas_table_exists(con, table)) {
    return(NULL)
  }
  df <- DBI::dbGetQuery(
    con,
    sprintf("SELECT cell, censor FROM %s WHERE drug = ?",
            as.character(DBI::dbQuoteIdentifier(con, table))),
    params = list(drug)
  )
  if (nrow(df) == 0L) {
    return(NULL)
  }
  stats::setNames(as.character(df$censor), as.character(df$cell))
}

# Apply dromas_load_drug()'s measured-IC50 filter to a projected drug table.
# A row without censor data keeps its values. Read the flags once for all rows.
.dromas_mask_censored_drugs <- function(con, project, values) {
  if (!nrow(values)) return(values)
  table <- paste0(project, "_drug_ic50_censor")
  flags <- if (.dromas_table_exists(con, table)) {
    DBI::dbGetQuery(con, paste0(
      "SELECT drug, cell, censor FROM ", DBI::dbQuoteIdentifier(con, table)
    ))
  }
  has_flags <- rownames(values) %in% flags$drug
  if (!all(has_flags)) {
    warning("No censor data for ", sum(!has_flags), " drugs in ", project,
            "; returning all samples for those drugs", call. = FALSE)
  }
  if (!any(has_flags)) return(values)
  i <- match(flags$drug, rownames(values))
  j <- match(flags$cell, colnames(values))
  take <- !is.na(i) & !is.na(j)
  # The single-drug loader takes the first flag for a sample.
  coords <- cbind(i[take], j[take])
  measured <- coords[!duplicated(coords) & flags$censor[take] %in% c("none", "interp"),
                     , drop = FALSE]
  keep <- values[measured]
  values[has_flags, ] <- NA_real_
  values[measured] <- keep
  values
}

#' Resolve an omics table across projects by sample overlap
#'
#' Some projects do not carry their own expression tables (GDSC1/GDSC2 share
#' `GDSC_mRNA`). This helper first tries [dromas_matrix_table()] for the given
#' project, then scans every `<any_project>_<feature_type>` table and keeps the
#' one with the largest harmonized sample overlap. Sparse event tables
#' (`mutation_gene`, `mutation_site`, `fusion`) are resolved the same way for
#' the event analysis layer; when the caller needs a matrix the caller rejects
#' the sparse result.
#'
#' @param con A read-only connection created by [dromas_connect()].
#' @param project Project name.
#' @param feature_type Omics feature type.
#' @param samples Sample names to match against; `NULL` picks the table with
#'   the most sample columns.
#' @param min_overlap Minimum overlap required when `samples` is given.
#' @return A list with `table`, `project` (inferred from the table name) and
#'   `overlap` (integer sample count).
#' @export
dromas_resolve_omics_table <- function(con, project, feature_type,
                                       samples = NULL, min_overlap = 3L,
                                       geneset_collection = NULL) {
  if (.dromas_is_pathway_type(feature_type)) {
    parsed <- .dromas_pathway_params(feature_type, geneset_collection)
    .dromas_geneset_resolve(parsed$collection)
    mrna <- .dromas_pathway_mrna_table(con, project)
    cols <- .dromas_sample_columns(con, mrna)
    overlap <- if (is.null(samples)) length(cols) else
      length(intersect(samples, cols))
    if (!is.null(samples) && overlap < min_overlap) {
      stop("No pathway samples overlap for project ", project,
           " (best overlap: ", overlap, ")", call. = FALSE)
    }
    return(list(
      table = dromas_pathway_table(project, parsed$collection),
      project = project,
      overlap = as.integer(overlap),
      layout = "matrix",
      pathway = TRUE,
      collection = parsed$collection
    ))
  }
  direct <- tryCatch(
    dromas_matrix_table(con, project, feature_type),
    error = function(e) e
  )
  if (inherits(direct, "error")) {
    own <- .dromas_feature_type_tables(con, project, feature_type)
    if (length(own) > 0L &&
        identical(.dromas_table_layout(con, own[[1]]), "sparse")) {
      # The project has its own event list; return it for the event layer.
      # Matrix callers reject it (see .dromas_reject_sparse_omics()).
      cols <- .dromas_sample_columns(con, own[[1]])
      overlap <- if (is.null(samples)) length(cols) else length(intersect(samples, cols))
      return(list(table = own[[1]], project = project,
                  overlap = as.integer(overlap), layout = "sparse"))
    }
    direct <- NULL
  }
  if (!is.null(direct)) {
    cols <- .dromas_sample_columns(con, direct)
    overlap <- if (is.null(samples)) length(cols) else length(intersect(samples, cols))
    return(list(table = direct, project = project, overlap = as.integer(overlap)))
  }

  tables <- .dromas_table_names(con)
  pattern <- paste0("_", feature_type, "(_zscore)?$")
  candidates <- tables[grepl(pattern, tables)]
  # only wide matrices and sparse event lists carry sample columns to score
  candidates <- candidates[vapply(candidates, function(tbl) {
    layout <- .dromas_table_layout(con, tbl)
    layout == "wide" || layout == "sparse"
  }, logical(1))]
  if (length(candidates) == 0L) {
    stop("No ", feature_type, " table with overlapping samples for project ",
         project, call. = FALSE)
  }

  aliases <- dromas_sample_aliases(con)
  target_h <- NULL
  if (!is.null(samples)) {
    target_h <- aliases$harmonized[match(samples, aliases$alias)]
    target_h <- unique(target_h[!is.na(target_h)])
    target_h <- unique(c(target_h, samples))
  }

  scores <- vapply(candidates, function(tbl) {
    layout <- .dromas_table_layout(con, tbl)
    cols <- if (identical(layout, "sparse")) {
      # event lists keep their samples in rows, not columns
      dromas_event_samples(con, tbl)
    } else {
      .dromas_sample_columns(con, tbl)
    }
    if (is.null(samples)) {
      return(length(cols))
    }
    col_h <- aliases$harmonized[match(cols, aliases$alias)]
    col_h[is.na(col_h)] <- cols[is.na(col_h)]
    length(intersect(col_h, target_h))
  }, integer(1))

  best <- max(scores)
  if (is.null(samples)) {
    chosen <- sort(candidates[scores == best])[[1]]
  } else {
    if (best < min_overlap) {
      stop("No ", feature_type, " table with overlapping samples for project ",
           project, " (best overlap: ", best, ")", call. = FALSE)
    }
    chosen <- sort(candidates[scores == best])[[1]]
  }

  list(
    table = chosen,
    project = dromas_table_project(con, chosen),
    overlap = as.integer(best),
    layout = .dromas_table_layout(con, chosen)
  )
}

#' Stop when a resolved omics table is not a matrix
#'
#' Matrix loaders and every matrix-based analysis call this after
#' [dromas_resolve_omics_table()]: the resolver now also returns sparse event
#' lists (for the event layer), so matrix callers must reject them explicitly.
#'
#' @param con A read-only DROMAS connection.
#' @param resolved Return value of [dromas_resolve_omics_table()].
#' @return `resolved`, invisibly, when the table is a wide matrix.
#' @noRd
.dromas_reject_sparse_omics <- function(con, resolved) {
  if (!is.null(resolved$layout) && resolved$layout == "sparse") {
    stop(.dromas_sparse_feature_message(
      con, resolved$project,
      sub(paste0("^", resolved$project, "_"), "", resolved$table)
    ), call. = FALSE)
  }
  invisible(resolved)
}

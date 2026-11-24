# R/db.R — read-only database access, metric metadata and sample matching
#
# Conventions:
#   * connections are always read-only (immutable=1 + SQLITE_RO + query_only)
#   * this file only queries metadata (sqlite_master, PRAGMA table_info,
#     projects / sample_anno lookup tables); it never reads matrix values
#   * SQL identifiers are validated against sqlite_master / PRAGMA results,
#     never pasted from raw strings

#' Open a read-only connection to a DROMAS SQLite database
#'
#' The file is opened with `immutable=1` and the `SQLITE_RO` flag, and the
#' connection is additionally switched to `PRAGMA query_only = ON`, so any
#' attempt to write through this connection fails. `immutable=1` also skips
#' locking/wal-recovery, which keeps large databases safe to share read-only.
#'
#' @param path Path to a DROMAS SQLite database file.
#' @return An open, read-only [DBI::DBIConnection-class].
#' @examples
#' \dontrun{
#' con <- dromas_connect("Input/droma.sqlite")
#' dromas_disconnect(con)
#' }
#' @export
dromas_connect <- function(path) {
  if (is.na(path) || !file.exists(path)) {
    stop("DROMAS database not found: ", path, call. = FALSE)
  }
  uri <- sprintf("file:%s?immutable=1", normalizePath(path, winslash = "/"))
  con <- DBI::dbConnect(RSQLite::SQLite(), uri, flags = RSQLite::SQLITE_RO)
  DBI::dbExecute(con, "PRAGMA query_only = ON")
  con
}

#' Close a DROMAS database connection
#'
#' @param con A connection created by [dromas_connect()].
#' @return Invisibly `TRUE` (after disconnecting).
#' @export
dromas_disconnect <- function(con) {
  DBI::dbDisconnect(con)
  invisible(TRUE)
}

#' All table names in the database
#'
#' @param con A read-only connection created by [dromas_connect()].
#' @return Character vector of table names from `sqlite_master`.
#' @keywords internal
#' @noRd
.dromas_table_names <- function(con) {
  key <- .dromas_connection_key(con)
  cached <- .dromas_table_names_cache[[key]]
  if (!is.null(cached)) return(cached)
  res <- DBI::dbGetQuery(
    con,
    "SELECT name FROM sqlite_master WHERE type = 'table'"
  )
  # The database is read-only for the lifetime of a connection, so the
  # table list cannot change underneath the cache.
  .dromas_table_names_cache[[key]] <- res$name
  res$name
}

.dromas_table_names_cache <- new.env(parent = emptyenv())

#' Whether a table exists in the database
#' @noRd
.dromas_table_exists <- function(con, table) {
  table %in% .dromas_table_names(con)
}

#' Read-only sample columns of a table (metadata columns removed)
#' @noRd
.dromas_sample_columns <- function(con, table, exclude = dromas_meta_columns()) {
  # A virtual pathway table shares the sample columns of its mRNA table.
  parsed <- dromas_pathway_parse(table)
  if (!is.null(parsed)) {
    table <- .dromas_pathway_mrna_table(con, parsed$project)
  }
  fields <- DBI::dbListFields(con, table)
  setdiff(fields, exclude)
}

#' Find the project whose name is the longest prefix of a table name
#'
#' @param con A read-only connection created by [dromas_connect()].
#' @param table Table name such as `"CCLE_drug_auc"` (i.e. `<project>_<datatype>`).
#' @return The longest matching project name, or `NA_character_` when no
#'   project name is a prefix of `table`.
#' @examples
#' \dontrun{
#' dromas_table_project(con, "GDSC2_drug_auc") # "GDSC2" (not "GDSC")
#' }
#' @export
dromas_table_project <- function(con, table) {
  # The projects table cannot change while a read-only connection is open, and
  # dromas_event_table() asks the same question for every candidate table and
  # every drug project (about 1,800 times for one pair inventory). Cache the
  # answer per connection so that scan costs one query per distinct table.
  key <- paste(.dromas_connection_key(con), table, sep = "::")
  cached <- .dromas_table_project_cache[[key]]
  if (!is.null(cached)) return(cached)
  project <- .dromas_table_project_lookup(con, table)
  .dromas_table_project_cache[[key]] <- project
  project
}

.dromas_table_project_cache <- new.env(parent = emptyenv())

#' Uncached project-of-table lookup
#' @noRd
.dromas_table_project_lookup <- function(con, table) {
  # the three CMP projects share the cmp_ prefix
  if (grepl("^cmp_(broad|sanger|pdo)_", table)) {
    return(sub("^(cmp_(broad|sanger|pdo))_.*$", "\\1", table))
  }

  projects <- DBI::dbGetQuery(
    con,
    "SELECT project_name FROM projects WHERE project_name LIKE 'cmp\\_%' ESCAPE '\\'"
  )$project_name
  # generic path needs the full cmp_* names present; the query above already
  # covers them, so fall through only for non-cmp prefixes
  if (length(projects) && startsWith(table, "cmp_")) {
    candidates <- projects[startsWith(table, projects) &
                             nzchar(substr(table, nchar(projects) + 1L,
                                           nchar(table)))]
    if (length(candidates)) {
      return(candidates[[which.max(nchar(candidates))]])
    }
    return(NA_character_)
  }

  projects <- DBI::dbGetQuery(
    con,
    "SELECT project_name FROM projects"
  )$project_name

  candidates <- projects[startsWith(table, projects) &
                           nzchar(substr(table, nchar(projects) + 1L, nchar(table)))]
  if (length(candidates) == 0L) {
    return(NA_character_)
  }
  candidates[[which.max(nchar(candidates))]]
}

#' List drug sensitivity metrics available for a project
#'
#' Checks `<project>_drug_auc` and `<project>_drug_ic50_log10` in
#' `sqlite_master` and returns the available metrics in the fixed order
#' `c("auc", "log10_ic50")`.
#'
#' @param con A read-only connection created by [dromas_connect()].
#' @param project Project name (must exist in the `projects` table).
#' @return Subset of `c("auc", "log10_ic50")`, or `character(0)` when the
#'   project has no drug sensitivity tables.
#' @export
dromas_available_metrics <- function(con, project) {
  known <- DBI::dbGetQuery(
    con,
    "SELECT project_name FROM projects WHERE project_name = ?",
    params = list(project)
  )
  if (nrow(known) == 0L) {
    stop("Unknown project: ", project, call. = FALSE)
  }

  tables <- .dromas_table_names(con)
  metrics <- character(0)
  if (paste0(project, "_drug_auc") %in% tables) {
    metrics <- c(metrics, "auc")
  }
  if (paste0(project, "_drug_ic50_log10") %in% tables) {
    metrics <- c(metrics, "log10_ic50")
  }
  metrics
}

#' Resolve a project + metric pair to a physical table name
#'
#' @inheritParams dromas_available_metrics
#' @param group Project name (the "group" in `<group>_<datatype>`).
#' @param type Data type family; only `"drug"` is currently supported.
#' @param metric One of `"auc"` / `"log10_ic50"`.
#' @return The table name, e.g. `"CCLE_drug_auc"`.
#' @examples
#' \dontrun{
#' dromas_resolve_table(con, "CCLE")                     # "CCLE_drug_auc"
#' dromas_resolve_table(con, "CCLE", metric = "log10_ic50")
#' }
#' @export
dromas_resolve_table <- function(con, group, type = "drug", metric = "auc") {
  if (!identical(type, "drug")) {
    stop("Unsupported type: ", type, " (only 'drug' is supported)", call. = FALSE)
  }
  info <- dromas_metric_info(metric) # validates the metric
  table <- paste0(group, info$table_suffix)

  if (!.dromas_table_exists(con, table)) {
    available <- dromas_available_metrics(con, group)
    if (length(available) == 0L) {
      stop(
        "Table ", table, " does not exist and project ", group,
        " has no available drug sensitivity metrics; ",
        "available metrics: (none)",
        call. = FALSE
      )
    }
    stop(
      "Table ", table, " does not exist; available metrics for ", group,
      ": ", paste(available, collapse = ", "),
      call. = FALSE
    )
  }
  table
}

#' Metadata for a drug sensitivity metric
#'
#' @param metric One of `"auc"` / `"log10_ic50"`.
#' @return A list with fields `name`, `label`, `unit`, `direction`,
#'   `transform`, `table_suffix` and `description`. The stored IC50 values are
#'   already on the log10 scale, so `transform` is always `"identity"` and the
#'   loading layer must not apply another log10.
#' @export
dromas_metric_info <- function(metric) {
  metrics <- list(
    auc = list(
      name = "auc",
      label = "AUC",
      unit = "AUC (0-1)",
      direction = "lower_is_more_sensitive",
      transform = "identity",
      table_suffix = "_drug_auc",
      description = "Area under the dose-response curve; lower = more sensitive"
    ),
    log10_ic50 = list(
      name = "log10_ic50",
      label = "log10 IC50",
      unit = "log10(\u00b5M)",
      direction = "lower_is_more_sensitive",
      transform = "identity",
      table_suffix = "_drug_ic50_log10",
      description =
        "log10 of half-maximal inhibitory concentration (uM); lower = more sensitive"
    )
  )

  if (!metric %in% names(metrics)) {
    stop("Unknown metric: ", metric,
         " (available: ", paste(names(metrics), collapse = ", "), ")",
         call. = FALSE)
  }
  metrics[[metric]]
}

#' Metadata of the projects table
#'
#' @param con A read-only connection created by [dromas_connect()].
#' @param project Optional project name; `NULL` returns all projects sorted by
#'   `project_name`, a unknown name raises an error.
#' @return A data.frame with columns `project_name`, `dataset_type`,
#'   `data_types`, `sample_count`, `drug_count`.
#' @export
dromas_project_info <- function(con, project = NULL) {
  info <- DBI::dbGetQuery(
    con,
    paste0(
      "SELECT project_name, dataset_type, data_types, sample_count, drug_count ",
      "FROM projects",
      if (!is.null(project)) " WHERE project_name = ?" else "",
      " ORDER BY project_name"
    ),
    params = if (!is.null(project)) list(project) else NULL
  )
  if (!is.null(project) && nrow(info) == 0L) {
    stop("Unknown project: ", project, call. = FALSE)
  }
  info
}

#' Build the alias -> harmonized sample identifier table
#'
#' Reads `sample_anno` and returns one row per alias. Each `SampleID` is an
#' alias of itself; `AlternateName` holds extra aliases separated by the
#' literal delimiter `:|:`. The harmonized identifier falls back to `SampleID`
#' when `HarmonizedIdentifier` is empty.
#'
#' @param con A read-only connection created by [dromas_connect()].
#' @return A data.frame with columns `alias` and `harmonized`, deduplicated by
#'   `alias` (first occurrence wins) and free of empty harmonized values.
#' @export
dromas_sample_aliases <- function(con) {
  # The alias table is derived from `sample_anno`, which does not change while
  # a connection is open. Reading it costs about 0.3 s, so a screen over many
  # dataset pairs would pay it once per pair. Cache it per connection.
  key <- .dromas_connection_key(con)
  cached <- .dromas_alias_cache[[key]]
  if (!is.null(cached)) return(cached)

  anno <- DBI::dbGetQuery(
    con,
    paste0(
      "SELECT SampleID, HarmonizedIdentifier, AlternateName ",
      "FROM sample_anno"
    )
  )
  # harmonized falls back to SampleID
  harmonized <- anno$HarmonizedIdentifier
  harmonized[is.na(harmonized) | !nzchar(trimws(harmonized))] <- anno$SampleID[
    is.na(harmonized) | !nzchar(trimws(harmonized))
  ]

  alias_list <- lapply(seq_len(nrow(anno)), function(i) {
    tokens <- strsplit(anno$AlternateName[[i]], ":\\|:", fixed = FALSE)[[1]]
    tokens <- trimws(tokens)
    # drop leading/trailing colons, then empty tokens
    tokens <- sub("^:+", "", sub(":+$", "", tokens))
    tokens <- tokens[nzchar(tokens)]
    c(anno$SampleID[[i]], tokens)
  })

  out <- data.frame(
    alias = unlist(alias_list, use.names = FALSE),
    harmonized = rep(harmonized, times = lengths(alias_list)),
    stringsAsFactors = FALSE
  )
  out$alias <- trimws(out$alias)
  ok <- !is.na(out$alias) & nzchar(out$alias) &
    !is.na(out$harmonized) & nzchar(trimws(out$harmonized))
  out <- out[ok, , drop = FALSE]
  out <- out[!duplicated(out$alias), , drop = FALSE]
  rownames(out) <- NULL
  .dromas_alias_cache[[key]] <- out
  out
}

# Cache of alias tables, keyed by connection.
.dromas_alias_cache <- new.env(parent = emptyenv())

#' A stable key for a database connection
#'
#' @param con A read-only connection.
#' @return A string identifying the connection.
#' @noRd
.dromas_connection_key <- function(con) {
  # The file name identifies the database, which is what a cache must key
  # on. `addr` is NULL for RSQLite, so the old key collapsed every
  # connection in a process to "default" and a second database reused the
  # first one's cached answers.
  info <- tryCatch(DBI::dbGetInfo(con), error = function(e) NULL)
  dbname <- if (is.null(info)) NULL else info$dbname
  if (!is.null(dbname) && length(dbname) == 1L && nzchar(dbname) &&
      !identical(dbname, ":memory:")) {
    return(as.character(dbname))
  }
  address <- if (is.null(info)) NULL else info$addr
  if (is.null(address)) "default" else paste0(as.character(address))
}

#' Match sample columns between two tables
#'
#' Pairs sample columns of `table_a` and `table_b` in two rounds:
#' 1. columns with the exact same name (`match_type = "name"`);
#' 2. remaining columns mapped through [dromas_sample_aliases()] to a shared
#'    harmonized identifier; a pair is only accepted when the harmonized id
#'    has exactly one candidate on each side (`match_type = "alias"`).
#' Each column is used at most once. Only real column names are returned.
#'
#' @param con A read-only connection created by [dromas_connect()].
#' @param table_a,table_b Table names.
#' @param exclude Metadata column names to ignore; defaults to
#'   [dromas_meta_columns()].
#' @return A data.frame with columns `a`, `b`, `harmonized_id`, `match_type`,
#'   sorted by `a`; zero rows when nothing matches.
#' @export
dromas_match_samples <- function(con, table_a, table_b,
                                 exclude = dromas_meta_columns()) {
  cols_a <- .dromas_sample_columns(con, table_a, exclude)
  cols_b <- .dromas_sample_columns(con, table_b, exclude)
  .dromas_match_sample_columns(cols_a, cols_b, dromas_sample_aliases(con))
}

.dromas_match_sample_columns <- function(cols_a, cols_b, aliases) {
  # round 1: exact name matches, harmonized id resolved through sample_anno
  # when the column name is a known alias (falls back to the name itself)
  common <- intersect(cols_a, cols_b)
  pairs <- data.frame(
    a = character(0),
    b = character(0),
    harmonized_id = character(0),
    match_type = character(0),
    stringsAsFactors = FALSE
  )
  if (length(common) > 0L) {
    idx <- match(common, aliases$alias)
    harmonized <- ifelse(is.na(idx), common, aliases$harmonized[idx])
    pairs <- rbind(pairs, data.frame(
      a = common,
      b = common,
      harmonized_id = harmonized,
      match_type = "name",
      stringsAsFactors = FALSE
    ))
  }
  # round 2: alias-based matches on the remaining columns
  rest_a <- setdiff(cols_a, common)
  rest_b <- setdiff(cols_b, common)
  if (length(rest_a) > 0L && length(rest_b) > 0L) {
    harm_a <- aliases$harmonized[match(rest_a, aliases$alias)]
    harm_b <- aliases$harmonized[match(rest_b, aliases$alias)]
    unique_b <- which(!is.na(harm_b) & !duplicated(harm_b) &
                        !duplicated(harm_b, fromLast = TRUE))
    hit <- unique_b[match(harm_a, harm_b[unique_b])]
    keep <- !is.na(hit) & !duplicated(harm_a)
    if (any(keep)) {
      pairs <- rbind(pairs, data.frame(
        a = rest_a[keep],
        b = rest_b[hit[keep]],
        harmonized_id = harm_a[keep],
        match_type = "alias",
        stringsAsFactors = FALSE
      ))
    }
  }

  pairs <- pairs[order(pairs$a), , drop = FALSE]
  rownames(pairs) <- NULL
  pairs
}

#' Metadata column names shared by DROMAS wide tables
#'
#' @return Character vector of metadata column names that never denote samples.
#' @export
dromas_meta_columns <- function() {
  c("feature_id", "drug", "cell", "censor", "n_rep", "n_meas", "n_right",
    "n_left", "n_extrap", "n_interp", "dmin", "dmax", "r2_median",
    "cells", "drugs")
}

#' Resolve user-supplied sample names to physical column names of a table
#'
#' @param con A read-only connection created by [dromas_connect()].
#' @param table Table name.
#' @param samples Character vector of sample names, or `NULL` to get every
#'   sample column of `table` (metadata columns removed).
#' @return Character vector of real column names, in input order, deduplicated.
#' @export
dromas_resolve_samples <- function(con, table, samples) {
  cols <- .dromas_sample_columns(con, table)

  if (is.null(samples) || length(samples) == 0L) {
    return(cols)
  }

  samples <- as.character(samples)
  resolved <- rep(NA_character_, length(samples))

  # pass 1: exact column name
  exact <- samples %in% cols
  resolved[exact] <- samples[exact]

  # pass 2: alias -> harmonized -> column(s) of this table
  # A table column resolves to the harmonized id when the column name is the
  # harmonized id itself or any of its aliases (SampleID / AlternateName).
  if (any(!exact)) {
    aliases <- dromas_sample_aliases(con)
    for (j in which(!exact)) {
      idx <- match(samples[[j]], aliases$alias)
      if (is.na(idx)) next
      h <- aliases$harmonized[[idx]]
      # every alias of this harmonized id that is a real column of `table`
      tok <- aliases$alias[aliases$harmonized == h]
      cand <- cols[cols %in% tok]
      if (length(cand) == 1L) {
        resolved[[j]] <- cand[[1]]
      } else if (length(cand) > 1L) {
        stop("Ambiguous sample '", samples[[j]],
             "': matches multiple columns in ", table, ": ",
             paste(cand, collapse = ", "), call. = FALSE)
      }
    }
  }

  missing <- samples[is.na(resolved)]
  if (length(missing) > 0L) {
    stop(
      "Cannot resolve sample(s) in ", table, ": ",
      paste(missing, collapse = ", "),
      call. = FALSE
    )
  }

  resolved <- unique(resolved) # keep input order, drop duplicates
  resolved
}

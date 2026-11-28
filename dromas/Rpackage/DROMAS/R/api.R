# R/api.R — pure request handlers shared by the plumber service
#
# Keeping the handlers free of plumber objects makes them unit-testable and
# keeps `inst/api/plumber.R` a thin routing layer. Every handler takes plain
# lists (as decoded from JSON) and returns a JSON-serialisable list.

#' Read a parameter with a default
#' @noRd
.dromas_param <- function(params, name, default = NULL) {
  value <- params[[name]]
  if (is.null(value) || (length(value) == 1L && is.na(value))) default else value
}

#' Coerce to a single string
#' @noRd
.dromas_param_chr <- function(params, name, default = NULL) {
  value <- .dromas_param(params, name, default)
  if (is.null(value)) return(NULL)
  as.character(value)[[1]]
}

#' Coerce to a single number
#' @noRd
.dromas_param_num <- function(params, name, default) {
  value <- .dromas_param(params, name, default)
  as.numeric(value)[[1]]
}

#' Image format for a download request
#'
#' One name for the three delivery formats, validated at the edge so an
#' unknown value is a 400 rather than a failed render deep inside ggsave.
#' @noRd
.dromas_param_format <- function(params, name = "format") {
  format <- .dromas_param_chr(params, name, "png")
  if (!format %in% c("png", "svg", "pdf")) {
    stop("'", name, "' must be 'png', 'svg' or 'pdf'", call. = FALSE)
  }
  format
}

#' Coerce to a single integer, preserving NULL
#' @noRd
.dromas_param_int <- function(params, name, default = NULL) {
  value <- .dromas_param(params, name, default)
  if (is.null(value)) return(NULL)
  as.integer(value)[[1]]
}

#' How many rows a response carries
#'
#' `top_n` counts them. Zero (or a missing value) means every tested row: the
#' web asks for the whole table, so its search and its CSV cover the screen
#' instead of a preview of it.
#' @noRd
.dromas_row_cap <- function(top_n) {
  if (is.null(top_n) || !is.finite(top_n) || top_n <= 0) return(NULL)
  as.integer(top_n)
}

#' The first rows of a table, or all of them
#' @noRd
.dromas_head_rows <- function(rows, cap) {
  if (is.null(cap)) return(rows)
  utils::head(rows, cap)
}

#' Coerce to a character vector, dropping blanks
#' @noRd
.dromas_param_chr_vec <- function(params, name, default = NULL) {
  value <- .dromas_param(params, name, default)
  if (is.null(value)) return(NULL)
  value <- trimws(as.character(unlist(value, use.names = FALSE)))
  value <- unique(value[!is.na(value) & nzchar(value)])
  if (!length(value)) NULL else value
}

#' Coerce to a logical flag
#' @noRd
.dromas_param_lgl <- function(params, name, default) {
  value <- .dromas_param(params, name, default)
  isTRUE(as.logical(value)[[1]])
}

# ---- catalogue cache ---------------------------------------------------------
#
# The inventory endpoints answer the same thing for every caller as long as
# the database file is the same, which is the life of a connection
# (.dromas_alias_cache, .dromas_pair_inventory_cache and the matrix cache use
# the same contract: a rebuilt database is picked up by restarting the API).
# Building them is 0.2 s for the projects, 2.3 s for the pair inventory and
# 4-6 s for the gene-set registry, which is what the first visitor used to
# pay for on every process start.

.dromas_catalogue_cache <- new.env(parent = emptyenv())

# Everything under this prefix belongs to one database.
.dromas_catalogue_prefix <- function(con) {
  paste0(.dromas_connection_key(con), "::")
}

.dromas_catalogue_put <- function(con, name, value) {
  key <- paste0(.dromas_catalogue_prefix(con), name)
  assign(key, value, envir = .dromas_catalogue_cache)
  invisible(TRUE)
}

.dromas_catalogue_take <- function(con, name) {
  get0(paste0(.dromas_catalogue_prefix(con), name), envir = .dromas_catalogue_cache)
}

#' Forget every cached catalogue of one database
#'
#' @param con A read-only DROMAS connection.
#' @return `TRUE` when something was forgotten.
#' @keywords internal
#' @noRd
.dromas_catalogue_forget <- function(con) {
  prefix <- .dromas_catalogue_prefix(con)
  keys <- ls(.dromas_catalogue_cache, all.names = TRUE)
  keys <- keys[startsWith(keys, prefix)]
  if (length(keys)) rm(list = keys, envir = .dromas_catalogue_cache)
  length(keys) > 0L
}

#' Which catalogues of one database are already in memory
#'
#' @param con A read-only DROMAS connection.
#' @param ctrdb Optional read-only connection to `ctrdb.sqlite`.
#' @return A named list of logicals, one per catalogue.
#' @keywords internal
#' @noRd
.dromas_catalogue_state <- function(con, ctrdb = NULL) {
  ctrdb_key <- if (is.null(ctrdb)) "" else paste0("+", .dromas_connection_key(ctrdb))
  list(
    projects = !is.null(.dromas_catalogue_take(con, paste0("projects", ctrdb_key))),
    coverage = !is.null(.dromas_catalogue_take(con, "coverage")),
    pair_sides = !is.null(.dromas_catalogue_take(con, "pair_sides"))
  )
}

#' Warm every catalogue of one database
#'
#' Called once, before the API process starts listening: the first request of
#' a cold process used to pay for the gene-set registry and the pair
#' inventory. A catalogue that fails is left cold and reported, so a warm-up
#' never keeps the process from serving.
#'
#' @param con A read-only DROMAS connection.
#' @param ctrdb Optional read-only connection to `ctrdb.sqlite`.
#' @return Invisibly the state after warming.
#' @keywords internal
#' @noRd
.dromas_catalogue_warm <- function(con, ctrdb = NULL) {
  ctrdb_key <- if (is.null(ctrdb)) "" else paste0("+", .dromas_connection_key(ctrdb))
  steps <- list(
    projects = list(args = list(ctrdb), name = paste0("projects", ctrdb_key),
                    call = dromas_api_projects),
    coverage = list(args = list(), name = "coverage", call = dromas_api_coverage),
    pair_sides = list(args = list(), name = "pair_sides", call = dromas_api_pair_sides)
  )
  for (step in steps) {
    if (!is.null(.dromas_catalogue_take(con, step$name))) next
    tryCatch({
      .dromas_catalogue_put(con, step$name,
                            do.call(step$call, c(list(con), step$args)))
    }, error = function(e) {
      message("DROMAS API: warming ", step$name, " failed: ", conditionMessage(e))
    })
  }
  # the gene-set registry does not take a connection; it is its own cache
  tryCatch(dromas_api_genesets(), error = function(e) {
    message("DROMAS API: warming genesets failed: ", conditionMessage(e))
  })
  invisible(.dromas_catalogue_state(con, ctrdb))
}

# ---- project inventory -------------------------------------------------------
#
# The project list is the answer behind GET /api/projects, the Browse Data
# table, the pair inventory and the coverage counts. It depends only on the
# database, so it is built once per database file.

#' Project, metric and feature-type inventory for the web UI
#'
#' @param con A read-only DROMAS connection.
#' @param ctrdb Optional read-only connection to `ctrdb.sqlite`. When given,
#'   the CTRDB row carries `feature_scales` (one entry, the scale every usable
#'   cohort is stored on), `ctrdb_scales`, a tally of the cohorts by the
#'   scale they came from (the unusable ones by name), and `cohorts`, one
#'   entry per cohort with its tumor type, treatment, sample and response
#'   counts and scale (see [dromas_ctrdb_cohort_info()]). Without it the CTRDB
#'   row has no omics, because its tables live in the other database.
#' @return A list with `projects`, each carrying its available metrics, its
#'   omics feature types and the scale each is stored on, and the dataset
#'   label to show a reader (`project_label`).
#' @export
dromas_api_projects <- function(con, ctrdb = NULL) {
  ctrdb_key <- if (is.null(ctrdb)) "" else paste0("+", .dromas_connection_key(ctrdb))
  cached <- .dromas_catalogue_take(con, paste0("projects", ctrdb_key))
  if (!is.null(cached)) return(cached)

  projects <- dromas_project_info(con)
  tables <- .dromas_table_names(con)
  ctrdb_scales <- if (!is.null(ctrdb)) .dromas_ctrdb_scale_tally(ctrdb) else NULL
  rows <- lapply(seq_len(nrow(projects)), function(i) {
    p <- projects$project_name[[i]]
    is_ctrdb <- identical(p, "CTRDB")
    metrics <- tryCatch(dromas_available_metrics(con, p),
                        error = function(e) character(0))
    # models that actually carry a response measurement = sample columns of
    # the project's response tables that sample_anno knows (the Table 1
    # "# Models" vs "w/ response" distinction, per project)
    response_tables <- grep(
      sprintf("^%s_(drug_auc|drug_ic50_log10)$", p), tables, value = TRUE
    )
    n_response <- 0L
    if (length(response_tables)) {
      seen <- character(0)
      anno <- DBI::dbGetQuery(
        con, "SELECT SampleID FROM sample_anno WHERE ProjectID = ?",
        params = list(p)
      )$SampleID
      for (table in response_tables) {
        columns <- setdiff(DBI::dbListFields(con, table),
                           dromas_meta_columns())
        seen <- union(seen, intersect(columns, anno))
      }
      n_response <- length(seen)
    }
    # The scale of every feature type this project stores, read off the
    # physical table names (the `_zscore` suffix is the signal), so the
    # browse table can show it next to the type the way Table 1 does.
    # CTRDB has no table in this database; its cohorts are summarised from
    # the other database instead.
    screenable <- if (is_ctrdb) character(0) else
      .dromas_screenable_feature_types(con, p)
    sparse <- if (is_ctrdb) character(0) else
      .dromas_long_table_feature_types(con, p)
    feature_scales <- local({
      if (is_ctrdb) {
        if (is.null(ctrdb_scales)) return(setNames(list(), character(0)))
        return(list(mRNA = ctrdb_scales$stored))
      }
      types <- c(screenable, sparse)
      tables <- vapply(types, function(t) {
        .dromas_feature_type_tables(con, p, t)[[1]]
      }, character(1))
      scales <- vapply(tables, function(x) dromas_feature_scale(x)$scale,
                       character(1), USE.NAMES = FALSE)
      stats::setNames(as.list(scales), types)
    })
    list(
      project_name = p,
      # The name to show a reader. The id stays the wire format; the shell
      # renders the label and sends the id back.
      project_label = dromas_project_label(p),
      dataset_type = projects$dataset_type[[i]],
      data_types = projects$data_types[[i]],
      sample_count = projects$sample_count[[i]],
      drug_count = projects$drug_count[[i]],
      n_response_samples = n_response,
      analyzable = length(metrics) > 0L,
      metrics = as.list(metrics),
      feature_types = as.list(screenable),
      sparse_feature_types = as.list(sparse),
      feature_scales = feature_scales,
      ctrdb_scales = if (is_ctrdb) ctrdb_scales else NULL,
      # One entry per CTRDB cohort (tumor type, treatment, samples, response
      # counts, scale), so the web can list the cohorts next to the model
      # datasets from the same response. Empty for every other project.
      cohorts = if (is_ctrdb && !is.null(ctrdb)) {
        .dromas_rows(dromas_ctrdb_cohort_info(con, ctrdb))
      } else list()
    )
  })
  out <- list(status = "ok", n = length(rows), projects = rows)
  .dromas_catalogue_put(con, paste0("projects", ctrdb_key), out)
  out
}

#' Tally the CTRDB cohorts by the scale they are stored on and came from
#' @inheritParams dromas_api_projects
#' @return A list with `stored` (one scale for every usable cohort), `source`
#'   (cohort counts by source scale), `unusable` (table names) and `note`, or
#'   `NULL` when the manifest does not cover the database.
#' @noRd
.dromas_ctrdb_scale_tally <- function(ctrdb) {
  manifest <- tryCatch(dromas_ctrdb_cohorts(ctrdb), error = function(e) NULL)
  if (is.null(manifest) || !all(manifest$present)) return(NULL)
  usable <- manifest[manifest$usable, ]
  stored <- unique(usable$log2_rule)
  if (length(stored) != 1L || !identical(stored, "identity")) {
    # the file is not the converted one: say what it is rather than "log2"
    return(list(
      stored = paste0("mixed (", paste(sort(unique(usable$log2_rule)),
                                        collapse = ", "), ")"),
      source = as.list(table(manifest$source_scale)),
      unusable = as.list(manifest$table_name[!manifest$usable]),
      note = "cohort tables are not on one scale; run Input/scripts/ctrdb_log2.py"
    ))
  }
  bad <- manifest[!manifest$usable, ]
  list(
    stored = "log2",
    # usable cohorts only, so the tally adds up to the cohorts that are
    # analysed; the unusable one is named separately below
    source = as.list(table(usable$source_scale)),
    unusable = as.list(bad$table_name),
    note = if (nrow(bad)) {
      # only what the other fields do not say: the file being log2 is
      # `stored`, and the names are `unusable`
      paste0(bad$table_name, " is stored as is but not used: ",
             paste0(bad$source_scale, collapse = ", "), ", no usable signal.")
    } else ""
  )
}

#' Database-wide coverage counts
#'
#' Counts what the database holds, deduplicated across datasets:
#'
#' - `n_samples`: distinct harmonized sample identifiers in `sample_anno`
#'   (a model profiled in several datasets counts once);
#' - `n_drugs`: distinct drugs across every `*_drug_auc` and
#'   `*_drug_ic50_log10` table;
#' - `n_response_samples`: distinct models that appear in at least one drug
#'   response table;
#' - `n_datasets`: number of registered projects.
#'
#' @param con A read-only DROMAS connection.
#' @return A list with the counts above plus `n_response_datasets`,
#'   `n_omics_types` and `n_metrics`.
#' @export
dromas_api_coverage <- function(con) {
  cached <- .dromas_catalogue_take(con, "coverage")
  if (!is.null(cached)) return(cached)

  projects <- dromas_project_info(con)
  tables <- .dromas_table_names(con)
  drug_tables <- grep("_(drug_auc|drug_ic50_log10)$", tables, value = TRUE)

  anno <- DBI::dbGetQuery(
    con,
    paste0("SELECT SampleID, ProjectID, HarmonizedIdentifier FROM sample_anno")
  )
  harmonized <- trimws(anno$HarmonizedIdentifier)
  empty <- is.na(harmonized) | !nzchar(harmonized)
  harmonized[empty] <- anno$SampleID[empty]

  response_samples <- character(0)
  for (table in drug_tables) {
    project <- sub("_(drug_auc|drug_ic50_log10)$", "", table)
    columns <- setdiff(DBI::dbListFields(con, table), dromas_meta_columns())
    response_samples <- c(
      response_samples,
      harmonized[anno$ProjectID == project & anno$SampleID %in% columns]
    )
  }

  n_drugs <- 0L
  if (length(drug_tables) > 0L) {
    union_sql <- paste(
      sprintf("SELECT feature_id FROM %s", DBI::dbQuoteIdentifier(con, drug_tables)),
      collapse = " UNION "
    )
    n_drugs <- DBI::dbGetQuery(
      con, sprintf("SELECT COUNT(*) n FROM (%s)", union_sql)
    )$n
  }

  metrics <- character(0)
  omics_types <- character(0)
  for (project in projects$project_name) {
    metrics <- c(metrics, tryCatch(dromas_available_metrics(con, project),
                                   error = function(e) character(0)))
    omics_types <- c(omics_types, tryCatch(.dromas_available_feature_types(con, project),
                                            error = function(e) character(0)))
  }

  out <- list(
    status = "ok",
    n_samples = length(unique(harmonized)),
    n_drugs = as.integer(n_drugs),
    n_response_samples = length(unique(response_samples)),
    n_datasets = nrow(projects),
    n_response_datasets = sum(vapply(projects$project_name, function(p) {
      length(tryCatch(dromas_available_metrics(con, p),
                      error = function(e) character(0))) > 0L
    }, logical(1))),
    n_omics_types = length(unique(omics_types)),
    n_metrics = length(unique(metrics)),
    # CTRDB is excluded from the dataset inventory (it has no drug-response
    # tables); the clinical samples it represents are reported separately so
    # the homepage numbers stay comparable with the visible dataset list.
    n_clinical_samples = as.integer(DBI::dbGetQuery(
      con,
      paste0("SELECT COUNT(*) n FROM sample_anno ",
             "WHERE ProjectID = 'CTRDB' AND CliUsedDrug IS NOT NULL")
    )$n)
  )
  .dromas_catalogue_put(con, "coverage", out)
  out
}

#' Metric metadata for one project
#'
#' @param con A read-only DROMAS connection.
#' @param project Project name.
#' @return A list with `project` and `metrics` (each with label, unit,
#'   direction, description and table name).
#' @export
dromas_api_metrics <- function(con, project) {
  project <- .dromas_project_id(project)
  available <- dromas_available_metrics(con, project)
  metrics <- lapply(available, function(metric) {
    info <- dromas_metric_info(metric)
    info$table <- dromas_resolve_table(con, project, "drug", metric)
    info
  })
  list(status = "ok", project = project, metrics = metrics)
}

.dromas_find_feature_ids <- function(con, tables, query, limit) {
  if (length(tables) == 0L) return(character())

  sources <- as.character(DBI::dbQuoteIdentifier(con, tables))
  source <- if (length(sources) == 1L) sources[[1]] else {
    paste0("(", paste(paste0("SELECT feature_id FROM ", sources),
                      collapse = " UNION "), ")")
  }
  sql <- paste0("SELECT feature_id FROM ", source)
  params <- list()
  order <- "feature_id"
  if (!is.null(query) && nzchar(query)) {
    query <- tolower(query)
    sql <- paste0(sql, " WHERE instr(lower(feature_id), ?) > 0")
    params <- list(query, query, query)
    order <- paste0("CASE WHEN lower(feature_id) = ? THEN 0 ",
                    "WHEN instr(lower(feature_id), ?) = 1 THEN 1 ",
                    "ELSE 2 END, feature_id")
  }
  sql <- paste0(sql, " ORDER BY ", order, " LIMIT ?")
  params <- c(params, list(as.integer(limit)))
  DBI::dbGetQuery(con, sql, params = params)$feature_id
}

#' One page of distinct feature ids across several matrices
#'
#' Unlike [.dromas_find_feature_ids()] this reports the catalogue total and
#' accepts an offset, so the Browse all picker can page through it. Order is
#' alphabetical: matrix features have a value for every sample, so there is no
#' prevalence to rank by.
#' @noRd
.dromas_feature_page <- function(con, tables, query = NULL, limit = 100L,
                                 offset = 0L) {
  if (length(tables) == 0L) return(list(total = 0L, ids = character()))
  sources <- as.character(DBI::dbQuoteIdentifier(con, tables))
  source <- if (length(sources) == 1L) sources[[1]] else {
    paste0("(", paste0("SELECT feature_id FROM ", sources, collapse = " UNION "),
           ")")
  }
  where <- ""
  params <- list()
  if (!is.null(query) && nzchar(query)) {
    where <- " WHERE instr(lower(feature_id), ?) > 0"
    params <- list(tolower(query))
  }
  total <- if (length(params)) {
    DBI::dbGetQuery(
      con,
      paste0("SELECT COUNT(*) AS n FROM (SELECT DISTINCT feature_id FROM ",
             source, where, ")"),
      params = params
    )$n
  } else {
    DBI::dbGetQuery(
      con,
      paste0("SELECT COUNT(*) AS n FROM (SELECT DISTINCT feature_id FROM ",
             source, where, ")")
    )$n
  }
  page_params <- c(params, list(as.integer(limit), as.integer(offset)))
  ids <- DBI::dbGetQuery(
    con,
    paste0("SELECT DISTINCT feature_id FROM ", source, where,
           " ORDER BY feature_id LIMIT ? OFFSET ?"),
    params = page_params
  )$feature_id
  list(total = as.integer(total), ids = ids[nzchar(ids)])
}

#' Search feature ids of one table
#'
#' @param con A read-only DROMAS connection.
#' @param project Project name.
#' @param type Feature type (`"mRNA"`, `"cnv"`, ..., or `"drug"`).
#' @param metric Drug metric when `type = "drug"` or `match_response = TRUE`.
#' @param query Optional case-insensitive substring filter. Exact and prefix
#'   matches appear first.
#' @param limit Maximum number of ids.
#' @param match_response Resolve omics tables by the selected drug response
#'   table's sample overlap when the project has no table of its own.
#' @param sort `"name"` (default) or `"prevalence"`. Prevalence orders an event
#'   type by how many samples carry the event, which is what an empty typeahead
#'   should suggest; matrix types have a value for every sample, so the order
#'   stays alphabetical there.
#' @return A list with `features` (character vector) and `n`.
#' @export
dromas_api_features <- function(con, project, type = "mRNA",
                                metric = "auc", query = NULL,
                                limit = 1000L,
                                match_response = FALSE,
                                sort = c("name", "prevalence"),
                                geneset_collection = NULL) {
  sort <- match.arg(sort)
  project <- .dromas_project_id(project)
  if (identical(type, "pathway")) {
    # Refuse a dataset whose mRNA is z-scored: listing sets would promise a
    # pathway feature the loader refuses to score.
    .dromas_pathway_mrna_table(con, project)
    collection <- .dromas_geneset_default_if_null(geneset_collection)
    sets <- dromas_geneset_sets(collection, query = query,
                                limit = limit, offset = 0L)
    ids <- sets$set
    return(list(status = "ok", project = project, type = "pathway",
                table = paste0("geneset:", collection),
                n = length(ids), features = as.list(ids)))
  }
  if (type %in% .dromas_event_types) {
    # sparse event list: search the distinct features of the event table
    table <- dromas_event_table(con, project, type)
    # Prevalence is the ordering for an empty list; once the user types, keep
    # exact/prefix matches first like every other search.
    prevalence <- identical(sort, "prevalence") &&
      (is.null(query) || !nzchar(query))
    ids <- .dromas_find_event_ids(con, table, query, limit,
                                  prevalence = prevalence)
    return(list(status = "ok", project = project, type = type, table = table,
                n = length(ids), features = as.list(ids)))
  }
  table <- if (isTRUE(match_response) && type != "drug") {
    drug_table <- dromas_resolve_table(con, project, metric = metric)
    samples <- .dromas_sample_columns(con, drug_table)
    dromas_resolve_omics_table(con, project, type, samples = samples)$table
  } else {
    dromas_matrix_table(con, project, type, metric = metric)
  }
  ids <- .dromas_find_feature_ids(con, table, query, limit)
  list(status = "ok", project = project, type = type, table = table,
       n = length(ids), features = as.list(ids))
}

#' Feature-match result as JSON-ready lists
#'
#' jsonlite with `auto_unbox = TRUE` turns a one-element character vector into
#' a string; the front end needs arrays for any number of names, so every
#' name list crosses the API as a list.
#' @param match A match list from `.dromas_match_feature_ids()` (optionally
#'   with `datasets` and a richer `map`).
#' @return A list of JSON-ready fields.
#' @noRd
.dromas_feature_match_json <- function(match) {
  if (is.null(match)) return(NULL)
  rows <- function(df) if (is.data.frame(df)) .dromas_rows(df) else list()
  out <- list(
    requested = as.list(match$requested),
    matched = as.list(match$matched),
    unmatched = as.list(match$unmatched),
    datasets = rows(match$datasets)
  )
  # The check endpoint carries one row per requested name; a batch result
  # only needs the three name lists and the per-dataset counts.
  if (is.data.frame(match$map)) out$names <- .dromas_rows(match$map)
  out
}

#' POST /api/feature_match handler
#'
#' Check a typed or pasted list of feature names against the datasets a screen
#' will read. Matching ignores case, so a lowercase gene list pasted from a
#' paper still resolves; every name is reported with the canonical spelling
#' the database uses and the number of datasets that measure it.
#'
#' @param con A read-only DROMAS connection.
#' @param params Decoded JSON body with `names` (character vector), `projects`
#'   (character vector; `project` is accepted for one), `feature_type`
#'   (`"mRNA"` by default, `"drug"` for a drug screen) and `metric` (drug
#'   tables only).
#' @return A list with `requested` (unique names as typed), `matched`
#'   (canonical ids present in at least one dataset), `unmatched` (names no
#'   dataset measures), `names` (one entry per requested name with `name`,
#'   `match`, `matched` and `n_datasets`) and `datasets` (per-project counts).
#' @export
dromas_api_feature_match <- function(con, params) {
  params <- .dromas_resolve_project_params(params)
  names_ <- .dromas_param_chr_vec(params, "names")
  if (is.null(names_)) {
    stop("'names' must contain at least one feature name", call. = FALSE)
  }
  projects <- .dromas_param_chr_vec(params, "projects")
  if (is.null(projects)) projects <- .dromas_param_chr_vec(params, "project")
  if (is.null(projects)) {
    stop("'projects' must contain at least one dataset", call. = FALSE)
  }
  projects <- .dromas_project_id(projects)
  feature_type <- .dromas_param_chr(params, "feature_type", "mRNA")
  metric <- .dromas_param_chr(params, "metric", "auc")
  geneset_collection <- .dromas_param_chr(params, "geneset_collection", NULL)
  if (identical(feature_type, "pathway")) {
    geneset_collection <- .dromas_geneset_default_if_null(geneset_collection)
  }
  # One dataset is checked against the table the single-screen form would
  # read (which may borrow another project's matrix); several datasets are
  # checked against their own tables, like the advanced plan.
  tables <- stats::setNames(lapply(projects, function(p) {
    if (identical(feature_type, "drug")) {
      dromas_resolve_table(con, p, type = "drug", metric = metric)
    } else if (feature_type %in% .dromas_event_types) {
      .dromas_event_table_direct(con, p, feature_type)
    } else if (length(projects) == 1L) {
      dromas_resolve_omics_table(con, p, feature_type,
                                 geneset_collection = geneset_collection)$table
    } else {
      dromas_matrix_table(con, p, feature_type,
                          geneset_collection = geneset_collection)
    }
  }), projects)
  matches <- lapply(tables, function(table) {
    .dromas_match_feature_ids(con, table, names_)
  })
  measured <- unique(unlist(lapply(matches, `[[`, "matched"),
                            use.names = FALSE))
  canonical <- vapply(names_, function(name) {
    if (name %in% measured) return(name)
    hit <- match(tolower(name), tolower(measured))
    if (is.na(hit)) NA_character_ else measured[[hit]]
  }, character(1))
  per_dataset <- lapply(matches, `[[`, "matched")
  entries <- do.call(rbind, lapply(seq_along(names_), function(i) {
    id <- canonical[[i]]
    data.frame(
      name = names_[[i]],
      match = id,
      matched = !is.na(id),
      n_datasets = if (is.na(id)) 0L else sum(vapply(
        per_dataset, function(ids) tolower(id) %in% tolower(ids), logical(1)
      )),
      stringsAsFactors = FALSE
    )
  }))
  datasets <- do.call(rbind, lapply(seq_along(projects), function(j) {
    data.frame(
      project = projects[[j]],
      table = tables[[j]],
      n_matched = sum(matches[[j]]$map$matched),
      stringsAsFactors = FALSE
    )
  }))
  out <- .dromas_feature_match_json(list(
    requested = names_,
    matched = measured,
    unmatched = names_[is.na(canonical)],
    map = entries,
    datasets = datasets
  ))
  out$status <- "ok"
  out$feature_type <- feature_type
  out
}

#' Search the feature column of an event table
#' @noRd
.dromas_find_event_ids <- function(con, table, query, limit,
                                   prevalence = FALSE) {
  col <- DBI::dbQuoteIdentifier(con, .dromas_event_column(con, table))
  table <- as.character(DBI::dbQuoteIdentifier(con, table))
  query <- if (is.null(query) || !nzchar(query)) NULL else tolower(query)
  if (isTRUE(prevalence)) {
    # An empty event typeahead should list the events that actually occur
    # often, not the alphabetically first gene symbols.
    sql <- paste0("SELECT ", col, " AS feature_id, COUNT(DISTINCT samples) AS n FROM ", table)
    params <- list()
    if (!is.null(query)) {
      sql <- paste0(sql, " WHERE instr(lower(", col, "), ?) > 0")
      params <- list(query)
    }
    sql <- paste0(sql, " GROUP BY ", col, " ORDER BY n DESC, feature_id LIMIT ?")
    out <- DBI::dbGetQuery(
      con, sql, params = c(params, list(as.integer(limit)))
    )$feature_id
    return(out[!duplicated(out)])
  }

  sql <- paste0("SELECT ", col, " AS feature_id FROM ", table)
  params <- list()
  order <- "feature_id"
  if (!is.null(query)) {
    sql <- paste0(sql, " WHERE instr(lower(", col, "), ?) > 0")
    params <- list(query, query, query)
    order <- paste0("CASE WHEN lower(feature_id) = ? THEN 0 ",
                    "WHEN instr(lower(feature_id), ?) = 1 THEN 1 ",
                    "ELSE 2 END, feature_id")
  }
  sql <- paste0(
    "SELECT DISTINCT feature_id FROM (", sql, ") ",
    "ORDER BY ", order, " LIMIT ?"
  )
  params <- c(params, list(as.integer(limit)))
  out <- DBI::dbGetQuery(con, sql, params = params)$feature_id
  out[!duplicated(out)]
}

#' Compatible datasets for drug-omics pair analysis
#'
#' @param con A read-only DROMAS connection.
#' @param feature_type,metric Omics type and drug metric for the two project lists.
#' @return A list with `drug_projects` and `omic_projects` for the requested
#'   type and metric, their labels (`drug_project_labels`,
#'   `omic_project_labels`), `compatible_pairs` for Single comparison and
#'   `event_screen_pairs` for harmonized event matching in Cross and Batch.
#'   Each entry includes the number of matched samples overall and per tumor
#'   type. Event screens need at least six matches before group splitting.
#' @export
dromas_api_pair_sides <- function(con, feature_type = "mRNA", metric = "auc") {
  dromas_metric_info(metric)
  inventory <- .dromas_pair_inventory(con)
  pairs <- inventory$pairs
  selected <- Filter(function(pair) {
    pair$metric == metric && pair$feature_type == feature_type
  }, pairs)
  list(status = "ok",
       drug_projects = as.list(unique(vapply(selected, `[[`, "", "drug_project"))),
       omic_projects = as.list(unique(vapply(selected, `[[`, "", "omic_project"))),
       drug_project_labels = as.list(dromas_project_label(
         unique(vapply(selected, `[[`, "", "drug_project")))),
       omic_project_labels = as.list(dromas_project_label(
         unique(vapply(selected, `[[`, "", "omic_project")))),
       compatible_pairs = pairs, event_screen_pairs = inventory$event_screens)
}

#' Every compatible drug x omics pairing in the database
#'
#' The inventory depends only on the database; `feature_type` and `metric`
#' only filter it. Building it checks every drug table against every omics
#' table (about two seconds cold), and the web app asks for the same inventory
#' from several panels, so it is computed once per connection and the callers
#' filter the cached list.
#' @noRd
.dromas_pair_inventory <- function(con) {
  key <- .dromas_connection_key(con)
  cached <- .dromas_pair_inventory_cache[[key]]
  if (!is.null(cached)) return(cached)

  inventory <- dromas_api_projects(con)$projects
  drug_sources <- do.call(rbind, lapply(inventory, function(p) {
    metrics <- unlist(p$metrics)
    if (!length(metrics)) return(NULL)
    data.frame(project = p$project_name, metric = metrics,
               table = vapply(metrics, function(m) {
                 dromas_resolve_table(con, p$project_name, metric = m)
               }, character(1)))
  }))
  omic_sources <- do.call(rbind, lapply(inventory, function(p) {
    types <- unlist(p$feature_types)
    if (!length(types)) return(NULL)
    data.frame(project = p$project_name, type = types,
               table = vapply(types, function(type) {
                 dromas_matrix_table(con, p$project_name, type)
               }, character(1)))
  }))
  event_sources <- do.call(rbind, lapply(inventory, function(p) {
    types <- intersect(unlist(p$sparse_feature_types), .dromas_event_types)
    if (!length(types)) return(NULL)
    data.frame(project = p$project_name, type = types,
               table = vapply(types, function(type) {
                  .dromas_event_table_direct(con, p$project_name, type)
               }, character(1)))
  }))

  pairs <- list()
  event_screens <- list()
  if (!is.null(drug_sources)) {
    tables <- unique(c(drug_sources$table, omic_sources$table))
    columns <- stats::setNames(lapply(tables, function(table) {
      .dromas_sample_columns(con, table)
    }), tables)
    aliases <- dromas_sample_aliases(con)
    event_samples <- stats::setNames(lapply(event_sources$table, function(table) {
      dromas_event_samples(con, table)
    }), event_sources$table)
    event_types <- if (is.null(event_sources)) character(0) else
      unique(event_sources$type)
    for (project in unique(drug_sources$project)) {
      anno <- .dromas_project_anno(con, project)
      tumors <- sort(unique(anno$TumorType[nzchar(anno$TumorType)]))
      # Samples per tumor type, resolved once. .dromas_tumor_samples()
      # repeats the same sample_anno lookup for every dataset pair and every
      # tumor type; this reduces the pair loop to one %in% per tumor.
      tumor_ids <- lapply(tumors, function(tumor) {
        keep <- anno$TumorType %in% tumor
        ids <- unique(c(anno$HarmonizedIdentifier[keep], anno$SampleID[keep]))
        ids[!is.na(ids) & nzchar(ids)]
      })
      for (i in which(drug_sources$project == project)) {
        drug <- drug_sources[i, ]
        drug_cols <- columns[[drug$table]]
        # Harmonized id of every drug-side column, falling back to the column
        # name exactly like .dromas_tumor_samples().
        drug_harmonized <- anno$HarmonizedIdentifier[
          match(drug_cols, anno$SampleID)]
        drug_harmonized[is.na(drug_harmonized)] <-
          drug_cols[is.na(drug_harmonized)]
        tumor_mask <- function(samples) {
          harmonized <- drug_harmonized[match(samples, drug_cols)]
          harmonized[is.na(harmonized)] <- samples[is.na(harmonized)]
          counts <- vapply(tumor_ids, function(ids) {
            sum(harmonized %in% ids)
          }, integer(1))
          list(counts = stats::setNames(counts, tumors),
               enough = counts >= 3L)
        }
        # Event-table resolution depends on the drug table's sample names, so
        # it is hoisted out of the event loop: one lookup per event type and
        # drug table instead of one per event-table candidate.
        event_tables <- if (!length(event_types)) NULL else
          stats::setNames(lapply(event_types, function(type) {
            tryCatch(
              dromas_event_table(con, project, type, samples = drug_cols),
              error = function(e) NULL
            )
          }), event_types)
        for (j in seq_len(NROW(omic_sources))) {
          omic <- omic_sources[j, ]
          matched <- .dromas_match_sample_columns(
            columns[[omic$table]], drug_cols, aliases
          )
          if (nrow(matched) < 3L) next
          has_samples <- tumor_mask(matched$b)
          pairs[[length(pairs) + 1L]] <- list(
            drug_project = project, metric = drug$metric,
            omic_project = omic$project, feature_type = omic$type,
            n_matched = nrow(matched),
            tumor_types = as.list(tumors[has_samples$enough]),
            # Matched samples per tumor type: a caller that filters by tumor
            # type can count a combination without screening it again.
            tumor_counts = as.list(has_samples$counts[has_samples$enough])
          )
        }
        for (j in seq_len(NROW(event_sources))) {
          event <- event_sources[j, ]
          samples <- event_samples[[event$table]]
          entry <- function(compared_samples, minimum) {
            counts <- tumor_mask(compared_samples)$counts
            counts <- counts[counts >= minimum]
            list(drug_project = project, metric = drug$metric,
                 omic_project = event$project, feature_type = event$type,
                 n_matched = length(compared_samples), tumor_types = as.list(names(counts)),
                 tumor_counts = as.list(counts), event = TRUE)
          }
          # Cross and Batch permit any selected event dataset with enough
          # harmonized matches. Single comparison keeps its family lookup.
          matched <- .dromas_match_sample_columns(samples, drug_cols, aliases)$b
          if (length(matched) >= 6L) {
            event_screens[[length(event_screens) + 1L]] <- entry(matched, 6L)
          }
          if (identical(event_tables[[event$type]], event$table)) {
            compared_samples <- intersect(drug_cols, samples)
            if (length(compared_samples) < 3L) next
            pairs[[length(pairs) + 1L]] <- entry(compared_samples, 3L)
          }
        }
      }
    }
  }

  # Pathway scores ride on the mRNA matrix: every mRNA pair of a dataset on the
  # measured scale can also be analysed as pathway scores over the same matched
  # samples. Z-scored mRNA datasets (HKUPDO, LICOB) get no pathway twin.
  pathway_projects <- dromas_projects_with_pathway(con)
  mrna_pairs <- Filter(function(pair) {
    identical(pair$feature_type, "mRNA") &&
      pair$omic_project %in% pathway_projects
  }, pairs)
  pairs <- c(pairs, lapply(mrna_pairs, function(pair) {
    pair$feature_type <- "pathway"
    pair
  }))

  out <- list(pairs = pairs, event_screens = event_screens)
  .dromas_pair_inventory_cache[[key]] <- out
  out
}

.dromas_pair_inventory_cache <- new.env(parent = emptyenv())

.dromas_exact_feature_id <- function(con, table, value) {
  if (is.null(value) || !nzchar(trimws(value))) return(NULL)
  value <- trimws(value)
  id <- DBI::dbGetQuery(con, paste0(
    "SELECT feature_id FROM ", DBI::dbQuoteIdentifier(con, table),
    " WHERE feature_id = ? COLLATE NOCASE ",
    "ORDER BY (feature_id = ?) DESC, feature_id LIMIT 1"
  ), params = list(value, value))$feature_id
  if (length(id)) id[[1]] else NULL
}

#' Exact feature lookup for event tables (features column)
#' @noRd
.dromas_exact_event_id <- function(con, table, value) {
  if (is.null(value) || !nzchar(trimws(value))) return(NULL)
  value <- trimws(value)
  col <- DBI::dbQuoteIdentifier(con, .dromas_event_column(con, table))
  id <- DBI::dbGetQuery(con, paste0(
    "SELECT ", col, " AS feature_id FROM ", DBI::dbQuoteIdentifier(con, table),
    " WHERE ", col, " = ? COLLATE NOCASE ORDER BY (", col, " = ?) DESC, ", col, " LIMIT 1"
  ), params = list(value, value))$feature_id
  if (length(id)) id[[1]] else NULL
}

#' Check values in the selected drug and omics datasets
#'
#' @param con A read-only DROMAS connection.
#' @param project,omic_project Drug response and omics project names.
#' @param drug,feature Optional drug name and feature ID.
#' @inheritParams analyzeDrugOmicPair
#' @return Canonical `drug` and `feature` IDs if present, `n_samples` with
#'   both measurements, and whether their correlation can be computed (`ready`).
#' @export
dromas_api_pair_selection <- function(con, project, omic_project,
                                      feature_type = "mRNA", metric = "auc",
                                      drug = NULL, feature = NULL,
                                      tumor_type = "all",
                                      geneset_collection = NULL) {
  project <- .dromas_project_id(project)
  omic_project <- .dromas_project_id(omic_project)
  drug_table <- dromas_resolve_table(con, project, metric = metric)
  if (identical(feature_type, "pathway")) {
    # Validate the set name against the registry and estimate the matched
    # sample count from the mRNA columns; computing the scores here would make
    # every keystroke pay the first GSVA run.
    collection <- .dromas_geneset_default_if_null(geneset_collection)
    omics_table <- dromas_matrix_table(con, omic_project, feature_type,
                                       geneset_collection = collection)
    drug <- .dromas_exact_feature_id(con, drug_table, drug)
    sets <- dromas_geneset_sets(collection)$set
    feature <- if (!is.null(feature) && nzchar(feature) &&
                   toupper(feature) %in% toupper(sets)) {
      toupper(feature)
    } else {
      NULL
    }
    n <- NA_integer_
    ready <- FALSE
    if (!is.null(drug) && !is.null(feature)) {
      matched <- dromas_match_samples(con, omics_table, drug_table)
      matched <- .dromas_filter_pair_samples(con, project, matched, tumor_type)
      n <- nrow(matched)
      ready <- n >= 3L
    }
    return(list(status = "ok", drug = drug, feature = feature,
                n_samples = n, ready = ready))
  }
  if (feature_type %in% c("mutation_gene", "mutation_site", "fusion")) {
    # Event tables can live in a different project than the drug response
    # (CTRP1 pairs with CCLE's fusion list, GDSC2 with GDSC's mutations).
    # Resolve through the omics project when the caller names one, exactly
    # like /api/pair's event_project, so the check validates the table the
    # analysis will actually read.
    event_project <- if (!is.null(omic_project) && nzchar(omic_project)) {
      omic_project
    } else {
      NULL
    }
    event_table <- tryCatch(
      dromas_event_table(con, if (!is.null(event_project)) event_project else project,
                         feature_type),
      error = function(e) NULL
    )
    drug <- .dromas_exact_feature_id(con, drug_table, drug)
    if (is.null(event_table)) {
      return(list(status = "ok", drug = drug, feature = NULL,
                  n_samples = NA_integer_, ready = FALSE))
    }
    feature <- .dromas_exact_event_id(con, event_table, feature)
    n <- NA_integer_
    ready <- FALSE
    if (!is.null(drug) && !is.null(feature)) {
      check <- tryCatch(
        analyzeDrugEventPair(con, project, feature, drug,
                             feature_type = feature_type, metric = metric,
                             tumor_type = tumor_type, min_samples = 3L,
                             event_project = event_project),
        error = function(e) NULL
      )
      if (!is.null(check)) {
        only <- check$pairs[[1]]
        n <- only$n_event + only$n_no_event
        ready <- only$n_event >= 3L && only$n_no_event >= 3L
        return(list(
          status = "ok", drug = drug, feature = feature, n_samples = n,
          ready = ready, n_event = only$n_event,
          n_no_event = only$n_no_event, n_excluded = only$n_excluded
        ))
      }
    }
    return(list(status = "ok", drug = drug, feature = feature,
                n_samples = n, ready = ready))
  }
  omics_table <- dromas_matrix_table(con, omic_project, feature_type)
  drug <- .dromas_exact_feature_id(con, drug_table, drug)
  feature <- .dromas_exact_feature_id(con, omics_table, feature)
  n <- NA_integer_
  ready <- FALSE
  if (!is.null(drug) && !is.null(feature)) {
    matched <- dromas_match_samples(con, omics_table, drug_table)
    matched <- .dromas_filter_pair_samples(con, project, matched, tumor_type)
    n <- 0L
    if (nrow(matched) > 0L) {
      drug_values <- dromas_load_drug(con, project, drug, metric = metric,
                                      samples = matched$b)
      expr <- dromas_load_matrix(con, omics_table, features = feature, samples = matched$a)
      values <- .dromas_pair_values(expr, drug_values, matched)
      n <- length(values$samples)
      ready <- n >= 3L && .dromas_pair_varies(values)
    }
  }
  list(status = "ok", drug = drug, feature = feature, n_samples = n, ready = ready)
}

#' Tumor types annotated for one project
#'
#' Tumor-type values come from `sample_anno` for the requested project; these
#' are exactly the values the `tumor_type` filter of [analyzeDrugOmicPair()]
#' matches against.
#'
#' @param con A read-only DROMAS connection.
#' @param project Project name.
#' @return A list with `project` and `tumor_types`, each a list with
#'   `tumor_type` and `n` (annotated samples), sorted by decreasing `n`.
#' @export
dromas_api_tumor_types <- function(con, project) {
  project <- .dromas_project_id(as.character(project)[[1]])
  known <- DBI::dbGetQuery(con, "SELECT project_name FROM projects")$project_name
  if (!project %in% known) {
    stop("Unknown project: ", project, call. = FALSE)
  }
  rows <- DBI::dbGetQuery(
    con,
    paste0(
      "SELECT TumorType AS tumor_type, COUNT(*) AS n FROM sample_anno ",
      "WHERE ProjectID = ? AND TumorType IS NOT NULL AND TumorType != '' ",
      "GROUP BY TumorType ORDER BY n DESC, tumor_type"
    ),
    params = list(project)
  )
  list(status = "ok", project = project,
       tumor_types = lapply(seq_len(nrow(rows)),
                            function(i) as.list(rows[i, , drop = FALSE])))
}

#' Drug and tumor-type options for the clinical panel
#'
#' Values come from the CTRDB rows of `sample_anno` (`ProjectID = 'CTRDB'`
#' with `CliUsedDrug IS NOT NULL`) — the only rows
#' [dromas_clinical_samples()] can analyse.
#'
#' @param con A read-only DROMAS connection.
#' @return A list with `drugs` and `tumor_types`, each a list of `value` + `n`
#'   lists sorted by decreasing `n`.
#' @export
dromas_api_clinical_options <- function(con) {
  fetch <- function(column) {
    rows <- DBI::dbGetQuery(
      con,
      paste0("SELECT ", column, " AS value, COUNT(*) AS n FROM sample_anno ",
             "WHERE ProjectID = 'CTRDB' AND CliUsedDrug IS NOT NULL ",
             "AND ", column, " IS NOT NULL AND ", column, " != '' ",
             "GROUP BY ", column, " ORDER BY n DESC, value")
    )
    lapply(seq_len(nrow(rows)), function(i) as.list(rows[i, , drop = FALSE]))
  }
  list(status = "ok",
       drugs = fetch("CliUsedDrug"),
       tumor_types = fetch("TumorType"))
}

#' Search genes in the matching CTRDB cohorts
#'
#' @param con A read-only DROMAS connection.
#' @param ctrdb A read-only connection to `ctrdb.sqlite`.
#' @param drug Drug name, matched as in [dromas_clinical_samples()].
#' @param tumor_type `"all"` or a tumor type filter.
#' @param query Optional case-insensitive substring filter.
#' @param limit Maximum number of ids.
#' @param offset Number of matches to skip (for paging).
#' @return A list with matching gene ids in `features`, their page count in
#'   `n` and the catalogue total in `total`.
#' @export
dromas_api_clinical_features <- function(con, ctrdb, drug, tumor_type = "all",
                                         query = NULL, limit = 24L,
                                         offset = 0L) {
  limit <- max(1L, min(500L, as.integer(limit)))
  offset <- max(0L, as.integer(offset))
  anno <- dromas_clinical_samples(con, drug, tumor_type = tumor_type)
  tables <- intersect(gsub("-", "_", anno$PatientID, fixed = TRUE),
                      DBI::dbListTables(ctrdb))
  page <- .dromas_feature_page(ctrdb, tables, query, limit, offset)
  list(status = "ok", n = length(page$ids), total = page$total,
       features = as.list(page$ids))
}

#' POST /api/pair handler
#'
#' @param con A read-only DROMAS connection.
#' @param params Decoded JSON body with `project` (string or vector), `drug`,
#'   `feature`, `feature_type`, `metric`, `zscore`, `min_samples`,
#'   `censor_filter`, `tumor_type`, `omic_project` (optional project that
#'   provides the omics matrix; enables cross-dataset pairing), `surface`
#'   (`"light"`, `"dark"` or `"card"`; see [plotCorrelation()]), `format` (`"png"`
#'   for the page, `"svg"` or `"pdf"` for a vector download).
#' @return A list with `data`, `meta`, `merged`, `plots` (base64 images in
#'   the requested format) and `plot_data` (the table behind each figure).
#' @export
dromas_api_pair <- function(con, params) {
  params <- .dromas_resolve_project_params(params)
  project <- .dromas_param(params, "project")
  drug <- .dromas_param_chr(params, "drug")
  feature <- .dromas_param_chr(params, "feature")
  if (is.null(project) || length(project) == 0L) {
    stop("'project' is required", call. = FALSE)
  }
  if (is.null(drug) || is.null(feature)) {
    stop("'drug' and 'feature' are required", call. = FALSE)
  }

  omic_project <- .dromas_param_chr(params, "omic_project", NULL)
  if (!is.null(omic_project) && !nzchar(omic_project)) omic_project <- NULL

  feature_type <- .dromas_param_chr(params, "feature_type", "mRNA")
  surface <- .dromas_param_chr(params, "surface", "light")
  if (!surface %in% c("light", "dark", "card")) {
    stop("'surface' must be 'light', 'dark' or 'card'", call. = FALSE)
  }
  format <- .dromas_param_format(params)
  geneset_collection <- .dromas_param_chr(params, "geneset_collection", NULL)

  if (feature_type %in% c("mutation_gene", "mutation_site", "fusion")) {
    return(.dromas_api_pair_event(con, params, project, drug, feature,
                                  feature_type, omic_project))
  }

  res <- analyzeDrugOmicPair(
    con,
    project = as.character(project),
    feature = feature,
    drug = drug,
    feature_type = feature_type,
    metric = .dromas_param_chr(params, "metric", "auc"),
    zscore = .dromas_param_lgl(params, "zscore", TRUE),
    min_samples = .dromas_param_num(params, "min_samples", 3L),
    censor_filter = .dromas_param_chr(params, "censor_filter", "all"),
    tumor_type = .dromas_param(params, "tumor_type", "all"),
    omic_project = omic_project,
    geneset_collection = geneset_collection
  )

  scatter_plot <- if (length(res$pairs) > 1L) {
    plotMultipleCorrelations(
      res$pairs,
      x_label = paste0(feature, " (", res$feature_type, ")"),
      y_label = paste0("Drug response (", res$metric, ")"),
      surface = surface
    )
  } else {
    y_label <- if (.dromas_is_card(surface)) {
      # The card labels the axis the way the static artwork does: the
      # drug name plus the scale, not the generic analysis wording.
      paste(drug, if (identical(res$metric, "auc")) "AUC" else "log10(IC50)")
    } else {
      paste0("Drug response (", res$metric, ")")
    }
    plotCorrelation(
      res$pairs[[1]],
      x_label = if (isTRUE(.dromas_param_lgl(params, "zscore", TRUE))) {
        paste0(feature, " expression (z-score)")
      } else {
        paste0(feature, " expression")
      },
      y_label = y_label,
      title = if (.dromas_is_card(surface)) NULL else paste(feature, "vs", drug),
      surface = surface
    )
  }

  if (is.data.frame(res$meta) && nrow(res$meta) == 1L) {
    res$meta <- as.list(res$meta[1, ])
  }
  if (is.data.frame(res$merged) && nrow(res$merged) == 1L) {
    res$merged <- as.list(res$merged[1, ])
  }

  bg <- .dromas_surface(surface)$background
  # The forest plot is an analysis figure, not a card figure: on the front
  # page card it keeps the light treatment and its own white background.
  forest_surface <- if (surface == "card") "light" else surface
  forest_plot <- if (nrow(res$data) > 1L) {
    createForestPlot(res, surface = forest_surface)
  } else {
    NULL
  }
  res$plots <- list(
    # The card slot is close to 2:1, so the card figure is rendered at the
    # card's own aspect instead of the analysis page's 7x5.
    scatter = dromas_to_base64(
      scatter_plot, format = format,
      width = if (.dromas_is_card(surface)) 8 else 7,
      height = if (.dromas_is_card(surface)) 4.05 else 5,
      bg = bg
    ),
    forest = dromas_to_base64(forest_plot, format = format,
                              bg = .dromas_surface(forest_surface)$background)
  )
  res$plot_data <- list(
    scatter = dromas_plot_data(scatter_plot),
    forest = dromas_plot_data(forest_plot)
  )
  res$status <- "ok"
  res
}

#' Event-feature branch of POST /api/pair
#'
#' @param params Raw request params (for the remaining options).
#' @param project,drug,feature,feature_type,omic_project Validated pair args.
#' @return Same shape as [dromas_api_pair()] with `data`, `meta`, `pairs` and
#'   `plots` (group comparison PNGs); `plots$scatter` holds the box plot.
#' @noRd
.dromas_api_pair_event <- function(con, params, project, drug, feature,
                                   feature_type, omic_project) {
  res <- analyzeDrugEventPair(
    con,
    project = as.character(project),
    feature = feature,
    drug = drug,
    feature_type = feature_type,
    metric = .dromas_param_chr(params, "metric", "auc"),
    min_samples = .dromas_param_num(params, "min_samples", 3L),
    censor_filter = .dromas_param_chr(params, "censor_filter", "all"),
    tumor_type = .dromas_param(params, "tumor_type", "all"),
    event_project = if (length(project) == 1L) omic_project else NULL
  )

  if (is.data.frame(res$meta) && nrow(res$meta) == 1L) {
    res$meta <- as.list(res$meta[1, ])
  }

  surface <- .dromas_param_chr(params, "surface", "light")
  event_noun <- if (identical(feature_type, "fusion")) "fusion" else "mutation"
  axis_label <- if (.dromas_is_card(surface)) {
    paste(drug, if (identical(res$metric, "auc")) "AUC" else "log10(IC50)")
  } else {
    paste0("Drug response (", res$metric, ")")
  }

  group_plot <- if (length(res$pairs) > 1L) {
    plotMultipleEventComparisons(
      res$pairs,
      y_label = axis_label,
      title = paste(feature, "vs", drug),
      surface = surface
    )
  } else {
    only <- res$pairs[[1]]
    plotEventComparison(
      only,
      group_labels = c(paste0("No ", feature, " ", event_noun, " recorded"),
                       paste0(feature, " ", event_noun, " recorded")),
      y_label = axis_label,
      title = paste(feature, "vs", drug),
      subtitle = sprintf("n = %d + %d (%d not profiled, excluded)",
                         only$n_event, only$n_no_event, only$n_excluded),
      surface = surface
    )
  }

  bg <- .dromas_surface(surface)$background
  forest_surface <- if (surface == "card") "light" else surface
  forest_plot <- if (nrow(res$data) > 1L) {
    createForestPlot(
      res$data, meta = res$meta, effect_label = "Cliff's delta",
      title = "Per-dataset effects", surface = forest_surface
    )
  } else {
    NULL
  }
  format <- .dromas_param_format(params)
  res$plots <- list(
    # The card slot is close to 2:1, so the card figure is rendered at the
    # card's own aspect instead of the analysis page's 7x5.
    scatter = dromas_to_base64(
      group_plot, format = format,
      width = if (.dromas_is_card(surface)) 8 else 7,
      height = if (.dromas_is_card(surface)) 4.05 else 5,
      bg = bg
    ),
    forest = dromas_to_base64(forest_plot, format = format,
                              bg = .dromas_surface(forest_surface)$background)
  )
  res$plot_data <- list(
    scatter = dromas_plot_data(group_plot),
    forest = dromas_plot_data(forest_plot)
  )
  res$status <- "ok"
  res
}

#' POST /api/cross handler
#'
#' Every drug-dataset x omic-dataset combination for one drug and one feature.
#'
#' @param con A read-only DROMAS connection.
#' @param params Decoded JSON body with `drug_projects` and `omic_projects`
#'   (string vectors, or `"auto"` for every matching dataset), `drug`,
#'   `feature`, `feature_type`, `metric`, `zscore`, `min_samples`,
#'   `censor_filter`, `tumor_type`, `format` (`"png"`, `"svg"` or `"pdf"`).
#' @return A list with `data` (one row per pooled combination, with `p` and
#'   BH-adjusted `q`), `meta`,
#'   `skipped`, `overlap` (pairs of combinations that shared response
#'   samples; only independent studies enter `data` and `meta`), `pairs`
#'   (per-combination scatter points or event groups),
#'   `plots` (base64 images) and `plot_data` (the table behind the forest
#'   figure; the grid's CSV is rebuilt from `pairs`).
#' @export
dromas_api_cross <- function(con, params) {
  params <- .dromas_resolve_project_params(params)
  drug <- .dromas_param_chr(params, "drug")
  feature <- .dromas_param_chr(params, "feature")
  if (is.null(drug) || is.null(feature)) {
    stop("'drug' and 'feature' are required", call. = FALSE)
  }

  drug_projects <- .dromas_param(params, "drug_projects", "auto")
  omic_projects <- .dromas_param(params, "omic_projects", "auto")

  res <- analyzeDrugOmicCross(
    con,
    drug_projects = as.character(drug_projects),
    omic_projects = as.character(omic_projects),
    feature = feature,
    drug = drug,
    feature_type = .dromas_param_chr(params, "feature_type", "mRNA"),
    metric = .dromas_param_chr(params, "metric", "auc"),
    zscore = .dromas_param_lgl(params, "zscore", TRUE),
    min_samples = .dromas_param_num(params, "min_samples", 3L),
    censor_filter = .dromas_param_chr(params, "censor_filter", "all"),
    tumor_type = .dromas_param(params, "tumor_type", "all"),
    geneset_collection = .dromas_param_chr(params, "geneset_collection", NULL)
  )

  if (is.data.frame(res$meta) && nrow(res$meta) == 1L) {
    res$meta <- as.list(res$meta[1, ])
  }

  if (!length(res$pairs)) {
    res$plots <- list(grid = NULL, forest = NULL)
    res$plot_data <- list(forest = NULL)
    res$status <- "ok"
    return(res)
  }

  format <- .dromas_param_format(params)
  grid <- plotCrossCombinationGrid(
    res,
    x_label = paste0(feature, " (", res$feature_type, ")"),
    y_label = paste0("Drug response (", res$metric, ")"),
    title = paste(feature, "vs", drug)
  )
  n_panels <- length(res$pairs)
  forest_plot <- if (nrow(res$data) > 1L) createForestPlot(res) else NULL

  # The per-dataset scatter points already travel in `pairs`; the grid's CSV
  # is rebuilt from them by the client instead of sending a second, flattened
  # copy of the same numbers.
  res$plots <- list(
    grid = dromas_to_base64(
      grid, format = format,
      width = max(7, min(16, 2.8 * ceiling(sqrt(n_panels)))),
      height = max(5, min(14, 2.5 * ceiling(sqrt(n_panels))))
    ),
    forest = dromas_to_base64(forest_plot, format = format)
  )
  res$plot_data <- list(forest = dromas_plot_data(forest_plot))
  res$status <- "ok"
  res
}

# ---- the screen cache ------------------------------------------------------
#
# A threshold is applied to a screen, never part of it: the correlations and
# their p-values are the same wherever the cut is drawn, and so are the labels
# a figure carries. The page asks for the screen again whenever a reader moves
# a threshold or names a gene (the reader asked to retune *this* figure), so
# the process keeps the last two screens and redraws them instead of screening
# again -- a few seconds for one pair, minutes for a pooled screen.
.dromas_screen_cache <- new.env(parent = emptyenv())
.dromas_screen_cache_lru <- new.env(parent = emptyenv())
.dromas_screen_cache_lru$order <- character(0)

.dromas_screen_cache_clear <- function() {
  rm(list = ls(.dromas_screen_cache, all.names = TRUE),
     envir = .dromas_screen_cache)
  .dromas_screen_cache_lru$order <- character(0)
  invisible(NULL)
}

.dromas_screen_cache_put <- function(key, value) {
  order <- .dromas_screen_cache_lru$order
  if (!key %in% order) order <- c(order, key)
  while (length(order) > 2L) {
    old <- order[[1]]
    order <- order[-1]
    rm(list = old, envir = .dromas_screen_cache)
  }
  .dromas_screen_cache_lru$order <- order
  assign(key, value, envir = .dromas_screen_cache)
  invisible(NULL)
}

#' The cache key of a single-dataset screen
#'
#' The key includes the fields that decide which items the screen tests.
#' `max_features` limits the BH correction to the tested items. The thresholds,
#' `use_q` and the labels shape the response after screening.
#' @noRd
.dromas_screen_key <- function(con, params) {
  fields <- c("direction", "mode", "project", "drug_project", "omic_project",
              "drug", "feature", "feature_type", "metric", "min_samples",
              "max_features", "features", "censor_filter",
              "geneset_collection")
  kept <- params[intersect(names(params), fields)]
  kept <- kept[!vapply(kept, is.null, logical(1))]
  .dromas_enrich_cache_key(con, kept)
}

#' POST /api/batch handler
#'
#' @param con A read-only DROMAS connection.
#' @param params Decoded JSON body with `direction` (`"features"` fixes a drug
#'   and screens omics features; `"drugs"` fixes a feature and screens drugs),
#'   `drug_project` (legacy name `project`), `omic_project`, the anchor
#'   (`drug` or `feature`), `feature_type`, `metric`, `p_threshold`,
#'   `use_q` (adjusted q-values for hits and the volcano axis, default `FALSE`),
#'   `effect_threshold`, `max_features` **or** `features` (an explicit
#'   character vector of ids to screen, matched case-insensitively; mutually
#'   exclusive with `max_features`), `top_n` (`0` returns every tested row),
#'   `label_top` (automatic labels
#'   per direction, 0-10), `labels` (explicit feature ids to label instead,
#'   at most 20), `format` (`"png"`, `"svg"` or `"pdf"`) and `plot_data`
#'   (default `TRUE`; set `FALSE` to skip the table behind the figure when
#'   the screen has tens of thousands of rows). `p_threshold`,
#'   `effect_threshold` and `use_q` flag hits and draw the volcano; they never
#'   change which items the screen tests.
#' @return A list with `project`, `omics_project` (the source of the feature
#'   matrix), `data` (top hits), counts, `feature_match` (when `features` was
#'   given: requested, matched and unmatched names), `n_labelled`,
#'   `labels_unmatched` (requested labels the screen did not test), `plots`
#'   (volcano image) and `plot_data` (the table behind it).
#' @export
dromas_api_batch <- function(con, params) {
  # Resolved before the cache key is built: the same screen asked for by
  # label and by id is the same screen and must hit the same entry.
  params <- .dromas_resolve_project_params(params)
  direction <- .dromas_param_chr(params, "direction",
                                 .dromas_param_chr(params, "mode", "features"))
  p_threshold <- .dromas_param_num(params, "p_threshold", 0.05)
  use_q <- .dromas_param_lgl(params, "use_q", FALSE)
  effect_threshold <- .dromas_param_num(params, "effect_threshold", 0)
  feature_type <- .dromas_param_chr(params, "feature_type", "mRNA")
  metric <- .dromas_param_chr(params, "metric", "auc")
  min_samples <- .dromas_param_num(params, "min_samples", 3L)
  max_features <- .dromas_param_int(params, "max_features", NULL)
  features <- .dromas_param_chr_vec(params, "features")
  censor_filter <- .dromas_param_chr(params, "censor_filter", "all")
  geneset_collection <- .dromas_param_chr(params, "geneset_collection", NULL)
  if (identical(feature_type, "pathway")) {
    geneset_collection <- .dromas_geneset_default_if_null(geneset_collection)
  }

  key <- .dromas_screen_key(con, params)
  res <- .dromas_screen_cache[[key]]
  if (is.null(res)) {
    if (identical(direction, "features")) {
      # `project` is the legacy name for the drug-response dataset.
      dp <- .dromas_param_chr(params, "drug_project")
      if (is.null(dp)) dp <- .dromas_param_chr(params, "project")
      op <- .dromas_param_chr(params, "omic_project")
      if (is.null(op)) op <- dp
      drug <- .dromas_param_chr(params, "drug")
      if (is.null(dp) || is.null(drug)) {
        stop("'project' and 'drug' are required for a feature screen",
             call. = FALSE)
      }
      res <- batchScreen(
        con, direction = "features", drug_project = dp, omics_project = op,
        drug = drug, feature_type = feature_type, metric = metric,
        min_samples = min_samples, p_threshold = p_threshold,
        effect_threshold = effect_threshold, max_features = max_features,
        censor_filter = censor_filter, geneset_collection = geneset_collection,
        features = features, use_q = use_q
      )
    } else {
      dp <- .dromas_param_chr(params, "drug_project")
      if (is.null(dp)) dp <- .dromas_param_chr(params, "project")
      op <- .dromas_param_chr(params, "omic_project")
      if (is.null(op)) op <- dp
      feature <- .dromas_param_chr(params, "feature")
      if (is.null(dp) || is.null(op) || is.null(feature)) {
        stop("'drug_project', 'omic_project' and 'feature' are required for a drug screen",
             call. = FALSE)
      }
      res <- batchScreen(
        con, direction = "drugs", drug_project = dp, omics_project = op,
        feature = feature, feature_type = feature_type, metric = metric,
        min_samples = min_samples, p_threshold = p_threshold,
        effect_threshold = effect_threshold, max_features = max_features,
        censor_filter = censor_filter, geneset_collection = geneset_collection,
        features = features, use_q = use_q
      )
    }
    .dromas_screen_cache_put(key, res)
  } else {
    # The cached table is the same screen: only the cut that defines its hit
    # set has moved, and that is a filter over rows already tested.
    res$significant <- getSignificantFeatures(
      res$data, p_threshold = p_threshold, effect_threshold = effect_threshold,
      use_q = use_q
    )
  }

  cap <- .dromas_row_cap(.dromas_param_int(params, "top_n", 500L))
  surface <- .dromas_param_chr(params, "surface", "light")
  if (!surface %in% c("light", "dark")) {
    stop("'surface' must be 'light' or 'dark'", call. = FALSE)
  }
  format <- .dromas_param_format(params)
  include_data <- .dromas_param_lgl(params, "plot_data", TRUE)

  kept <- .dromas_batch_keep_get(con, params)
  if (!is.null(kept)) {
    res <- kept$res
    volcano <- kept$volcano
    direction <- kept$direction
    p_threshold <- kept$p_threshold
    effect_threshold <- kept$effect_threshold
    surface <- kept$surface
    rendered <- kept$rendered
    if (is.null(rendered)) rendered <- new.env(parent = emptyenv())
  } else {
    label_top <- .dromas_param_int(params, "label_top", 5L)
    labels <- .dromas_param_chr_vec(params, "labels")
    volcano <- if (nrow(res$data)) {
      plotMetaVolcano(res, p_threshold = p_threshold,
                      effect_threshold = effect_threshold,
                      label_top = label_top, labels = labels,
                      title = if (identical(direction, "drugs")) {
                        paste0(res$feature, " across drugs")
                      } else {
                        paste0(res$drug, " across features")
                      },
                      surface = surface, use_q = use_q)
    }
    # The page asks for the same figure for the CSV table and for every
    # export; keep the bytes the first render produced per format, so the
    # CSV request does not pay for a PNG it throws away.
    rendered <- new.env(parent = emptyenv())
    .dromas_batch_keep_put(con, params, list(res = res, volcano = volcano,
                                              direction = direction,
                                              p_threshold = p_threshold,
                                              effect_threshold = effect_threshold,
                                              surface = surface,
                                              rendered = rendered))
  }
  plot_data <- if (!is.null(volcano)) dromas_plot_data(volcano)
  if (!is.null(volcano) && is.null(rendered[[format]])) {
    .dromas_batch_keep_state$renders <- .dromas_batch_keep_state$renders + 1L
    rendered[[format]] <- dromas_to_base64(
      volcano, format = format, width = 7, height = 5,
      bg = .dromas_surface(surface)$background
    )
  }

  significant <- res$significant
  n_significant_positive <- if (is.null(significant) || !nrow(significant)) {
    0L
  } else {
    sum(significant$effect_size > 0, na.rm = TRUE)
  }
  n_significant_negative <- if (is.null(significant) || !nrow(significant)) {
    0L
  } else {
    sum(significant$effect_size < 0, na.rm = TRUE)
  }

  list(
    status = "ok",
    mode = "single",
    direction = res$direction,
    project = res$drug_project,
    drug_project = res$drug_project,
    omics_project = res$omics_project,
    drug = res$drug,
    feature = res$feature,
    feature_type = res$feature_type,
    metric = res$metric,
    metric_info = res$metric_info,
    use_q = use_q,
    n_features = nrow(res$data),
    n_significant = nrow(res$significant),
    n_significant_positive = n_significant_positive,
    n_significant_negative = n_significant_negative,
    n_labelled = sum(plot_data$labelled),
    labels_unmatched = as.list(attr(volcano, "labels_unmatched")),
    feature_match = .dromas_feature_match_json(res$feature_match),
    data = .dromas_head_rows(res$data, cap),
    reason = res$reason,
    plots = list(volcano = rendered[[format]]),
    plot_data = if (include_data) {
      list(volcano = plot_data)
    } else {
      NULL
    }
  )
}

#' POST /api/batch_advanced handler
#'
#' @param con A read-only DROMAS connection.
#' @param params Decoded JSON body. See [batchScreenAdvanced()]. Set `use_q`
#'   to `TRUE` to apply `p_threshold` to adjusted q-values and plot them.
#'   `top_n` caps the rows a response carries; `0` returns every pooled row.
#'   `plot_data` (default `TRUE`) includes the table behind the volcano.
#' @return A list with `data` (one pooled row per screened feature, capped at
#'   `top_n`), `single` (one row per item that only one dataset could test,
#'   capped the same way), `studies` (the per-dataset statistics behind the
#'   first hundred pooled features), `summary`, `skipped`, `overlap`
#'   (dataset pairs that shared response samples; only one study per shared
#'   sample set is pooled, and `studies$used` marks the rows that entered the
#'   pool), a volcano image of all retained hits and `plot_data` (the table
#'   behind it). `n_features` counts `data`, `n_single` counts `single`.
#' @export
dromas_api_batch_advanced <- function(con, params) {
  params <- .dromas_resolve_project_params(params)
  p_threshold <- .dromas_param_num(params, "p_threshold", 0.05)
  effect_threshold <- .dromas_param_num(params, "effect_threshold", 0)
  res <- batchScreenAdvanced(con, params)
  out <- .dromas_api_batch_advanced_format(res, params, p_threshold, effect_threshold)
  # the figure is for a caller that keeps the response (R/tasks.R); the
  # endpoint's answer is the JSON body only
  attr(out, "volcano") <- NULL
  out
}

#' The API response for the result of an advanced screen
#'
#' Split from [dromas_api_batch_advanced()] so that a task which computed
#' the screen in slices (R/tasks.R) formats what it computed instead of
#' running the screen again. A result that was stopped part-way carries
#' `cancelled` and `n_pending`, and they travel into the response.
#' @param res The result of [batchScreenAdvanced()].
#' @inheritParams dromas_api_batch_advanced
#' @return The response of [dromas_api_batch_advanced()].
#' @noRd
.dromas_api_batch_advanced_format <- function(res, params, p_threshold = NULL,
                                               effect_threshold = NULL,
                                               volcano = NULL) {
  if (is.null(p_threshold)) p_threshold <- .dromas_param_num(params, "p_threshold", 0.05)
  if (is.null(effect_threshold)) effect_threshold <- .dromas_param_num(params, "effect_threshold", 0)
  use_q <- .dromas_param_lgl(params, "use_q", FALSE)
  cap <- .dromas_row_cap(.dromas_param_int(params, "top_n", 100L))
  label_top <- .dromas_param_int(params, "label_top", 5L)
  labels <- .dromas_param_chr_vec(params, "labels")
  if (is.null(volcano)) {
    volcano <- if (nrow(res$data)) {
      plotMetaVolcano(res, p_threshold = p_threshold,
                      effect_threshold = effect_threshold, use_q = use_q,
                      label_top = label_top, labels = labels,
                      title = if (identical(res$direction, "drugs")) {
                        "Pooled across datasets: drugs"
                      } else {
                        "Pooled across datasets: features"
                      })
    } else NULL
  }
  format <- .dromas_param_format(params)
  include_data <- .dromas_param_lgl(params, "plot_data", TRUE)
  plot_data <- if (is.null(volcano)) NULL else dromas_plot_data(volcano)
  shown <- .dromas_head_rows(res$data, cap)
  single <- .dromas_head_rows(res$single, cap)
  significant <- getSignificantFeatures(
    res$data, p_threshold = p_threshold, effect_threshold = effect_threshold,
    use_q = use_q
  )
  n_significant <- if (is.null(significant)) 0L else nrow(significant)
  n_significant_positive <- if (is.null(significant) || !nrow(significant)) {
    0L
  } else {
    sum(significant$effect_size > 0, na.rm = TRUE)
  }
  n_significant_negative <- if (is.null(significant) || !nrow(significant)) {
    0L
  } else {
    sum(significant$effect_size < 0, na.rm = TRUE)
  }
  # The per-dataset rows behind the pooled estimates: one row per feature and
  # study. Every shared feature would carry tens of thousands of them, so the
  # table keeps the first hundred features of the answer.
  study_features <- utils::head(unique(shown$feature_id), 100L)
  studies <- if (nrow(res$studies)) {
    res$studies[res$studies$feature_id %in% study_features, , drop = FALSE]
  } else {
    res$studies
  }
  out <- list(
    status = "ok",
    mode = "advanced",
    direction = res$direction,
    feature_type = res$feature_type,
    metric = res$metric,
    metric_info = res$metric_info,
    use_q = use_q,
    n_features = nrow(res$data),
    n_single = nrow(res$single),
    n_combinations = nrow(res$summary),
    n_significant = n_significant,
    n_significant_positive = n_significant_positive,
    n_significant_negative = n_significant_negative,
    n_labelled = if (is.null(plot_data)) 0L else sum(plot_data$labelled),
    labels_unmatched = as.list(attr(volcano, "labels_unmatched")),
    summary = res$summary,
    skipped = res$skipped,
    overlap = res$overlap,
    feature_match = .dromas_feature_match_json(res$feature_match),
    data = shown,
    single = single,
    studies = studies,
    plots = list(volcano = dromas_to_base64(volcano, format = format,
                                            width = 8, height = 5.5)),
    plot_data = if (include_data) {
      list(volcano = plot_data)
    } else {
      NULL
    }
  )
  if (isTRUE(res$cancelled)) {
    out$cancelled <- TRUE
    out$n_pending <- res$n_pending
  }
  # the figure itself, for a caller that keeps the response and serves
  # downloads from it (R/tasks.R). It never travels in the JSON.
  attr(out, "volcano") <- volcano
  out
}

#' POST /api/clinical handler
#'
#' @param con A read-only DROMAS connection.
#' @param ctrdb A read-only connection to `ctrdb.sqlite`.
#' @param params Decoded JSON body with `drug`, `feature`, `tumor_type`,
#'   `data_type`, `normalization`, `format` (`"png"`, `"svg"` or `"pdf"`).
#' @return A list with `data` (per-cohort stats including `auc`), `meta`
#'   (pooled Cliff's delta), `auc_meta` (pooled AUC), `roc_auc`, `sample_ledger`
#'   (labelled cohorts excluded or only partially represented, and why),
#'   `plots` (`forest` = pooled evidence, `cohorts` = response distributions,
#'   `roc` = within-cohort ROC curves) and
#'   `plot_data` (the table behind each figure).
#' @export
dromas_api_clinical <- function(con, ctrdb, params) {
  drug <- .dromas_param_chr(params, "drug")
  feature <- .dromas_param_chr(params, "feature")
  if (is.null(drug) || is.null(feature)) {
    stop("'drug' and 'feature' are required", call. = FALSE)
  }

  res <- analyzeClinicalDrugResponse(
    con, ctrdb,
    drug = drug,
    feature = feature,
    tumor_type = .dromas_param(params, "tumor_type", "all"),
    data_type = .dromas_param(params, "data_type", "all"),
    normalization = .dromas_param_chr(params, "normalization", "none")
  )

  if (is.data.frame(res$meta) && nrow(res$meta) == 1L) {
    res$meta <- as.list(res$meta[1, ])
  }
  if (is.data.frame(res$auc_meta) && nrow(res$auc_meta) == 1L) {
    res$auc_meta <- as.list(res$auc_meta[1, ])
  }

  forest_plot <- plotClinicalAucForest(res)
  cohorts_plot <- plotClinicalCohorts(res)
  roc_plot <- plotClinicalDrugResponseRoc(res)
  format <- .dromas_param_format(params)
  n_cohorts <- nrow(res$data)
  panel_width <- if (n_cohorts == 1L) 6 else 9
  panel_height <- max(5.5, 3.3 * ceiling(n_cohorts / 3) + 1.5)
  res$plots <- list(
    # Tab 1: the pooled evidence (per-cohort AUCs + meta estimate).
    # Tabs 2 and 3 keep distributions and ROC curves within each cohort.
    forest = dromas_to_base64(forest_plot, format = format),
    cohorts = dromas_to_base64(cohorts_plot, format = format,
                              width = panel_width, height = panel_height),
    roc = dromas_to_base64(roc_plot, format = format,
                          width = panel_width, height = panel_height)
  )
  res$plot_data <- list(
    forest = dromas_plot_data(forest_plot),
    cohorts = dromas_plot_data(cohorts_plot),
    roc = dromas_plot_data(roc_plot)
  )
  # sample-level rows back the per-cohort panel; they are not worth shipping
  # over JSON once the figure exists (plot_data carries the plotted subset).
  res$cohort_values <- NULL
  res$status <- "ok"
  res
}

#' GET /api/health handler
#'
#' @param con A read-only DROMAS connection.
#' @param db_path Path of the database behind `con` (for reporting only).
#' @return Runtime status, table count and metric coverage.
#' @export
dromas_api_health <- function(con, db_path = NULL) {
  tables <- .dromas_table_names(con)
  projects <- dromas_project_info(con)
  with_auc <- sum(grepl("_drug_auc$", tables))
  with_ic50 <- sum(grepl("_drug_ic50_log10$", tables))
  list(
    status = "ok",
    database = if (is.null(db_path)) NA_character_ else basename(db_path),
    n_tables = length(tables),
    n_projects = nrow(projects),
    n_projects_auc = with_auc,
    n_projects_log10_ic50 = with_ic50,
    r_version = paste(R.version$major, R.version$minor, sep = "."),
    dromas_version = as.character(utils::packageVersion("DROMAS"))
  )
}

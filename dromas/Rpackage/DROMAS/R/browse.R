# R/browse.R — read-only handlers for browsing data and downloading tables
#
# These handlers back the Browse Data page and the Browse all pickers. They
# reuse the same loaders as the analysis layer so a value shown in the browser
# is the value the statistics would use. No handler mutates the database.
#
# All row collections are returned as lists of lists, which serialize to JSON
# arrays of objects; data.frames would serialize column-wise and break the
# front-end table renderer.

`%||%` <- function(x, y) if (is.null(x)) y else x

#' Convert a data.frame into a list of row lists for JSON output
#'
#' The columns are turned into lists once and the rows are assembled from
#' them. Subsetting the data.frame once per row (`as.list(df[i, ])`) does
#' the same work 20 times over: 983 rows take 0.9 ms here against 20 ms,
#' and every table endpoint goes through this. The result is the same list,
#' element for element, including the names; the row names are not kept,
#' as before. A list column is the one difference, and none of the callers
#' passes one: its cells are given as they are, where the row subset
#' wrapped every cell in a list of one (a cell `c(1, 2)` came out as
#' `list(list(c(1, 2)))`, a missing one as `list(NULL)`).
#' @noRd
.dromas_rows <- function(df) {
  n <- nrow(df)
  names_ <- names(df)
  cols <- lapply(unclass(df), as.list)
  out <- vector("list", n)
  for (i in seq_len(n)) {
    row <- vector("list", length(cols))
    for (j in seq_along(cols)) row[[j]] <- cols[[j]][[i]]
    out[[i]] <- stats::setNames(row, names_)
  }
  out
}

#' Case-insensitive substring filter returning a logical mask
#' @noRd
.dromas_like_filter <- function(values, query) {
  if (is.null(query) || !nzchar(query)) return(rep(TRUE, length(values)))
  grepl(tolower(query), tolower(values), fixed = TRUE)
}

#' Drug response tables that can carry a metric
#'
#' @param con A read-only connection created by [dromas_connect()].
#' @param metric `"auc"` or `"log10_ic50"`.
#' @return A named character vector: names are projects, values are table names.
#' @noRd
.dromas_drug_tables <- function(con, metric) {
  if (!metric %in% c("auc", "log10_ic50")) {
    stop("Unsupported metric: ", metric, " (expected 'auc' or 'log10_ic50')",
         call. = FALSE)
  }
  suffix <- if (identical(metric, "auc")) "_drug_auc" else "_drug_ic50_log10"
  tables <- .dromas_table_names(con)
  hits <- grep(paste0(suffix, "$"), tables, value = TRUE)
  stats::setNames(hits, sub(suffix, "", hits))
}

#' Drug catalog for the Browse all picker
#'
#' Lists drug names present in the response tables, optionally scoped to one
#' project and metric. In the project scope `n_measured` is counted from the
#' loaded values. The global scope reports how many projects measure each drug
#' but does not scan every value (NCI60 alone holds ~55k names).
#'
#' @param con A read-only connection created by [dromas_connect()].
#' @param project Optional project name. `NULL` searches all projects.
#' @param projects Optional character vector of projects to pool. The catalog
#'   then orders drugs by how many of those datasets measure them, which is
#'   what a multi-dataset form should suggest on an empty query. One project is
#'   the same as `project`.
#' @param metric Metric that scopes the catalog (`"auc"` or `"log10_ic50"`),
#'   in both the project and the global scope. A drug measured only under the
#'   other metric is not listed.
#' @param query Case-insensitive substring filter on the drug name.
#' @param limit Maximum number of drugs to return.
#' @param offset Number of matches to skip (for paging).
#' @param sort `"name"` (default) or `"prevalence"`. Prevalence orders one
#'   project's drugs by the number of samples with a measured value, which is
#'   what an empty typeahead should suggest; it has no effect on the global or
#'   pooled scope (already ordered by how many datasets measure the drug) or on
#'   a filtered query.
#' @return A list with `status`, `scope`, `total` and `drugs`.
#' @export
dromas_api_drug_catalog <- function(con, project = NULL, projects = NULL,
                                    metric = "auc",
                                    query = NULL, limit = 100L,
                                    offset = 0L,
                                    sort = c("name", "prevalence")) {
  sort <- match.arg(sort)
  limit <- max(1L, min(500L, as.integer(limit)))
  offset <- max(0L, as.integer(offset))
  if (!is.null(project)) project <- .dromas_project_id(project)
  if (!is.null(projects)) projects <- unique(as.character(projects))
  if (length(projects) == 0L) projects <- NULL
  if (length(projects) == 1L) {
    if (is.null(project)) project <- projects[[1]]
    projects <- NULL
  }
  scope <- list(project = project, projects = projects, metric = metric)
  page_index <- function(total) {
    if (total < 1L) return(integer(0))
    seq.int(offset + 1L, min(total, offset + limit))
  }
  unrestricted <- is.null(query) || !nzchar(query)

  if (!is.null(project)) {
    tables <- .dromas_drug_tables(con, metric)
    if (!project %in% names(tables)) {
      stop("Project '", project, "' has no ", metric, " response table",
           call. = FALSE)
    }
    table <- as.character(DBI::dbQuoteIdentifier(con, tables[[project]]))
    fields <- setdiff(DBI::dbListFields(con, tables[[project]]), "feature_id")
    measured <- paste(sprintf("(%s IS NOT NULL)", vapply(
      fields, function(field) as.character(DBI::dbQuoteIdentifier(con, field)),
      character(1)
    )), collapse = " + ")
    if (identical(sort, "prevalence") && unrestricted) {
      # "Most measured" is the useful meaning of an empty list. Building the
      # non-null count in SQL keeps this to one scan; loading the matrix and
      # ranking in R would move the same cells through R for no reason.
      ids <- DBI::dbGetQuery(
        con,
        sprintf("SELECT feature_id FROM %s ORDER BY (%s) DESC, feature_id",
                table, measured)
      )$feature_id
    } else {
      ids <- DBI::dbGetQuery(
        con, sprintf("SELECT feature_id FROM %s ORDER BY feature_id", table)
      )$feature_id
    }
    ids <- ids[nzchar(ids)]
    matched <- ids[.dromas_like_filter(ids, query)]
    total <- length(matched)
    page <- matched[page_index(total)]
    # Counting one row at a time meant one full matrix load per drug, which
    # dominated this endpoint (50 rows = 50 queries). The counts are columns
    # of the same table, so one aggregate query answers the whole page.
    n_samples <- length(dromas_resolve_samples(con, tables[[project]], NULL))
    counts <- if (length(page)) {
      placeholder <- paste(rep("?", length(page)), collapse = ", ")
      stats::setNames(
        DBI::dbGetQuery(
          con,
          sprintf("SELECT feature_id, (%s) AS n_measured FROM %s WHERE feature_id IN (%s)",
                  measured, table, placeholder),
          params = as.list(page)
        )[, c("feature_id", "n_measured")],
        c("feature_id", "n_measured")
      )
    } else {
      data.frame(feature_id = character(0), n_measured = integer(0))
    }
    measured_by_id <- stats::setNames(counts$n_measured, counts$feature_id)
    drugs <- lapply(page, function(id) {
      list(
        drug = id,
        n_samples = n_samples,
        n_measured = as.integer(measured_by_id[[id]]),
        n_projects = 1L,
        projects = list(project)
      )
    })
    return(list(status = "ok", scope = scope, total = as.integer(total),
                drugs = drugs, has_more = (offset + limit) < total))
  }

  # Global or pooled scope: count distinct tables per drug name directly.  The
  # metric decides which tables count -- a drug measured only as log10 IC50 is
  # not a valid choice while the selected metric is AUC, so the global scope
  # must follow the metric exactly like the project scope does.
  tables <- .dromas_drug_tables(con, metric)
  if (!is.null(projects)) {
    missing <- setdiff(projects, names(tables))
    if (length(missing)) {
      stop("Project(s) ", paste(missing, collapse = ", "), " have no ",
           metric, " response table", call. = FALSE)
    }
    tables <- tables[projects]
  }
  parts <- lapply(unname(tables), function(table) {
    DBI::dbGetQuery(
      con,
      sprintf("SELECT DISTINCT feature_id FROM %s",
              as.character(DBI::dbQuoteIdentifier(con, table)))
    )$feature_id
  })
  names(parts) <- names(tables)
  all_ids <- unlist(parts, use.names = FALSE)
  counts <- table(all_ids)
  hits <- data.frame(
    feature_id = names(counts),
    n_projects = as.integer(counts),
    stringsAsFactors = FALSE
  )
  hits <- hits[order(-hits$n_projects, hits$feature_id), , drop = FALSE]
  hits <- hits[.dromas_like_filter(hits$feature_id, query), , drop = FALSE]
  total <- nrow(hits)
  page <- hits[page_index(total), , drop = FALSE]
  drugs <- lapply(seq_len(nrow(page)), function(i) {
    list(
      drug = page$feature_id[[i]],
      n_projects = as.integer(page$n_projects[[i]]),
      n_samples = NA_integer_,
      n_measured = NA_integer_,
      projects = list()
    )
  })
  list(status = "ok", scope = scope, total = as.integer(total), drugs = drugs,
       has_more = (offset + limit) < total)
}

#' Response of one drug by dataset, with sample annotations
#'
#' Returns one entry per project/metric that measures the drug. Each entry
#' carries per-sample values and annotation columns for filtering and plots.
#' Cross-dataset z-scoring is deliberately not applied: stored values keep
#' their original scale and the caller decides how to compare them.
#'
#' @param con A read-only connection created by [dromas_connect()].
#' @param drug Drug name (`feature_id` of the drug table); matched
#'   case-insensitively and echoed in its stored spelling.
#' @param metric `"auc"`, `"log10_ic50"`, or `NULL` for both.
#' @param projects Optional project names; `NULL` uses every project with the
#'   requested metric.
#' @param tumor_type Tumor type filter, or `"all"`.
#' @param data_type Model type filter (matched against `sample_anno.DataType`),
#'   or `"all"`.
#' @param censor_filter Censoring filter, only for `log10_ic50`.
#' @return A list with `status`, `drug`, `metric`, `datasets` and `n_datasets`.
#' @export
dromas_api_drug_feature <- function(con, drug, metric = NULL, projects = NULL,
                                    tumor_type = "all", data_type = "all",
                                    censor_filter = "all") {
  drug <- as.character(drug)[[1]]
  if (!is.null(projects)) projects <- .dromas_project_id(as.character(projects))
  metrics <- if (is.null(metric)) c("auc", "log10_ic50") else {
    if (!metric %in% c("auc", "log10_ic50")) {
      stop("Unsupported metric: ", metric, " (expected 'auc' or 'log10_ic50')",
           call. = FALSE)
    }
    metric
  }

  anno <- DBI::dbGetQuery(con, paste0(
    "SELECT SampleID, ProjectID, TumorType, MolecularSubtype, DataType, ",
    "Gender, Age, Primary_Metastasis FROM sample_anno"
  ))

  datasets <- list()
  drug_found <- FALSE
  resolved_drug <- NULL
  for (m in metrics) {
    tables <- .dromas_drug_tables(con, m)
    candidates <- if (is.null(projects)) names(tables) else {
      intersect(as.character(projects), names(tables))
    }
    for (project in candidates) {
      table <- tables[[project]]
      exists <- DBI::dbGetQuery(
        con,
        sprintf("SELECT 1 FROM %s WHERE feature_id = ? LIMIT 1",
                as.character(DBI::dbQuoteIdentifier(con, table))),
        params = list(drug)
      )
      canonical <- if (nrow(exists)) drug else {
        .dromas_exact_feature_id(con, table, drug)
      }
      if (is.null(canonical)) next
      if (is.null(resolved_drug)) resolved_drug <- canonical
      drug_found <- TRUE

      x <- tryCatch(
        dromas_load_drug(con, project, canonical, metric = m,
                         censor_filter = censor_filter),
        error = function(e) NULL
      )
      if (is.null(x)) next

      meta <- anno[anno$ProjectID == project, , drop = FALSE]
      meta <- meta[!duplicated(meta$SampleID), , drop = FALSE]
      idx <- match(names(x), meta$SampleID)
      pick <- function(column, default) {
        out <- rep(default, length(x))
        hit <- !is.na(idx)
        out[hit] <- meta[[column]][idx[hit]]
        out[is.na(out)] <- default
        out
      }
      values <- data.frame(
        sample = names(x),
        value = as.numeric(x),
        tumor_type = pick("TumorType", ""),
        subtype = pick("MolecularSubtype", ""),
        model_type = pick("DataType", ""),
        gender = pick("Gender", ""),
        age = as.numeric(pick("Age", NA_real_)),
        stringsAsFactors = FALSE
      )
      if (identical(m, "log10_ic50")) {
        # IC50 values pinned to a detection limit are not measurements. The
        # flag travels with the value so the table, the figure and the CSV
        # can all say which points are bounds instead of drawing them as
        # ordinary observations.
        flags <- attr(x, "censor")
        values$censor <- if (is.null(flags)) {
          rep("", nrow(values))
        } else {
          out <- unname(flags[match(values$sample, names(flags))])
          out[is.na(out)] <- ""
          out
        }
      }
      if (!identical(tumor_type, "all") && nzchar(tumor_type)) {
        values <- values[tolower(values$tumor_type) == tolower(tumor_type), , drop = FALSE]
      }
      if (!identical(data_type, "all") && nzchar(data_type)) {
        values <- values[tolower(values$model_type) == tolower(data_type), , drop = FALSE]
      }
      if (nrow(values) == 0L) next

      info <- dromas_metric_info(m)
      datasets[[length(datasets) + 1L]] <- list(
        project = project,
        metric = m,
        table = table,
        dataset_type = dromas_project_info(con, project)$dataset_type[[1]],
        metric_info = list(name = info$name, unit = info$unit,
                           direction = info$direction),
        n_samples = nrow(values),
        n_measured = sum(!is.na(values$value)),
        values = .dromas_rows(values)
      )
    }
  }
  if (!drug_found) {
    stop("No dataset measures drug '", drug, "' with the requested metric",
         call. = FALSE)
  }
  list(status = "ok", drug = if (is.null(resolved_drug)) drug else resolved_drug,
       metric = if (length(metrics) == 1L) metrics[[1]] else "all",
       datasets = datasets, n_datasets = length(datasets))
}

#' Search an annotation table with paging
#'
#' @param con A read-only connection created by [dromas_connect()].
#' @param kind Either `"samples"` (`sample_anno`) or `"drugs"` (`drug_anno`).
#' @param project Optional project filter.
#' @param tumor_type Tumor type filter for samples.
#' @param query Case-insensitive substring filter across a few text columns.
#' @param limit Maximum rows to return.
#' @param offset Rows to skip.
#' @param order Column to sort by; `NULL` keeps the table's stable default
#'   order. Samples accept `"sample_id"`, `"harmonized_id"`, `"dataset"`,
#'   `"tumor_type"`, `"subtype"`, `"model_type"`, `"gender"`, `"age"`,
#'   `"cohort"`, `"treatment"` and `"response"`; drugs accept
#'   `"drug_name"`, `"dataset"`, `"moa"`, `"targets"`, `"clinical_phase"`
#'   and `"pubchem"`.
#' @param order_dir `"asc"` (default) or `"desc"`. Empty values sort last in
#'   both directions.
#' @return A list with `status`, `kind`, `total` and `rows`.
#' @export
dromas_api_annotations <- function(con, kind = "samples", project = NULL,
                                   tumor_type = NULL, query = NULL,
                                   limit = 100L, offset = 0L,
                                   order = NULL,
                                   order_dir = c("asc", "desc")) {
  kind <- match.arg(kind, c("samples", "drugs"))
  order_dir <- match.arg(order_dir)
  limit <- max(1L, min(1000L, as.integer(limit)))
  offset <- max(0L, as.integer(offset))
  table <- if (identical(kind, "samples")) "sample_anno" else "drug_anno"

  # The sortable columns are named in the API, not copied from a request: a
  # caller cannot put arbitrary SQL into ORDER BY. The default order doubles
  # as the tie-breaker, so a page is stable even when many rows share a key.
  order_map <- if (identical(kind, "samples")) {
    c(sample_id = "SampleID", harmonized_id = "HarmonizedIdentifier",
      dataset = "ProjectID", tumor_type = "TumorType",
      subtype = "MolecularSubtype", model_type = "DataType",
      gender = "Gender", age = "Age", cohort = "PatientID",
      treatment = "CliUsedDrug", response = "Response")
  } else {
    c(drug_name = "DrugName", dataset = "ProjectID", moa = "MOA",
      targets = "Targets", clinical_phase = "Clinical Phase",
      pubchem = "Harmonized ID (Pubchem ID)")
  }
  if (!is.null(order)) {
    order <- as.character(order)[[1]]
    if (!order %in% names(order_map)) {
      stop("'order' must be one of: ", paste(names(order_map), collapse = ", "),
           call. = FALSE)
    }
  }
  default_order <- if (identical(kind, "samples")) {
    c("SampleID", "ProjectID")
  } else {
    c("DrugName", "ProjectID")
  }
  primary <- if (is.null(order)) default_order[[1]] else unname(order_map[[order]])
  # Age is the one numeric sort column in this whitelist; comparing it with
  # '' would force a cast, so only NULL is treated as empty there.
  empty <- if (identical(primary, "Age")) {
    paste0("(", DBI::dbQuoteIdentifier(con, primary), " IS NULL)")
  } else {
    quoted <- DBI::dbQuoteIdentifier(con, primary)
    paste0("(", quoted, " IS NULL OR ", quoted, " = '')")
  }
  collate <- if (identical(primary, "Age")) "" else " COLLATE NOCASE"
  order_terms <- c(
    paste0(empty, " ASC"),
    paste0(DBI::dbQuoteIdentifier(con, primary), collate, " ", toupper(order_dir))
  )
  for (tie in setdiff(default_order, primary)) {
    order_terms <- c(order_terms,
                     paste0(DBI::dbQuoteIdentifier(con, tie), " COLLATE NOCASE ASC"))
  }
  order_sql <- paste0(" ORDER BY ", paste(order_terms, collapse = ", "))

  clauses <- character(0)
  params <- list()
  if (!is.null(project) && nzchar(project)) {
    project <- .dromas_project_id(as.character(project)[[1]])
    clauses <- c(clauses, "ProjectID = ?")
    params <- c(params, list(project))
  }
  if (identical(kind, "samples") && !is.null(tumor_type) &&
      nzchar(tumor_type) && !identical(tumor_type, "all")) {
    clauses <- c(clauses, "TumorType = ?")
    params <- c(params, list(as.character(tumor_type)[[1]]))
  }
  # CTRDB rows carry their facts in the clinical columns: PatientID is the
  # cohort (not a patient), CliUsedDrug the treatment, Response the label.
  # The generic columns (Cellosaurus ID, subtype) are empty for them. The
  # search is a case-insensitive substring match over every text column.
  text_cols <- if (identical(kind, "samples")) {
    c("SampleID", "HarmonizedIdentifier", "TumorType", "MolecularSubtype",
      "PatientID", "CliUsedDrug", "Response")
  } else {
    c("DrugName", "MOA", "Targets")
  }
  if (!is.null(query) && nzchar(query)) {
    like <- paste(vapply(text_cols, function(col) {
      paste0("COALESCE(", as.character(DBI::dbQuoteIdentifier(con, col)), ", '') LIKE ?")
    }, character(1)), collapse = " OR ")
    clauses <- c(clauses, paste0("(", like, ")"))
    needle <- paste0("%", tolower(query), "%")
    params <- c(params, rep(list(needle), length(text_cols)))
  }
  where <- if (length(clauses)) paste0(" WHERE ", paste(clauses, collapse = " AND ")) else ""
  quoted <- as.character(DBI::dbQuoteIdentifier(con, table))

  # DBI rejects a parameterised call when the SQL carries no placeholder
  # ("Query does not require parameters"), which is exactly the unfiltered
  # "All datasets" case, so the params only travel when they exist.
  total <- if (length(params)) {
    DBI::dbGetQuery(
      con, paste0("SELECT COUNT(*) AS n FROM ", quoted, where), params = params
    )$n
  } else {
    DBI::dbGetQuery(con, paste0("SELECT COUNT(*) AS n FROM ", quoted))$n
  }
  page <- if (length(params)) {
    DBI::dbGetQuery(
      con, paste0("SELECT * FROM ", quoted, where, order_sql, " LIMIT ? OFFSET ?"),
      params = c(params, list(limit, offset))
    )
  } else {
    DBI::dbGetQuery(
      con, paste0("SELECT * FROM ", quoted, order_sql, " LIMIT ? OFFSET ?"),
      params = list(limit, offset)
    )
  }
  # The row names its dataset; the label says which one it is. A caller that
  # only knows the library can tell "cmp_broad" from "cmp_sanger".
  if ("ProjectID" %in% names(page)) {
    page$ProjectLabel <- dromas_project_label(page$ProjectID)
  }
  rows <- .dromas_rows(page)
  list(status = "ok", kind = kind, table = table, total = as.integer(total),
       rows = rows, has_more = (offset + limit) < total)
}

#' Feature catalog for the Browse all features picker
#'
#' @param con A read-only connection created by [dromas_connect()].
#' @param project Project name providing the omics matrix.
#' @param feature_type Feature type, e.g. `"mRNA"`.
#' @param query Case-insensitive substring filter.
#' @param limit Maximum number of ids.
#' @param offset Ids to skip.
#' @param sort `"name"` (default) or `"prevalence"`. Prevalence only affects
#'   event types with an empty query: the picker then starts with the events
#'   that occur in the most samples instead of the alphabetically first ids.
#' @return A list with `status`, `total`, `features` and `has_more`.
#' @export
dromas_api_feature_catalog <- function(con, project, feature_type = "mRNA",
                                       query = NULL, limit = 100L,
                                       offset = 0L,
                                       sort = c("name", "prevalence"),
                                       geneset_collection = NULL) {
  sort <- match.arg(sort)
  limit <- max(1L, min(500L, as.integer(limit)))
  offset <- max(0L, as.integer(offset))
  if (identical(feature_type, "pathway")) {
    # Same refusal as the feature search: no pathway features on a dataset
    # whose expression is z-scored.
    .dromas_pathway_mrna_table(con, project)
    collection <- .dromas_geneset_default_if_null(geneset_collection)
    sets <- dromas_geneset_sets(collection, query = query, limit = limit,
                                offset = offset)
    total <- if (nrow(sets)) sets$n_total[[1]] else 0L
    return(list(status = "ok", project = project, feature_type = "pathway",
                table = paste0("geneset:", collection),
                total = as.integer(total), features = as.list(sets$set),
                has_more = (offset + limit) < total))
  }
  event <- feature_type %in% .dromas_event_types
  if (event) {
    table <- dromas_event_table(con, project, feature_type)
    col <- .dromas_event_column(con, table)
  } else {
    table <- dromas_matrix_table(con, project, feature_type)
    col <- "feature_id"
  }
  quoted <- as.character(DBI::dbQuoteIdentifier(con, c(table, col)))
  where <- ""
  params <- list()
  if (!is.null(query) && nzchar(query)) {
    where <- paste0(" WHERE instr(lower(", quoted[[2]], "), ?) > 0")
    params <- list(tolower(query))
  }
  total <- {
    sql <- paste0("SELECT COUNT(DISTINCT ", quoted[[2]], ") AS n FROM ",
                  quoted[[1]], where)
    if (length(params)) DBI::dbGetQuery(con, sql, params = params)$n
    else DBI::dbGetQuery(con, sql)$n
  }
  page <- {
    if (event && identical(sort, "prevalence") && !length(params)) {
      sql <- paste0("SELECT ", quoted[[2]], " AS feature_id FROM ", quoted[[1]],
                    " GROUP BY ", quoted[[2]],
                    " ORDER BY COUNT(DISTINCT samples) DESC, feature_id LIMIT ? OFFSET ?")
      DBI::dbGetQuery(con, sql, params = list(limit, offset))$feature_id
    } else {
      sql <- paste0("SELECT DISTINCT ", quoted[[2]], " AS feature_id FROM ",
                    quoted[[1]], where, " ORDER BY feature_id LIMIT ? OFFSET ?")
      DBI::dbGetQuery(con, sql, params = c(params, list(limit, offset)))$feature_id
    }
  }
  ids <- page[nzchar(page)]
  list(status = "ok", project = project, feature_type = feature_type,
       table = table, total = as.integer(total), features = as.list(ids),
       has_more = (offset + limit) < total)
}

#' Preview the first rows of a physical table
#'
#' Sparse event tables are not matrix-ized; their layout and a short note are
#' returned so the UI can explain why no numeric grid is shown.
#'
#' @param con A read-only connection created by [dromas_connect()].
#' @param project Project name.
#' @param data_type Data type suffix (`"drug_auc"`, `"drug_ic50_log10"`,
#'   `"mRNA"`, ...).
#' @param metric Metric alias accepted for `drug_auc`/`drug_ic50_log10`.
#' @param limit Number of rows to preview.
#' @return A list with `status`, `table`, `layout`, `columns`, `rows` and `note`.
#' @export
dromas_api_table_preview <- function(con, project, data_type,
                                     metric = "auc", limit = 10L) {
  limit <- max(1L, min(200L, as.integer(limit)))
  project <- as.character(project)[[1]]
  if (data_type %in% c("drug", "drug_auc", "drug_ic50_log10")) {
    resolved_metric <- if (identical(data_type, "drug_ic50_log10")) {
      "log10_ic50"
    } else {
      metric
    }
    table <- dromas_resolve_table(con, project, type = "drug",
                                  metric = resolved_metric)
  } else if (data_type %in% c("mutation_gene", "mutation_site", "fusion")) {
    # Sparse event lists cannot go through dromas_matrix_table(); read the
    # physical table directly and disclose its layout to the caller.
    table <- paste0(project, "_", data_type)
    if (!.dromas_table_exists(con, table)) {
      table <- .dromas_feature_type_tables(con, project, data_type)[[1]]
    }
  } else {
    table <- dromas_matrix_table(con, project, data_type)
  }
  layout <- .dromas_table_layout(con, table)
  note <- ""
  if (identical(layout, "sparse")) {
    note <- paste0(table, " stores one (sample, feature) event per row, not a ",
                   "numeric matrix. Browse the raw rows or use the event ",
                   "analysis in Pair analysis.")
  }
  rows <- DBI::dbGetQuery(
    con,
    sprintf("SELECT * FROM %s LIMIT ?",
            as.character(DBI::dbQuoteIdentifier(con, table))),
    params = list(limit)
  )
  list(status = "ok", project = project, table = table, layout = layout,
       columns = names(rows), rows = .dromas_rows(rows), note = note)
}

#' Inventory figures for the Browse Data views
#'
#' One endpoint per whole-library figure. Every figure is a global fact
#' (it does not change with the browse filters), so the front end fetches
#' each once and caches it for the session.
#'
#' @param con A read-only connection created by [dromas_connect()].
#' @param view Which figure: `"matrix"`, `"counts"`, `"sample_overlap"`,
#'   `"drug_overlap"`, `"moa"`, or `"tumor_type"`.
#' @param top Intersections or categories to show, where applicable.
#' @param format Image format: `"png"` (default, shown on the page), `"svg"`
#'   or `"pdf"` (vector downloads).
#' @return A list with `status`, `view`, `format`, `plot` (base64 image) and
#'   `plot_data` (the table the figure was drawn from).
#' @export
dromas_api_inventory_plot <- function(con, view,
                                      top = 15L,
                                      format = "png") {
  format <- .dromas_check_format(format)
  view <- match.arg(view, c("matrix", "counts", "sample_overlap",
                            "drug_overlap", "moa", "tumor_type"))
  sizes <- list(matrix = c(12, 6), counts = c(12, 6),
                sample_overlap = c(12, 6), drug_overlap = c(12, 6),
                moa = c(12, 6), tumor_type = c(12, 5))
  plot <- switch(view,
    matrix = plotInventoryMatrix(con),
    counts = plotInventoryCounts(con),
    sample_overlap = plotSampleOverlap(con, top = top),
    drug_overlap = plotDrugOverlap(con, top = top),
    moa = plotDrugMoa(con, top = top),
    tumor_type = plotInventoryTumorTypes(con)
  )
  size <- sizes[[view]]
  list(status = "ok", view = view, format = format,
       plot = dromas_to_base64(plot, format = format, width = size[[1]],
                               height = size[[2]]),
       plot_data = dromas_plot_data(plot))
}

#' Response distribution figure for the Drug Feature page
#'
#' `view = "datasets"` draws every measuring dataset in one panel; pass
#' `project` to draw just that dataset. The grouped views (`tumor_type`,
#' `subtype`, `gender`, `age`) require a single `project` and share the query
#' parameters with [dromas_api_drug_feature()], so the figure and the table
#' show identical values.
#'
#' @param con A read-only connection created by [dromas_connect()].
#' @param drug,metric,project,tumor_type,data_type Same meaning as in
#'   [dromas_api_drug_feature()].
#' @param view `"datasets"`, `tumor_type`, `subtype`, `gender` or `age`.
#' @param bins Kept for backward compatibility; the age view is a scatter.
#' @param highlight A tumour type to highlight in the `tumor_type` and `age`
#'   views, or `NULL` for no highlight.
#' @param format Image format: `"png"` (default), `"svg"` or `"pdf"`.
#' @return A list with `status`, `view`, `format`, `plot` (base64 image),
#'   `plot_data` (the table the figure was drawn from), `highlight` and
#'   `highlight_options` (the tumour types the figure could highlight).
#' @export
dromas_api_drug_feature_plot <- function(con, drug, metric = "auc",
                                         project = NULL,
                                         tumor_type = "all",
                                         data_type = "all",
                                         view = "datasets",
                                         bins = 4L,
                                         highlight = NULL,
                                         format = "png") {
  format <- .dromas_check_format(format)
  view <- match.arg(view, c("datasets", "tumor_type", "subtype",
                            "gender", "age"))
  feature <- dromas_api_drug_feature(
    con, drug, metric = metric,
    projects = project,
    tumor_type = tumor_type, data_type = data_type
  )
  # The tumour types the figure could highlight: the ones this dataset
  # actually measures. The browser offers exactly this list, so a reader
  # cannot pick a name the server would reject.
  highlight_options <- character(0)
  if (!is.null(project) && length(project) == 1L) {
    values <- .dromas_feature_values(feature)
    values <- values[values$project == project & is.finite(values$value), ,
                     drop = FALSE]
    highlight_options <- sort(unique(values$tumor_type[nzchar(values$tumor_type)]))
  }

  plot <- if (identical(view, "datasets")) {
    plotDrugFeatureDatasets(feature)
  } else {
    if (is.null(project) || length(project) != 1L) {
      stop("view '", view, "' needs exactly one project", call. = FALSE)
    }
    plotDrugFeatureGroups(feature, project, group_by = view, bins = bins,
                          highlight = highlight)
  }
  # The by-tumour-type view has one row per group, so it needs the height.
  height <- if (identical(view, "datasets")) {
    max(5, 0.55 * feature$n_datasets + 2)
  } else if (identical(view, "tumor_type")) {
    max(5.5, 0.42 * length(levels(plot$data$group)) + 2)
  } else {
    5.5
  }
  list(status = "ok", view = view, project = project, format = format,
       n_datasets = feature$n_datasets,
       highlight = highlight,
       highlight_options = highlight_options,
       plot = dromas_to_base64(plot, format = format, width = 9,
                               height = height),
       plot_data = dromas_plot_data(plot))
}

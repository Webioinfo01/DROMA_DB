# droma plumber API
#
# One compute service for both the web page and the MCP adapter. The file is
# also importable: sourcing it returns a `plumber` router and only starts the
# server when run as a script.
#
# Package resolution: when this file runs from a source checkout
# (`<pkg>/inst/api/plumber.R`), the checkout is loaded with pkgload, so both
# the code and the web assets are the files on disk. Only an installed run --
# a deployment, or a released MCP adapter -- uses `library(droma)`, and then
# the freshness check refuses to start against a stale install.
#
# Environment:
#   DROMA_DB    path to droma.sqlite (default: Input/droma.sqlite)
#   DROMA_CTRDB path to ctrdb.sqlite
#   DROMA_PORT  listen port (default 8000)
#   DROMA_HOST  listen address (default 0.0.0.0; a server behind a proxy
#                sets 127.0.0.1 so nothing is reachable but the proxy)
#   DROMA_MATRIX_CACHE_MB  memory the API process may keep for matrices it
#                has read (default 800; 0 turns it off). A long-lived
#                process re-reads the same tables on every screen, and moving
#                a wide table into R is seconds of CPU per request. A pathway
#                screen keeps its score table here too; a pair reads only the
#                pathway rows it names and keeps nothing.
#   DROMA_PATHWAY_DB  path to pathway.sqlite (default: next to the database)

.droma_script_file <- local({
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", args, value = TRUE)
  if (length(file_arg) > 0L) sub("^--file=", "", file_arg[[1]]) else ""
})
if (nzchar(.droma_script_file)) {
  source(file.path(dirname(.droma_script_file), "package-check.R"))
}
.droma_source_root <- if (nzchar(.droma_script_file)) {
  .droma_source_checkout_root(.droma_script_file)
} else {
  ""
}

suppressPackageStartupMessages(library(plumber))

# A UTF-8 locale, pinned before any figure is rendered.
#
# A process started without LANG (systemd, a Docker image, a service
# manager) runs in the C locale, where R marks every string as "unknown"
# encoding. The graphics device then cannot map a non-ASCII character and
# escapes it as "<U+2013>" -- literally drawing that text into the PNG.
# Pinning the locale makes the strings UTF-8 at parse time, so the figure
# carries the character it was given. Labels that must never depend on
# this stay ASCII; this is the second line of defence, not the only one.
.droma_pin_utf8_locale <- function() {
  current <- Sys.getlocale("LC_CTYPE")
  if (!is.na(current) && grepl("UTF-?8", current, ignore.case = TRUE)) {
    return(current)
  }
  for (candidate in c("en_US.UTF-8", "C.UTF-8", "en_GB.UTF-8")) {
    chosen <- suppressWarnings(Sys.setlocale("LC_CTYPE", candidate))
    if (!is.na(chosen) && nzchar(chosen)) {
      message("droma API: LC_CTYPE set to ", chosen,
              " (was ", current, ") so figures render non-ASCII text")
      return(chosen)
    }
  }
  message("droma API: no UTF-8 locale available (LC_CTYPE is ", current,
          "); figure labels must stay ASCII")
  current
}
.droma_pin_utf8_locale()

if (nzchar(.droma_source_root) && requireNamespace("pkgload", quietly = TRUE)) {
  pkgload::load_all(.droma_source_root, quiet = TRUE, export_all = FALSE)
  message("droma API: running the source checkout at ", .droma_source_root,
          " (not the installed package)")
} else {
  suppressPackageStartupMessages(library(droma))
  if (nzchar(.droma_source_root)) {
    message("droma API: pkgload is not installed, so the installed package ",
            "is used; install.packages(\"pkgload\") runs straight from the ",
            "source checkout instead.")
  }
  if (nzchar(.droma_script_file)) .droma_check_api_runtime(.droma_script_file)
}

.find_default_db <- function() {
  env <- Sys.getenv("DROMA_DB", unset = "")
  if (nzchar(env)) return(env)
  candidates <- c(
    file.path(getwd(), "Input", "droma.sqlite"),
    file.path(getwd(), "..", "Input", "droma.sqlite"),
    file.path(getwd(), "..", "..", "Input", "droma.sqlite")
  )
  hit <- candidates[file.exists(candidates)]
  if (length(hit) > 0L) return(normalizePath(hit[[1]]))
  stop("DROMA_DB is not set and Input/droma.sqlite was not found")
}

.find_default_ctrdb <- function(db_path) {
  env <- Sys.getenv("DROMA_CTRDB", unset = "")
  if (nzchar(env)) return(env)
  candidate <- file.path(dirname(db_path), "ctrdb.sqlite")
  if (file.exists(candidate)) candidate else ""
}

.db_path <- .find_default_db()
.ctrdb_path <- .find_default_ctrdb(.db_path)
con <- droma_connect(.db_path)
ctrdb <- if (nzchar(.ctrdb_path) && file.exists(.ctrdb_path)) {
  droma_connect(.ctrdb_path)
} else {
  NULL
}
# Every request of this process re-reads the same wide tables; keep them.
# Keyed by database file (read-only for the process' life), so a rebuilt
# database is picked up by restarting the API, like the package's other caches.
# Top-level code here cannot use bare internal names under
# pkgload::load_all(export_all = FALSE), hence the :::.
.droma_matrix_cache <- droma:::.droma_api_enable_matrix_cache()
if (.droma_matrix_cache$limit < .droma_matrix_cache$requested) {
  message("droma API: memory limited to ",
          round(droma:::.droma_cgroup_memory_limit_bytes() / 1024^2),
          " MB; matrix cache capped at ", .droma_matrix_cache$limit, " MB")
}

.handle <- function(res, expr) {
  tryCatch(
    expr,
    error = function(e) {
      res$status <- if (inherits(e, "droma_task_forbidden")) 403L else
        if (inherits(e, "droma_task_limit")) 429L else
        if (grepl("elapsed time limit", conditionMessage(e), fixed = TRUE)) 504L else 400L
      if (res$status == 429L) res$setHeader("Retry-After", "6")
      list(status = "error", message = conditionMessage(e))
    }
  )
}

.require_ctrdb <- function() {
  if (is.null(ctrdb)) {
    stop("CTRDB is not configured (set DROMA_CTRDB)", call. = FALSE)
  }
  ctrdb
}

# JSON with scalars unboxed and full numeric precision (p-values matter)
.serializer <- function() {
  function(val, req, res, errorHandler) {
    # The web page is served as raw HTML, not as a JSON string.
    if (inherits(val, "droma_html")) {
      res$setHeader("Content-Type", "text/html; charset=utf-8")
      res$body <- as.character(val)
      return(res)
    }
    tryCatch({
      json <- jsonlite::toJSON(val, auto_unbox = TRUE, null = "null",
                               na = "null", digits = NA)
      res$setHeader("Content-Type", "application/json; charset=utf-8")
      res$body <- json
      res
    }, error = function(e) errorHandler(res, e))
  }
}

pr <- plumber::pr()
pr <- plumber::pr_set_serializer(pr, .serializer())

`%||%` <- function(a, b) if (is.null(a)) b else a

# Shared-secret auth. Enabled only when DROMA_API_KEY is set; loopback
# requests are always allowed so the local MCP mode and health checks keep
# working without configuration. A reverse proxy on the same host can
# forward or inject the Authorization header for the web page.
.api_key <- Sys.getenv("DROMA_API_KEY", unset = "")
if (nzchar(.api_key)) {
  pr <- plumber::pr_filter(pr, "auth", function(req, res) {
    # Loopback is decided by the TCP peer address, never by headers: a
    # remote client can forge "Host: 127.0.0.1" and must not get the
    # exemption. REMOTE_ADDR is the socket's source address.
    remote <- tolower(as.character(req$REMOTE_ADDR %||% ""))
    if (remote %in% c("127.0.0.1", "::1", "[::1]", "localhost")) {
      return(forward())
    }
    auth <- req$HTTP_AUTHORIZATION %||% ""
    if (identical(auth, paste("Bearer", .api_key))) return(forward())
    res$status <- 401L
    list(error = "401 unauthorized")
  })
}

pr <- plumber::pr_get(pr, "/api/health", function(res) {
  .handle(res, {
    health <- droma_api_health(con, .db_path)
    health$scheduler <- list(running = as.integer(!is.null(droma:::.droma_tasks_running())),
      waiting = length(droma:::.droma_tasks_queued()),
      queue_max = droma:::.droma_task_queue_capacity(),
      client_max = droma:::.droma_task_client_max(), max_seconds = droma:::.droma_task_max_seconds())
    health
  })
})

pr <- plumber::pr_get(pr, "/api/projects", function(res) {
  .handle(res, droma_api_projects(con, ctrdb = ctrdb))
})

pr <- plumber::pr_get(pr, "/api/drugs",
                      function(res, project = NULL, projects = NULL,
                                metric = "auc", q = NULL,
                                limit = 100, offset = 0, sort = "name") {
  .handle(res, droma_api_drug_catalog(
    con, project = project,
    projects = if (is.null(projects)) NULL else strsplit(projects, ",", fixed = TRUE)[[1]],
    metric = metric, query = q,
    limit = as.integer(limit), offset = as.integer(offset), sort = sort
  ))
})

pr <- plumber::pr_get(pr, "/api/drug_feature",
                      function(res, drug, metric = "auc", project = NULL,
                                tumor_type = "all", data_type = "all") {
  .handle(res, droma_api_drug_feature(
    con, drug, metric = metric,
    projects = if (is.null(project)) NULL else strsplit(project, ",", fixed = TRUE)[[1]],
    tumor_type = tumor_type, data_type = data_type
  ))
})

pr <- plumber::pr_get(pr, "/api/inventory_plot",
                      function(res, view = c("matrix", "counts",
                                             "sample_overlap", "drug_overlap",
                                             "moa", "tumor_type"),
                                top = 15L, format = "png") {
  .handle(res, droma_api_inventory_plot(con, view = view,
                                         top = as.integer(top),
                                         format = format))
})

pr <- plumber::pr_get(pr, "/api/drug_feature_plot",
                      function(res, drug, metric = "auc", project = NULL,
                                tumor_type = "all", data_type = "all",
                                view = c("datasets", "tumor_type", "subtype",
                                         "gender", "age"),
                                bins = 4L, highlight = NULL, format = "png") {
  .handle(res, droma_api_drug_feature_plot(
    con, drug, metric = metric, project = project,
    tumor_type = tumor_type, data_type = data_type, view = view,
    bins = as.integer(bins), highlight = highlight, format = format
  ))
})

pr <- plumber::pr_get(pr, "/api/annotations",
                      function(res, kind = "samples", project = NULL,
                                tumor_type = NULL, q = NULL,
                                limit = 100, offset = 0,
                                order = NULL, order_dir = "asc") {
  .handle(res, droma_api_annotations(
    con, kind = kind, project = project, tumor_type = tumor_type, query = q,
    limit = as.integer(limit), offset = as.integer(offset),
    order = order, order_dir = order_dir
  ))
})

pr <- plumber::pr_get(pr, "/api/table_preview",
                      function(res, project, data_type, metric = "auc",
                                limit = 10) {
  .handle(res, droma_api_table_preview(
    con, project, data_type, metric = metric, limit = as.integer(limit)
  ))
})

pr <- plumber::pr_get(pr, "/api/coverage", function(res) {
  .handle(res, droma_api_coverage(con))
})

pr <- plumber::pr_get(pr, "/api/metrics", function(res, project = "CCLE") {
  .handle(res, droma_api_metrics(con, project))
})

pr <- plumber::pr_get(pr, "/api/feature_catalog",
                      function(res, project, feature_type = "mRNA", q = NULL,
                                limit = 100, offset = 0, sort = "name",
                                geneset_collection = NULL) {
  .handle(res, droma_api_feature_catalog(
    con, project, feature_type = feature_type, query = q,
    limit = as.integer(limit), offset = as.integer(offset), sort = sort,
    geneset_collection = geneset_collection
  ))
})

pr <- plumber::pr_get(pr, "/api/features",
                      function(res, project, type = "mRNA",
                                metric = "auc", q = NULL, limit = 1000,
                                match_response = FALSE, sort = "name",
                                geneset_collection = NULL) {
  .handle(res, droma_api_features(
    con, project, type = type, metric = metric, query = q,
    limit = as.integer(limit),
    match_response = as.logical(match_response),
    sort = sort,
    geneset_collection = geneset_collection
  ))
})

# A POST rather than a GET: a pasted list can be thousands of names long and
# would not fit in a query string.
pr <- plumber::pr_post(pr, "/api/feature_match", function(req, res) {
  .handle(res, {
    params <- jsonlite::fromJSON(req$postBody, simplifyVector = FALSE)
    droma_api_feature_match(con, params)
  })
})

pr <- plumber::pr_get(pr, "/api/tumor_types", function(res, project) {
  .handle(res, droma_api_tumor_types(con, project))
})

pr <- plumber::pr_get(pr, "/api/pair_sides", function(res,
                                                      feature_type = "mRNA",
                                                      metric = "auc") {
  .handle(res, droma_api_pair_sides(con, feature_type, metric))
})

pr <- plumber::pr_get(pr, "/api/pair_selection", function(res, project, omic_project,
                                                          feature_type = "mRNA",
                                                          metric = "auc", drug = "",
                                                          feature = "", tumor_type = "all",
                                                          geneset_collection = NULL) {
  .handle(res, droma_api_pair_selection(
    con, project, omic_project, feature_type, metric, drug, feature, tumor_type,
    geneset_collection = geneset_collection
  ))
})

pr <- plumber::pr_get(pr, "/api/clinical_options", function(res) {
  .handle(res, droma_api_clinical_options(con))
})

pr <- plumber::pr_get(pr, "/api/clinical_features",
                      function(res, drug, tumor_type = "all", q = NULL,
                                limit = 24L, offset = 0) {
  .handle(res, droma_api_clinical_features(
    con, .require_ctrdb(), drug, tumor_type = tumor_type,
    query = q, limit = as.integer(limit), offset = as.integer(offset)
  ))
})

pr <- plumber::pr_post(pr, "/api/pair", function(req, res) {
  .handle(res, {
    params <- jsonlite::fromJSON(req$postBody, simplifyVector = FALSE)
    droma_api_pair(con, params)
  })
})

pr <- plumber::pr_post(pr, "/api/cross", function(req, res) {
  .handle(res, {
    params <- jsonlite::fromJSON(req$postBody, simplifyVector = FALSE)
    droma:::.droma_sync_screen(droma_api_cross(con, params), droma:::.droma_request_client(req))
  })
})

pr <- plumber::pr_post(pr, "/api/batch", function(req, res) {
  .handle(res, {
    params <- jsonlite::fromJSON(req$postBody, simplifyVector = FALSE)
    droma:::.droma_sync_screen(droma_api_batch(con, params), droma:::.droma_request_client(req))
  })
})

pr <- plumber::pr_post(pr, "/api/batch_advanced", function(req, res) {
  .handle(res, {
    params <- jsonlite::fromJSON(req$postBody, simplifyVector = FALSE)
    droma:::.droma_sync_screen(droma_api_batch_advanced(con, params), droma:::.droma_request_client(req))
  })
})

# ---- tasks: a long screen cut into slices ---------------------------------
#
# A screen can run as a task: the process answers the submit at once, runs
# the work one slice at a time on the event loop (later, from httpuv), and
# other requests are served between slices. The synchronous endpoints above
# are unchanged; these are for the page, which wants progress and a stop.
# The backend is droma:::R/tasks.R.

pr <- plumber::pr_post(pr, "/api/tasks", function(req, res) {
  .handle(res, {
    body <- jsonlite::fromJSON(req$postBody, simplifyVector = FALSE)
    kind <- body$kind
    if (!is.character(kind) || length(kind) != 1L || is.na(kind) || !is.list(body$params)) {
      stop("'kind' (advanced, cross or batch) and an object 'params' are required", call. = FALSE)
    }
    # The submit answers at once with the task's id. A screen that has to
    # wait behind others is queued on the server; its status carries the
    # position, which the page and the MCP adapter read while they poll.
    id <- droma:::.droma_task_submit(kind, body$params, con,
      schedule = later::later, client = droma:::.droma_request_client(req))
    c(list(task_id = id), droma:::.droma_task_status(id))
  })
})

pr <- plumber::pr_get(pr, "/api/tasks/<id>", function(id, req, res) {
  .handle(res, {
  droma:::.droma_task_authorize(droma:::.droma_task_get(id), droma:::.droma_task_read_client(req))
  status <- droma:::.droma_task_status(id)
  if (identical(status$status, "missing")) res$status <- 404L
  status
  })
})

pr <- plumber::pr_post(pr, "/api/tasks/<id>/cancel", function(id, req, res) {
  .handle(res, {
  status <- droma:::.droma_task_status(id)
  if (identical(status$status, "missing")) {
    res$status <- 404L
    return(list(status = "missing"))
  }
  body <- if (nzchar(req$postBody %||% "")) jsonlite::fromJSON(req$postBody) else list()
  changed <- droma:::.droma_task_cancel(id, client = droma:::.droma_request_client(req),
                            queued_only = isTRUE(body$queued_only))
  list(status = droma:::.droma_task_status(id)$status, cancel_requested = changed)
  })
})

pr <- plumber::pr_get(pr, "/api/tasks/<id>/result", function(id, req, res,
                                                             plot_data = NULL,
                                                             format = NULL,
                                                             p_threshold = NULL,
                                                             effect_threshold = NULL,
                                                             label_top = NULL,
                                                             labels = NULL,
                                                             use_q = NULL) {
  .handle(res, {
  droma:::.droma_task_authorize(droma:::.droma_task_get(id), droma:::.droma_task_read_client(req))
  status <- droma:::.droma_task_status(id)
  if (identical(status$status, "missing")) {
    res$status <- 404L
    return(list(status = "missing"))
  }
  # Retuning a finished screen: the values only move the thresholds and the
  # labels, so the task answers from the table it kept instead of running
  # again. An empty query value means "not given" (keep what the screen used).
  number_or_null <- function(value) {
    if (is.null(value) || !nzchar(value)) return(NULL)
    as.numeric(value)
  }
  count_or_null <- function(value) {
    number <- number_or_null(value)
    if (is.null(number)) NULL else as.integer(number)
  }
  labels_or_null <- function(value) {
    if (is.null(value) || !nzchar(value)) return(NULL)
    trimws(strsplit(value, ",")[[1]])
  }
  result <- droma:::.droma_task_result(
    id,
    plot_data = !is.null(plot_data) && tolower(plot_data) %in% c("1", "true", "yes"),
    format = format,
    p_threshold = number_or_null(p_threshold),
    effect_threshold = number_or_null(effect_threshold),
    label_top = count_or_null(label_top),
    labels = labels_or_null(labels),
    use_q = if (!is.null(use_q) && nzchar(use_q)) tolower(use_q) %in% c("1", "true")
  )
  if (is.null(result)) {
    res$status <- 409L
    # the status says why there is nothing to hand back yet
    message <- if (identical(status$status, "cancelling")) {
      "The screen is being stopped; what it computed is pooled next"
    } else if (identical(status$status, "cancelled")) {
      status$message %||% "The screen was stopped before a result was available"
    } else if (identical(status$status, "error")) {
      "The screen failed"
    } else {
      "The screen has not finished"
    }
    return(list(status = status$status, message = message))
  }
  result
  })
})

pr <- plumber::pr_post(pr, "/api/clinical", function(req, res) {
  .handle(res, {
    ctrdb_con <- .require_ctrdb()
    params <- jsonlite::fromJSON(req$postBody, simplifyVector = FALSE)
    droma_api_clinical(con, ctrdb_con, params)
  })
})

# ---- gene sets and enrichment ------------------------------------------

pr <- plumber::pr_get(pr, "/api/genesets", function(res, collection = NULL,
                                                    set = NULL, q = NULL,
                                                    limit = 500L,
                                                    offset = 0L) {
  .handle(res, droma_api_genesets(
    collection = collection, set = set, query = q,
    limit = as.integer(limit), offset = as.integer(offset)
  ))
})

pr <- plumber::pr_post(pr, "/api/genesets", function(req, res) {
  .handle(res, {
    params <- jsonlite::fromJSON(req$postBody, simplifyVector = FALSE)
    droma_api_geneset_create(params)
  })
})

pr <- plumber::pr_delete(pr, "/api/genesets", function(res, collection) {
  .handle(res, droma_api_geneset_delete(collection))
})

pr <- plumber::pr_post(pr, "/api/enrich", function(req, res) {
  .handle(res, {
    params <- jsonlite::fromJSON(req$postBody, simplifyVector = FALSE)
    droma:::.droma_sync_screen(droma_api_enrich(con, params), droma:::.droma_request_client(req))
  })
})

# ---- request log -------------------------------------------------------
#
# One line per completed API call, plus any request that failed (a missing
# asset included). Static files bypass plumber's hooks, so a page load does
# not bury the calls that do work. message() writes to stderr, so the line
# lands in the service log next to R's warnings and errors. A failed call
# also carries the serialized body, which is how .handle() surfaces the R
# error message: a 400 in the browser, its cause in the log.
pr <- plumber::pr_hook(pr, "preroute", function(req) {
  req$droma_started <- proc.time()[["elapsed"]]
})
pr <- plumber::pr_hook(pr, "postserialize", function(req, res) {
  status <- as.integer(res$status %||% 200L)
  path <- as.character(req$PATH_INFO %||% "")
  # Health probes are frequent and carry no work; the panel polls them.
  if (status < 400L && (path == "/api/health" ||
                        !startsWith(tolower(path), "/api/"))) {
    return(invisible())
  }
  started <- req$droma_started %||% proc.time()[["elapsed"]]
  ms <- round((proc.time()[["elapsed"]] - started) * 1000)
  query <- sub("^\\?", "", as.character(req$QUERY_STRING %||% ""))
  target <- if (nzchar(query)) {
    paste0(path, "?", substr(query, 1L, 120L))
  } else {
    path
  }
  line <- sprintf("[%s] %s %s -> %d (%d ms)",
                  format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
                  req$REQUEST_METHOD %||% "?", target, status, ms)
  if (status >= 400L) {
    body <- tryCatch(paste(as.character(res$body), collapse = ""),
                     error = function(e) "")
    if (nzchar(body)) line <- paste0(line, " | ", substr(body, 1L, 300L))
  }
  message(line)
})

# ---- web assets --------------------------------------------------------
#
# The page must never mix an old script with a new page. Two rules make
# that automatic:
#
#   1. index.html is served by this script, not by the static mount, and
#      every asset reference gets "?v=<content hash>" rewritten at request
#      time. Editing site.js changes its hash, hence its URL, so the
#      browser downloads the new file instead of reusing the cached one.
#      No manual version bump is needed after an edit.
#   2. The HTML is sent with no-store and the assets with no-cache, so a
#      reload always revalidates them.
#
# DROMA_WEB_DIR points the static files at a source checkout instead of the
# installed package, so a local edit of site.js/site.css is live on the next
# reload without reinstalling the package. Unset (the default, and the only
# option in the container) serves the installed copy.
web_dir <- Sys.getenv("DROMA_WEB_DIR", unset = "")
if (!nzchar(web_dir) || !dir.exists(web_dir)) {
  # a source checkout serves its own inst/web; pkgload's load_all() only shims
  # system.file() inside the package namespace, not for this script
  web_dir <- if (nzchar(.droma_source_root) &&
                 dir.exists(file.path(.droma_source_root, "inst", "web"))) {
    file.path(.droma_source_root, "inst", "web")
  } else {
    system.file("web", package = "droma")
  }
}
if (nzchar(web_dir) && dir.exists(web_dir)) {
  pr <- plumber::pr_get(pr, "/", function(res) {
    html <- paste(readLines(file.path(web_dir, "index.html"), warn = FALSE),
                  collapse = "\n")
    res$setHeader("Cache-Control", "no-store")
    structure(droma_stamp_asset_versions(html, web_dir),
              class = "droma_html")
  })
  pr <- plumber::pr_filter(pr, "freshness", function(req, res) {
    path <- tolower(as.character(req$PATH_INFO %||% ""))
    if (grepl("\\.(css|js|webp|png|svg|woff2?)$", path)) {
      res$setHeader("Cache-Control", "no-cache")
    } else {
      res$setHeader("Cache-Control", "no-store")
    }
    forward()
  })
  pr <- plumber::pr_static(pr, "/", web_dir)
}

if (sys.nframe() == 0L) {
  port <- as.integer(Sys.getenv("DROMA_PORT", unset = "8000"))
  # The catalogues are the same answer for every request of this process, and
  # the slow ones are the gene-set registry (about 5 s cold) and the pair
  # inventory (about 2 s cold). They are built here, before the port is
  # listening, so no request waits behind them and the health check is up only
  # once the process is ready to answer; a catalogue that fails is left cold
  # and reported rather than stopping the process. Only the server warms
  # them: sourcing the file builds the router and starts nothing.
  tryCatch(
    invisible(droma:::.droma_catalogue_warm(con, ctrdb)),
    error = function(e) message("droma API: warm-up failed: ", conditionMessage(e))
  )
  # Pathway scores are read from the precomputed tables and never loaded as
  # a block: a pair reads the rows it names (milliseconds) and a screen keeps
  # its table in the matrix cache like any other matrix. What is worth
  # knowing at start-up is whether those tables would be used at all, since
  # one whose inputs changed falls back to computing on request (seconds to
  # minutes) without a word. The inventory runs the same checks a read runs.
  tryCatch({
    inventory <- droma::droma_pathway_inventory(con)
    usable <- sum(inventory$usable)
    message("droma API: pathway scores: ", usable, " of ", nrow(inventory),
            " precomputed tables usable")
    stale <- inventory[!inventory$usable, , drop = FALSE]
    if (nrow(stale)) {
      print(stale[, c("project", "collection", "reason")], row.names = FALSE)
    }
  }, error = function(e) {
    message("droma API: pathway inventory failed: ", conditionMessage(e))
  })
  plumber::pr_run(pr, host = Sys.getenv("DROMA_HOST", unset = "0.0.0.0"),
                  port = port)
}

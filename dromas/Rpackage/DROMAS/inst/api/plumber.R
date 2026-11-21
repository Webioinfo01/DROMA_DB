# DROMAS plumber API
#
# One compute service for both the web page and the MCP adapter. The file is
# also importable: sourcing it returns a `plumber` router and only starts the
# server when run as a script.
#
# Environment:
#   DROMAS_DB    path to droma.sqlite (default: Input/droma.sqlite or the
#                package snapshot)
#   DROMAS_CTRDB path to ctrdb.sqlite
#   DROMAS_PORT  listen port (default 8000)

suppressPackageStartupMessages({
  library(DROMAS)
  library(plumber)
})

# The API loads the *installed* package, so an outdated install would make
# the newer endpoints fail at request time. Refuse to start instead.
.dromas_script_file <- local({
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", args, value = TRUE)
  if (length(file_arg) > 0L) sub("^--file=", "", file_arg[[1]]) else ""
})
if (nzchar(.dromas_script_file)) {
  source(file.path(dirname(.dromas_script_file), "package-check.R"))
  .dromas_check_api_runtime(.dromas_script_file)
}

.find_default_db <- function() {
  env <- Sys.getenv("DROMAS_DB", unset = "")
  if (nzchar(env)) return(env)
  candidates <- c(
    file.path(getwd(), "Input", "droma.sqlite"),
    file.path(getwd(), "..", "Input", "droma.sqlite"),
    file.path(getwd(), "..", "..", "Input", "droma.sqlite")
  )
  hit <- candidates[file.exists(candidates)]
  if (length(hit) > 0L) return(normalizePath(hit[[1]]))
  stop("DROMAS_DB is not set and Input/droma.sqlite was not found")
}

.find_default_ctrdb <- function(db_path) {
  env <- Sys.getenv("DROMAS_CTRDB", unset = "")
  if (nzchar(env)) return(env)
  candidate <- file.path(dirname(db_path), "ctrdb.sqlite")
  if (file.exists(candidate)) candidate else ""
}

.db_path <- .find_default_db()
.ctrdb_path <- .find_default_ctrdb(.db_path)
con <- dromas_connect(.db_path)
ctrdb <- if (nzchar(.ctrdb_path) && file.exists(.ctrdb_path)) {
  dromas_connect(.ctrdb_path)
} else {
  NULL
}

.handle <- function(res, expr) {
  tryCatch(
    expr,
    error = function(e) {
      res$status <- 400L
      list(status = "error", message = conditionMessage(e))
    }
  )
}

.require_ctrdb <- function() {
  if (is.null(ctrdb)) {
    stop("CTRDB is not configured (set DROMAS_CTRDB)", call. = FALSE)
  }
  ctrdb
}

# JSON with scalars unboxed and full numeric precision (p-values matter)
.serializer <- function() {
  function(val, req, res, errorHandler) {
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

pr <- plumber::pr_get(pr, "/api/health", function(res) {
  .handle(res, dromas_api_health(con, .db_path))
})

pr <- plumber::pr_get(pr, "/api/projects", function(res) {
  .handle(res, dromas_api_projects(con))
})

pr <- plumber::pr_get(pr, "/api/coverage", function(res) {
  .handle(res, dromas_api_coverage(con))
})

pr <- plumber::pr_get(pr, "/api/metrics", function(res, project = "CCLE") {
  .handle(res, dromas_api_metrics(con, project))
})

pr <- plumber::pr_get(pr, "/api/features",
                      function(res, project, type = "mRNA",
                                metric = "auc", q = NULL, limit = 1000,
                                subset = NULL, match_response = FALSE) {
  .handle(res, dromas_api_features(
    con, project, type = type, metric = metric, query = q,
    limit = as.integer(limit), subset = subset,
    match_response = as.logical(match_response)
  ))
})

pr <- plumber::pr_get(pr, "/api/tumor_types", function(res, project) {
  .handle(res, dromas_api_tumor_types(con, project))
})

pr <- plumber::pr_get(pr, "/api/pair_sides", function(res,
                                                      feature_type = "mRNA",
                                                      metric = "auc") {
  .handle(res, dromas_api_pair_sides(con, feature_type, metric))
})

pr <- plumber::pr_get(pr, "/api/pair_selection", function(res, project, omic_project,
                                                          feature_type = "mRNA",
                                                          metric = "auc", drug = "",
                                                          feature = "", tumor_type = "all") {
  .handle(res, dromas_api_pair_selection(
    con, project, omic_project, feature_type, metric, drug, feature, tumor_type
  ))
})

pr <- plumber::pr_get(pr, "/api/clinical_options", function(res) {
  .handle(res, dromas_api_clinical_options(con))
})

pr <- plumber::pr_get(pr, "/api/clinical_features",
                      function(res, drug, tumor_type = "all", q = NULL,
                                limit = 24L) {
  .handle(res, dromas_api_clinical_features(
    con, .require_ctrdb(), drug, tumor_type = tumor_type,
    query = q, limit = as.integer(limit)
  ))
})

pr <- plumber::pr_post(pr, "/api/pair", function(req, res) {
  .handle(res, {
    params <- jsonlite::fromJSON(req$postBody, simplifyVector = FALSE)
    dromas_api_pair(con, params)
  })
})

pr <- plumber::pr_post(pr, "/api/cross", function(req, res) {
  .handle(res, {
    params <- jsonlite::fromJSON(req$postBody, simplifyVector = FALSE)
    dromas_api_cross(con, params)
  })
})

pr <- plumber::pr_post(pr, "/api/batch", function(req, res) {
  .handle(res, {
    params <- jsonlite::fromJSON(req$postBody, simplifyVector = FALSE)
    dromas_api_batch(con, params)
  })
})

pr <- plumber::pr_post(pr, "/api/batch_advanced", function(req, res) {
  .handle(res, {
    params <- jsonlite::fromJSON(req$postBody, simplifyVector = FALSE)
    dromas_api_batch_advanced(con, params)
  })
})

pr <- plumber::pr_post(pr, "/api/clinical", function(req, res) {
  .handle(res, {
    ctrdb_con <- .require_ctrdb()
    params <- jsonlite::fromJSON(req$postBody, simplifyVector = FALSE)
    dromas_api_clinical(con, ctrdb_con, params)
  })
})

web_dir <- system.file("web", package = "DROMAS")
if (nzchar(web_dir) && dir.exists(web_dir)) {
  pr <- plumber::pr_static(pr, "/", web_dir)
}

if (sys.nframe() == 0L) {
  port <- as.integer(Sys.getenv("DROMAS_PORT", unset = "8000"))
  plumber::pr_run(pr, host = "0.0.0.0", port = port)
}

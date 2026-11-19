# DROMAS API — installed package freshness check
#
# The API is started from a source checkout (`Rscript
# dromas/Rpackage/DROMAS/inst/api/plumber.R`) but `library(DROMAS)` loads the
# *installed* package. When the installed copy is older than the source
# tree, the API starts and then fails at request time with
# "could not find function ..." -- the endpoints that the newer source added
# simply do not exist in the installed package.
#
# This file is sourced by plumber.R before the server starts. It is kept
# separate (and free of side effects) so the check can be unit tested
# without opening a database.

#' Exported names declared by a package NAMESPACE file
#'
#' @param namespace_file Path to a `NAMESPACE` file.
#' @return Character vector of exported names, or `character(0)` when the file
#'   does not exist.
#' @noRd
.dromas_namespace_exports <- function(namespace_file) {
  if (!file.exists(namespace_file)) return(character(0))
  lines <- readLines(namespace_file, warn = FALSE)
  exports <- sub("^export\\((.*)\\)\\s*$", "\\1", grep("^export\\(", lines, value = TRUE))
  unique(exports[nzchar(exports)])
}

#' Message describing how an installed package differs from a source tree
#'
#' @param source_exports Character vector of names the source tree exports.
#' @param installed_exports Character vector of names the installed package
#'   exports.
#' @return A single string, or `NULL` when the two agree.
#' @noRd
.dromas_drift_message <- function(source_exports, installed_exports) {
  missing <- setdiff(source_exports, installed_exports)
  if (length(missing) == 0L) return(NULL)
  paste0(
    "The installed DROMAS package is out of date: it is missing ",
    length(missing), " exported function(s) that the source tree provides (",
    paste(utils::head(missing, 8L), collapse = ", "),
    if (length(missing) > 8L) ", ..." else "",
    ").\n",
    "The API loads the installed package, so requests to those endpoints ",
    "would fail with 'could not find function'.\n",
    "Reinstall the package from the source tree:\n",
    "    R CMD INSTALL --no-docs dromas/Rpackage/DROMAS"
  )
}

#' Stop when the installed DROMAS package is older than the source tree
#'
#' @param source_root Root of the DROMAS package source tree (the directory
#'   holding `NAMESPACE`).
#' @return `invisible(TRUE)` when the installed package is current, or when
#'   no source tree is available. Stops with an actionable message otherwise.
#' @noRd
.dromas_check_package_current <- function(source_root) {
  if (is.null(source_root) || !nzchar(source_root)) return(invisible(TRUE))
  namespace_file <- file.path(source_root, "NAMESPACE")
  if (!file.exists(namespace_file)) return(invisible(TRUE))

  source_exports <- .dromas_namespace_exports(namespace_file)
  if (length(source_exports) == 0L) return(invisible(TRUE))

  installed_exports <- tryCatch(
    getNamespaceExports(asNamespace("DROMAS")),
    error = function(e) character(0)
  )
  if (length(installed_exports) == 0L) return(invisible(TRUE))

  message_text <- .dromas_drift_message(source_exports, installed_exports)
  if (!is.null(message_text)) stop(message_text, call. = FALSE)
  invisible(TRUE)
}

#' Locate the DROMAS package source tree that this script belongs to
#'
#' `plumber.R` lives at `<root>/inst/api/plumber.R` in a source checkout and
#' at `<lib>/DROMAS/api/plumber.R` once installed. The package root is the
#' nearest ancestor directory that holds a `NAMESPACE` file.
#'
#' @param script_file Path to the running script.
#' @return The package root path, or `""` when it cannot be determined.
#' @noRd
.dromas_package_root <- function(script_file) {
  if (is.null(script_file) || !nzchar(script_file)) return("")
  dir <- dirname(normalizePath(script_file, winslash = "/", mustWork = FALSE))
  for (i in seq_len(6L)) {
    if (file.exists(file.path(dir, "NAMESPACE"))) return(dir)
    parent <- dirname(dir)
    if (identical(parent, dir)) break
    dir <- parent
  }
  ""
}

#' Check that the running API is not shadowed by an older installed package
#'
#' @param script_file Path to the running script (`plumber.R`).
#' @return `invisible(TRUE)`, or stops with an actionable message.
#' @noRd
.dromas_check_api_runtime <- function(script_file) {
  source_root <- .dromas_package_root(script_file)
  if (!nzchar(source_root)) return(invisible(TRUE))

  installed_root <- tryCatch(
    normalizePath(system.file(package = "DROMAS"), winslash = "/",
                  mustWork = FALSE),
    error = function(e) ""
  )
  # Running the installed copy: the installed package *is* the source tree.
  if (nzchar(installed_root) && identical(installed_root, source_root)) {
    return(invisible(TRUE))
  }
  .dromas_check_package_current(source_root)
}

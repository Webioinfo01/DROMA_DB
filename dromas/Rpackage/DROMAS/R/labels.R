# R/labels.R — the names a dataset is shown under
#
# The library's dataset ids are snake_case and stable (`cmp_broad`), because
# they are also the physical table prefixes (`cmp_broad_mRNA`,
# `cmp_pdo_drug_ic50_log10`). They stay the wire format.
#
# The three CMP datasets are one merged Cell Model Passports RNA-seq release
# split by sequencing centre, though, and a reader has to see which centre a
# dataset came from: Broad = the DepMap batch, Sanger = the in-house RSEM
# batch, PDO = the HCMI organoids. So the id stays and the label is
# "CMP (Broad)", "CMP (Sanger)", "CMP (PDO)".
#
# This file is the only place a label is written down. The web, the API, the
# MCP adapter and the paper's figures all read it from here; none of them
# keeps a copy.

#' Dataset display labels
#'
#' @return A named character vector, dataset id to display label.
#' @noRd
.dromas_project_label_map <- function() {
  c(cmp_broad = "CMP (Broad)",
    cmp_sanger = "CMP (Sanger)",
    cmp_pdo = "CMP (PDO)")
}

#' Display label of a dataset
#'
#' The dataset id is what the library stores and what every API call takes
#' (`cmp_broad`); this is the name to show a reader. The three CMP datasets
#' are one merged Cell Model Passports RNA-seq release split by sequencing
#' centre, so they read `CMP (Broad)`, `CMP (Sanger)` and `CMP (PDO)`. Every
#' other dataset is its own id.
#'
#' @param project Dataset id(s), e.g. `"cmp_broad"`.
#' @return The display label(s). An id without a label of its own comes back
#'   unchanged.
#' @examples
#' dromas_project_label("cmp_broad")
#' dromas_project_label(c("CCLE", "cmp_pdo"))
#' @export
dromas_project_label <- function(project) {
  project <- as.character(project)
  labels <- .dromas_project_label_map()
  out <- unname(labels[project])
  out[is.na(out)] <- project[is.na(out)]
  out
}

#' Every dataset display label
#'
#' The whole map, so a shell can label a dataset without listing the library
#' first.
#'
#' @return A named character vector, dataset id to display label.
#' @examples
#' dromas_project_labels()
#' @export
dromas_project_labels <- function() {
  .dromas_project_label_map()
}

#' Resolve a display label back to the dataset id
#'
#' The API takes either spelling of a dataset name -- the id (`cmp_broad`) or
#' the label (`CMP (Broad)`) -- so a name copied off a figure or a table
#' works as input. The id is what the rest of the package uses.
#'
#' @param project Dataset id(s) or label(s).
#' @return The dataset id(s). Anything that is not a label comes back
#'   unchanged.
#' @noRd
.dromas_project_id <- function(project) {
  project <- as.character(project)
  labels <- .dromas_project_label_map()
  hit <- match(project, unname(labels))
  out <- project
  out[!is.na(hit)] <- names(labels)[hit[!is.na(hit)]]
  out
}

#' Normalise the dataset names in a request body
#'
#' The API takes either spelling of a dataset name -- the id (`cmp_broad`) or
#' the label (`CMP (Broad)`) -- so a request body is resolved to ids once,
#' before anything reads it. Doing it here also keeps the screen endpoints'
#' cache keys independent of the spelling the caller used: the same screen
#' asked for by label and by id is the same screen.
#'
#' @param params A decoded request body.
#' @return The same list, with the dataset fields resolved to ids.
#' @noRd
.dromas_resolve_project_params <- function(params) {
  if (!is.list(params)) return(params)
  for (field in c("project", "projects", "drug_project", "drug_projects",
                  "omic_project", "omic_projects")) {
    if (!field %in% names(params)) next
    value <- params[[field]]
    if (is.null(value) || !is.character(value)) next
    params[[field]] <- .dromas_project_id(value)
  }
  params
}

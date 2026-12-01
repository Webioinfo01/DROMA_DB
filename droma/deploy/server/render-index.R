# Render the installed web entry once per deployment so nginx can serve it
# even while R is computing. Reuse the same content hashes as local plumber.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 1L)
web <- system.file("web", package = "droma", mustWork = TRUE)
html <- paste(readLines(file.path(web, "index.html"), warn = FALSE), collapse = "\n")
html <- droma::droma_stamp_asset_versions(html, web)
writeLines(html, args[[1]], useBytes = TRUE)

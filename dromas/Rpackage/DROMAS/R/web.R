# R/web.R — web asset versioning
#
# The web page references its assets (site.js, site.css, suggestions.js)
# with a query token. When the token is a manual string, an edited file
# keeps the same URL and the browser serves the cached copy -- the page then
# runs old code against new markup. Deriving the token from the file content
# removes the manual step: editing a file changes its URL, so the next
# reload necessarily downloads the new one.
#
# The API (inst/api/plumber.R) serves the page through this helper; nothing
# else in the package depends on it.

#' Rewrite local asset URLs with their content hash
#'
#' Every reference to a local file below `web_dir` that carries a `?v=`
#' query is rewritten to `?v=<content hash>`. Files that do not exist are
#' left untouched, so a reference to a missing asset still fails loudly
#' instead of turning into a silent 404.
#'
#' @param html HTML text.
#' @param web_dir Directory holding the asset files.
#' @return The HTML with the asset URLs stamped.
#' @export
dromas_stamp_asset_versions <- function(html, web_dir) {
  html <- as.character(html)[[1]]
  pattern <- "[A-Za-z0-9_.-]+\\.(css|js|webp|png|svg|woff2?)\\?v=[^\"'&]*"
  hits <- unique(regmatches(html, gregexpr(pattern, html, perl = TRUE))[[1]])
  for (hit in hits) {
    file <- sub("\\?v=.*$", "", hit)
    path <- file.path(web_dir, file)
    if (!file.exists(path)) next
    token <- substr(unname(tools::md5sum(path)), 1L, 12L)
    html <- gsub(hit, paste0(file, "?v=", token), html, fixed = TRUE)
  }
  html
}

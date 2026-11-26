#!/usr/bin/env Rscript
# Print the R half of deploy/server/environment.yml for this library.
#
# The server runs the same R and the same R packages as the machine the paper
# numbers come from, so the version of record is never typed by hand: run this
# where DROMAS is installed (the mac), paste the output under `dependencies:`
# in environment.yml, and set `r-base=` to the same R version.
#
#     Rscript dromas/deploy/server/package-versions.R
#
# It reads the installed library, not a source tree, and needs no database.

ip <- installed.packages()
db <- ip[, c("Package", "Version", "Depends", "Imports", "LinkingTo")]

# Everything the API needs: the package's declared dependencies, plus the two
# packages plumber.R uses that DESCRIPTION only suggests.
seen <- character()
frontier <- c("DROMAS", "plumber", "jsonlite")
while (length(frontier) > 0L) {
  seen <- union(seen, frontier)
  deps <- tools::package_dependencies(
    frontier, db = db, which = c("Depends", "Imports", "LinkingTo"),
    recursive = FALSE
  )
  frontier <- setdiff(unique(unlist(deps)), seen)
}

base <- c("base", "compiler", "datasets", "grDevices", "graphics", "grid",
          "methods", "parallel", "splines", "stats", "stats4", "tcltk",
          "tools", "utils")
# The recommended packages ship with R itself; conda-forge splits them into
# separate packages, so they are listed too and the server library has the
# same set as this one.
recommended <- ip[!is.na(ip[, "Priority"]) & ip[, "Priority"] == "recommended",
                  "Package"]
wanted <- sort(unique(c(setdiff(seen, c(base, "DROMAS")), recommended)))

version <- ip[match(wanted, ip[, "Package"]), "Version"]
# conda writes a CRAN version's hyphen as an underscore: 0.1-3 is 0.1_3.
lines <- sprintf("  - r-%s=%s", tolower(wanted),
                 gsub("-", "_", version, fixed = TRUE))

cat("  - r-base=", as.character(getRversion()), "\n", sep = "")
cat(lines, sep = "\n")
cat("\n")

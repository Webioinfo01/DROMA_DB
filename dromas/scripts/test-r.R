#!/usr/bin/env Rscript
# Run from any directory; an optional regex selects test files by name.
args <- commandArgs(trailingOnly = TRUE)
usage <- paste(
  "Usage: Rscript dromas/scripts/test-r.R [test-file-regex]",
  "Example: Rscript dromas/scripts/test-r.R '^(plot|clinical-plots|cross-grid)$'",
  "Set DROMAS_SLOW_TESTS=1 to include full-scale tests.",
  sep = "\n"
)
if (identical(args, "--help")) {
  cat(usage, "\n")
  quit(status = 0L)
}
if (length(args) > 1L) stop(usage, call. = FALSE)

script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[[1]])
package_dir <- normalizePath(file.path(dirname(script), "..", "Rpackage", "DROMAS"))
filter <- if (length(args)) args[[1]] else NULL

elapsed <- system.time(testthat::test_local(
  package_dir, filter = filter, reporter = "summary", stop_on_failure = TRUE
))[["elapsed"]]
cat(sprintf("\nElapsed: %.1f seconds\n", elapsed))

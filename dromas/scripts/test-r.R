#!/usr/bin/env Rscript
# Run from any directory; an optional regex selects test files by name.
args <- commandArgs(trailingOnly = TRUE)
usage <- paste(
  "Usage: Rscript dromas/scripts/test-r.R [test-file-regex]",
  "Example: Rscript dromas/scripts/test-r.R '^(plot|clinical-plots|cross-grid)$'",
  "Set DROMAS_SLOW_TESTS=1 to include full-scale tests.",
  "Set DROMAS_TEST_WORKERS=<n> to cap the parallel workers (default: one per",
  "file, up to the number of cores); 0 or 1 runs the files in sequence.",
  sep = "\n"
)
if (identical(args, "--help")) {
  cat(usage, "\n")
  quit(status = 0L)
}
if (length(args) > 1L) stop(usage, call. = FALSE)

# A UTF-8 locale, pinned before the package is loaded.
#
# The API pins its locale at boot (inst/api/plumber.R) so a figure carries
# the character it was given. A shell started without LANG (launchd, some
# terminal emulators) runs in the C locale, where R marks every string as
# "unknown" encoding: a test that asserts a Greek delta in a label then sees
# "<U+03b4>" and fails on a correct figure. The same pin here makes the
# test runner agree with the service it tests.
current <- Sys.getlocale("LC_CTYPE")
if (is.na(current) || !grepl("UTF-?8", current, ignore.case = TRUE)) {
  for (candidate in c("en_US.UTF-8", "C.UTF-8", "en_GB.UTF-8")) {
    chosen <- suppressWarnings(Sys.setlocale("LC_CTYPE", candidate))
    if (!is.na(chosen) && nzchar(chosen)) {
      message("test-r: LC_CTYPE set to ", chosen, " (was ", current,
              ") so label tests see UTF-8 text")
      break
    }
  }
}

script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[[1]])
package_dir <- normalizePath(file.path(dirname(script), "..", "Rpackage", "DROMAS"))
filter <- if (length(args)) args[[1]] else NULL

# One R process per test file. The suite is a long run of independent
# database reads: 37 files, each opening its own read-only connection, with
# no state shared between files (the env-var and option changes are made and
# restored inside one file). In sequence that leaves nine of ten cores idle.
# A worker is a separate process that loads the package itself, so a
# Sys.setenv() in test-pathway.R cannot reach test-api.R.
# DROMAS_TEST_WORKERS caps the number of workers (testthat otherwise uses
# one per file up to the number of cores); 0 or 1 runs the files in sequence.
workers <- Sys.getenv("DROMAS_TEST_WORKERS", unset = "")
if (!nzchar(workers)) {
  # testthat's own default is two workers; the suite has 37 independent
  # files on a machine with more cores than that
  n <- min(parallel::detectCores(), 8L)
} else {
  n <- suppressWarnings(as.integer(workers))
  if (is.na(n)) stop("DROMAS_TEST_WORKERS must be an integer, got: ", workers,
                     call. = FALSE)
}
if (n > 1L) {
  Sys.setenv(TESTTHAT_PARALLEL = "TRUE", TESTTHAT_CPUS = as.character(n))
} else {
  Sys.setenv(TESTTHAT_PARALLEL = "FALSE")
}

elapsed <- system.time(testthat::test_local(
  package_dir, filter = filter, reporter = "summary", stop_on_failure = TRUE
))[["elapsed"]]
cat(sprintf("\nElapsed: %.1f seconds\n", elapsed))

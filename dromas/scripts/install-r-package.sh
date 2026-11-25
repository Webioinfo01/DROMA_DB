#!/usr/bin/env bash
# Install the DROMAS R package from this checkout.
#
# The API and the MCP local mode load the *installed* package when they are
# not running from a source tree, and `R CMD INSTALL` is the only step that
# refreshes it. Run this after changing `R/`, `inst/api/` or `inst/web/` when
# you are deploying rather than developing from the checkout.
#
# Usage: dromas/scripts/install-r-package.sh
set -euo pipefail

pkg_root="$(cd "$(dirname "${BASH_SOURCE[0]}")/../Rpackage/DROMAS" && pwd)"

# A .o that pkgload::load_all built (-O0, unoptimised) is silently reused by
# R CMD INSTALL, which only relinks, and the installed library then runs
# about 4x slower than the source (see the note in src/spearman_rows.cpp).
# The test suite leaves one behind on every run.
rm -f "$pkg_root"/src/*.o

echo "Installing DROMAS from $pkg_root"
R CMD INSTALL --no-docs "$pkg_root"

Rscript -e '
suppressPackageStartupMessages(library(DROMAS))
cat("Installed DROMAS", as.character(packageVersion("DROMAS")),
    "at", system.file(package = "DROMAS"), "\n")
'

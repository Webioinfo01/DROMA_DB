test_that("asset URLs carry a content hash", {
  dir <- tempfile("web")
  dir.create(dir)
  on.exit(unlink(dir, recursive = TRUE), add = TRUE)
  writeLines("console.log(1);", file.path(dir, "site.js"))
  writeLines("console.log('tables');", file.path(dir, "tables.js"))
  writeLines("body{}", file.path(dir, "site.css"))

  html <- paste0(
    '<link rel="stylesheet" href="site.css?v=old">',
    '<script src="site.js?v=old" defer></script>',
    '<script src="tables.js?v=old" defer></script>',
    '<script src="missing.js?v=old" defer></script>',
    '<img src="logo.svg?v=old">'
  )
  stamped <- dromas_stamp_asset_versions(html, dir)

  js_hash <- substr(unname(tools::md5sum(file.path(dir, "site.js"))), 1L, 12L)
  tables_hash <- substr(unname(tools::md5sum(file.path(dir, "tables.js"))), 1L, 12L)
  css_hash <- substr(unname(tools::md5sum(file.path(dir, "site.css"))), 1L, 12L)
  expect_true(grepl(paste0("site.js\\?v=", js_hash), stamped))
  expect_true(grepl(paste0("tables.js\\?v=", tables_hash), stamped))
  expect_true(grepl(paste0("site.css\\?v=", css_hash), stamped))
  # The token is the content, not the old manual string.
  expect_false(grepl("site.js?v=old", stamped, fixed = TRUE))
  expect_false(grepl("tables.js?v=old", stamped, fixed = TRUE))
  expect_false(grepl("site.css?v=old", stamped, fixed = TRUE))
  # A missing asset keeps its reference: a silent 404 would hide the typo.
  expect_true(grepl("missing.js?v=old", stamped, fixed = TRUE))
  # A file without a token is left alone (nothing to rewrite).
  plain <- dromas_stamp_asset_versions('<script src="site.js"></script>', dir)
  expect_identical(plain, '<script src="site.js"></script>')
})

test_that("the asset hash changes with the file content", {
  dir <- tempfile("web")
  dir.create(dir)
  on.exit(unlink(dir, recursive = TRUE), add = TRUE)
  path <- file.path(dir, "site.js")
  writeLines("console.log(1);", path)
  html <- '<script src="site.js?v=x"></script>'

  first <- dromas_stamp_asset_versions(html, dir)
  writeLines("console.log(2);", path)
  second <- dromas_stamp_asset_versions(html, dir)

  expect_false(identical(first, second))
})

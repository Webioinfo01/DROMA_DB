test_that("the API script pins a UTF-8 locale before it loads the package", {
  # A process started without LANG (systemd, a Docker image, a service
  # manager) runs in the C locale, where R marks every string literal as
  # "unknown" encoding. The graphics device then cannot map a non-ASCII
  # character and escapes it as "<U+2013>", drawing that literal text into
  # the PNG. The locale has to be set before the package sources are parsed,
  # because a literal is marked with the locale that was active when it was
  # read; setting the locale later leaves the already-parsed strings
  # unmarked.
  script <- system.file("api", "plumber.R", package = "DROMAS")
  expect_true(nzchar(script))
  lines <- readLines(script, warn = FALSE)

  locale_call <- grep("^\\.dromas_pin_utf8_locale\\(\\)\\s*$", lines)
  expect_length(locale_call, 1L)

  # The call has to come before the package is loaded, otherwise the
  # sources are parsed under the C locale and the fix does nothing. Only
  # the real calls count: the file mentions both in its header comment, so
  # a line that starts with "#" is not a call.
  load_line <- grep("load_all\\(|library\\(DROMAS\\)", lines)
  load_line <- load_line[!grepl("^\\s*#", lines[load_line])]
  expect_true(length(load_line) > 0L)
  expect_lt(locale_call, min(load_line))

  # And the helper has to try a UTF-8 locale rather than trust the
  # environment.
  expect_true(any(grepl("en_US.UTF-8", lines, fixed = TRUE)))
  expect_true(any(grepl("Sys.setlocale", lines, fixed = TRUE)))
})

test_that("figure labels that ship through the API are ASCII", {
  # Belt and braces: even with a UTF-8 locale pinned, a label should not
  # depend on it. A non-ASCII character in a title is the one thing that
  # turns into visible mojibake in the browser.
  skip_if_no_db()
  con <- dromas_connect(dromas_test_db())
  on.exit(dromas_disconnect(con), add = TRUE)

  counts <- plotInventoryCounts(con)
  expect_true(all(charToRaw(counts$labels$subtitle) < as.raw(128)))
  expect_true(all(charToRaw(counts$labels$y) < as.raw(128)))
})

test_that("the render path draws a non-ASCII character instead of escaping it", {
  # The render path is the one that turns a character into "<U+XXXX>".
  # It is exercised here with a non-ASCII label on purpose, so the test
  # fails if the device ever stops handling UTF-8 text. The two renders
  # must differ: if the device escaped the character, both would show the
  # same "<U+00B7>" text and the images would be identical.
  skip_if_no_db()
  con <- dromas_connect(dromas_test_db())
  on.exit(dromas_disconnect(con), add = TRUE)

  # The device reads the label with the locale of the process, so the test
  # pins the same locale the API pins. Without it the middot would be
  # escaped in both renders and the images would match.
  old_locale <- Sys.getlocale("LC_CTYPE")
  on.exit(suppressWarnings(Sys.setlocale("LC_CTYPE", old_locale)), add = TRUE)
  skip_if_not(suppressWarnings(Sys.setlocale("LC_CTYPE", "en_US.UTF-8")) != "")

  p <- plotInventoryCounts(con)
  # The middot is written as an escape: a literal one in this file would be
  # parsed under whatever locale the test runs in, which is the very
  # problem this test is about.
  p$labels$subtitle <- "axis break 3,500 to 53,000 \u00b7 middot"
  with_middot <- dromas_to_base64(p, format = "png", width = 4, height = 3)

  p$labels$subtitle <- "axis break 3,500 to 53,000 plain"
  without_middot <- dromas_to_base64(p, format = "png", width = 4, height = 3)

  expect_true(is.character(with_middot))
  expect_gt(nchar(with_middot), 100L)
  expect_false(identical(with_middot, without_middot))
})

test_that("the test runner pins a UTF-8 locale before it loads the package", {
  # The runner is a script in the repository, not part of the package: it
  # lives at dromas/scripts/test-r.R, four levels above tests/testthat/
  # (system.file() cannot reach it).
  runner <- normalizePath(file.path("..", "..", "..", "..", "scripts", "test-r.R"))
  expect_true(file.exists(runner))
  lines <- readLines(runner, warn = FALSE)

  # The pin has to come before testthat::test_local() sources the package,
  # for the same reason the API pins before load_all(): a literal is marked
  # with the locale that was active when it was parsed.
  pin <- grep("Sys.setlocale\\(\"LC_CTYPE\"", lines)
  pin <- pin[!grepl("^\\s*#", lines[pin])]
  expect_length(pin, 1L)
  run <- grep("test_local\\(", lines)
  run <- run[!grepl("^\\s*#", lines[run])]
  expect_true(length(run) > 0L)
  expect_lt(pin, min(run))

  # and it tries a UTF-8 locale rather than trust the environment
  expect_true(any(grepl("en_US.UTF-8", lines, fixed = TRUE)))
})

test_that("the package sources carry no non-ASCII character outside a comment", {
  # A literal delta or minus in a string is parsed under whatever locale
  # R started in. In the C locale it is marked "unknown" and the graphics
  # device draws it as "<U+03b4>". The escapes ("\u03b4", "\u2212") are
  # ASCII in the file and resolve to the character whatever the locale, so
  # every non-ASCII character that reaches a figure is written that way.
  # The API's locale pin is the second line of defence, not this one.
  sources <- list.files(file.path("..", "..", "R"), pattern = "\\.R$",
                        full.names = TRUE)
  expect_gt(length(sources), 0L)
  offenders <- character(0)
  for (f in sources) {
    lines <- readLines(f, warn = FALSE, encoding = "UTF-8")
    code <- lines[!grepl("^\\s*#", lines)]
    hits <- code[grepl("[^ -~]", code)]
    if (length(hits)) {
      offenders <- c(offenders, sprintf("%s: %s", basename(f), hits[[1]]))
    }
  }
  expect_identical(offenders, character(0))

  # and the two formatters are defined once, as escapes
  defs <- unlist(lapply(sources, function(f) {
    lines <- readLines(f, warn = FALSE)
    sub(" <- function.*$", "", grep("^\\.dromas_fmt_(num|p) <- function", lines,
                                    value = TRUE))
  }), use.names = FALSE)
  expect_identical(sort(defs), c(".dromas_fmt_num", ".dromas_fmt_p"))
  expect_identical(.dromas_fmt_num(-0.5), "-0.50" |> sub(pattern = "^-",
                                                         replacement = "\u2212"))
})

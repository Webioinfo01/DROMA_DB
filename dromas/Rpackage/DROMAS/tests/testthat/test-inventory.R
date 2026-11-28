# Inventory figures: coverage matrix, counts, UpSet overlaps, MOA.
# These read the real library so the counts double as anchors: the numbers
# asserted here are quoted on the web pages (5,877 / 2,054 / 845 / 3.4%).

test_that("coverage matrix renders one dot per project x feature type", {
  skip_if_no_db()
  con <- dromas_connect(dromas_test_db())
  on.exit(dromas_disconnect(con))

  p <- plotInventoryMatrix(con)
  cells <- p$data
  expect_true("state" %in% names(cells))
  # CCLE is the widest project: mRNA..proteinms screenable, mutations sparse
  ccle <- cells[cells$project == "CCLE", ]
  expect_true("mRNA" %in% ccle$feature_type[ccle$state == "screenable"])
  expect_true("mutation_gene" %in% ccle$feature_type[ccle$state == "sparse"])
  expect_gt(nrow(cells), 20 * 5)  # >20 projects, >5 feature types

  # the drug response row is back (the paper's coverage figure has one) and
  # every project with response tables carries it as screenable
  expect_true("drug" %in% ccle$feature_type)
  expect_equal(ccle$state[ccle$feature_type == "drug"], "screenable")
  ctrdb <- cells[cells$project == "CTRDB", ]
  expect_equal(ctrdb$state[ctrdb$feature_type == "drug"], "screenable")
  expect_equal(ctrdb$state[ctrdb$feature_type == "mRNA"], "screenable")
  expect_equal(as.character(ccle$label[ccle$feature_type == "drug"]),
               "Drug response")

  # rows are ordered by coverage, rarest first: factor level 1 sits at the
  # bottom, so the covering-project counts decrease along the levels
  coverage <- vapply(levels(cells$label), function(lab) {
    sum(cells$label == lab & cells$state != "none")
  }, integer(1))
  expect_false(is.unsorted(-coverage))

  # dots are coloured by dataset type from the hue-separated palette, not
  # the reference package's four-shade green ramp; every type owns a
  # distinct hue so CellLine and PDO cannot collapse into two greens
  palette <- .dromas_dataset_type_colors()
  expect_equal(length(palette), 5L)
  expect_equal(unname(palette[["PDC"]]), "#3272B8")
  expect_equal(unname(palette[["PDO"]]), "#F6C245")
  expect_equal(unname(palette[["Clinical"]]), "#EE5D6C")
  expect_equal(length(unique(unname(palette))), 5L)

  # the figure carries two dot layers only: collected (filled, coloured) and
  # not collected (faint). Sparse event tables are collected data, so they
  # must appear in the filled layer -- no hollow second-class marker.
  points <- vapply(p$layers, function(l) inherits(l$geom, "GeomPoint"),
                   logical(1))
  expect_equal(sum(points), 2L)
  filled <- p$layers[[2]]$data
  expect_true("mutation_gene" %in% filled$feature_type[filled$project == "CCLE"])
  expect_false(any(filled$state == "none"))
})

test_that("inventory counts disclose the axis break and retain counts", {
  skip_if_no_db()
  con <- dromas_connect(dromas_test_db())
  on.exit(dromas_disconnect(con))

  p <- plotInventoryCounts(con)
  expect_s3_class(p, "ggplot")
  expect_match(p$labels$subtitle, "NCI60")
  expect_match(p$labels$subtitle, "Axis break")
  expect_match(p$labels$subtitle, "drug-dataset entries")
  # The subtitle must be ASCII: a non-ASCII character the graphics device
  # cannot encode is drawn as a literal "<U+XXXX>" into the PNG.
  expect_true(all(charToRaw(p$labels$subtitle) < as.raw(128)))
  exported <- dromas_plot_data(p)
  expect_equal(nrow(exported), 2L * nrow(dromas_project_info(con)))
  expect_true(any(exported$project == "GDSC" & exported$what == "Drug names" & exported$count == 0))
  # The break is needed because NCI60 dwarfs the smaller drug panels.
  nci <- sum(p$data$count[p$data$project == "NCI60" & p$data$what == "Drug names"])
  ccle_drugs <- max(p$data$count[p$data$project == "CCLE" &
                                   p$data$what == "Drug names"], na.rm = TRUE)
  expect_gt(nci / ccle_drugs, 2000)
})

test_that("sample overlap counts shared identities with the coverage API", {
  skip_if_no_db()
  con <- dromas_connect(dromas_test_db())
  on.exit(dromas_disconnect(con))

  membership <- .dromas_sample_membership(con)
  shared <- sum(vapply(membership, length, integer(1)) >= 2L)
  expect_equal(shared, 1629)  # 2026-11-22 anchor, quoted on the Samples page

  coverage <- dromas_api_coverage(con)
  expect_equal(length(membership), coverage$n_samples)  # 5,877
})

test_that("drug overlap keeps only drugs shared across datasets", {
  skip_if_no_db()
  con <- dromas_connect(dromas_test_db())
  on.exit(dromas_disconnect(con))

  stats <- .dromas_drug_overlap_stats(con, min_projects = 2L)
  expect_equal(stats$n_total, 56489)
  # 2026-11-22 anchor: (drug, project) deduplicated, so a project with both
  # AUC and IC50 tables does not inflate the project count (that mistake
  # yields 2,098 -- counting table occurrences, not datasets)
  expect_equal(stats$n_kept, 845)
  expect_match(stats$subtitle, "NCI60")

  p <- plotDrugOverlap(con)
  expect_s3_class(p, "ggplot")
  expect_match(p$patches$annotation$caption, "845")
  expect_equal(dromas_plot_data(p)$count[[1]], 198L)
})

test_that("upset helper orders intersections by size and drops singletons", {
  membership <- list(a = c("P1", "P2"), b = c("P1", "P2"), c = c("P2", "P3"),
                     d = "P1", e = c("P1", "P2", "P3"))
  p <- .dromas_upset(membership[c("a", "b", "c", "e")], top = 3L)
  expect_s3_class(p, "ggplot")
  # Exact intersections exclude identities that also belong to another set.
  bars <- dromas_plot_data(p)
  expect_equal(bars$count[bars$sets == "P1;P2"], 2L)
  expect_equal(bars$count[bars$sets == "P1;P2;P3"], 1L)
  expect_equal(sum(bars$count), 4L)
  expect_true(all(bars$n_sets >= 2L))
})

test_that("upset helper refuses trivial input", {
  expect_error(.dromas_upset(list(a = "P1", b = "P2")), "more than one dataset")
})

test_that("MOA plot discloses its coverage in the subtitle", {
  skip_if_no_db()
  con <- dromas_connect(dromas_test_db())
  on.exit(dromas_disconnect(con))

  p <- plotDrugMoa(con, top = 10L)
  expect_s3_class(p, "ggplot")
  # 607 of 56,487 distinct drug names carry an MOA (2026-11-22 anchor)
  expect_match(p$labels$subtitle, "607 of 56,487 drug names")
  expect_lte(nrow(p$data), 10L)
  # composite mechanisms are split, a drug counts towards each of its parts
  expect_true("EGFR inhibitor" %in% as.character(p$data$moa))
})

test_that("tumor type bubbles count unique samples per type", {
  skip_if_no_db()
  con <- dromas_connect(dromas_test_db())
  on.exit(dromas_disconnect(con))

  p <- plotInventoryTumorTypes(con)
  expect_s3_class(p, "ggplot")
  # 2026-11-23 anchors, deduplicated by Cellosaurus ID: the library holds
  # 5,877 unique samples, 5,027 of which carry a known tumor type
  expect_equal(p$data$n[p$data$tumor_type == "haematopoietic/lymphoid"], 1335)
  expect_equal(p$data$n[p$data$tumor_type == "breast"], 1230)
  expect_equal(sum(p$data$n), 5027L)
  expect_true(all(c("Blood & Lymphatic", "Reproductive - Female", "Other") %in%
                    as.character(p$data$system)))
  # Direct labels carry counts; the download retains the original values.
  repel <- vapply(p$layers, function(l) inherits(l$geom, "GeomTextRepel"),
                  logical(1))
  expect_equal(sum(repel), 0L)
  expect_equal(sum(dromas_plot_data(p)$n), 5027L)
})

test_that("inventory plot endpoint returns base64 PNGs per view", {
  skip_if_no_db()
  con <- dromas_connect(dromas_test_db())
  on.exit(dromas_disconnect(con))

  for (view in c("matrix", "counts", "sample_overlap", "drug_overlap",
                 "moa", "tumor_type")) {
    out <- dromas_api_inventory_plot(con, view = view)
    expect_equal(out$status, "ok")
    expect_match(out$plot, "^[A-Za-z0-9+/=]+$")
  }
  expect_error(dromas_api_inventory_plot(con, view = "nope"), "arg")
})

test_that("drug feature plot endpoint shares query params with the table", {
  skip_if_no_db()
  con <- dromas_connect(dromas_test_db())
  on.exit(dromas_disconnect(con))

  out <- dromas_api_drug_feature_plot(con, "Paclitaxel", metric = "auc",
                                      view = "datasets")
  expect_equal(out$status, "ok")
  expect_equal(out$n_datasets, 14L)  # 2026-11-22 anchor
  expect_match(out$plot, "^[A-Za-z0-9+/=]+$")

  grouped <- dromas_api_drug_feature_plot(con, "Paclitaxel", metric = "auc",
                                          project = "CCLE", view = "gender")
  expect_equal(grouped$project, "CCLE")
  expect_error(dromas_api_drug_feature_plot(con, "Paclitaxel",
                                            view = "gender"),
               "one project")

  # `project` filters the datasets view too; silently dropping it would draw
  # the whole library beside a table that was narrowed to one dataset.
  filtered <- dromas_api_drug_feature_plot(con, "Paclitaxel", metric = "auc",
                                           project = "CCLE", view = "datasets")
  expect_equal(filtered$n_datasets, 1L)
  expect_equal(unique(filtered$plot_data$project), "CCLE")
})

test_that("drug feature plot endpoint offers and accepts a tumour-type highlight", {
  skip_if_no_db()
  con <- dromas_connect(dromas_test_db())
  on.exit(dromas_disconnect(con))

  out <- dromas_api_drug_feature_plot(con, "Bortezomib", metric = "log10_ic50",
                                      project = "CTRP2", view = "tumor_type")
  # the options are the tumour types this dataset measures
  expect_type(out$highlight_options, "character")
  expect_true("haematopoietic/lymphoid cancer" %in% out$highlight_options)
  expect_null(out$highlight)

  # a highlight the dataset measures is accepted and travels back
  hi <- dromas_api_drug_feature_plot(con, "Bortezomib", metric = "log10_ic50",
                                      project = "CTRP2", view = "tumor_type",
                                      highlight = "haematopoietic/lymphoid cancer")
  expect_equal(hi$highlight, "haematopoietic/lymphoid cancer")
  expect_match(hi$plot, "^[A-Za-z0-9+/=]+$")

  # one it does not measure is an error, not a silent no-op
  expect_error(dromas_api_drug_feature_plot(con, "Bortezomib",
                                            metric = "log10_ic50",
                                            project = "CTRP2",
                                            view = "tumor_type",
                                            highlight = "NotATumour"),
               "highlight")
})

test_that("projects response carries per-project response model counts", {
  skip_if_no_db()
  con <- dromas_connect(dromas_test_db())
  on.exit(dromas_disconnect(con))

  projects <- dromas_api_projects(con)$projects
  ccle <- projects[[which(vapply(projects,
                                 function(p) p$project_name == "CCLE",
                                 logical(1)))]]
  expect_gt(ccle$n_response_samples, 0L)
  expect_lte(ccle$n_response_samples, ccle$sample_count)
  # a response-only dataset keeps its full model count
  pdtx <- projects[[which(vapply(projects,
                                 function(p) p$project_name == "PDTXBreast",
                                 logical(1)))]]
  expect_equal(pdtx$n_response_samples, pdtx$sample_count)
})

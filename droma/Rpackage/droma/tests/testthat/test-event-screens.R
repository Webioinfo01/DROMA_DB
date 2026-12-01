event_screen_db <- function(env = parent.frame()) {
  con <- DBI::dbConnect(RSQLite::SQLite(), withr::local_tempfile(.local_envir = env))
  withr::defer(DBI::dbDisconnect(con), envir = env)
  projects <- c("DrugA", "DrugB", "EventA", "EventB")
  drug_samples <- paste0("D", seq_len(11))
  event_samples <- paste0("E", seq_len(9))
  DBI::dbWriteTable(con, "projects", data.frame(
    project_name = projects, dataset_type = "CellLine", sample_count = 11L,
    data_types = c("drug_auc,drug_ic50_log10", "drug_auc", rep("mutation_gene", 2)),
    drug_count = c(2L, 2L, 0L, 0L)
  ))
  # Drugs profile D1..D11; the event lists cover the same models as E1..E9.
  # D10 and D11 are therefore never profiled: they are the excluded group.
  DBI::dbWriteTable(con, "sample_anno", data.frame(
    ProjectID = rep(projects, times = c(11, 11, 9, 9)),
    SampleID = c(drug_samples, drug_samples, event_samples, event_samples),
    HarmonizedIdentifier = c(paste0("S", seq_len(11)), paste0("S", seq_len(11)),
                             paste0("S", seq_len(9)), paste0("S", seq_len(9))),
    AlternateName = "", TumorType = "Lung"
  ))
  drug_table <- function(a, b) {
    data.frame(feature_id = c("Drug One", "Drug Two"),
               as.data.frame(stats::setNames(lapply(seq_along(a), function(i) {
                 c(a[i], b[i])
               }), drug_samples)))
  }
  a <- drug_table(c(.9, .7, .2, .4, .8, .6, NA, .5, .3, .95, .05),
                  c(.1, .1, .6, .3, .7, .9, .2, .8, .2, NA, .5))
  DBI::dbWriteTable(con, "DrugA_drug_auc", a)
  DBI::dbWriteTable(con, "DrugA_drug_ic50_log10", a)
  DBI::dbWriteTable(con, "DrugA_drug_ic50_censor", data.frame(
    drug = "Drug One", cell = drug_samples,
    censor = c("right", rep("none", length(drug_samples) - 1L))
  ))
  DBI::dbWriteTable(con, "DrugB_drug_auc", drug_table(
    c(.7, .8, .3, .5, .4, .4, .2, .9, NA, .3, .6), c(.9, .8, .1, .7, .2, .4, .3, .5, .6, .1, .2)
  ))
  # EventA spells the feature column `features`, EventB `feature_id`: both
  # layouts exist in the library and both must be readable.
  events <- function(samples, ids, col) {
    out <- data.frame(samples = samples, value = ids, stringsAsFactors = FALSE)
    names(out)[2] <- col
    out
  }
  DBI::dbWriteTable(con, "EventA_mutation_gene", events(
    c("E1", "E1", "E3", "E4", "E6", "E1", event_samples, event_samples),
    c(rep("TP53", 5), "Rare", rep("All", 9), rep("Noise", 9)), "features"
  ))
  # A site-like item with three carriers, one of which DrugB cannot measure:
  # testable in DrugA only, so an advanced screen reports it as one study.
  DBI::dbWriteTable(con, "EventA_mutation_gene",
                    data.frame(samples = c("E1", "E2", "E9"),
                               features = rep("Partial", 3)),
                    append = TRUE)
  DBI::dbWriteTable(con, "EventB_mutation_gene", events(
    event_samples, c("tp53", "tp53", "tp53", rep("Other", 5), "tp53"), "feature_id"
  ))
  con
}

test_that("Cross and both single Batch directions agree on event groups", {
  con <- event_screen_db()
  event <- analyzeDrugOmicCross(con, "DrugA", "EventA", feature = "tp53",
                                drug = "drug one", feature_type = "mutation_gene")
  pair <- event$pairs[[1]]
  expect_equal(c(pair$n_event, pair$n_no_event, pair$n_excluded), c(4L, 4L, 2L))
  recorded <- c(.9, .2, .4, .6)
  comparison <- c(.7, .8, .5, .3)
  expect_equal(pair$effect, effsize::cliff.delta(recorded, comparison)$estimate)
  expect_equal(pair$p_value, stats::wilcox.test(recorded, comparison)$p.value)

  for (direction in c("features", "drugs")) {
    screen <- batchScreen(con, direction, "DrugA", "EventA", drug = "Drug One",
                           feature = "tp53", feature_type = "mutation_gene",
                           features = if (direction == "features") c("tp53", "Rare", "missing") else
                             c("drug one", "Drug Two"))
    row <- screen$data[screen$data$feature_id %in% c("TP53", "Drug One"), ]
    expect_equal(row$effect_size, pair$effect)
    expect_equal(row$p_value, pair$p_value)
    expect_equal(c(row$n_event, row$n_no_event), c(4L, 4L))
    expect_equal(screen$data$q_value, p.adjust(screen$data$p_value, "BH"))
    if (direction == "features") expect_identical(screen$feature_match$unmatched, "missing")
  }
})

test_that("event screens count samples the event table never profiled", {
  con <- event_screen_db()
  # fixed drug: the two drug samples outside the event table are excluded
  screen <- batchScreen(con, "features", "DrugA", "EventA", drug = "Drug One",
                        feature_type = "mutation_gene", features = "TP53")
  expect_equal(screen$data$n_excluded, 2L)
  # fixed event: each drug excludes the samples it lacks a measurement for,
  # counted over the whole drug table and not just the matched columns
  screen <- batchScreen(con, "drugs", "DrugA", "EventA", feature = "TP53",
                        feature_type = "mutation_gene")
  expect_equal(screen$data$n_excluded[screen$data$feature_id == "Drug One"], 2L)
  expect_equal(screen$data$n_excluded[screen$data$feature_id == "Drug Two"], 1L)
})

test_that("event drug screens use each drug's finite measured IC50 values", {
  con <- event_screen_db()
  screen <- suppressWarnings(batchScreen(
    con, "drugs", "DrugA", "EventA", feature = "TP53", feature_type = "mutation_gene",
    metric = "log10_ic50", censor_filter = "measured"
  ))
  row <- screen$data[screen$data$feature_id == "Drug One", ]
  expect_equal(c(row$n_event, row$n_no_event), c(3L, 4L))
  expect_equal(row$p_value, stats::wilcox.test(c(.2, .4, .6), c(.7, .8, .5, .3))$p.value)
  row <- screen$data[screen$data$feature_id == "Drug Two", ]
  expect_equal(c(row$n_event, row$n_no_event), c(4L, 5L))
})

test_that("advanced event screens match Cross and pool shared drug samples once", {
  con <- event_screen_db()
  params <- list(drug_projects = c("DrugA", "DrugB"), omic_projects = c("EventA", "EventB"),
                 drug = "Drug One", feature = "TP53", feature_type = "mutation_gene")
  cross <- droma_api_cross(con, params)
  expect_identical(cross$n_combinations, 4L)
  expect_equal(nrow(cross$data), 2L)
  expect_gt(nchar(cross$plots$grid), 1000)
  expect_gt(nchar(cross$plots$forest), 1000)

  for (direction in c("features", "drugs")) {
    request <- c(params, list(direction = direction,
                              features = if (direction == "features") "tp53" else "drug one"))
    screen <- batchScreenAdvanced(con, request)
    expect_equal(nrow(screen$data), 1L)
    expect_equal(sum(screen$studies$used), 2L)
    expect_equal(nrow(screen$overlap), 2L)
    expect_equal(screen$data$effect_size, cross$meta$effect_size)
    expect_equal(screen$data$p_value, cross$meta$p_value)
  }

  id <- droma:::.droma_task_submit("advanced", request, con)
  droma:::.droma_task_run_to_end(id)
  task <- droma:::.droma_task_result(id, effect_threshold = 0.2, plot_data = TRUE)
  expect_equal(task$data, screen$data)
  expect_gt(nchar(task$plots$volcano), 1000)
})

test_that("event screens report sparse groups and recognize both event column names", {
  con <- event_screen_db()
  params <- list(drug_project = "DrugA", omic_project = "EventA", drug = "Drug One",
                 feature_type = "mutation_gene", features = "Rare")
  out <- droma_api_batch(con, params)
  expect_identical(out$status, "ok")
  expect_equal(nrow(out$data), 0L)
  expect_null(out$plots$volcano)

  cross <- droma_api_cross(con, list(drug_projects = "DrugA", omic_projects = "EventA",
                                    drug = "Drug One", feature = "Rare",
                                    feature_type = "mutation_gene"))
  expect_match(cross$skipped$reason, "1 event and 7 no-record samples")
  ids <- droma_api_features(con, "EventA", "mutation_gene", query = "tp53")
  expect_identical(unlist(ids$features), "TP53")
  match <- droma_api_feature_match(con, list(projects = c("EventA", "EventB"),
                                            names = "tp53", feature_type = "mutation_gene"))
  expect_equal(match$names[[1]]$n_datasets, 2L)
})

test_that("event screens allow every matched combination without lowering sample thresholds", {
  con <- event_screen_db()
  params <- list(drug_projects = c("DrugA", "DrugB"),
                 omic_projects = c("EventA", "EventB"),
                 drug = "Drug One", feature = "TP53", feature_type = "mutation_gene",
                 dedup = FALSE)
  cross <- analyzeDrugOmicCross(con, params$drug_projects, params$omic_projects,
                                feature = params$feature, drug = params$drug,
                                feature_type = params$feature_type, dedup = FALSE)
  expect_identical(nrow(cross$data), 4L)
  expect_identical(cross$meta$n_datasets, 4L)
  expect_false(cross$dedup)
  for (direction in c("features", "drugs")) {
    request <- c(params, list(direction = direction,
                             features = if (direction == "features") "TP53" else "Drug One"))
    screen <- batchScreenAdvanced(con, request)
    expect_true(all(screen$studies$used))
    expect_identical(screen$data$n_datasets, 4L)
    expect_equal(screen$data$effect_size, cross$meta$effect_size)
    expect_equal(screen$data$p_value, cross$meta$p_value)
    limited <- batchScreenAdvanced(con, c(request, list(min_samples = 10L)))
    expect_identical(nrow(limited$data), 0L)
  }
})

test_that("event pooling uses the tie-corrected null variance and stays finite", {
  variance <- function(n1, n2, ties = 0) {
    total <- n1 + n2
    (total + 1 - ties / (total * (total - 1))) / (3 * n1 * n2)
  }
  # Equal effects: no between-study variance, so the pooled SE is the
  # inverse-variance sum of the per-study variances.
  st <- data.frame(study = c("A", "B"), effect = c(.4, .4), p = c(.2, .2),
                   n1 = c(4, 10), n2 = c(6, 30), ties = c(0, 24))
  out <- droma_meta_condis(st)
  expect_equal(out$tau2, 0)
  se <- sqrt(1 / (1 / variance(4, 6) + 1 / variance(10, 30, 24)))
  expect_equal(out$ci_upper - out$ci_lower, 2 * qnorm(.975) * se)

  # Two completely separated 3 v 3 studies: the old (1 - delta^2) variance was
  # zero here and the fit produced p = 1e-33. The null variance keeps the
  # weight finite, and 0.005 is the value the stratified test gives.
  sep <- data.frame(study = c("A", "B"), effect = c(1, 1), p = c(.1, .1),
                    n1 = c(3, 3), n2 = c(3, 3))
  out <- droma_meta_condis(sep)
  expect_equal(out$effect_size, 1)
  expect_equal(out$p_value, 2 * pnorm(-1 / sqrt(variance(3, 3) / 2)))
  expect_gt(out$p_value, 1e-3)
})

test_that("advanced screens keep single-dataset items in their own view", {
  con <- event_screen_db()
  # Two response datasets test TP53 twice; Partial is measurable in DrugA only
  # (DrugB has no value for one of its carriers).
  screen <- batchScreenAdvanced(con, list(
    drug_projects = c("DrugA", "DrugB"), omic_projects = "EventA",
    drug = "Drug One", feature_type = "mutation_gene"
  ))
  expect_true("TP53" %in% screen$data$feature_id)
  expect_true(all(screen$data$n_datasets >= 2L))
  expect_identical(screen$single$feature_id, "Partial")
  expect_identical(screen$single$study, "DrugA \u00d7 EventA")
  expect_identical(screen$single$n_datasets, 1L)
  expect_identical(screen$single$method, "single")
  expect_equal(c(screen$single$n_event, screen$single$n_no_event), c(3L, 5L))
  # q comes from one BH pass over the two views, so it does not move with the
  # view the page shows.
  q <- stats::p.adjust(c(screen$data$p_value, screen$single$p_value), "BH")
  names(q) <- c(screen$data$feature_id, screen$single$feature_id)
  expect_equal(screen$data$q_value, unname(q[screen$data$feature_id]))
  expect_equal(screen$single$q_value, unname(q[screen$single$feature_id]))

  # One response dataset and two event datasets: every item rests on the same
  # response samples, so the overlap rule leaves one study each and the whole
  # screen is single-dataset.
  only_single <- batchScreenAdvanced(con, list(
    drug_projects = "DrugA", omic_projects = c("EventA", "EventB"),
    drug = "Drug One", feature_type = "mutation_gene"
  ))
  expect_equal(nrow(only_single$data), 0L)
  expect_setequal(only_single$single$feature_id, c("TP53", "Other", "Partial"))
  api <- droma_api_batch_advanced(con, list(
    drug_projects = "DrugA", omic_projects = c("EventA", "EventB"),
    drug = "Drug One", feature_type = "mutation_gene"
  ))
  expect_identical(api$n_features, 0L)
  expect_identical(api$n_single, 3L)
  expect_equal(nrow(api$single), 3L)
  expect_null(api$plots$volcano)
})

test_that("a feature stored under two spellings is one study, not two", {
  con <- DBI::dbConnect(RSQLite::SQLite(), withr::local_tempfile())
  withr::defer(DBI::dbDisconnect(con))
  samples <- paste0("D", seq_len(10))
  DBI::dbWriteTable(con, "projects", data.frame(
    project_name = c("DrugA", "EventA"), dataset_type = "CellLine",
    sample_count = 10L, data_types = c("drug_auc", "mutation_gene"),
    drug_count = c(1L, 0L)
  ))
  DBI::dbWriteTable(con, "sample_anno", data.frame(
    ProjectID = rep(c("DrugA", "EventA"), each = 10),
    SampleID = rep(samples, 2),
    HarmonizedIdentifier = rep(paste0("S", seq_len(10)), 2),
    AlternateName = "", TumorType = "Lung"
  ))
  drug <- data.frame(feature_id = "Drug One", stringsAsFactors = FALSE)
  for (value in list(c(.9, .7, .6, .2, .3, .4, .5, .1, .8, .35))) {
    for (i in seq_along(samples)) drug[[samples[[i]]]] <- value[[i]]
  }
  DBI::dbWriteTable(con, "DrugA_drug_auc", drug)
  DBI::dbWriteTable(con, "EventA_mutation_gene", data.frame(
    samples = c("D1", "D2", "D3", "D4", "D5", "D6", "D7", "D8", "D9", "D10"),
    features = c("BRCA1", "BRCA1", "BRCA1", "brca1",
                 rep("Other", 6))
  ))
  screen <- batchScreenAdvanced(con, list(
    drug_projects = "DrugA", omic_projects = "EventA",
    drug = "Drug One", feature_type = "mutation_gene"
  ))
  row <- screen$studies[tolower(screen$studies$feature_id) == "brca1", ]
  expect_equal(nrow(row), 1L)
  expect_identical(row$feature_id, "BRCA1")
  expect_equal(c(row$n1, row$n2), c(4L, 6L))
  expect_equal(nrow(screen$single), 2L)
})

test_that("a single-dataset event screen says which group is too small", {
  con <- event_screen_db()
  out <- droma_api_batch(con, list(
    mode = "drugs", drug_project = "DrugA", omic_project = "EventA",
    feature = "Rare", feature_type = "mutation_gene"
  ))
  expect_identical(out$status, "ok")
  expect_equal(nrow(out$data), 0L)
  expect_match(out$reason, "Only 1 recorded and 8 no-record samples")
  expect_match(out$reason, "min_samples = 3 per group")

  features <- droma_api_batch(con, list(
    project = "DrugA", drug_project = "DrugA", omic_project = "EventA",
    drug = "Drug One", feature_type = "mutation_gene", features = "Rare"
  ))
  expect_match(features$reason, "No feature had at least 3 recorded")
})

test_that("event pooling stays defined for complete separation", {
  single <- data.frame(study = "A", effect = 1, p = 0.02, n1 = 3, n2 = 3)
  expect_equal(droma_meta_condis(single)$effect_size, 1)
  expect_equal(droma_meta_condis(single)$p_value, 0.02)
  expect_identical(droma_meta_condis(single)$method, "single")

  perfect <- data.frame(study = c("A", "B"), effect = c(1, 1), p = c(.02, .03),
                        n1 = c(3, 3), n2 = c(3, 3))
  out <- droma_meta_condis(perfect)
  expect_equal(out$effect_size, 1)
  expect_identical(out$n_datasets, 2L)
  expect_identical(out$method, "cliff_delta_random")
  expect_true(is.finite(out$p_value))
  expect_gt(out$ci_lower, 0)
})

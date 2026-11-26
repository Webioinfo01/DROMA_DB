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
  cross <- dromas_api_cross(con, params)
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

  id <- DROMAS:::.dromas_task_submit("advanced", request, con)
  DROMAS:::.dromas_task_run_to_end(id)
  task <- DROMAS:::.dromas_task_result(id, effect_threshold = 0.2, plot_data = TRUE)
  expect_equal(task$data, screen$data)
  expect_gt(nchar(task$plots$volcano), 1000)
})

test_that("event screens report sparse groups and recognize both event column names", {
  con <- event_screen_db()
  params <- list(drug_project = "DrugA", omic_project = "EventA", drug = "Drug One",
                 feature_type = "mutation_gene", features = "Rare")
  out <- dromas_api_batch(con, params)
  expect_identical(out$status, "ok")
  expect_equal(nrow(out$data), 0L)
  expect_null(out$plots$volcano)

  cross <- dromas_api_cross(con, list(drug_projects = "DrugA", omic_projects = "EventA",
                                    drug = "Drug One", feature = "Rare",
                                    feature_type = "mutation_gene"))
  expect_match(cross$skipped$reason, "1 event and 7 no-record samples")
  ids <- dromas_api_features(con, "EventA", "mutation_gene", query = "tp53")
  expect_identical(unlist(ids$features), "TP53")
  match <- dromas_api_feature_match(con, list(projects = c("EventA", "EventB"),
                                            names = "tp53", feature_type = "mutation_gene"))
  expect_equal(match$names[[1]]$n_datasets, 2L)
})

test_that("event pooling stays defined for complete separation", {
  single <- data.frame(study = "A", effect = 1, p = 0.02, n1 = 3, n2 = 3)
  expect_equal(dromas_meta_condis(single)$effect_size, 1)
  expect_equal(dromas_meta_condis(single)$p_value, 0.02)
  expect_identical(dromas_meta_condis(single)$method, "single")

  perfect <- data.frame(study = c("A", "B"), effect = c(1, 1), p = c(.02, .03),
                        n1 = c(3, 3), n2 = c(3, 3))
  out <- dromas_meta_condis(perfect)
  expect_equal(out$effect_size, 1)
  expect_identical(out$n_datasets, 2L)
  expect_identical(out$method, "cliff_delta_random")
  expect_true(is.finite(out$p_value))
  expect_gt(out$ci_lower, 0)
})

test_that("a dataset label is the name a reader knows it by", {
  # The three CMP datasets are one merged Cell Model Passports RNA-seq
  # release split by sequencing centre; the id stays the raw name.
  expect_identical(dromas_project_label("cmp_broad"), "CMP (Broad)")
  expect_identical(dromas_project_label("cmp_sanger"), "CMP (Sanger)")
  expect_identical(dromas_project_label("cmp_pdo"), "CMP (PDO)")
  # Every other dataset is its own name.
  expect_identical(dromas_project_label("CCLE"), "CCLE")
  expect_identical(dromas_project_label(c("CCLE", "cmp_pdo")),
                   c("CCLE", "CMP (PDO)"))
  expect_identical(dromas_project_label(character(0)), character(0))
})

test_that("every label names a dataset the library knows", {
  skip_if_no_db()
  con <- dromas_connect(dromas_test_db())
  on.exit(dromas_disconnect(con), add = TRUE)

  known <- dromas_project_info(con)$project_name
  expect_true(all(names(dromas_project_labels()) %in% known))
  expect_identical(names(dromas_project_labels()),
                   c("cmp_broad", "cmp_sanger", "cmp_pdo"))
})

test_that("a dataset can be named by its label as well as by its id", {
  skip_if_no_db()
  con <- dromas_connect(dromas_test_db())
  on.exit(dromas_disconnect(con), add = TRUE)

  # The label is what the figures and the web show, so it has to work as
  # input too.
  expect_identical(
    dromas_matrix_table(con, "CMP (Broad)", "mRNA"),
    dromas_matrix_table(con, "cmp_broad", "mRNA")
  )
  expect_identical(
    dromas_resolve_table(con, "CMP (PDO)", metric = "log10_ic50"),
    "cmp_pdo_drug_ic50_log10"
  )
  expect_identical(
    dromas_project_info(con, "CMP (Sanger)")$project_name, "cmp_sanger"
  )
  # An unknown name is still an unknown name.
  expect_error(dromas_project_info(con, "CMP (Broadish)"), "Unknown project")
})

test_that("the project inventory carries the label next to the id", {
  skip_if_no_db()
  con <- dromas_connect(dromas_test_db())
  on.exit(dromas_disconnect(con), add = TRUE)

  res <- dromas_api_projects(con)
  rows <- res$projects
  names(rows) <- vapply(rows, function(p) p$project_name, character(1))
  expect_identical(rows[["cmp_broad"]]$project_label, "CMP (Broad)")
  expect_identical(rows[["cmp_pdo"]]$project_label, "CMP (PDO)")
  expect_identical(rows[["CCLE"]]$project_label, "CCLE")
})

test_that("the coverage matrix draws the label and keeps the id", {
  skip_if_no_db()
  con <- dromas_connect(dromas_test_db())
  on.exit(dromas_disconnect(con), add = TRUE)

  plot <- plotInventoryMatrix(con)
  table <- dromas_plot_data(plot)
  expect_true("CMP (Broad)" %in% table$project_label)
  expect_true("cmp_broad" %in% table$project)
})

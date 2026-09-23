library(testthat)
library(tibble)
library(dplyr)

source(file.path("R", "progress_helpers.R"))

test_that("status initialization creates one row per chemical-stage", {
  status_table <- initialize_run_status(
    chemical_keys = c("acetaminophen", "lead_acetate"),
    stages = c("input_validation", "signature_construction"),
    chemical_names = c(
      acetaminophen = "Acetaminophen",
      lead_acetate = "Lead acetate"
    )
  )

  expect_equal(nrow(status_table), 4)
  expect_true(all(status_table$status == "queued"))
  expect_setequal(
    unique(status_table$chemical_key),
    c("acetaminophen", "lead_acetate")
  )
  expect_setequal(
    unique(status_table$stage),
    c("input_validation", "signature_construction")
  )
})

test_that("stage status transitions record timing and messages", {
  status_table <- initialize_run_status(
    chemical_keys = "acetaminophen",
    stages = "input_validation",
    chemical_names = c(
      acetaminophen = "Acetaminophen"
    )
  )

  started <- as.POSIXct("2026-09-16 10:00:00")

  status_table <- update_run_status(
    status_table,
    chemical_key = "acetaminophen",
    stage = "input_validation",
    status = "running",
    message = "Checking input.",
    timestamp = started
  )

  completed <- as.POSIXct("2026-09-16 10:00:05")

  status_table <- update_run_status(
    status_table,
    chemical_key = "acetaminophen",
    stage = "input_validation",
    status = "completed",
    message = "Input accepted.",
    timestamp = completed
  )

  expect_equal(
    status_table$status[[1]],
    "completed"
  )
  expect_equal(
    status_table$message[[1]],
    "Input accepted."
  )
  expect_equal(
    status_table$elapsed_seconds[[1]],
    5
  )
})

test_that("skipped stages count as resolved progress", {
  status_table <- initialize_run_status(
    chemical_keys = "acetaminophen",
    stages = c(
      "input_validation",
      "reference_evidence"
    )
  )

  status_table <- update_run_status(
    status_table,
    chemical_key = "acetaminophen",
    stage = "input_validation",
    status = "completed"
  )

  status_table <- update_run_status(
    status_table,
    chemical_key = "acetaminophen",
    stage = "reference_evidence",
    status = "skipped",
    message = "No CTD input."
  )

  progress <- calculate_overall_progress(status_table)

  expect_equal(progress$total_stages, 2)
  expect_equal(progress$resolved_stages, 2)
  expect_equal(progress$percent_complete, 100)
  expect_equal(progress$completed_chemicals, 1)
})

test_that("run log appends required metadata", {
  run_log <- append_run_log(
    run_log = empty_run_log(),
    run_id = "run_test",
    chemical_key = "acetaminophen",
    chemical_name = "Acetaminophen",
    stage = "signature_construction",
    event = "stage_update",
    status = "completed",
    message = "Signature created.",
    elapsed_seconds = 2.4,
    app_version = "0.5.4"
  )

  expect_equal(nrow(run_log), 1)
  expect_equal(run_log$run_id[[1]], "run_test")
  expect_equal(run_log$chemical_key[[1]], "acetaminophen")
  expect_equal(run_log$status[[1]], "completed")
  expect_equal(run_log$app_version[[1]], "0.5.4")
})
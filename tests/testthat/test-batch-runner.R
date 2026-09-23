library(testthat)
library(tibble)
library(dplyr)

source(file.path("R", "progress_helpers.R"))
source(file.path("R", "batch_runner.R"))

make_mock_inputs <- function() {
  list(
    acetaminophen = list(
      deg = tibble(gene = "TP53"),
      bmd = tibble(gene = "TP53"),
      ctd = tibble(
        chemical = "Aspirin",
        gene = "PTGS1"
      )
    ),
    lead_acetate = list(
      deg = tibble(gene = "NFKB1"),
      bmd = tibble(gene = "NFKB1"),
      ctd = NULL
    )
  )
}

make_mock_stage_functions <- function(
  fail_signature_for = NULL,
  fail_connectivity_for = NULL
) {
  list(
    validate_inputs = function(inputs, options) {
      if (is.null(inputs$deg) || is.null(inputs$bmd)) {
        stop("Required input is missing.")
      }

      invisible(TRUE)
    },

    build_signature = function(inputs, options) {
      if (
        !is.null(fail_signature_for) &&
          identical(inputs$chemical_key, fail_signature_for)
      ) {
        stop("Synthetic signature failure.")
      }

      tibble(
        gene = "TP53",
        BMD = 10,
        logFC = 1.2,
        pvalue = 0.01,
        FDR = 0.02,
        direction = "up",
        rank_score = 2,
        abs_rank_score = 2
      )
    },

    run_connectivity = function(signature, inputs, options) {
      if (
        !is.null(fail_connectivity_for) &&
          identical(inputs$chemical_key, fail_connectivity_for)
      ) {
        stop("Synthetic connectivity service failure.")
      }

      tibble(
        target = "Aspirin",
        similarity = 0.7
      )
    },

    run_pathway = function(signature, inputs, options) {
      list(
        pathway_object = NULL,
        pathway_table = tibble(
          description = "Mock pathway",
          geneid = "TP53"
        )
      )
    },

    parse_reference_evidence = function(ctd, inputs, options) {
      tibble(
        target = "PTGS1",
        chemical = "Aspirin",
        chemical_key = "aspirin",
        reference_count = 1,
        curated_flag = TRUE
      )
    },

    extract_targets = function(
      signature,
      connectivity,
      pathway_table,
      reference_evidence,
      inputs,
      options
    ) {
      list(
        connectivity_compounds = tibble(
          perturbagen = "Aspirin",
          perturbagen_key = "aspirin",
          connectivity_score = 0.7,
          connectivity_fdr = NA_real_
        ),
        connectivity_targets = tibble(
          target = "PTGS1",
          perturbagen = "Aspirin",
          connectivity_score = 0.7
        ),
        pathway_targets = tibble(
          target = "TP53",
          pathway_name = "Mock pathway",
          pathway_fdr = 0.01,
          pathway_pvalue = 0.01
        ),
        reference_evidence = reference_evidence
      )
    },

    score_targets = function(
      signature,
      connectivity_targets,
      pathway_targets,
      reference_evidence,
      inputs,
      options
    ) {
      tibble(
        target = "TP53",
        final_score = 0.9
      )
    }
  )
}

run_mock_batch <- function(
  stage_functions,
  existing_results = list()
) {
  inputs <- make_mock_inputs()

  run_batch_sequentially(
    chemical_keys = c(
      "acetaminophen",
      "lead_acetate"
    ),
    chemical_names = c(
      acetaminophen = "Acetaminophen",
      lead_acetate = "Lead acetate"
    ),
    get_inputs = function(chemical_key) {
      c(
        list(
          chemical_key = chemical_key,
          chemical_name = chemical_key
        ),
        inputs[[chemical_key]]
      )
    },
    stage_functions = stage_functions,
    existing_results = existing_results,
    options = list(),
    app_version = "test",
    cancel_requested = function() FALSE
  )
}

test_that("one chemical failure does not stop later chemicals", {
  output <- run_mock_batch(
    make_mock_stage_functions(
      fail_signature_for = "acetaminophen"
    )
  )

  expect_equal(
    output$results$acetaminophen$overall_status,
    "failed"
  )

  expect_true(
    "signature_construction" %in%
      names(output$results$acetaminophen$errors)
  )

  expect_true(
    output$results$lead_acetate$overall_status %in%
      c("completed", "completed_with_warning")
  )

  lead_signature_status <- output$status_table |>
    filter(
      chemical_key == "lead_acetate",
      stage == "signature_construction"
    ) |>
    pull(status)

  expect_equal(lead_signature_status, "completed")
})

test_that("connectivity failure is isolated and later stages continue", {
  output <- run_mock_batch(
    make_mock_stage_functions(
      fail_connectivity_for = "acetaminophen"
    )
  )

  connectivity_status <- output$status_table |>
    filter(
      chemical_key == "acetaminophen",
      stage == "connectivity_mapping"
    ) |>
    pull(status)

  scoring_status <- output$status_table |>
    filter(
      chemical_key == "acetaminophen",
      stage == "target_scoring"
    ) |>
    pull(status)

  expect_equal(connectivity_status, "failed")
  expect_equal(scoring_status, "completed")

  expect_true(
    output$results$acetaminophen$overall_status %in%
      c("completed_with_warning", "completed")
  )
})

test_that("absent CTD reference evidence is skipped and result is exploratory", {
  output <- run_mock_batch(
    make_mock_stage_functions()
  )

  reference_status <- output$status_table |>
    filter(
      chemical_key == "lead_acetate",
      stage == "reference_evidence"
    ) |>
    pull(status)

  expect_equal(reference_status, "skipped")
  expect_true(output$results$lead_acetate$exploratory)
  expect_equal(
    nrow(output$results$lead_acetate$reference_evidence),
    0
  )
})

test_that("existing completed results are preserved when failed chemicals rerun", {
  completed_result <- empty_chemical_result(
    chemical_key = "acetaminophen",
    chemical_name = "Acetaminophen"
  )

  completed_result$overall_status <- "completed"
  completed_result$signature <- tibble(gene = "PREVIOUS_RESULT")

  existing_results <- list(
    acetaminophen = completed_result
  )

  inputs <- make_mock_inputs()

  rerun_output <- run_batch_sequentially(
    chemical_keys = "lead_acetate",
    chemical_names = c(
      lead_acetate = "Lead acetate"
    ),
    get_inputs = function(chemical_key) {
      c(
        list(
          chemical_key = chemical_key,
          chemical_name = chemical_key
        ),
        inputs[[chemical_key]]
      )
    },
    stage_functions = make_mock_stage_functions(),
    existing_results = existing_results,
    options = list(),
    app_version = "test",
    cancel_requested = function() FALSE
  )

  expect_true(
    "acetaminophen" %in% names(rerun_output$results)
  )

  expect_equal(
    rerun_output$results$acetaminophen$signature$gene[[1]],
    "PREVIOUS_RESULT"
  )

  expect_true(
    "lead_acetate" %in% names(rerun_output$results)
  )
})

test_that("rerunning a previously failed chemical replaces only its result", {
  first_output <- run_mock_batch(
    make_mock_stage_functions(
      fail_signature_for = "acetaminophen"
    )
  )

  expect_equal(
    first_output$results$acetaminophen$overall_status,
    "failed"
  )

  inputs <- make_mock_inputs()

  rerun_output <- run_batch_sequentially(
    chemical_keys = "acetaminophen",
    chemical_names = c(
      acetaminophen = "Acetaminophen"
    ),
    get_inputs = function(chemical_key) {
      c(
        list(
          chemical_key = chemical_key,
          chemical_name = chemical_key
        ),
        inputs[[chemical_key]]
      )
    },
    stage_functions = make_mock_stage_functions(),
    existing_results = first_output$results,
    options = list(),
    app_version = "test",
    cancel_requested = function() FALSE
  )

  expect_true(
    rerun_output$results$acetaminophen$overall_status %in%
      c("completed", "completed_with_warning")
  )

  expect_true(
    "lead_acetate" %in% names(rerun_output$results)
  )
})
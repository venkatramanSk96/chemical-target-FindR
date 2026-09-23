# R/batch_runner.R
# Phase 2 sequential multi-chemical workflow runner.
#
# This runner is intentionally synchronous and sequential. It does not call
# external connectivity services in parallel.

if (!exists("BATCH_STAGES", inherits = TRUE)) {
  progress_helpers_path <- file.path("R", "progress_helpers.R")
  current_env <- environment()

  if (file.exists(progress_helpers_path)) {
    sys.source(progress_helpers_path, envir = current_env)
  }
}

if (!exists("BATCH_STAGES", inherits = TRUE)) {
  stop(
    "Could not load batch progress helpers. Expected R/progress_helpers.R to define BATCH_STAGES."
  )
}

empty_chemical_result <- function(
  chemical_key,
  chemical_name = chemical_key
) {
  list(
    chemical_key = chemical_key,
    chemical_name = chemical_name,
    signature = NULL,
    connectivity = NULL,
    pathway_object = NULL,
    pathway_table = tibble::tibble(),
    connectivity_compounds = tibble::tibble(),
    connectivity_targets = tibble::tibble(),
    pathway_targets = tibble::tibble(),
    reference_evidence = tibble::tibble(),
    scored_targets = tibble::tibble(),
    warnings = character(),
    errors = list(),
    exploratory = FALSE,
    completed_at = as.POSIXct(NA),
    overall_status = "queued"
  )
}

batch_stage_is_optional <- function(stage) {
  stage %in%
    c(
      "connectivity_mapping",
      "pathway_enrichment",
      "reference_evidence",
      "target_extraction",
      "target_scoring",
      "comparative_analysis"
    )
}

run_batch_sequentially <- function(
  chemical_keys,
  chemical_names,
  get_inputs,
  stage_functions,
  options = list(),
  existing_results = list(),
  status_table = NULL,
  run_log = NULL,
  run_id = paste0(
    "run_",
    format(Sys.time(), "%Y%m%d_%H%M%S")
  ),
  app_version = NA_character_,
  on_status_update = NULL,
  on_result_update = NULL,
  cancel_requested = function() FALSE
) {
  required_stage_functions <- c(
    "validate_inputs",
    "build_signature",
    "run_connectivity",
    "run_pathway",
    "parse_reference_evidence",
    "extract_targets",
    "score_targets"
  )

  missing_functions <- setdiff(
    required_stage_functions,
    names(stage_functions)
  )

  if (length(missing_functions) > 0) {
    stop(
      "stage_functions is missing: ",
      paste(missing_functions, collapse = ", ")
    )
  }

  chemical_keys <- unique(as.character(chemical_keys))

  if (length(chemical_keys) == 0) {
    return(list(
      results = existing_results,
      status_table = if (is.null(status_table)) {
        empty_run_status()
      } else {
        status_table
      },
      run_log = if (is.null(run_log)) {
        empty_run_log()
      } else {
        run_log
      },
      cancelled = FALSE
    ))
  }

if (is.null(names(chemical_names))) {
  chemical_names <- stats::setNames(
    as.character(chemical_names),
    chemical_keys
  )
}

# Preserve chemical-key names because later code retrieves names with:
# chemical_names[[chemical_key]].
chemical_names <- chemical_names[chemical_keys]

missing_name <- is.na(chemical_names) | chemical_names == ""

chemical_names[missing_name] <- chemical_keys[missing_name]

chemical_names <- stats::setNames(
  as.character(chemical_names),
  chemical_keys
)

  if (is.null(status_table)) {
    status_table <- initialize_run_status(
      chemical_keys = chemical_keys,
      stages = BATCH_STAGES,
      chemical_names = chemical_names
    )
  }

  if (is.null(run_log)) {
    run_log <- empty_run_log()
  }

  results <- existing_results
  batch_cancelled <- FALSE

  notify_status <- function(
    chemical_key,
    chemical_name,
    stage,
    status,
    message = NULL,
    warning = NULL,
    error_message = NULL
  ) {
    status_table <<- update_run_status(
      status_table = status_table,
      chemical_key = chemical_key,
      stage = stage,
      status = status,
      message = message,
      warning = warning,
      error_message = error_message
    )

    row <- status_table |>
      dplyr::filter(
        chemical_key == !!chemical_key,
        stage == !!stage
      )

    run_log <<- append_run_log(
      run_log = run_log,
      run_id = run_id,
      chemical_key = chemical_key,
      chemical_name = chemical_name,
      stage = stage,
      event = "stage_update",
      status = status,
      message = message,
      warning = warning,
      error = error_message,
      elapsed_seconds = row$elapsed_seconds[[1]],
      app_version = app_version
    )

    if (is.function(on_status_update)) {
      on_status_update(
        status_table = status_table,
        run_log = run_log,
        chemical_key = chemical_key,
        chemical_name = chemical_name,
        stage = stage,
        status = status
      )
    }

    invisible(NULL)
  }

  mark_remaining_stages <- function(
    chemical_key,
    chemical_name,
    stages,
    status,
    message
  ) {
    for (stage in stages) {
      existing_status <- status_table |>
        dplyr::filter(
          chemical_key == !!chemical_key,
          stage == !!stage
        ) |>
        dplyr::pull(status)

      if (
        length(existing_status) == 1 &&
          identical(existing_status, "queued")
      ) {
        notify_status(
          chemical_key = chemical_key,
          chemical_name = chemical_name,
          stage = stage,
          status = status,
          message = message
        )
      }
    }
  }

  for (chemical_key in chemical_keys) {
    chemical_name <- chemical_names[[chemical_key]]

    result <- existing_results[[chemical_key]]

    if (is.null(result)) {
      result <- empty_chemical_result(
        chemical_key = chemical_key,
        chemical_name = chemical_name
      )
    }

    result$chemical_key <- chemical_key
    result$chemical_name <- chemical_name
    result$warnings <- character()
    result$errors <- list()
    result$exploratory <- FALSE
    result$overall_status <- "running"

    inputs <- NULL
    signature_available <- FALSE
    fatal_failure <- FALSE
    cancelled_this_chemical <- FALSE

    # --------------------------------------------------------
    # 1. Input validation
    # --------------------------------------------------------
    notify_status(
      chemical_key,
      chemical_name,
      "input_validation",
      "running",
      "Validating DESeq2 and BMDExpress3 input tables."
    )

    input_result <- tryCatch(
      {
        inputs <- get_inputs(chemical_key)

        stage_functions$validate_inputs(
          inputs = inputs,
          options = options
        )

        TRUE
      },
      warning = function(w) {
        result$warnings <<- c(result$warnings, conditionMessage(w))

        invokeRestart("muffleWarning")
      },
      error = function(e) e
    )

    if (inherits(input_result, "error")) {
      fatal_failure <- TRUE
      result$errors$input_validation <- input_result$message

      notify_status(
        chemical_key,
        chemical_name,
        "input_validation",
        "failed",
        error_message = input_result$message
      )
    } else {
      notify_status(
        chemical_key,
        chemical_name,
        "input_validation",
        "completed"
      )
    }

    # --------------------------------------------------------
    # 2. Signature construction
    # --------------------------------------------------------
    if (!fatal_failure) {
      notify_status(
        chemical_key,
        chemical_name,
        "signature_construction",
        "running",
        "Constructing BMD-filtered DESeq2 signature."
      )

      signature_result <- tryCatch(
        {
          stage_functions$build_signature(
            inputs = inputs,
            options = options
          )
        },
        warning = function(w) {
          result$warnings <<- c(result$warnings, conditionMessage(w))
          invokeRestart("muffleWarning")
        },
        error = function(e) e
      )

      if (inherits(signature_result, "error")) {
        fatal_failure <- TRUE
        result$errors$signature_construction <- signature_result$message

        notify_status(
          chemical_key,
          chemical_name,
          "signature_construction",
          "failed",
          error_message = signature_result$message
        )
      } else if (is.null(signature_result) || nrow(signature_result) == 0) {
        fatal_failure <- TRUE

        result$errors$signature_construction <-
          "Signature construction returned zero usable genes."

        notify_status(
          chemical_key,
          chemical_name,
          "signature_construction",
          "failed",
          error_message = result$errors$signature_construction
        )
      } else {
        result$signature <- signature_result
        signature_available <- TRUE

        notify_status(
          chemical_key,
          chemical_name,
          "signature_construction",
          if (length(result$warnings) > 0) {
            "completed_with_warning"
          } else {
            "completed"
          },
          warning = if (length(result$warnings) > 0) {
            paste(unique(result$warnings), collapse = " | ")
          } else {
            NULL
          }
        )
      }
    } else {
      notify_status(
        chemical_key,
        chemical_name,
        "signature_construction",
        "skipped",
        "Skipped because input validation failed."
      )
    }

    # --------------------------------------------------------
    # Cancel only between stages. Do not interrupt active calls.
    # --------------------------------------------------------
    if (!fatal_failure && isTRUE(cancel_requested())) {
      cancelled_this_chemical <- TRUE
      batch_cancelled <- TRUE
    }

    # --------------------------------------------------------
    # 3. Connectivity mapping: optional/nonfatal
    # --------------------------------------------------------
    if (fatal_failure) {
      notify_status(
        chemical_key,
        chemical_name,
        "connectivity_mapping",
        "skipped",
        "Skipped because no usable signature was available."
      )
    } else if (cancelled_this_chemical) {
      notify_status(
        chemical_key,
        chemical_name,
        "connectivity_mapping",
        "cancelled",
        "Cancelled after the preceding completed stage."
      )
    } else if (isTRUE(options$skip_connectivity)) {
      notify_status(
        chemical_key,
        chemical_name,
        "connectivity_mapping",
        "skipped",
        "Connectivity mapping was disabled for this batch."
      )
    } else {
      notify_status(
        chemical_key,
        chemical_name,
        "connectivity_mapping",
        "running",
        "Running sequential drugfindR connectivity mapping."
      )

      connectivity_result <- tryCatch(
        {
          stage_functions$run_connectivity(
            signature = result$signature,
            inputs = inputs,
            options = options
          )
        },
        warning = function(w) {
          result$warnings <<- c(result$warnings, conditionMessage(w))
          invokeRestart("muffleWarning")
        },
        error = function(e) e
      )

      if (inherits(connectivity_result, "error")) {
        result$errors$connectivity_mapping <- connectivity_result$message

        notify_status(
          chemical_key,
          chemical_name,
          "connectivity_mapping",
          "failed",
          error_message = connectivity_result$message
        )
      } else if (
        is.null(connectivity_result) ||
          nrow(connectivity_result) == 0
      ) {
        notify_status(
          chemical_key,
          chemical_name,
          "connectivity_mapping",
          "completed_with_warning",
          warning = "Connectivity mapping returned no positive hits."
        )
      } else {
        result$connectivity <- connectivity_result

        notify_status(
          chemical_key,
          chemical_name,
          "connectivity_mapping",
          "completed"
        )
      }
    }

    if (
      !fatal_failure && !cancelled_this_chemical && isTRUE(cancel_requested())
    ) {
      cancelled_this_chemical <- TRUE
      batch_cancelled <- TRUE
    }

    # --------------------------------------------------------
    # 4. Pathway enrichment: optional/nonfatal
    # --------------------------------------------------------
    if (fatal_failure) {
      notify_status(
        chemical_key,
        chemical_name,
        "pathway_enrichment",
        "skipped",
        "Skipped because no usable signature was available."
      )
    } else if (cancelled_this_chemical) {
      notify_status(
        chemical_key,
        chemical_name,
        "pathway_enrichment",
        "cancelled",
        "Cancelled after the preceding completed stage."
      )
    } else if (isTRUE(options$skip_pathway)) {
      notify_status(
        chemical_key,
        chemical_name,
        "pathway_enrichment",
        "skipped",
        "Pathway enrichment was disabled for this batch."
      )
    } else {
      notify_status(
        chemical_key,
        chemical_name,
        "pathway_enrichment",
        "running",
        "Running pathway enrichment."
      )

      pathway_result <- tryCatch(
        {
          stage_functions$run_pathway(
            signature = result$signature,
            inputs = inputs,
            options = options
          )
        },
        warning = function(w) {
          result$warnings <<- c(result$warnings, conditionMessage(w))
          invokeRestart("muffleWarning")
        },
        error = function(e) e
      )

      if (inherits(pathway_result, "error")) {
        result$errors$pathway_enrichment <- pathway_result$message

        notify_status(
          chemical_key,
          chemical_name,
          "pathway_enrichment",
          "failed",
          error_message = pathway_result$message
        )
      } else {
        result$pathway_object <- pathway_result$pathway_object
        result$pathway_table <- pathway_result$pathway_table

        notify_status(
          chemical_key,
          chemical_name,
          "pathway_enrichment",
          "completed"
        )
      }
    }

    if (
      !fatal_failure && !cancelled_this_chemical && isTRUE(cancel_requested())
    ) {
      cancelled_this_chemical <- TRUE
      batch_cancelled <- TRUE
    }

    # --------------------------------------------------------
    # 5. Optional CTD/reference evidence
    # --------------------------------------------------------
    has_ctd <- !is.null(inputs) &&
      !is.null(inputs$ctd) &&
      nrow(inputs$ctd) > 0

    if (fatal_failure) {
      notify_status(
        chemical_key,
        chemical_name,
        "reference_evidence",
        "skipped",
        "Skipped because no usable signature was available."
      )
    } else if (cancelled_this_chemical) {
      notify_status(
        chemical_key,
        chemical_name,
        "reference_evidence",
        "cancelled",
        "Cancelled after the preceding completed stage."
      )
    } else if (!has_ctd) {
      result$reference_evidence <- tibble::tibble()
      result$exploratory <- TRUE

      notify_status(
        chemical_key,
        chemical_name,
        "reference_evidence",
        "skipped",
        "No CTD reference-evidence table is available; result is exploratory."
      )
    } else {
      notify_status(
        chemical_key,
        chemical_name,
        "reference_evidence",
        "running",
        "Parsing CTD reference evidence."
      )

      reference_result <- tryCatch(
        {
          stage_functions$parse_reference_evidence(
            ctd = inputs$ctd,
            inputs = inputs,
            options = options
          )
        },
        warning = function(w) {
          result$warnings <<- c(result$warnings, conditionMessage(w))
          invokeRestart("muffleWarning")
        },
        error = function(e) e
      )

      if (inherits(reference_result, "error")) {
        result$reference_evidence <- tibble::tibble()
        result$exploratory <- TRUE
        result$errors$reference_evidence <- reference_result$message

        notify_status(
          chemical_key,
          chemical_name,
          "reference_evidence",
          "failed",
          error_message = reference_result$message
        )
      } else {
        result$reference_evidence <- reference_result

        notify_status(
          chemical_key,
          chemical_name,
          "reference_evidence",
          "completed"
        )
      }
    }

    if (
      !fatal_failure && !cancelled_this_chemical && isTRUE(cancel_requested())
    ) {
      cancelled_this_chemical <- TRUE
      batch_cancelled <- TRUE
    }

    # --------------------------------------------------------
    # 6. Target extraction: optional/nonfatal
    # --------------------------------------------------------
    if (fatal_failure) {
      notify_status(
        chemical_key,
        chemical_name,
        "target_extraction",
        "skipped",
        "Skipped because no usable signature was available."
      )
    } else if (cancelled_this_chemical) {
      notify_status(
        chemical_key,
        chemical_name,
        "target_extraction",
        "cancelled",
        "Cancelled after the preceding completed stage."
      )
    } else {
      notify_status(
        chemical_key,
        chemical_name,
        "target_extraction",
        "running",
        "Extracting connectivity, pathway, and reference targets."
      )

      target_result <- tryCatch(
        {
          stage_functions$extract_targets(
            signature = result$signature,
            connectivity = result$connectivity,
            pathway_table = result$pathway_table,
            reference_evidence = result$reference_evidence,
            inputs = inputs,
            options = options
          )
        },
        warning = function(w) {
          result$warnings <<- c(result$warnings, conditionMessage(w))
          invokeRestart("muffleWarning")
        },
        error = function(e) e
      )

      if (inherits(target_result, "error")) {
        result$errors$target_extraction <- target_result$message

        notify_status(
          chemical_key,
          chemical_name,
          "target_extraction",
          "failed",
          error_message = target_result$message
        )
      } else {
        result$connectivity_compounds <-
          target_result$connectivity_compounds
        result$connectivity_targets <-
          target_result$connectivity_targets
        result$pathway_targets <-
          target_result$pathway_targets
        result$reference_evidence <-
          target_result$reference_evidence

        notify_status(
          chemical_key,
          chemical_name,
          "target_extraction",
          "completed"
        )
      }
    }

    if (
      !fatal_failure && !cancelled_this_chemical && isTRUE(cancel_requested())
    ) {
      cancelled_this_chemical <- TRUE
      batch_cancelled <- TRUE
    }

    # --------------------------------------------------------
    # 7. Target scoring: optional/nonfatal
    # --------------------------------------------------------
    if (fatal_failure) {
      notify_status(
        chemical_key,
        chemical_name,
        "target_scoring",
        "skipped",
        "Skipped because no usable signature was available."
      )
    } else if (cancelled_this_chemical) {
      notify_status(
        chemical_key,
        chemical_name,
        "target_scoring",
        "cancelled",
        "Cancelled after the preceding completed stage."
      )
    } else {
      notify_status(
        chemical_key,
        chemical_name,
        "target_scoring",
        "running",
        "Scoring targets using available evidence."
      )

      scoring_result <- tryCatch(
        {
          stage_functions$score_targets(
            signature = result$signature,
            connectivity_targets = result$connectivity_targets,
            pathway_targets = result$pathway_targets,
            reference_evidence = result$reference_evidence,
            inputs = inputs,
            options = options
          )
        },
        warning = function(w) {
          result$warnings <<- c(result$warnings, conditionMessage(w))
          invokeRestart("muffleWarning")
        },
        error = function(e) e
      )

      if (inherits(scoring_result, "error")) {
        result$errors$target_scoring <- scoring_result$message

        notify_status(
          chemical_key,
          chemical_name,
          "target_scoring",
          "failed",
          error_message = scoring_result$message
        )
      } else {
        result$scored_targets <- scoring_result

        notify_status(
          chemical_key,
          chemical_name,
          "target_scoring",
          "completed"
        )
      }
    }

    # --------------------------------------------------------
    # Comparative analysis is intentionally deferred to Phase 3+.
    # --------------------------------------------------------
    if (cancelled_this_chemical) {
      notify_status(
        chemical_key,
        chemical_name,
        "comparative_analysis",
        "cancelled",
        "Batch cancellation requested."
      )
    } else {
      notify_status(
        chemical_key,
        chemical_name,
        "comparative_analysis",
        "skipped",
        "Comparative analysis is not implemented in Phase 2."
      )
    }

    # --------------------------------------------------------
    # 8. Result storage always runs so partial results persist.
    # --------------------------------------------------------
    notify_status(
      chemical_key,
      chemical_name,
      "result_storage",
      "running",
      "Storing completed and partial chemical results."
    )

    chemical_status_rows <- status_table |>
      dplyr::filter(chemical_key == !!chemical_key)

    any_failed_stage <- any(
      chemical_status_rows$status == "failed"
    )

    if (cancelled_this_chemical) {
      result$overall_status <- "cancelled"
    } else if (fatal_failure) {
      result$overall_status <- "failed"
    } else if (any_failed_stage || length(result$warnings) > 0) {
      result$overall_status <- "completed_with_warning"
    } else {
      result$overall_status <- "completed"
    }

    result$completed_at <- Sys.time()

    results[[chemical_key]] <- result

    notify_status(
      chemical_key,
      chemical_name,
      "result_storage",
      if (identical(result$overall_status, "completed")) {
        "completed"
      } else if (identical(result$overall_status, "cancelled")) {
        "cancelled"
      } else {
        "completed_with_warning"
      },
      message = paste(
        "Result stored with overall status:",
        result$overall_status
      )
    )

    if (is.function(on_result_update)) {
      on_result_update(
        chemical_key = chemical_key,
        result = result,
        results = results
      )
    }

    if (batch_cancelled) {
      remaining_keys <- chemical_keys[
        match(chemical_key, chemical_keys) + 1:length(chemical_keys)
      ]

      remaining_keys <- remaining_keys[
        !is.na(remaining_keys)
      ]

      for (remaining_key in remaining_keys) {
        remaining_name <- chemical_names[[remaining_key]]

        mark_remaining_stages(
          chemical_key = remaining_key,
          chemical_name = remaining_name,
          stages = BATCH_STAGES,
          status = "cancelled",
          message = "Cancelled before chemical processing began."
        )

        if (is.null(results[[remaining_key]])) {
          cancelled_result <- empty_chemical_result(
            chemical_key = remaining_key,
            chemical_name = remaining_name
          )

          cancelled_result$overall_status <- "cancelled"
          cancelled_result$completed_at <- Sys.time()

          results[[remaining_key]] <- cancelled_result
        }
      }

      break
    }
  }

  list(
    results = results,
    status_table = status_table,
    run_log = run_log,
    cancelled = batch_cancelled
  )
}
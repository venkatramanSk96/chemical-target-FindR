# R/progress_helpers.R
# Phase 2 batch progress, status, and run-log helpers.

BATCH_STAGES <- c(
  "input_validation",
  "signature_construction",
  "connectivity_mapping",
  "pathway_enrichment",
  "reference_evidence",
  "target_extraction",
  "target_scoring",
  "result_storage",
  "comparative_analysis"
)

BATCH_STATUSES <- c(
  "queued",
  "running",
  "completed",
  "completed_with_warning",
  "failed",
  "skipped",
  "cancelled"
)

terminal_batch_statuses <- function() {
  c(
    "completed",
    "completed_with_warning",
    "failed",
    "skipped",
    "cancelled"
  )
}

empty_run_status <- function() {
  tibble::tibble(
    chemical_key = character(),
    chemical_name = character(),
    stage = character(),
    status = character(),
    started_at = as.POSIXct(character()),
    completed_at = as.POSIXct(character()),
    elapsed_seconds = numeric(),
    message = character(),
    warning = character(),
    error_message = character()
  )
}

empty_run_log <- function() {
  tibble::tibble(
    timestamp = as.POSIXct(character()),
    run_id = character(),
    chemical_key = character(),
    chemical_name = character(),
    stage = character(),
    event = character(),
    status = character(),
    message = character(),
    warning = character(),
    error = character(),
    elapsed_seconds = numeric(),
    app_version = character()
  )
}

initialize_run_status <- function(
  chemical_keys,
  stages = BATCH_STAGES,
  chemical_names = NULL
) {
  chemical_keys <- unique(as.character(chemical_keys))
  stages <- unique(as.character(stages))

  if (length(chemical_keys) == 0 || length(stages) == 0) {
    return(empty_run_status())
  }

  invalid_stages <- setdiff(stages, BATCH_STAGES)

  if (length(invalid_stages) > 0) {
    stop(
      "Unsupported batch stage(s): ",
      paste(invalid_stages, collapse = ", ")
    )
  }

  if (is.null(chemical_names)) {
    chemical_names <- stats::setNames(
      chemical_keys,
      chemical_keys
    )
  }

  if (is.null(names(chemical_names))) {
    if (length(chemical_names) != length(chemical_keys)) {
      stop(
        "chemical_names must either be named by chemical key or have ",
        "one value per chemical key."
      )
    }

    chemical_names <- stats::setNames(
      as.character(chemical_names),
      chemical_keys
    )
  }

  chemical_names <- chemical_names[chemical_keys]

  missing_name <- is.na(chemical_names) | chemical_names == ""

  chemical_names[missing_name] <- chemical_keys[missing_name]

  chemical_names <- stats::setNames(
    as.character(chemical_names),
    chemical_keys
  )

  tidyr::crossing(
    chemical_key = chemical_keys,
    stage = stages
  ) |>
    dplyr::mutate(
      chemical_name = unname(chemical_names[chemical_key]),
      status = "queued",
      started_at = as.POSIXct(NA),
      completed_at = as.POSIXct(NA),
      elapsed_seconds = NA_real_,
      message = NA_character_,
      warning = NA_character_,
      error_message = NA_character_
    ) |>
    dplyr::select(
      chemical_key,
      chemical_name,
      stage,
      status,
      started_at,
      completed_at,
      elapsed_seconds,
      message,
      warning,
      error_message
    )
}

update_run_status <- function(
  status_table,
  chemical_key,
  stage,
  status,
  message = NULL,
  warning = NULL,
  error_message = NULL,
  timestamp = Sys.time()
) {
  if (!status %in% BATCH_STATUSES) {
    stop(
      "Unsupported status '",
      status,
      "'. Allowed statuses are: ",
      paste(BATCH_STATUSES, collapse = ", ")
    )
  }

  if (!stage %in% BATCH_STAGES) {
    stop(
      "Unsupported stage '",
      stage,
      "'. Allowed stages are: ",
      paste(BATCH_STAGES, collapse = ", ")
    )
  }

  row_index <- which(
    status_table$chemical_key == chemical_key &
      status_table$stage == stage
  )

  if (length(row_index) != 1) {
    stop(
      "Expected exactly one status row for chemical_key='",
      chemical_key,
      "' and stage='",
      stage,
      "'."
    )
  }

  previous_status <- status_table$status[[row_index]]
  previous_started_at <- status_table$started_at[[row_index]]

  if (identical(status, "running") && is.na(previous_started_at)) {
    status_table$started_at[[row_index]] <- timestamp
  }

  if (status %in% terminal_batch_statuses()) {
    if (is.na(status_table$started_at[[row_index]])) {
      status_table$started_at[[row_index]] <- timestamp
    }

    status_table$completed_at[[row_index]] <- timestamp

    status_table$elapsed_seconds[[row_index]] <- as.numeric(
      difftime(
        status_table$completed_at[[row_index]],
        status_table$started_at[[row_index]],
        units = "secs"
      )
    )
  }

  status_table$status[[row_index]] <- status

  if (!is.null(message)) {
    status_table$message[[row_index]] <- as.character(message)
  }

  if (!is.null(warning)) {
    status_table$warning[[row_index]] <- as.character(warning)
  }

  if (!is.null(error_message)) {
    status_table$error_message[[row_index]] <- as.character(error_message)
  }

  attr(status_table, "previous_status") <- previous_status

  status_table
}

calculate_overall_progress <- function(status_table) {
  if (is.null(status_table) || nrow(status_table) == 0) {
    return(list(
      total_stages = 0L,
      resolved_stages = 0L,
      running_stages = 0L,
      queued_stages = 0L,
      percent_complete = 0,
      total_chemicals = 0L,
      completed_chemicals = 0L,
      failed_chemicals = 0L,
      current_chemical = NA_character_,
      current_stage = NA_character_,
      elapsed_seconds = 0,
      estimated_remaining_seconds = NA_real_
    ))
  }

  terminal <- status_table$status %in% terminal_batch_statuses()

  total_stages <- nrow(status_table)
  resolved_stages <- sum(terminal)
  running_stages <- sum(status_table$status == "running")
  queued_stages <- sum(status_table$status == "queued")

  total_chemicals <- dplyr::n_distinct(status_table$chemical_key)

  chemical_summary <- status_table |>
    dplyr::group_by(chemical_key) |>
    dplyr::summarise(
      all_resolved = all(status %in% terminal_batch_statuses()),
      any_failed = any(status == "failed"),
      .groups = "drop"
    )

  completed_chemicals <- sum(chemical_summary$all_resolved)
  failed_chemicals <- sum(chemical_summary$any_failed)

  running_row <- status_table |>
    dplyr::filter(status == "running") |>
    dplyr::slice_head(n = 1)

  current_chemical <- if (nrow(running_row) == 1) {
    running_row$chemical_name[[1]]
  } else {
    NA_character_
  }

  current_stage <- if (nrow(running_row) == 1) {
    running_row$stage[[1]]
  } else {
    NA_character_
  }

  started_values <- status_table$started_at[
    !is.na(status_table$started_at)
  ]

  elapsed_seconds <- if (length(started_values) == 0) {
    0
  } else {
    as.numeric(
      difftime(
        Sys.time(),
        min(started_values),
        units = "secs"
      )
    )
  }

  estimated_remaining_seconds <- NA_real_

  if (resolved_stages > 0 && resolved_stages < total_stages) {
    average_seconds_per_stage <- elapsed_seconds / resolved_stages
    estimated_remaining_seconds <- average_seconds_per_stage *
      (total_stages - resolved_stages)
  }

  list(
    total_stages = total_stages,
    resolved_stages = resolved_stages,
    running_stages = running_stages,
    queued_stages = queued_stages,
    percent_complete = round(100 * resolved_stages / total_stages, 1),
    total_chemicals = total_chemicals,
    completed_chemicals = completed_chemicals,
    failed_chemicals = failed_chemicals,
    current_chemical = current_chemical,
    current_stage = current_stage,
    elapsed_seconds = elapsed_seconds,
    estimated_remaining_seconds = estimated_remaining_seconds
  )
}

append_run_log <- function(
  run_log,
  run_id,
  chemical_key = NA_character_,
  chemical_name = NA_character_,
  stage = NA_character_,
  event = "stage_update",
  status = NA_character_,
  message = NA_character_,
  warning = NA_character_,
  error = NA_character_,
  elapsed_seconds = NA_real_,
  app_version = NA_character_,
  timestamp = Sys.time()
) {
  if (is.null(run_log)) {
    run_log <- empty_run_log()
  }

  new_row <- tibble::tibble(
    timestamp = as.POSIXct(timestamp),
    run_id = as.character(run_id),
    chemical_key = as.character(chemical_key),
    chemical_name = as.character(chemical_name),
    stage = as.character(stage),
    event = as.character(event),
    status = as.character(status),
    message = as.character(message),
    warning = as.character(warning),
    error = as.character(error),
    elapsed_seconds = as.numeric(elapsed_seconds),
    app_version = as.character(app_version)
  )

  dplyr::bind_rows(run_log, new_row)
}

format_batch_stage <- function(stage) {
  labels <- c(
    input_validation = "Input validation",
    signature_construction = "Signature construction",
    connectivity_mapping = "Connectivity mapping",
    pathway_enrichment = "Pathway enrichment",
    reference_evidence = "Reference evidence",
    target_extraction = "Target extraction",
    target_scoring = "Target scoring",
    result_storage = "Result storage",
    comparative_analysis = "Comparative analysis"
  )

  unname(labels[stage] %||% stage)
}
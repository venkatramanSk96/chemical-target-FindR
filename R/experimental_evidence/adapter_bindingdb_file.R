# R/experimental_evidence/adapter_bindingdb_file.R

parse_bindingdb_file <- function(
  data,
  metadata = list(),
  mapping_overrides = list()
) {
  source_name <- "BindingDB"
  data <- standardize_evidence_names(data)

  endpoint_columns <- c(
    Ki = first_matching_column(
      data,
      c("ki_nm", "ki", "ki_n_m")
    ),
    Kd = first_matching_column(
      data,
      c("kd_nm", "kd", "kd_n_m")
    ),
    IC50 = first_matching_column(
      data,
      c("ic50_nm", "ic50", "ic_50")
    ),
    EC50 = first_matching_column(
      data,
      c("ec50_nm", "ec50", "ec_50")
    )
  )

  endpoint_columns <- endpoint_columns[
    !is.na(endpoint_columns)
  ]

  if (length(endpoint_columns) == 0) {
    return(list(
      evidence = empty_evidence_table(),
      status = tibble::tibble(
        source = source_name,
        filename = metadata$filename %||% NA_character_,
        sheet = metadata$sheet %||% NA_character_,
        parser = "parse_bindingdb_file",
        parser_version = "0.1.0",
        status = "failed",
        n_input_rows = nrow(data),
        n_normalized_rows = 0L,
        n_unmatched_rows = nrow(data),
        message = NA_character_,
        warning = NA_character_,
        error_message = paste(
          "No supported BindingDB endpoint columns were found.",
          "Expected Ki, Kd, IC50, or EC50."
        )
      ),
      unmatched = data,
      warnings = character(),
      detected_mapping = list()
    ))
  }

  mapping <- apply_mapping_override(
    detect_evidence_columns(data, "bindingdb"),
    mapping_overrides
  )

  long <- purrr::imap_dfr(
    endpoint_columns,
    function(column, endpoint_name) {
      tibble::tibble(
        row_number = seq_len(nrow(data)),
        endpoint = endpoint_name,
        value = suppressWarnings(as.numeric(data[[column]]))
      )
    }
  ) |>
    dplyr::filter(
      !is.na(value),
      is.finite(value),
      value > 0
    ) |>
    dplyr::left_join(
      data |>
        dplyr::mutate(row_number = dplyr::row_number()),
      by = "row_number"
    )

  interaction_map <- map_interaction_direction(
    safe_evidence_column(long, mapping$interaction),
    long$endpoint,
    source = source_name
  )

  normalized_nm <- long$value

  evidence <- make_evidence_record(
    n = nrow(long),
    chemical_id = safe_evidence_column(long, mapping$chemical_id),
    chemical_name = safe_evidence_column(long, mapping$chemical_name),
    chemical_form = metadata$chemical_form %||% "unknown",
    source = source_name,
    source_record_id = safe_evidence_column(long, mapping$source_record_id),
    gene_symbol = normalize_evidence_gene_symbol(
      safe_evidence_column(long, mapping$gene_symbol)
    ),
    protein_id = safe_evidence_column(long, mapping$protein_id),
    target_name = safe_evidence_column(long, mapping$target_name),
    organism = safe_evidence_column(long, mapping$organism),
    interaction = interaction_map$interaction,
    direction = interaction_map$direction,
    endpoint = long$endpoint,
    value = long$value,
    units = "nM",
    normalized_value_nm = normalized_nm,
    pchembl_value = calculate_pchembl(normalized_nm),
    assay_id = safe_evidence_column(long, mapping$assay_id),
    publication_id = safe_evidence_column(long, mapping$publication_id),
    doi = safe_evidence_column(long, mapping$doi),
    document_id = safe_evidence_column(long, mapping$document_id),
    evidence_type = "BindingDB quantitative binding measurement",
    quality_tier = quality_tier_from_fields(
      interaction_map$interaction,
      long$endpoint,
      normalized_nm,
      experimentally_validated = TRUE
    ),
    experimentally_validated = TRUE,
    uploaded_filename = metadata$filename %||% NA_character_,
    uploaded_sheet = metadata$sheet %||% NA_character_,
    database_release = metadata$database_release %||% NA_character_,
    parser_version = "0.1.0"
  )

  evidence <- deduplicate_within_source(evidence)

  list(
    evidence = evidence,
    status = tibble::tibble(
      source = source_name,
      filename = metadata$filename %||% NA_character_,
      sheet = metadata$sheet %||% NA_character_,
      parser = "parse_bindingdb_file",
      parser_version = "0.1.0",
      status = "completed",
      n_input_rows = nrow(data),
      n_normalized_rows = nrow(evidence),
      n_unmatched_rows = 0L,
      message = "BindingDB endpoint measurements were pivoted to long format.",
      warning = NA_character_,
      error_message = NA_character_
    ),
    unmatched = tibble::tibble(),
    warnings = character(),
    detected_mapping = mapping
  )
}
# R/experimental_evidence/adapter_pubchem_bioassay_file.R

parse_pubchem_bioassay_file <- function(
  data,
  metadata = list(),
  mapping_overrides = list()
) {
  source_name <- "PubChem BioAssay"
  data <- standardize_evidence_names(data)

  mapping <- apply_mapping_override(
    detect_evidence_columns(data, "pubchem"),
    mapping_overrides
  )

  outcome <- safe_evidence_column(
    data,
    mapping$activity_outcome,
    NA_character_
  ) |>
    stringr::str_to_lower()

  assay_mode <- safe_evidence_column(
    data,
    mapping$assay_mode,
    NA_character_
  ) |>
    stringr::str_to_lower()

  endpoint <- normalize_endpoint(
    safe_evidence_column(data, mapping$endpoint)
  )

  value <- suppressWarnings(
    as.numeric(
      safe_evidence_column(data, mapping$value, NA_real_)
    )
  )

  units <- safe_evidence_column(data, mapping$units)

  normalized_nm <- normalize_concentration_nm(
    value,
    units
  )

  confirmatory <- stringr::str_detect(
    assay_mode,
    "confirm|dose.?response|concentration.?response"
  ) |
    !is.na(normalized_nm)

  preliminary <- !confirmatory |
    stringr::str_detect(
      assay_mode,
      "single.?point|primary.?screen|hts"
    )

  interaction_map <- map_interaction_direction(
    safe_evidence_column(data, mapping$interaction),
    endpoint,
    source = source_name
  )

  evidence <- make_evidence_record(
    n = nrow(data),
    chemical_id = safe_evidence_column(data, mapping$chemical_id),
    chemical_name = safe_evidence_column(data, mapping$chemical_name),
    chemical_form = metadata$chemical_form %||% "unknown",
    pubchem_cid = safe_evidence_column(
      data,
      first_matching_column(data, c("cid", "pubchem_cid"))
    ),
    source = source_name,
    source_record_id = safe_evidence_column(data, mapping$source_record_id),
    gene_symbol = normalize_evidence_gene_symbol(
      safe_evidence_column(data, mapping$gene_symbol)
    ),
    protein_id = safe_evidence_column(data, mapping$protein_id),
    target_name = safe_evidence_column(data, mapping$target_name),
    organism = safe_evidence_column(data, mapping$organism),
    interaction = interaction_map$interaction,
    direction = interaction_map$direction,
    endpoint = endpoint,
    value = value,
    units = units,
    normalized_value_nm = normalized_nm,
    pchembl_value = calculate_pchembl(normalized_nm),
    assay_id = safe_evidence_column(data, mapping$assay_id),
    assay_type = paste(
      "PubChem outcome:",
      outcome
    ),
    publication_id = safe_evidence_column(data, mapping$publication_id),
    doi = safe_evidence_column(data, mapping$doi),
    document_id = safe_evidence_column(data, mapping$document_id),
    evidence_type = ifelse(
      confirmatory,
      "PubChem confirmatory or dose-response assay",
      "PubChem preliminary screening assay"
    ),
    quality_tier = quality_tier_from_fields(
      interaction_map$interaction,
      endpoint,
      normalized_nm,
      experimentally_validated = confirmatory,
      preliminary_screening = preliminary
    ),
    experimentally_validated = confirmatory,
    preliminary_screening = preliminary,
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
      parser = "parse_pubchem_bioassay_file",
      parser_version = "0.1.0",
      status = "completed",
      n_input_rows = nrow(data),
      n_normalized_rows = nrow(evidence),
      n_unmatched_rows = 0L,
      message = "PubChem records classified as confirmatory or screening.",
      warning = if (any(preliminary)) {
        "Preliminary/single-point records were retained as Tier 4."
      } else {
        NA_character_
      },
      error_message = NA_character_
    ),
    unmatched = tibble::tibble(),
    warnings = character(),
    detected_mapping = mapping
  )
}
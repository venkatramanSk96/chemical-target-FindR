# R/experimental_evidence/adapter_string_file.R

parse_string_file <- function(
  data,
  metadata = list(),
  mapping_overrides = list()
) {
  source_name <- "STRING"
  data <- standardize_evidence_names(data)

  mapping <- apply_mapping_override(
    detect_evidence_columns(data, "string"),
    mapping_overrides
  )

  experimental <- suppressWarnings(
    as.numeric(
      safe_evidence_column(
        data,
        mapping$experimental_score,
        0
      )
    )
  )

  textmining <- suppressWarnings(
    as.numeric(
      safe_evidence_column(
        data,
        mapping$textmining_score,
        0
      )
    )
  )

  experimental_network <- experimental > 0
  text_only <- !experimental_network & textmining > 0

  evidence <- make_evidence_record(
    n = nrow(data),
    chemical_id = metadata$chemical_id %||% NA_character_,
    chemical_name = metadata$chemical_name %||% NA_character_,
    chemical_form = metadata$chemical_form %||% "unknown",
    source = source_name,
    source_record_id = safe_evidence_column(data, mapping$source_record_id),
    gene_symbol = normalize_evidence_gene_symbol(
      safe_evidence_column(data, mapping$gene_symbol)
    ),
    protein_id = safe_evidence_column(data, mapping$protein_id),
    target_name = safe_evidence_column(data, mapping$target_name),
    organism = safe_evidence_column(data, mapping$organism),
    interaction = "protein interaction/network context",
    direction = "unspecified",
    assay_type = "STRING network evidence",
    evidence_type = ifelse(
      text_only,
      "STRING text-mining network context",
      "STRING experimental network context"
    ),
    quality_tier = ifelse(
      text_only,
      "Tier 5",
      "Tier 4"
    ),
    experimentally_validated = FALSE,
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
      parser = "parse_string_file",
      parser_version = "0.1.0",
      status = "completed",
      n_input_rows = nrow(data),
      n_normalized_rows = nrow(evidence),
      n_unmatched_rows = 0L,
      message = "STRING was retained as network-context evidence only.",
      warning = "STRING does not establish direct chemical-target binding.",
      error_message = NA_character_
    ),
    unmatched = tibble::tibble(),
    warnings = character(),
    detected_mapping = mapping
  )
}
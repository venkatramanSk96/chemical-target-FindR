# R/experimental_evidence/adapter_stitch_file.R

parse_stitch_file <- function(
  data,
  metadata = list(),
  mapping_overrides = list()
) {
  source_name <- "STITCH"
  data <- standardize_evidence_names(data)

  mapping <- apply_mapping_override(
    detect_evidence_columns(data, "stitch"),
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

  database <- suppressWarnings(
    as.numeric(
      safe_evidence_column(
        data,
        mapping$database_score,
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

  prediction <- suppressWarnings(
    as.numeric(
      safe_evidence_column(
        data,
        mapping$prediction_score,
        0
      )
    )
  )

  experimental_support <- experimental > 0 | database > 0
  prediction_or_text_only <- !experimental_support &
    (textmining > 0 | prediction > 0)

  evidence <- make_evidence_record(
    n = nrow(data),
    chemical_id = safe_evidence_column(data, mapping$chemical_id),
    chemical_name = safe_evidence_column(data, mapping$chemical_name),
    chemical_form = metadata$chemical_form %||% "unknown",
    source = source_name,
    source_record_id = safe_evidence_column(data, mapping$source_record_id),
    gene_symbol = normalize_evidence_gene_symbol(
      safe_evidence_column(data, mapping$gene_symbol)
    ),
    protein_id = safe_evidence_column(data, mapping$protein_id),
    target_name = safe_evidence_column(data, mapping$target_name),
    organism = safe_evidence_column(data, mapping$organism),
    interaction = ifelse(
      experimental_support,
      "protein interaction/network context",
      "unspecified"
    ),
    direction = "unspecified",
    assay_type = "STITCH evidence channels",
    evidence_type = ifelse(
      prediction_or_text_only,
      "STITCH text-mining/prediction context",
      "STITCH experimental/database network context"
    ),
    quality_tier = ifelse(
      prediction_or_text_only,
      "Tier 5",
      "Tier 4"
    ),
    experimentally_validated = FALSE,
    preliminary_screening = FALSE,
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
      parser = "parse_stitch_file",
      parser_version = "0.1.0",
      status = "completed",
      n_input_rows = nrow(data),
      n_normalized_rows = nrow(evidence),
      n_unmatched_rows = 0L,
      message = "STITCH channels normalized without inferring direct binding.",
      warning = if (any(prediction_or_text_only)) {
        "Prediction/text-mining-only records were classified as Tier 5."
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
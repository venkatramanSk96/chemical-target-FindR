# R/experimental_evidence/adapter_literature_file.R

parse_literature_file <- function(
  data,
  metadata = list(),
  mapping_overrides = list()
) {
  source_name <- "Literature"
  data <- standardize_evidence_names(data)

  mapping <- apply_mapping_override(
    detect_evidence_columns(data, "literature"),
    mapping_overrides
  )

  curated_experimental_column <- first_matching_column(
    data,
    c(
      "manually_curated_experimental",
      "experimentally_validated",
      "curated_experimental_classification"
    )
  )

  curated_experimental <- if (!is.na(curated_experimental_column)) {
    parse_logical_safe(
      data[[curated_experimental_column]],
      default = FALSE
    )
  } else {
    rep(FALSE, nrow(data))
  }

  interaction_map <- map_interaction_direction(
    safe_evidence_column(data, mapping$interaction),
    safe_evidence_column(data, mapping$endpoint)
  )

  evidence <- make_evidence_record(
    n = nrow(data),
    chemical_id = safe_evidence_column(data, mapping$chemical_id),
    chemical_name = safe_evidence_column(data, mapping$chemical_name),
    chemical_form = metadata$chemical_form %||% "unknown",
    source = source_name,
    source_record_id = safe_evidence_column(data, mapping$source_record_id),
    gene_id = safe_evidence_column(
      data,
      first_matching_column(data, c("gene_id", "entrez_id"))
    ),
    gene_symbol = normalize_evidence_gene_symbol(
      safe_evidence_column(data, mapping$gene_symbol)
    ),
    protein_id = safe_evidence_column(data, mapping$protein_id),
    target_name = safe_evidence_column(data, mapping$target_name),
    organism = safe_evidence_column(data, mapping$organism),
    interaction = ifelse(
      curated_experimental,
      interaction_map$interaction,
      "unspecified"
    ),
    direction = ifelse(
      curated_experimental,
      interaction_map$direction,
      "unspecified"
    ),
    publication_id = safe_evidence_column(data, mapping$publication_id),
    doi = safe_evidence_column(data, mapping$doi),
    document_id = safe_evidence_column(data, mapping$document_id),
    evidence_type = ifelse(
      curated_experimental,
      "Manually curated experimental literature evidence",
      "Literature co-mention"
    ),
    quality_tier = ifelse(
      curated_experimental,
      "Tier 3",
      "Tier 5"
    ),
    experimentally_validated = curated_experimental,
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
      parser = "parse_literature_file",
      parser_version = "0.1.0",
      status = "completed",
      n_input_rows = nrow(data),
      n_normalized_rows = nrow(evidence),
      n_unmatched_rows = 0L,
      message = "Literature rows normalized.",
      warning = if (any(!curated_experimental)) {
        "Literature co-mentions were retained as Tier 5 unless explicitly manually curated as experimental."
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
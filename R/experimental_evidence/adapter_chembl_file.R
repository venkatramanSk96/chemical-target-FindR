# R/experimental_evidence/adapter_chembl_file.R

parse_chembl_file <- function(
  data,
  metadata = list(),
  mapping_overrides = list(),
  minimum_pchembl = 6
) {
  source_name <- "ChEMBL"
  data <- standardize_evidence_names(data)

  mapping <- apply_mapping_override(
    detect_evidence_columns(data, "chembl"),
    mapping_overrides
  )

  target_type <- safe_evidence_column(
    data,
    mapping$target_type,
    NA_character_
  )

  confidence <- suppressWarnings(
    as.numeric(
      safe_evidence_column(
        data,
        mapping$confidence_score,
        NA_real_
      )
    )
  )

  relation <- safe_evidence_column(
    data,
    mapping$relation,
    NA_character_
  )

  validity <- safe_evidence_column(
    data,
    mapping$validity_comment,
    NA_character_
  )

  potential_duplicate <- safe_evidence_column(
    data,
    mapping$potential_duplicate,
    FALSE
  )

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

  pchembl <- suppressWarnings(
    as.numeric(
      safe_evidence_column(
        data,
        mapping$pchembl_value,
        NA_real_
      )
    )
  )

  pchembl[is.na(pchembl)] <- calculate_pchembl(
    normalized_nm[is.na(pchembl)]
  )

  interaction_map <- map_interaction_direction(
    safe_evidence_column(data, mapping$interaction),
    endpoint,
    source = source_name
  )

  high_confidence <- ((is.na(target_type) |
    stringr::str_to_upper(target_type) == "SINGLE PROTEIN") &
    (is.na(confidence) | confidence == 9) &
    endpoint %in% c("Ki", "Kd", "IC50", "EC50") &
    (is.na(relation) | relation %in% c("=", "==")) &
    (is.na(validity) | validity == "") &
    !(tolower(as.character(potential_duplicate)) %in% c("1", "true", "yes")) &
    !is.na(pchembl) &
    pchembl >= minimum_pchembl)

  evidence <- make_evidence_record(
    n = nrow(data),
    chemical_id = safe_evidence_column(data, mapping$chemical_id),
    chemical_name = safe_evidence_column(data, mapping$chemical_name),
    chemical_form = metadata$chemical_form %||% "unknown",
    inchikey = safe_evidence_column(
      data,
      first_matching_column(data, c("standard_inchi_key", "inchikey"))
    ),
    pubchem_cid = safe_evidence_column(
      data,
      first_matching_column(data, c("pubchem_cid", "cid"))
    ),
    source = source_name,
    source_record_id = safe_evidence_column(data, mapping$source_record_id),
    gene_id = safe_evidence_column(
      data,
      first_matching_column(data, c("target_gene_id", "gene_id"))
    ),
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
    pchembl_value = pchembl,
    assay_id = safe_evidence_column(data, mapping$assay_id),
    assay_type = safe_evidence_column(
      data,
      first_matching_column(data, c("assay_type", "assay_desc"))
    ),
    publication_id = safe_evidence_column(data, mapping$publication_id),
    doi = safe_evidence_column(data, mapping$doi),
    document_id = safe_evidence_column(data, mapping$document_id),
    evidence_type = "ChEMBL activity assay",
    quality_tier = ifelse(
      high_confidence,
      quality_tier_from_fields(
        interaction_map$interaction,
        endpoint,
        normalized_nm,
        experimentally_validated = TRUE
      ),
      "Tier 4"
    ),
    experimentally_validated = high_confidence,
    preliminary_screening = !high_confidence,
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
      parser = "parse_chembl_file",
      parser_version = "0.1.0",
      status = "completed",
      n_input_rows = nrow(data),
      n_normalized_rows = nrow(evidence),
      n_unmatched_rows = 0L,
      message = "ChEMBL activities normalized.",
      warning = if (any(!high_confidence)) {
        "Rows not meeting strict high-confidence criteria were retained as Tier 4."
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
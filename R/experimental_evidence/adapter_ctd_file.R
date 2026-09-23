# R/experimental_evidence/adapter_ctd_file.R

parse_ctd_file <- function(
  data,
  metadata = list(),
  mapping_overrides = list()
) {
  source_name <- "CTD"
  data <- standardize_evidence_names(data)

mapping <- detect_evidence_columns(data, "ctd")

if (is.na(mapping$chemical_name)) {
  mapping$chemical_name <- first_matching_column(
    data,
    c(
      "chemicalname",
      "chemical_name",
      "chemical"
    )
  )
}

if (is.na(mapping$gene_symbol)) {
  mapping$gene_symbol <- first_matching_column(
    data,
    c(
      "genesymbol",
      "gene_symbol",
      "gene"
    )
  )
}

if (is.na(mapping$organism)) {
  mapping$organism <- first_matching_column(
    data,
    c(
      "organism",
      "species"
    )
  )
}

mapping <- apply_mapping_override(
  mapping,
  mapping_overrides
)
  required <- c("chemical_name", "gene_symbol")

  missing <- required[
    is.na(unlist(mapping[required]))
  ]

  if (length(missing) > 0) {
    return(list(
      evidence = empty_evidence_table(),
      status = tibble::tibble(
        source = source_name,
        filename = metadata$filename %||% NA_character_,
        sheet = metadata$sheet %||% NA_character_,
        parser = "parse_ctd_file",
        parser_version = "0.1.0",
        status = "failed",
        n_input_rows = nrow(data),
        n_normalized_rows = 0L,
        n_unmatched_rows = nrow(data),
        message = NA_character_,
        warning = NA_character_,
        error_message = paste(
          "Missing required CTD mapping(s):",
          paste(missing, collapse = ", ")
        )
      ),
      unmatched = data,
      warnings = character(),
      detected_mapping = mapping
    ))
  }

  interaction_text <- safe_evidence_column(
    data,
    mapping$interaction,
    NA_character_
  )

  action_text <- safe_evidence_column(
    data,
    first_matching_column(
      data,
      c("interactionactions", "interaction_actions", "action")
    ),
    NA_character_
  )

  direction_map <- map_interaction_direction(
    paste(interaction_text, action_text)
  )

  evidence <- make_evidence_record(
    n = nrow(data),
    chemical_id = safe_evidence_column(
      data,
      first_matching_column(
        data,
        c("chemicalid", "chemical_id")
      )
    ),
    chemical_name = safe_evidence_column(
      data,
      mapping$chemical_name
    ),
    chemical_form = metadata$chemical_form %||% "unknown",
    source = source_name,
    source_record_id = safe_evidence_column(
      data,
      first_matching_column(
        data,
        c("chemical_gene_interaction_id", "record_id")
      )
    ),
    gene_id = as.character(
      safe_evidence_column(
        data,
        first_matching_column(
          data,
          c("geneid", "gene_id")
        )
      )
    ),
    gene_symbol = normalize_evidence_gene_symbol(
      safe_evidence_column(data, mapping$gene_symbol)
    ),
    organism = safe_evidence_column(data, mapping$organism),
    interaction = direction_map$interaction,
    direction = direction_map$direction,
    publication_id = safe_evidence_column(
      data,
      first_matching_column(
        data,
        c("pubmedids", "pubmed_id", "pmid")
      )
    ),
    evidence_type = "CTD curated chemical-gene interaction",
    quality_tier = "Tier 3",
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
      parser = "parse_ctd_file",
      parser_version = "0.1.0",
      status = "completed",
      n_input_rows = nrow(data),
      n_normalized_rows = nrow(evidence),
      n_unmatched_rows = 0L,
      message = "CTD records normalized.",
      warning = NA_character_,
      error_message = NA_character_
    ),
    unmatched = tibble::tibble(),
    warnings = character(),
    detected_mapping = mapping
  )
}
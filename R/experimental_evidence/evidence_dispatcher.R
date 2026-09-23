# R/experimental_evidence/evidence_dispatcher.R

parse_experimental_evidence_source <- function(
  source,
  data,
  metadata = list(),
  mapping_overrides = list(),
  filters = list()
) {
  source_key <- tolower(source)

  parser <- switch(
    source_key,
    "ctd" = parse_ctd_file,
    "chembl" = parse_chembl_file,
    "bindingdb" = parse_bindingdb_file,
    "pubchem bioassay" = parse_pubchem_bioassay_file,
    "pubchem" = parse_pubchem_bioassay_file,
    "stitch" = parse_stitch_file,
    "string" = parse_string_file,
    "literature" = parse_literature_file,
    "pubmed" = parse_literature_file,
    "europe pmc" = parse_literature_file,
    stop("Unsupported experimental-evidence source: ", source)
  )

  if (source_key == "chembl") {
    return(
      parser(
        data = data,
        metadata = metadata,
        mapping_overrides = mapping_overrides,
        minimum_pchembl = filters$minimum_pchembl %||% 6
      )
    )
  }

  parser(
    data = data,
    metadata = metadata,
    mapping_overrides = mapping_overrides
  )
}

collect_uploaded_chemical_evidence <- function(
  chemical,
  uploaded_sources,
  filters = list(),
  source_config = list()
) {
  all_evidence <- empty_evidence_table()
  all_status <- empty_parser_status()
  all_unmatched <- list()
  all_warnings <- character()
  mappings <- list()

  for (item_name in names(uploaded_sources)) {
    item <- uploaded_sources[[item_name]]

    result <- tryCatch(
      {
        parse_experimental_evidence_source(
          source = item$source,
          data = item$data,
          metadata = c(
            item$metadata,
            list(
              chemical_name = chemical$chemical_name %||% NA_character_,
              chemical_id = chemical$chemical_id %||% NA_character_,
              chemical_form = chemical$chemical_form %||% "unknown"
            )
          ),
          mapping_overrides = item$mapping_overrides %||% list(),
          filters = filters
        )
      },
      error = function(e) {
        list(
          evidence = empty_evidence_table(),
          status = tibble::tibble(
            source = item$source,
            filename = item$metadata$filename %||% NA_character_,
            sheet = item$metadata$sheet %||% NA_character_,
            parser = "dispatcher",
            parser_version = "0.1.0",
            status = "failed",
            n_input_rows = nrow(item$data),
            n_normalized_rows = 0L,
            n_unmatched_rows = nrow(item$data),
            message = NA_character_,
            warning = NA_character_,
            error_message = e$message
          ),
          unmatched = item$data,
          warnings = e$message,
          detected_mapping = list()
        )
      }
    )

    all_evidence <- dplyr::bind_rows(
      all_evidence,
      result$evidence
    )

    all_status <- dplyr::bind_rows(
      all_status,
      result$status
    )

    all_unmatched[[item_name]] <- result$unmatched
    all_warnings <- c(all_warnings, result$warnings)
    mappings[[item_name]] <- result$detected_mapping
  }

  all_evidence <- all_evidence |>
    deduplicate_within_source() |>
    flag_possible_cross_source_duplicates() |>
    filter_uploaded_evidence(filters = filters)

  list(
    evidence = all_evidence,
    summary = summarize_uploaded_evidence(all_evidence),
    status = all_status,
    unmatched = all_unmatched,
    warnings = unique(all_warnings),
    detected_mapping = mappings
  )
}
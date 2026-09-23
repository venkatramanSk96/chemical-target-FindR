# R/experimental_evidence/evidence_schema.R

EVIDENCE_SCHEMA_COLUMNS <- c(
  "chemical_id",
  "chemical_name",
  "chemical_form",
  "inchikey",
  "pubchem_cid",
  "source",
  "source_record_id",
  "gene_id",
  "gene_symbol",
  "protein_id",
  "target_name",
  "organism",
  "interaction",
  "direction",
  "endpoint",
  "value",
  "units",
  "normalized_value_nm",
  "pchembl_value",
  "assay_id",
  "assay_type",
  "publication_id",
  "doi",
  "document_id",
  "evidence_type",
  "quality_tier",
  "experimentally_validated",
  "source_url",
  "retrieval_date",
  "possible_cross_source_duplicate",
  "ambiguous_target_mapping",
  "preliminary_screening",
  "uploaded_filename",
  "uploaded_sheet",
  "database_release",
  "parser_version"
)

EVIDENCE_INTERACTIONS <- c(
  "binding",
  "binding/displacement",
  "inhibition",
  "activation",
  "expression",
  "abundance",
  "activity",
  "localization",
  "metabolism",
  "phosphorylation",
  "functional activity",
  "protein interaction/network context",
  "unspecified"
)

EVIDENCE_DIRECTIONS <- c(
  "increase",
  "decrease",
  "bidirectional",
  "conflicting",
  "unspecified"
)

CHEMICAL_FORMS <- c(
  "parent compound",
  "salt",
  "stereoisomer",
  "metabolite",
  "mixture",
  "unknown"
)

empty_evidence_table <- function() {
  tibble::tibble(
    chemical_id = character(),
    chemical_name = character(),
    chemical_form = character(),
    inchikey = character(),
    pubchem_cid = character(),
    source = character(),
    source_record_id = character(),
    gene_id = character(),
    gene_symbol = character(),
    protein_id = character(),
    target_name = character(),
    organism = character(),
    interaction = character(),
    direction = character(),
    endpoint = character(),
    value = numeric(),
    units = character(),
    normalized_value_nm = numeric(),
    pchembl_value = numeric(),
    assay_id = character(),
    assay_type = character(),
    publication_id = character(),
    doi = character(),
    document_id = character(),
    evidence_type = character(),
    quality_tier = character(),
    experimentally_validated = logical(),
    source_url = character(),
    retrieval_date = as.Date(character()),
    possible_cross_source_duplicate = logical(),
    ambiguous_target_mapping = logical(),
    preliminary_screening = logical(),
    uploaded_filename = character(),
    uploaded_sheet = character(),
    database_release = character(),
    parser_version = character()
  )
}

empty_parser_status <- function() {
  tibble::tibble(
    source = character(),
    filename = character(),
    sheet = character(),
    parser = character(),
    parser_version = character(),
    status = character(),
    n_input_rows = integer(),
    n_normalized_rows = integer(),
    n_unmatched_rows = integer(),
    message = character(),
    warning = character(),
    error_message = character()
  )
}

validate_evidence_schema <- function(evidence) {
  if (is.null(evidence)) {
    stop("Evidence object is NULL.")
  }

  missing_columns <- setdiff(
    EVIDENCE_SCHEMA_COLUMNS,
    names(evidence)
  )

  if (length(missing_columns) > 0) {
    stop(
      "Normalized evidence is missing required column(s): ",
      paste(missing_columns, collapse = ", ")
    )
  }

  invalid_interactions <- unique(
    evidence$interaction[
      !is.na(evidence$interaction) &
        !evidence$interaction %in% EVIDENCE_INTERACTIONS
    ]
  )

  if (length(invalid_interactions) > 0) {
    stop(
      "Evidence contains unsupported interaction values: ",
      paste(invalid_interactions, collapse = ", ")
    )
  }

  invalid_directions <- unique(
    evidence$direction[
      !is.na(evidence$direction) &
        !evidence$direction %in% EVIDENCE_DIRECTIONS
    ]
  )

  if (length(invalid_directions) > 0) {
    stop(
      "Evidence contains unsupported direction values: ",
      paste(invalid_directions, collapse = ", ")
    )
  }

  invisible(TRUE)
}

as_evidence_table <- function(x) {
  if (is.null(x) || nrow(x) == 0) {
    return(empty_evidence_table())
  }

  x <- tibble::as_tibble(x)

  missing_columns <- setdiff(
    EVIDENCE_SCHEMA_COLUMNS,
    names(x)
  )

  for (column in missing_columns) {
    x[[column]] <- empty_evidence_table()[[column]]
  }

  x |>
    dplyr::select(dplyr::all_of(EVIDENCE_SCHEMA_COLUMNS))
}
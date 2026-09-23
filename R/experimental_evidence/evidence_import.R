# R/experimental_evidence/evidence_import.R

read_evidence_upload <- function(path, filename) {
  extension <- tolower(tools::file_ext(filename))

  if (!extension %in% c("csv", "tsv", "txt", "xls", "xlsx")) {
    stop(
      "Unsupported evidence file type: .",
      extension,
      ". Supported formats are CSV, TSV/TXT, XLS, and XLSX."
    )
  }

  if (extension %in% c("xls", "xlsx")) {
    sheets <- readxl::excel_sheets(path)

    if (length(sheets) == 0) {
      stop("The uploaded workbook has no worksheets.")
    }

    tables <- purrr::set_names(
      lapply(
        sheets,
        function(sheet) {
          readxl::read_excel(
            path,
            sheet = sheet,
            .name_repair = "unique"
          ) |>
            standardize_evidence_names()
        }
      ),
      sheets
    )

    return(list(
      input_type = "workbook",
      tables = tables,
      manifest = tibble::tibble(
        uploaded_sheet = sheets,
        n_rows = vapply(tables, nrow, integer(1)),
        n_columns = vapply(tables, ncol, integer(1))
      )
    ))
  }

  delimiter <- if (extension == "csv") "," else "\t"

  table <- readr::read_delim(
    path,
    delim = delimiter,
    show_col_types = FALSE,
    trim_ws = TRUE,
    name_repair = "unique"
  ) |>
    standardize_evidence_names()

  list(
    input_type = "single",
    tables = list("single" = table),
    manifest = tibble::tibble(
      uploaded_sheet = NA_character_,
      n_rows = nrow(table),
      n_columns = ncol(table)
    )
  )
}
parse_evidence_sheet_identity <- function(
  sheet_name,
  default_source = NULL
) {
  parts <- strsplit(
    sheet_name,
    "__",
    fixed = TRUE
  )[[1]]

  if (length(parts) == 2) {
    return(list(
      chemical_key = normalize_evidence_chemical_key(
        parts[[1]]
      ),
      source_key = tolower(
        stringr::str_trim(parts[[2]])
      )
    ))
  }

  list(
    chemical_key = normalize_evidence_chemical_key(sheet_name),
    source_key = tolower(
      default_source %||% ""
    )
  )
}
evidence_chemical_manifest_template <- function() {
  tibble::tibble(
    preferred_chemical_name = character(),
    chemical_key = character(),
    chemical_form = character(),
    parent_chemical = character(),
    CAS_RN = character(),
    PubChem_CID = character(),
    InChIKey = character(),
    ChEMBL_molecule_ID = character(),
    source_sheet_name = character()
  )
}

resolve_evidence_chemical <- function(
  data,
  sheet_name = NULL,
  chemical_column = NULL,
  manual_chemical_name = NULL,
  manual_chemical_form = "unknown",
  manual_ids = list(),
  chemical_manifest = NULL
) {
  if (
    !is.null(chemical_column) &&
      !is.na(chemical_column) &&
      chemical_column %in% names(data)
  ) {
    chemical_name <- as.character(data[[chemical_column]])
  } else if (!is.null(sheet_name) && nzchar(sheet_name)) {
    chemical_name <- rep(sheet_name, nrow(data))
  } else if (
    !is.null(manual_chemical_name) &&
      nzchar(manual_chemical_name)
  ) {
    chemical_name <- rep(manual_chemical_name, nrow(data))
  } else {
    stop(
      "Chemical identity is unresolved. Provide an explicit chemical column, ",
      "use a named worksheet, or enter the chemical name manually."
    )
  }

  chemical_key <- normalize_evidence_chemical_key(chemical_name)

  chemical_form <- rep(manual_chemical_form, nrow(data))

  if (!is.null(chemical_manifest) && nrow(chemical_manifest) > 0) {
    manifest <- chemical_manifest |>
      dplyr::mutate(
        chemical_key = normalize_evidence_chemical_key(chemical_key)
      )

    matches <- manifest |>
      dplyr::filter(
        chemical_key %in% unique(chemical_key)
      )

    forms_by_key <- matches |>
      dplyr::count(
        chemical_key,
        chemical_form,
        name = "n"
      ) |>
      dplyr::group_by(chemical_key) |>
      dplyr::summarise(
        n_forms = dplyr::n_distinct(chemical_form),
        .groups = "drop"
      )

    ambiguous <- forms_by_key |>
      dplyr::filter(n_forms > 1)

    if (nrow(ambiguous) > 0 && identical(manual_chemical_form, "unknown")) {
      stop(
        "Multiple chemical forms map to one normalized chemical name. ",
        "Select an explicit chemical form before importing evidence."
      )
    }
  }

  list(
    chemical_id = rep(
      manual_ids$chemical_id %||% NA_character_,
      nrow(data)
    ),
    chemical_name = chemical_name,
    chemical_key = chemical_key,
    chemical_form = chemical_form,
    inchikey = rep(
      manual_ids$inchikey %||% NA_character_,
      nrow(data)
    ),
    pubchem_cid = rep(
      manual_ids$pubchem_cid %||% NA_character_,
      nrow(data)
    )
  )
}
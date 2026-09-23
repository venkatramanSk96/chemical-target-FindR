# R/input_workbooks.R
# Workbook and delimited-file input helpers for Phase 1 multi-chemical support.

normalize_worksheet_chemical_key <- function(x) {
  x |>
    as.character() |>
    stringr::str_trim() |>
    stringr::str_to_lower() |>
    stringr::str_replace_all("[^a-z0-9]+", "_") |>
    stringr::str_replace_all("^_+|_+$", "")
}

.input_standardize_names <- function(df) {
  df <- tibble::as_tibble(df)

  names(df) <- names(df) |>
    tolower() |>
    stringr::str_replace_all("[^a-z0-9]+", "_") |>
    stringr::str_replace_all("^_+|_+$", "")

  df
}

.detect_delimiter <- function(path) {
  lines <- readLines(
    path,
    warn = FALSE,
    encoding = "UTF-8"
  )

  usable_lines <- lines[
    !stringr::str_detect(lines, "^\\s*#") &
      stringr::str_trim(lines) != ""
  ]

  if (length(usable_lines) == 0) {
    stop("The uploaded delimited file contains no readable rows.")
  }

  first_line <- usable_lines[[1]]

  if (
    stringr::str_count(first_line, "\t") > stringr::str_count(first_line, ",")
  ) {
    "\t"
  } else {
    ","
  }
}

.read_delimited_upload <- function(path, source_type) {
  delimiter <- .detect_delimiter(path)

  if (identical(tolower(source_type), "ctd")) {
    lines <- readLines(
      path,
      warn = FALSE,
      encoding = "UTF-8"
    )

    noncomment_lines <- lines[
      !stringr::str_detect(lines, "^\\s*#") &
        stringr::str_trim(lines) != ""
    ]

    possible_headers <- lines[
      stringr::str_detect(
        stringr::str_to_lower(lines),
        "chemical.?name"
      ) &
        stringr::str_detect(
          stringr::str_to_lower(lines),
          "gene.?symbol"
        )
    ]

    if (length(possible_headers) > 0) {
      header <- possible_headers[[length(possible_headers)]] |>
        stringr::str_replace("^\\s*#+\\s*", "") |>
        stringr::str_replace(
          stringr::regex("^fields\\s*:\\s*", ignore_case = TRUE),
          ""
        )

      input_text <- paste(
        c(header, noncomment_lines),
        collapse = "\n"
      )

      out <- readr::read_delim(
        I(input_text),
        delim = delimiter,
        show_col_types = FALSE,
        trim_ws = TRUE,
        name_repair = "unique"
      )
    } else {
      out <- readr::read_delim(
        path,
        delim = delimiter,
        comment = "#",
        show_col_types = FALSE,
        trim_ws = TRUE,
        name_repair = "unique"
      )
    }
  } else {
    out <- readr::read_delim(
      path,
      delim = delimiter,
      show_col_types = FALSE,
      trim_ws = TRUE,
      comment = "",
      name_repair = "unique"
    )
  }

  .input_standardize_names(out)
}

.validate_single_table <- function(tbl, label) {
  if (is.null(tbl)) {
    stop(label, " could not be read.")
  }

  if (ncol(tbl) == 0) {
    stop(label, " has no columns.")
  }

  if (nrow(tbl) == 0) {
    stop(label, " has zero rows.")
  }

  invisible(TRUE)
}

#' Read an uploaded delimited file or Excel workbook.
#'
#' @param path Uploaded file path, usually input$...$datapath.
#' @param filename Original uploaded filename.
#' @param source_type One of "DESeq2", "BMDExpress3", or "CTD".
#' @param chemical_name Required identity for a single CSV/TSV/TXT file.
#'
#' @return A list with input_type, tables, and manifest.
read_tabular_upload <- function(
  path,
  filename,
  source_type,
  chemical_name = NULL
) {
  if (is.null(path) || !nzchar(path) || !file.exists(path)) {
    stop("The uploaded file is unavailable or no longer exists.")
  }

  if (is.null(filename) || !nzchar(filename)) {
    filename <- basename(path)
  }

  extension <- tools::file_ext(filename) |>
    tolower()

  supported_extensions <- c("csv", "tsv", "txt", "xls", "xlsx")

  if (!extension %in% supported_extensions) {
    stop(
      "Unsupported file type for ",
      source_type,
      ": '.",
      extension,
      "'. ",
      "Supported types are CSV, TSV/TXT, XLS, and XLSX."
    )
  }

  is_workbook <- extension %in% c("xls", "xlsx")

  if (!is_workbook) {
    chemical_name <- chemical_name %||% ""

    if (!nzchar(stringr::str_trim(chemical_name))) {
      stop(
        source_type,
        " was uploaded as a single delimited file. ",
        "Enter a chemical name before uploading or re-upload the file."
      )
    }

    chemical_key <- normalize_worksheet_chemical_key(chemical_name)

    if (!nzchar(chemical_key)) {
      stop(
        "The supplied chemical name for ",
        source_type,
        " does not produce a valid normalized chemical key."
      )
    }

    table <- tryCatch(
      .read_delimited_upload(path, source_type),
      error = function(e) {
        stop(
          "Unable to read ",
          source_type,
          " file '",
          filename,
          "': ",
          e$message
        )
      }
    )

    .validate_single_table(
      table,
      paste0(source_type, " file '", filename, "'")
    )

    manifest <- tibble::tibble(
      source_type = source_type,
      filename = filename,
      original_sheet_name = chemical_name,
      chemical_key = chemical_key,
      n_rows = nrow(table),
      n_columns = ncol(table),
      read_status = "ok",
      warning = NA_character_,
      error_message = NA_character_
    )

    return(list(
      input_type = "single",
      tables = stats::setNames(list(table), chemical_key),
      manifest = manifest
    ))
  }

  sheets <- tryCatch(
    readxl::excel_sheets(path),
    error = function(e) {
      stop(
        "Unable to inspect Excel workbook '",
        filename,
        "': ",
        e$message
      )
    }
  )

  if (length(sheets) == 0) {
    stop("Excel workbook '", filename, "' contains no worksheets.")
  }

  sheet_keys <- normalize_worksheet_chemical_key(sheets)

  if (any(!nzchar(sheet_keys))) {
    invalid_sheets <- sheets[!nzchar(sheet_keys)]

    stop(
      "Excel workbook '",
      filename,
      "' contains worksheet name(s) that cannot be normalized: ",
      paste(shQuote(invalid_sheets), collapse = ", "),
      "."
    )
  }

  duplicate_keys <- unique(sheet_keys[duplicated(sheet_keys)])

  if (length(duplicate_keys) > 0) {
    duplicate_messages <- vapply(
      duplicate_keys,
      function(key) {
        duplicate_sheets <- sheets[sheet_keys == key]

        paste0(
          "normalized key '",
          key,
          "' from sheets ",
          paste(shQuote(duplicate_sheets), collapse = ", ")
        )
      },
      character(1)
    )

    stop(
      "Workbook '",
      filename,
      "' has duplicate normalized worksheet chemical keys: ",
      paste(duplicate_messages, collapse = "; "),
      ". Rename the worksheets so each normalized key is unique."
    )
  }

  tables <- list()
  manifest_rows <- vector("list", length(sheets))

  for (i in seq_along(sheets)) {
    sheet_name <- sheets[[i]]
    chemical_key <- sheet_keys[[i]]

    result <- tryCatch(
      {
        table <- readxl::read_excel(
          path,
          sheet = sheet_name,
          .name_repair = "unique"
        ) |>
          .input_standardize_names()

        .validate_single_table(
          table,
          paste0(
            source_type,
            " worksheet '",
            sheet_name,
            "' in workbook '",
            filename,
            "'"
          )
        )

        list(
          table = table,
          read_status = "ok",
          warning = NA_character_,
          error_message = NA_character_
        )
      },
      error = function(e) {
        list(
          table = NULL,
          read_status = "error",
          warning = NA_character_,
          error_message = e$message
        )
      }
    )

    if (identical(result$read_status, "ok")) {
      tables[[chemical_key]] <- result$table
    }

    manifest_rows[[i]] <- tibble::tibble(
      source_type = source_type,
      filename = filename,
      original_sheet_name = sheet_name,
      chemical_key = chemical_key,
      n_rows = if (is.null(result$table)) NA_integer_ else nrow(result$table),
      n_columns = if (is.null(result$table)) {
        NA_integer_
      } else {
        ncol(result$table)
      },
      read_status = result$read_status,
      warning = result$warning,
      error_message = result$error_message
    )
  }

  manifest <- dplyr::bind_rows(manifest_rows)

  failed <- manifest |>
    dplyr::filter(read_status != "ok")

  if (nrow(failed) > 0) {
    details <- failed |>
      dplyr::transmute(
        detail = paste0(
          "'",
          original_sheet_name,
          "' [",
          chemical_key,
          "]: ",
          error_message
        )
      ) |>
      dplyr::pull(detail)

    stop(
      "Workbook '",
      filename,
      "' has unreadable or invalid worksheet(s): ",
      paste(details, collapse = "; ")
    )
  }

  list(
    input_type = "workbook",
    tables = tables,
    manifest = manifest
  )
}

.empty_input_manifest <- function(source_type) {
  tibble::tibble(
    source_type = character(),
    filename = character(),
    original_sheet_name = character(),
    chemical_key = character(),
    n_rows = integer(),
    n_columns = integer(),
    read_status = character(),
    warning = character(),
    error_message = character()
  )
}

.input_manifest_for_alignment <- function(input_object, prefix) {
  if (is.null(input_object)) {
    return(tibble::tibble(
      chemical_key = character(),
      !!paste0(prefix, "_sheet_name") := character(),
      !!paste0("has_", prefix) := logical()
    ))
  }

  input_object$manifest |>
    dplyr::filter(read_status == "ok") |>
    dplyr::transmute(
      chemical_key,
      !!paste0(prefix, "_sheet_name") := original_sheet_name,
      !!paste0("has_", prefix) := TRUE
    )
}

#' Validate chemical-key alignment across uploaded source tables.
#'
#' CTD is optional and does not determine signature readiness.
validate_workbook_alignment <- function(
  deg_input,
  bmd_input,
  ctd_input = NULL
) {
  deg_tbl <- .input_manifest_for_alignment(deg_input, "deseq2")
  bmd_tbl <- .input_manifest_for_alignment(bmd_input, "bmdexpress")
  ctd_tbl <- .input_manifest_for_alignment(ctd_input, "ctd")

  all_keys <- sort(unique(c(
    deg_tbl$chemical_key,
    bmd_tbl$chemical_key,
    ctd_tbl$chemical_key
  )))

  if (length(all_keys) == 0) {
    return(tibble::tibble(
      chemical_key = character(),
      deseq2_sheet_name = character(),
      bmdexpress_sheet_name = character(),
      ctd_sheet_name = character(),
      has_deseq2 = logical(),
      has_bmdexpress = logical(),
      has_ctd = logical(),
      ready_for_signature = logical(),
      validation_status = character(),
      warning = character()
    ))
  }

  base <- tibble::tibble(chemical_key = all_keys)

  alignment <- base |>
    dplyr::left_join(deg_tbl, by = "chemical_key") |>
    dplyr::left_join(bmd_tbl, by = "chemical_key") |>
    dplyr::left_join(ctd_tbl, by = "chemical_key") |>
    dplyr::mutate(
      has_deseq2 = dplyr::coalesce(has_deseq2, FALSE),
      has_bmdexpress = dplyr::coalesce(has_bmdexpress, FALSE),
      has_ctd = dplyr::coalesce(has_ctd, FALSE),
      ready_for_signature = has_deseq2 & has_bmdexpress,
      validation_status = dplyr::case_when(
        ready_for_signature ~ "ready",
        !has_deseq2 & !has_bmdexpress ~ "ctd_only_unmatched",
        !has_deseq2 ~ "missing_deseq2",
        !has_bmdexpress ~ "missing_bmdexpress",
        TRUE ~ "invalid"
      ),
      warning = dplyr::case_when(
        ready_for_signature & !has_ctd ~
          "CTD is not available for this chemical; signature analysis remains available.",
        !has_deseq2 & has_bmdexpress ~
          "BMDExpress worksheet has no matching DESeq2 worksheet.",
        has_deseq2 & !has_bmdexpress ~
          "DESeq2 worksheet has no matching BMDExpress worksheet.",
        !has_deseq2 & !has_bmdexpress & has_ctd ~
          "CTD worksheet has no matching DESeq2/BMDExpress pair.",
        TRUE ~ NA_character_
      )
    ) |>
    dplyr::select(
      chemical_key,
      deseq2_sheet_name,
      bmdexpress_sheet_name,
      ctd_sheet_name,
      has_deseq2,
      has_bmdexpress,
      has_ctd,
      ready_for_signature,
      validation_status,
      warning
    )

  alignment
}
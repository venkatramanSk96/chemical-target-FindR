# R/reporting.R

sanitize_excel_sheet_name <- function(x, used = character()) {
  x <- gsub("[\\\\/:*?\\[\\]]", "_", x)
  x <- substr(x, 1, 31)

  if (!nzchar(x)) {
    x <- "Sheet"
  }

  base <- x
  i <- 1L

  while (x %in% used) {
    suffix <- paste0("_", i)
    x <- paste0(
      substr(base, 1, 31 - nchar(suffix)),
      suffix
    )
    i <- i + 1L
  }

  x
}

write_xlsx_report <- function(
  path,
  report_tables
) {
  if (!requireNamespace("openxlsx", quietly = TRUE)) {
    stop("Package 'openxlsx' is required for XLSX report generation.")
  }

  wb <- openxlsx::createWorkbook()
  used_names <- character()
  excel_row_limit <- 1048576L

  for (table_name in names(report_tables)) {
    table <- report_tables[[table_name]]

    if (is.null(table)) {
      next
    }

    table <- tibble::as_tibble(table)

    chunks <- split(
      seq_len(max(nrow(table), 1L)),
      ceiling(seq_len(max(nrow(table), 1L)) / excel_row_limit)
    )

    for (i in seq_along(chunks)) {
      sheet_base <- if (length(chunks) == 1) {
        table_name
      } else {
        paste0(table_name, "_", i)
      }

      sheet_name <- sanitize_excel_sheet_name(
        sheet_base,
        used_names
      )

      used_names <- c(used_names, sheet_name)

      openxlsx::addWorksheet(
        wb,
        sheet_name
      )

      chunk <- if (nrow(table) == 0) {
        table
      } else {
        table[chunks[[i]], , drop = FALSE]
      }

      openxlsx::writeData(
        wb,
        sheet = sheet_name,
        x = chunk,
        withFilter = TRUE
      )

      openxlsx::freezePane(
        wb,
        sheet = sheet_name,
        firstRow = TRUE
      )
    }
  }

  openxlsx::saveWorkbook(
    wb,
    path,
    overwrite = TRUE
  )
}
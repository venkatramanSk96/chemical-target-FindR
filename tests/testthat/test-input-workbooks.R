library(testthat)
library(tibble)
library(dplyr)
library(readr)
library(writexl)

source(file.path("R", "input_workbooks.R"))

make_deg_table <- function() {
  tibble(
    gene = c("TP53", "NFKB1", "EGFR"),
    log2FoldChange = c(1.2, -0.8, 0.5),
    pvalue = c(0.001, 0.01, 0.03),
    padj = c(0.01, 0.04, 0.08)
  )
}

make_bmd_table <- function() {
  tibble(
    gene = c("TP53", "NFKB1", "EGFR"),
    BMD = c(10, 20, 30),
    pvalue = c(0.001, 0.01, 0.02),
    FDR = c(0.01, 0.04, 0.04)
  )
}

test_that("a CSV is read as a single named chemical input", {
  csv_file <- tempfile(fileext = ".csv")

  readr::write_csv(make_deg_table(), csv_file)

  result <- read_tabular_upload(
    path = csv_file,
    filename = "deseq2.csv",
    source_type = "DESeq2",
    chemical_name = "Acetaminophen"
  )

  expect_identical(result$input_type, "single")
  expect_named(result$tables, "acetaminophen")
  expect_equal(nrow(result$tables$acetaminophen), 3)
  expect_equal(result$manifest$original_sheet_name, "Acetaminophen")
  expect_equal(result$manifest$chemical_key, "acetaminophen")
  expect_equal(result$manifest$read_status, "ok")
})

test_that("a multi-sheet XLSX workbook is read by normalized worksheet key", {
  xlsx_file <- tempfile(fileext = ".xlsx")

  writexl::write_xlsx(
    list(
      "Acetaminophen" = make_deg_table(),
      "Benzo[a]pyrene" = make_deg_table(),
      "Lead acetate" = make_deg_table()
    ),
    xlsx_file
  )

  result <- read_tabular_upload(
    path = xlsx_file,
    filename = "deg_workbook.xlsx",
    source_type = "DESeq2"
  )

  expect_identical(result$input_type, "workbook")
  expect_setequal(
    names(result$tables),
    c("acetaminophen", "benzo_a_pyrene", "lead_acetate")
  )
  expect_equal(nrow(result$manifest), 3)
  expect_true(all(result$manifest$read_status == "ok"))
  expect_true(all(result$manifest$n_rows == 3))
  expect_true(all(result$manifest$n_columns == 4))
})

test_that("DESeq2 and BMDExpress worksheets match by normalized chemical key", {
  deg_file <- tempfile(fileext = ".xlsx")
  bmd_file <- tempfile(fileext = ".xlsx")

  writexl::write_xlsx(
    list(
      "Acetaminophen" = make_deg_table(),
      "Benzo[a]pyrene" = make_deg_table(),
      "Lead acetate" = make_deg_table()
    ),
    deg_file
  )

  writexl::write_xlsx(
    list(
      "acetaminophen" = make_bmd_table(),
      "Benzo a pyrene" = make_bmd_table(),
      "Lead-acetate" = make_bmd_table()
    ),
    bmd_file
  )

  deg_input <- read_tabular_upload(
    deg_file,
    "deg.xlsx",
    "DESeq2"
  )

  bmd_input <- read_tabular_upload(
    bmd_file,
    "bmd.xlsx",
    "BMDExpress3"
  )

  manifest <- validate_workbook_alignment(
    deg_input = deg_input,
    bmd_input = bmd_input
  )

  expect_equal(nrow(manifest), 3)
  expect_true(all(manifest$ready_for_signature))
  expect_true(all(manifest$has_deseq2))
  expect_true(all(manifest$has_bmdexpress))
  expect_true(all(!manifest$has_ctd))
  expect_true(all(manifest$validation_status == "ready"))
})

test_that("unmatched worksheets are reported in the alignment manifest", {
  deg_file <- tempfile(fileext = ".xlsx")
  bmd_file <- tempfile(fileext = ".xlsx")

  writexl::write_xlsx(
    list(
      "Acetaminophen" = make_deg_table(),
      "Lead acetate" = make_deg_table()
    ),
    deg_file
  )

  writexl::write_xlsx(
    list(
      "Acetaminophen" = make_bmd_table(),
      "Mercury chloride" = make_bmd_table()
    ),
    bmd_file
  )

  deg_input <- read_tabular_upload(
    deg_file,
    "deg.xlsx",
    "DESeq2"
  )

  bmd_input <- read_tabular_upload(
    bmd_file,
    "bmd.xlsx",
    "BMDExpress3"
  )

  manifest <- validate_workbook_alignment(
    deg_input = deg_input,
    bmd_input = bmd_input
  )

  acetaminophen <- manifest |>
    filter(chemical_key == "acetaminophen")

  lead_acetate <- manifest |>
    filter(chemical_key == "lead_acetate")

  mercury <- manifest |>
    filter(chemical_key == "mercury_chloride")

  expect_true(acetaminophen$ready_for_signature)
  expect_false(lead_acetate$ready_for_signature)
  expect_false(mercury$ready_for_signature)
  expect_equal(lead_acetate$validation_status, "missing_bmdexpress")
  expect_equal(mercury$validation_status, "missing_deseq2")
  expect_match(
    lead_acetate$warning,
    "no matching BMDExpress worksheet"
  )
  expect_match(
    mercury$warning,
    "no matching DESeq2 worksheet"
  )
})

test_that("duplicate normalized worksheet keys are rejected", {
  xlsx_file <- tempfile(fileext = ".xlsx")

  writexl::write_xlsx(
    list(
      "Lead acetate" = make_deg_table(),
      "Lead-acetate" = make_deg_table()
    ),
    xlsx_file
  )

  expect_error(
    read_tabular_upload(
      xlsx_file,
      "duplicate_keys.xlsx",
      "DESeq2"
    ),
    regexp = "duplicate normalized worksheet chemical keys.*lead_acetate"
  )
})

test_that("CTD is optional and does not affect signature readiness", {
  deg_file <- tempfile(fileext = ".xlsx")
  bmd_file <- tempfile(fileext = ".xlsx")

  writexl::write_xlsx(
    list("Acetaminophen" = make_deg_table()),
    deg_file
  )

  writexl::write_xlsx(
    list("Acetaminophen" = make_bmd_table()),
    bmd_file
  )

  deg_input <- read_tabular_upload(
    deg_file,
    "deg.xlsx",
    "DESeq2"
  )

  bmd_input <- read_tabular_upload(
    bmd_file,
    "bmd.xlsx",
    "BMDExpress3"
  )

  manifest <- validate_workbook_alignment(
    deg_input = deg_input,
    bmd_input = bmd_input,
    ctd_input = NULL
  )

  expect_equal(nrow(manifest), 1)
  expect_true(manifest$ready_for_signature)
  expect_false(manifest$has_ctd)
  expect_equal(manifest$validation_status, "ready")
  expect_match(manifest$warning, "CTD is not available")
})
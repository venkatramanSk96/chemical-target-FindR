# data/ctd/build_ctd_chemical_gene_reference.R
#
# Builds a local, app-ready CTD chemical-gene reference database from the
# official CTD Chemical-Gene Interactions download.
#
# Input:
#   data/ctd/CTD_chem_gene_ixns.tsv.gz
#
# Outputs:
#   data/ctd/ctd_chemical_gene_reference.rds
#   data/ctd/ctd_reference_metadata.csv
#
# Do not modify the original CTD download. This script creates a derived,
# normalized local reference for connectivity-perturbagen target mapping.

suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(stringr)
  library(tibble)
})

ctd_dir <- file.path("data", "ctd")

input_file <- file.path(
  ctd_dir,
  "CTD_chem_gene_ixns.tsv.gz"
)

output_file <- file.path(
  ctd_dir,
  "ctd_chemical_gene_reference.rds"
)

metadata_file <- file.path(
  ctd_dir,
  "ctd_reference_metadata.csv"
)

if (!file.exists(input_file)) {
  stop(
    "Could not find the official CTD download:\n  ",
    normalizePath(input_file, mustWork = FALSE),
    "\n\nDownload the CTD Chemical-Gene Interactions file from ",
    "https://ctdbase.org/downloads/ and save it with this filename."
  )
}

normalize_ctd_chemical_key <- function(x) {
  x |>
    as.character() |>
    str_trim() |>
    str_to_lower() |>
    str_replace_all("[^a-z0-9]+", "") |>
    na_if("")
}

# ------------------------------------------------------------------
# Read official CTD files.
#
# CTD downloads contain comment/metadata lines and usually have a field
# header that begins with "# ChemicalName".
# ------------------------------------------------------------------

raw_lines <- readLines(
  input_file,
  warn = FALSE,
  encoding = "UTF-8"
)

if (length(raw_lines) == 0) {
  stop("The CTD source file is empty.")
}

header_index <- grep(
  "^#?\\s*ChemicalName\\t",
  raw_lines,
  ignore.case = TRUE
)[1]

if (is.na(header_index)) {
  stop(
    "Could not find the CTD tabular header beginning with ChemicalName. ",
    "Confirm this is the CTD Chemical-Gene Interactions download."
  )
}

header <- raw_lines[[header_index]] |>
  str_replace("^#\\s*", "")

data_lines <- raw_lines[
  seq.int(header_index + 1, length(raw_lines))
]

data_lines <- data_lines[
  str_trim(data_lines) != "" &
    !str_detect(data_lines, "^#")
]

if (length(data_lines) == 0) {
  stop("The CTD source file contains no records after its header.")
}

ctd_raw <- readr::read_tsv(
  I(paste(c(header, data_lines), collapse = "\n")),
  show_col_types = FALSE,
  name_repair = "unique",
  progress = FALSE
)

names(ctd_raw) <- names(ctd_raw) |>
  tolower() |>
  str_replace_all("[^a-z0-9]+", "_") |>
  str_replace_all("^_+|_+$", "")

required_columns <- c(
  "chemicalname",
  "chemicalid",
  "genesymbol",
  "geneid",
  "organism",
  "interaction"
)

missing_columns <- setdiff(
  required_columns,
  names(ctd_raw)
)

if (length(missing_columns) > 0) {
  stop(
    "The CTD file is missing expected column(s): ",
    paste(missing_columns, collapse = ", "),
    ". Available columns: ",
    paste(names(ctd_raw), collapse = ", ")
  )
}

# Preserve selected official fields. Optional fields are created when absent.
ctd_reference <- ctd_raw |>
  transmute(
    chemical = as.character(chemicalname),
    chemical_key = normalize_ctd_chemical_key(chemicalname),
    chemical_id = as.character(chemicalid),

    cas_rn = if ("casrn" %in% names(ctd_raw)) {
      as.character(casrn)
    } else {
      NA_character_
    },

    target = as.character(genesymbol),
    gene_id = as.character(geneid),

    interaction = as.character(interaction),

    interaction_actions = if ("interactionactions" %in% names(ctd_raw)) {
      as.character(interactionactions)
    } else {
      NA_character_
    },

    organism = as.character(organism),

    pubmed_ids = if ("pubmedids" %in% names(ctd_raw)) {
      as.character(pubmedids)
    } else {
      NA_character_
    },

    reference_count = if ("pubmedids" %in% names(ctd_raw)) {
      ifelse(
        is.na(pubmedids) | str_trim(pubmedids) == "",
        0L,
        str_count(as.character(pubmedids), "\\|") + 1L
      )
    } else {
      1L
    },

    source = "CTD local chemical-gene reference",
    database_release = basename(input_file)
  ) |>
  mutate(
    target = target |>
      str_trim() |>
      str_to_upper(),

    chemical = str_trim(chemical),

    reference_count = as.integer(reference_count)
  ) |>
  filter(
    !is.na(chemical),
    chemical != "",
    !is.na(chemical_key),
    chemical_key != "",
    !is.na(target),
    target != ""
  ) |>
  distinct()

saveRDS(
  ctd_reference,
  output_file,
  compress = "xz"
)

metadata <- tibble(
  source = "Comparative Toxicogenomics Database (CTD)",
  source_file = basename(input_file),
  source_url = "https://ctdbase.org/downloads/",
  processed_file = basename(output_file),
  imported_at = as.character(Sys.time()),
  n_records = nrow(ctd_reference),
  n_chemicals = n_distinct(ctd_reference$chemical_key),
  n_genes = n_distinct(ctd_reference$target),
  r_version = R.version.string
)

readr::write_csv(
  metadata,
  metadata_file
)

message(
  "\nCreated local CTD perturbagen reference:\n  ",
  normalizePath(output_file),
  "\n\nMetadata:\n  ",
  normalizePath(metadata_file),
  "\n\nRecords: ",
  nrow(ctd_reference),
  "\nChemicals: ",
  n_distinct(ctd_reference$chemical_key),
  "\nGenes: ",
  n_distinct(ctd_reference$target),
  "\n"
)
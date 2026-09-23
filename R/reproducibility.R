# R/reproducibility.R

build_reproducibility_metadata <- function(
  app_version,
  run_id,
  selected_chemicals,
  chemical_manifest,
  deg_input,
  bmd_input,
  ctd_input,
  evidence_manifest,
  scoring_settings,
  connectivity_settings,
  pathway_settings
) {
  list(
    app_version = app_version,
    run_id = run_id,
    created_at = as.character(Sys.time()),
    r_version = R.version.string,
    operating_system = Sys.info()[["sysname"]],
    platform = R.version$platform,
    selected_chemicals = selected_chemicals,
    workbook_manifest = chemical_manifest,
    original_filenames = list(
      DESeq2 = deg_input$manifest$filename %||% character(),
      BMDExpress3 = bmd_input$manifest$filename %||% character(),
      CTD = ctd_input$manifest$filename %||% character()
    ),
    scoring_settings = scoring_settings,
    connectivity_settings = connectivity_settings,
    pathway_settings = pathway_settings,
    evidence_manifest = evidence_manifest,
    package_versions = vapply(
      c(
        "shiny",
        "dplyr",
        "readr",
        "readxl",
        "DT",
        "ggplot2",
        "plotly"
      ),
      function(package_name) {
        if (requireNamespace(package_name, quietly = TRUE)) {
          as.character(utils::packageVersion(package_name))
        } else {
          NA_character_
        }
      },
      character(1)
    )
  )
}
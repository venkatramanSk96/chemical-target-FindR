# R/experimental_evidence/evidence_module.R

mod_experimental_evidence_ui <- function(id) {
  ns <- shiny::NS(id)

  shinydashboard::tabItem(
    tabName = "experimental_evidence",

    shiny::fluidRow(
      shinydashboard::box(
        width = 12,
        title = "Experimental Chemical–Target Evidence",
        status = "primary",
        solidHeader = TRUE,

        shiny::helpText(
          "Evidence is imported only from user-uploaded files or local ",
          "official database exports. No live evidence APIs are queried."
        ),

        shiny::fluidRow(
          shiny::column(
            3,
            shiny::selectInput(
              ns("source"),
              "Evidence source",
              choices = c(
                "CTD",
                "ChEMBL",
                "BindingDB",
                "PubChem BioAssay",
                "STITCH",
                "STRING",
                "Literature"
              )
            )
          ),
          shiny::column(
            3,
            shiny::fileInput(
              ns("evidence_files"),
              "Upload evidence file(s)",
              multiple = TRUE,
              accept = c(
                ".csv",
                ".tsv",
                ".txt",
                ".xls",
                ".xlsx",
                "text/csv",
                "text/tab-separated-values",
                "text/plain",
                "application/vnd.ms-excel",
                "application/vnd.openxmlformats-officedocument.spreadsheetml.sheet"
              )
            )
          ),
          shiny::column(
            3,
            shiny::textInput(
              ns("database_release"),
              "Database release/version",
              value = ""
            )
          ),
          shiny::column(
            3,
            shiny::selectInput(
              ns("chemical_form"),
              "Chemical form",
              choices = CHEMICAL_FORMS,
              selected = "unknown"
            )
          )
        ),

        shiny::fluidRow(
          shiny::column(
            3,
            shiny::textInput(
              ns("chemical_name"),
              "Chemical name / form confirmation",
              value = ""
            )
          ),
          shiny::column(
            3,
            shiny::textInput(
              ns("cas_rn"),
              "Optional CAS RN",
              value = ""
            )
          ),
          shiny::column(
            3,
            shiny::textInput(
              ns("pubchem_cid"),
              "Optional PubChem CID",
              value = ""
            )
          ),
          shiny::column(
            3,
            shiny::textInput(
              ns("inchikey"),
              "Optional InChIKey",
              value = ""
            )
          )
        ),

        shiny::fluidRow(
          shiny::column(
            3,
            shiny::textInput(
              ns("chembl_id"),
              "Optional ChEMBL molecule ID",
              value = ""
            )
          ),
          shiny::column(
            3,
            shiny::textInput(
              ns("organism_filter"),
              "Organism filter",
              value = "Homo sapiens"
            )
          ),
          shiny::column(
            3,
            shiny::numericInput(
              ns("minimum_pchembl"),
              "Minimum pChEMBL",
              value = 6,
              min = 0,
              step = 0.5
            )
          ),
          shiny::column(
            3,
            shiny::checkboxGroupInput(
              ns("endpoints"),
              "Endpoints",
              choices = c("Ki", "Kd", "IC50", "EC50"),
              selected = c("Ki", "Kd", "IC50", "EC50"),
              inline = TRUE
            )
          )
        ),

        shiny::fluidRow(
          shiny::column(
            3,
            shiny::numericInput(
              ns("minimum_publications"),
              "Minimum publications",
              value = 0,
              min = 0,
              step = 1
            )
          ),
          shiny::column(
            3,
            shiny::checkboxInput(
              ns("include_hts"),
              "Include HTS / preliminary screens",
              value = FALSE
            )
          ),
          shiny::column(
            3,
            shiny::checkboxInput(
              ns("quantitative_only"),
              "Quantitative evidence only",
              value = FALSE
            )
          ),
          shiny::column(
            3,
            shiny::checkboxInput(
              ns("high_confidence_only"),
              "High confidence only (Tier 1/2)",
              value = FALSE
            )
          )
        ),

        shiny::actionButton(
          ns("inspect_file"),
          "Inspect uploaded file",
          class = "btn-info"
        ),

        shiny::actionButton(
          ns("import_evidence"),
          "Normalize and import evidence",
          class = "btn-primary"
        )
      )
    ),

    shiny::fluidRow(
      shinydashboard::box(
        width = 12,
        title = "Uploaded-file manifest and proposed column mapping",
        status = "info",
        solidHeader = TRUE,
        shiny::selectInput(
          ns("selected_upload_id"),
          "File to inspect for column mapping",
          choices = character()
        ),

        shiny::selectInput(
          ns("selected_sheet"),
          "Worksheet/table to inspect for column mapping",
          choices = character()
        ),
        DT::DTOutput(ns("evidence_manifest")),
        shiny::br(),

        shiny::verbatimTextOutput(ns("detected_columns")),
        shiny::uiOutput(ns("mapping_ui"))
      )
    ),

    shiny::fluidRow(
      shinydashboard::box(
        width = 12,
        title = "Parser status",
        status = "info",
        solidHeader = TRUE,

        DT::DTOutput(ns("parser_status")),
        shiny::verbatimTextOutput(ns("parser_warnings"))
      )
    ),

    shiny::fluidRow(
      shinydashboard::box(
        width = 12,
        title = "Normalized evidence summary",
        status = "primary",
        solidHeader = TRUE,

        DT::DTOutput(ns("evidence_summary")),
        shiny::br(),

        shiny::downloadButton(
          ns("download_summary_csv"),
          "Download summary CSV"
        ),
        shiny::downloadButton(
          ns("download_summary_tsv"),
          "Download summary TSV"
        )
      )
    ),

    shiny::fluidRow(
      shinydashboard::box(
        width = 12,
        title = "Evidence-level table",
        status = "info",
        solidHeader = TRUE,
        collapsible = TRUE,
        collapsed = TRUE,

        DT::DTOutput(ns("evidence_table")),
        shiny::br(),

        shiny::downloadButton(
          ns("download_evidence_csv"),
          "Download evidence CSV"
        ),
        shiny::downloadButton(
          ns("download_evidence_tsv"),
          "Download evidence TSV"
        )
      )
    )
  )
}

mod_experimental_evidence_server <- function(
  id,
  app_version = "unknown", 
  on_import = NULL
) {
  shiny::moduleServer(
    id,
    function(input, output, session) {
      ns <- session$ns

      rv <- shiny::reactiveValues(
        imported = NULL,

        # One entry per uploaded file.
        uploads = list(),

        # Combined manifest across all selected files/sheets.
        upload_manifest = tibble::tibble(),

        detected_mapping = list(),
        selected_upload_id = NULL,
        selected_sheet = NULL
      )

     selected_table <- shiny::reactive({
      shiny::req(rv$uploads)
      shiny::req(rv$selected_upload_id)
      shiny::req(rv$selected_sheet)

      rv$uploads[[rv$selected_upload_id]]$upload$tables[[
        rv$selected_sheet
      ]]
    })
      observeEvent(input$inspect_file, {
        shiny::req(input$evidence_files)

        tryCatch(
          {
            uploaded_files <- input$evidence_files

            rv$uploads <- list()
            manifest_rows <- list()

            for (i in seq_len(nrow(uploaded_files))) {
              filename <- uploaded_files$name[[i]]
              datapath <- uploaded_files$datapath[[i]]

              upload <- read_evidence_upload(
                path = datapath,
                filename = filename
              )

              upload_id <- paste0(
                tools::file_path_sans_ext(filename),
                "__file_",
                i
              )

              rv$uploads[[upload_id]] <- list(
                filename = filename,
                upload = upload
              )

              sheet_rows <- upload$manifest |>
                dplyr::mutate(
                  upload_id = upload_id,
                  filename = filename,
                  source_selected_in_ui = input$source,
                  .before = 1
                )

              # Apply sheet-name routing when a worksheet follows:
              # <chemical_key>__<source>
              if ("uploaded_sheet" %in% names(sheet_rows)) {
                routing <- lapply(
                  sheet_rows$uploaded_sheet,
                  function(sheet_name) {
                    if (is.na(sheet_name) || !nzchar(sheet_name)) {
                      list(
                        chemical_key = NA_character_,
                        source_key = tolower(input$source)
                      )
                    } else {
                      parse_evidence_sheet_identity(
                        sheet_name = sheet_name,
                        default_source = input$source
                      )
                    }
                  }
                )

                sheet_rows$chemical_key_from_sheet <- vapply(
                  routing,
                  function(x) x$chemical_key,
                  character(1)
                )

                sheet_rows$source_key_from_sheet <- vapply(
                  routing,
                  function(x) x$source_key,
                  character(1)
                )
              } else {
                sheet_rows$chemical_key_from_sheet <- NA_character_
                sheet_rows$source_key_from_sheet <- tolower(input$source)
              }

              manifest_rows[[i]] <- sheet_rows
            }

            rv$upload_manifest <- dplyr::bind_rows(manifest_rows)

            # Select the first imported file and its first available table/sheet
            # for column inspection and optional mapping override.
            first_upload_id <- names(rv$uploads)[[1]]

            rv$selected_upload_id <- first_upload_id
            rv$selected_sheet <- names(
              rv$uploads[[first_upload_id]]$upload$tables
            )[[1]]

            rv$detected_mapping <- detect_evidence_columns(
              selected_table(),
              input$source
            )

            shiny::showNotification(
              paste(
                nrow(uploaded_files),
                "evidence file(s) inspected.",
                "Review the manifest and proposed mapping."
              ),
              type = "message"
            )
          },
          error = function(e) {
            shiny::showNotification(
              paste(
                "Evidence file error:",
                e$message
              ),
              type = "error",
              duration = 12
            )
          }
        )
      })
observeEvent(
  rv$uploads,
  {
    if (length(rv$uploads) == 0) {
      return()
    }

    upload_choices <- vapply(
      rv$uploads,
      function(x) x$filename,
      character(1)
    )

    updateSelectInput(
      session,
      "selected_upload_id",
      choices = upload_choices,
      selected = names(rv$uploads)[[1]]
    )
  },
  ignoreInit = TRUE
)

observeEvent(
  input$selected_upload_id,
  {
    shiny::req(input$selected_upload_id)
    shiny::req(rv$uploads[[input$selected_upload_id]])

    sheet_choices <- names(
      rv$uploads[[input$selected_upload_id]]$upload$tables
    )

    updateSelectInput(
      session,
      "selected_sheet",
      choices = sheet_choices,
      selected = sheet_choices[[1]]
    )

    rv$selected_upload_id <- input$selected_upload_id
    rv$selected_sheet <- sheet_choices[[1]]
  },
  ignoreInit = TRUE
)

observeEvent(
  input$selected_sheet,
  {
    shiny::req(input$selected_upload_id)
    shiny::req(input$selected_sheet)

    rv$selected_upload_id <- input$selected_upload_id
    rv$selected_sheet <- input$selected_sheet

    rv$detected_mapping <- detect_evidence_columns(
      selected_table(),
      input$source
    )
  },
  ignoreInit = TRUE
)
      output$evidence_manifest <- DT::renderDT({
        shiny::req(rv$upload_manifest)

        DT::datatable(
          rv$upload_manifest,
          rownames = FALSE,
          filter = "top",
          options = list(
            pageLength = 20,
            scrollX = TRUE
          )
        )
      })

      output$detected_columns <- shiny::renderPrint({
        shiny::req(rv$uploads)
        shiny::req(rv$selected_upload_id)
        shiny::req(rv$selected_sheet)

        selected_filename <- rv$uploads[[rv$selected_upload_id]]$filename

        cat("Selected file:", selected_filename, "\n")
        cat("Selected sheet/table:", rv$selected_sheet, "\n\n")

        cat("Detected columns:\n")
        print(names(selected_table()))

        cat("\nProposed mapping:\n")
        print(rv$detected_mapping)
      })

      output$mapping_ui <- shiny::renderUI({
        shiny::req(rv$upload)

        columns <- c(
          stats::setNames("", ""),
          stats::setNames(
            names(selected_table()),
            names(selected_table())
          )
        )

        mapping_names <- c(
          "chemical_name",
          "chemical_id",
          "gene_symbol",
          "protein_id",
          "target_name",
          "organism",
          "interaction",
          "endpoint",
          "value",
          "units",
          "pchembl_value",
          "assay_id",
          "source_record_id",
          "publication_id",
          "doi",
          "document_id"
        )

        shiny::tagList(
          shiny::tags$h4("Column mapping overrides"),
          shiny::helpText(
            "Blank values retain the proposed mapping. Required mappings are ",
            "not guessed when multiple plausible columns exist."
          ),
          shiny::fluidRow(
            lapply(
              mapping_names,
              function(mapping_name) {
                shiny::column(
                  width = 3,
                  shiny::selectInput(
                    ns(paste0("map_", mapping_name)),
                    mapping_name,
                    choices = columns,
                    selected = rv$detected_mapping[[mapping_name]] %||% ""
                  )
                )
              }
            )
          )
        )
      })

      mapping_overrides <- shiny::reactive({
        mapping_names <- c(
          "chemical_name",
          "chemical_id",
          "gene_symbol",
          "protein_id",
          "target_name",
          "organism",
          "interaction",
          "endpoint",
          "value",
          "units",
          "pchembl_value",
          "assay_id",
          "source_record_id",
          "publication_id",
          "doi",
          "document_id"
        )

        out <- lapply(
          mapping_names,
          function(name) {
            input[[paste0("map_", name)]]
          }
        )

        names(out) <- mapping_names
        out
      })

      observeEvent(input$import_evidence, {
  shiny::req(rv$uploads)

  tryCatch(
    {
      filters <- list(
        minimum_pchembl = input$minimum_pchembl,
        endpoints = input$endpoints,
        organism = input$organism_filter,
        minimum_publications = input$minimum_publications,
        include_hts = input$include_hts,
        quantitative_only = input$quantitative_only,
        high_confidence_only = input$high_confidence_only
      )

      all_evidence <- empty_evidence_table()
      all_summary <- tibble::tibble()
      all_status <- empty_parser_status()
      all_warnings <- character()
      import_manifest_rows <- list()
      imported_by_chemical <- list()

      manifest_index <- 0L

      # Loop through every uploaded file.
      for (upload_id in names(rv$uploads)) {
        upload_entry <- rv$uploads[[upload_id]]
        upload <- upload_entry$upload
        filename <- upload_entry$filename

        # Loop through every worksheet/table within that file.
        for (sheet_name in names(upload$tables)) {
          source_table <- upload$tables[[sheet_name]]

          if (is.null(source_table) || nrow(source_table) == 0) {
            all_warnings <- c(
              all_warnings,
              paste(
                "Skipped empty table:",
                filename,
                "/",
                sheet_name
              )
            )

            next
          }

          # Supports sheet names:
          #   acetaminophen__chembl
          #   lead_acetate__bindingdb
          #
          # If no __source suffix is present, use the source selected in UI.
          sheet_identity <- parse_evidence_sheet_identity(
            sheet_name = sheet_name,
            default_source = input$source
          )

          chemical_key <- sheet_identity$chemical_key
          source_key <- sheet_identity$source_key

          if (is.null(source_key) || !nzchar(source_key)) {
            source_key <- tolower(input$source)
          }

          allowed_source_keys <- c(
            "ctd",
            "chembl",
            "bindingdb",
            "pubchem",
            "stitch",
            "string",
            "literature",
            "pubmed",
            "europe pmc"
          )

          if (!source_key %in% allowed_source_keys) {
            all_warnings <- c(
              all_warnings,
              paste(
                "Skipped worksheet with unsupported source key:",
                sheet_name,
                "Expected names such as acetaminophen__chembl."
              )
            )

            next
          }

          # For multi-file/source imports, automatic source-specific
          # column detection is safer than applying an override that was
          # chosen while inspecting a different source worksheet.
          #
          # User mapping overrides are applied only when this is the
          # currently selected file/sheet being inspected.
          use_mapping_overrides <- list()

          if (
            identical(upload_id, rv$selected_upload_id) &&
            identical(sheet_name, rv$selected_sheet)
          ) {
            use_mapping_overrides <- mapping_overrides()
          }

          metadata <- list(
            filename = filename,
            sheet = sheet_name,
            database_release = input$database_release,
            chemical_name = input$chemical_name,
            chemical_id = input$chembl_id,
            chemical_form = input$chemical_form,
            pubchem_cid = input$pubchem_cid,
            inchikey = input$inchikey,
            cas_rn = input$cas_rn,
            app_version = app_version
          )

          parsed <- tryCatch(
            {
              parse_experimental_evidence_source(
                source = source_key,
                data = source_table,
                metadata = metadata,
                mapping_overrides = use_mapping_overrides,
                filters = filters
              )
            },
            error = function(e) {
              list(
                evidence = empty_evidence_table(),
                status = tibble::tibble(
                  source = source_key,
                  filename = filename,
                  sheet = sheet_name,
                  parser = "multi_file_import_handler",
                  parser_version = "1.0.0",
                  status = "failed",
                  n_input_rows = nrow(source_table),
                  n_normalized_rows = 0L,
                  n_unmatched_rows = nrow(source_table),
                  message = NA_character_,
                  warning = NA_character_,
                  error_message = e$message
                ),
                unmatched = source_table,
                warnings = e$message,
                detected_mapping = list()
              )
            }
          )

          parsed$evidence <- as_evidence_table(
            parsed$evidence
          )

          # Ensure a sheet-defined chemical is retained if the source
          # record does not itself supply a chemical identity.
          parsed$evidence <- parsed$evidence |>
            dplyr::mutate(
              chemical_name = dplyr::if_else(
                is.na(chemical_name) | chemical_name == "",
                input$chemical_name %||% chemical_key,
                chemical_name
              ),
              chemical_form = dplyr::if_else(
                is.na(chemical_form) | chemical_form == "",
                input$chemical_form %||% "unknown",
                chemical_form
              ),
              uploaded_filename = filename,
              uploaded_sheet = sheet_name,
              database_release = input$database_release,
              parser_version = dplyr::coalesce(
                parser_version,
                "1.0.0"
              )
            )

          all_evidence <- dplyr::bind_rows(
            all_evidence,
            parsed$evidence
          )

          all_status <- dplyr::bind_rows(
            all_status,
            parsed$status
          )

          all_warnings <- c(
            all_warnings,
            parsed$warnings %||% character()
          )

          manifest_index <- manifest_index + 1L

          import_manifest_rows[[manifest_index]] <- tibble::tibble(
            chemical_key = chemical_key,
            source_key = source_key,
            filename = filename,
            uploaded_sheet = sheet_name,
            n_input_rows = nrow(source_table),
            n_normalized_rows = nrow(parsed$evidence),
            database_release = input$database_release,
            chemical_form = input$chemical_form,
            parser_status = parsed$status$status[[1]] %||% "unknown",
            parser_version = parsed$status$parser_version[[1]] %||% "unknown",
            imported_at = Sys.time()
          )

          imported_by_chemical[[chemical_key]] <-
            imported_by_chemical[[chemical_key]] %||% list()

          imported_by_chemical[[chemical_key]][[source_key]] <- list(
            evidence = parsed$evidence,
            status = parsed$status,
            manifest = import_manifest_rows[[manifest_index]]
          )
        }
      }

      all_evidence <- all_evidence |>
        deduplicate_within_source() |>
        flag_possible_cross_source_duplicates()

      all_summary <- summarize_uploaded_evidence(
        all_evidence
      )

      rv$imported <- list(
        evidence = all_evidence,
        summary = all_summary,
        status = all_status,
        warnings = unique(all_warnings),
        imported_by_chemical = imported_by_chemical,
        import_manifest = dplyr::bind_rows(
          import_manifest_rows
        )
      )

      # Write normalized imported evidence into app-level registry.
      if (is.function(on_import)) {
        on_import(rv$imported)
      }

      n_success <- sum(
        all_status$status %in% c(
          "completed",
          "completed_with_warning"
        )
      )

      n_failed <- sum(
        all_status$status == "failed"
      )

      shiny::showNotification(
        paste(
          "Evidence import finished:",
          nrow(all_evidence),
          "normalized record(s),",
          n_success,
          "successful parser import(s),",
          n_failed,
          "failed parser import(s)."
        ),
        type = if (n_failed > 0) "warning" else "message",
        duration = 12
      )
    },
    error = function(e) {
      shiny::showNotification(
        paste(
          "Evidence import error:",
          e$message
        ),
        type = "error",
        duration = 12
      )
    }
  )
})

      output$parser_status <- DT::renderDT({
        shiny::req(rv$imported)

        DT::datatable(
          rv$imported$status,
          rownames = FALSE,
          options = list(
            pageLength = 10,
            scrollX = TRUE
          )
        )
      })

      output$parser_warnings <- shiny::renderPrint({
        shiny::req(rv$imported)

        if (length(rv$imported$warnings) == 0) {
          cat("No parser warnings.")
        } else {
          cat(
            paste(
              unique(rv$imported$warnings),
              collapse = "\n"
            )
          )
        }
      })

      output$evidence_summary <- DT::renderDT({
        shiny::req(rv$imported)

        summary <- rv$imported$summary |>
          dplyr::filter(
            n_publications >= input$minimum_publications
          )

        DT::datatable(
          summary,
          filter = "top",
          rownames = FALSE,
          options = list(
            pageLength = 15,
            scrollX = TRUE
          )
        )
      })

      output$evidence_table <- DT::renderDT({
        shiny::req(rv$imported)

        DT::datatable(
          rv$imported$evidence,
          filter = "top",
          rownames = FALSE,
          options = list(
            pageLength = 20,
            scrollX = TRUE
          )
        )
      })

      output$download_summary_csv <- shiny::downloadHandler(
        filename = function() {
          "experimental_chemical_target_evidence_summary.csv"
        },
        content = function(file) {
          readr::write_csv(
            rv$imported$summary,
            file
          )
        }
      )

      output$download_summary_tsv <- shiny::downloadHandler(
        filename = function() {
          "experimental_chemical_target_evidence_summary.tsv"
        },
        content = function(file) {
          readr::write_tsv(
            rv$imported$summary,
            file
          )
        }
      )

      output$download_evidence_csv <- shiny::downloadHandler(
        filename = function() {
          "experimental_chemical_target_evidence.csv"
        },
        content = function(file) {
          readr::write_csv(
            rv$imported$evidence,
            file
          )
        }
      )

      output$download_evidence_tsv <- shiny::downloadHandler(
        filename = function() {
          "experimental_chemical_target_evidence.tsv"
        },
        content = function(file) {
          readr::write_tsv(
            rv$imported$evidence,
            file
          )
        }
      )

      shiny::reactive(
        rv$imported
      )
    }
  )
}
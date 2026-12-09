library(testthat)
if (!file.exists("app.R")) withr::local_dir(file.path("..", ".."))
source("app.R")

test_that("data-only projects round-trip tables matrices and enrichment objects", {
  requireNamespace("DOSE")
  result <- empty_chemical_result("a", "Chemical A")
  result$signature <- tibble::tibble(gene = c("TP53", "EGFR"),
                                    logFC = c(1.23456789012345, NaN))
  result$pathway_object <- methods::new("enrichResult")
  state <- stats::setNames(rep(list(NULL), length(PROJECT_STATE_FIELDS)), PROJECT_STATE_FIELDS)
  state$chemical_results <- list(a = result)
  state$comparative_results <- list(matrix = matrix(c(1, NA, 0, .8), nrow = 2,
                                                    dimnames = list(c("a", "b"), c("x", "y"))))
  state$run_status <- empty_run_status()
  state$chemical_manifest <- tibble::tibble()
  file <- tempfile(fileext = ".json")
  on.exit(unlink(file))
  write_analysis_project(state, list(w_pathway = .5, chemicals_multi = c("a", "b")), file, APP_VERSION)
  restored <- read_analysis_project(file)
  expect_equal(restored$state$chemical_results$a$signature, result$signature)
  expect_identical(restored$state$chemical_results$a$signature$logFC, result$signature$logFC)
  expect_equal(restored$state$comparative_results$matrix, state$comparative_results$matrix)
  expect_s4_class(restored$state$chemical_results$a$pathway_object, "enrichResult")
  expect_equal(restored$settings$chemicals_multi, c("a", "b"))
  jsonlite::write_json(list(format = "chemical-target-FindR-project", version = 99), file, auto_unbox = TRUE)
  expect_error(read_analysis_project(file), "incompatible")
  expect_error(decode_project_value(list(type = "environment")), "Unsupported")
})

test_that("projects are gzip-compressed vectorized JSON and legacy projects still load", {
  state <- stats::setNames(rep(list(NULL), length(PROJECT_STATE_FIELDS)), PROJECT_STATE_FIELDS)
  result <- empty_chemical_result("a", "Chemical A")
  result$scored_targets <- tibble::tibble(target = paste0("G", 1:5000),
                                          final_score = c(Inf, -Inf, NaN, NA, runif(4996)))
  state$chemical_results <- list(a = result)
  state$comparative_results <- list()
  state$run_status <- empty_run_status()
  state$chemical_manifest <- tibble::tibble()
  file <- tempfile(fileext = ".json.gz")
  on.exit(unlink(file))
  write_analysis_project(state, list(), file, APP_VERSION)
  expect_identical(readBin(file, "raw", 2), as.raw(c(0x1f, 0x8b)))
  restored <- read_analysis_project(file)$state$chemical_results$a$scored_targets
  expect_identical(restored$final_score, result$scored_targets$final_score)
  expect_identical(restored$target, result$scored_targets$target)
  # Projects saved before compression/vectorization stored each scalar as a one-element array.
  legacy <- function(x) {
    if (!is.list(x) || is.null(x$type)) return(x)
    if (x$type %in% c("character", "double", "integer", "logical")) {
      x$value <- lapply(x$value, function(v) if (is.na(v)) NULL else v)
      return(x)
    }
    if (is.list(x$value)) x$value <- lapply(x$value, legacy)
    x
  }
  payload <- list(format = "chemical-target-FindR-project", version = 1L, app_version = APP_VERSION,
                  r_version = "4.6.0", packages = list(shiny = "1.0"),
                  state = legacy(encode_project_value(state)),
                  settings = encode_project_value(list(w_pathway = .5)))
  old_file <- tempfile(fileext = ".json")
  on.exit(unlink(old_file), add = TRUE)
  jsonlite::write_json(payload, old_file, auto_unbox = TRUE, na = "null", null = "null", digits = NA)
  old <- read_analysis_project(old_file)
  expect_identical(old$state$chemical_results$a$scored_targets$target, result$scored_targets$target)
  expect_equal(old$settings$w_pathway, .5)
})

test_that("long classed JSON is written in full and verified without formatted output", {
  state <- stats::setNames(rep(list(NULL), length(PROJECT_STATE_FIELDS)), PROJECT_STATE_FIELDS)
  state$chemical_results <- list(a = empty_chemical_result("a"))
  state$chemical_results$a$signature <- tibble::tibble(
    gene = c(paste(rep("A", 150000), collapse = ""), "\u03b1\u2014\u03b2")
  )
  state$comparative_results <- list()
  state$run_status <- empty_run_status()
  state$chemical_manifest <- tibble::tibble()
  saved <- tempfile()
  on.exit(unlink(saved))
  stages <- character()
  expect_s3_class(jsonlite::toJSON(list(value = "x")), "json")
  writer <- write_analysis_project
  environment(writer) <- new.env(parent = environment(write_analysis_project))
  environment(writer)$writeLines <- function(...) stop("Formatted output must not be used.")
  expect_warning(writer(state, list(), saved, APP_VERSION,
                        progress = function(stage) stages <<- c(stages, stage)), NA)
  expect_identical(stages, c("Encoding project data", "Serializing project JSON",
                             "Compressing project file", "Verifying saved file"))
  result <- read_analysis_project(saved)
  expect_identical(result$state$chemical_results$a$signature$gene,
                   state$chemical_results$a$signature$gene)
})

test_that("interrupted statuses are explicit and cannot resume mid-stage", {
  state <- stats::setNames(rep(list(NULL), length(PROJECT_STATE_FIELDS)), PROJECT_STATE_FIELDS)
  state$chemical_manifest <- tibble::tibble()
  state$chemical_results <- list(a = empty_chemical_result("a"))
  state$comparative_results <- list()
  state$run_status <- initialize_run_status("a", chemical_names = c(a = "A"))
  state$run_status$status[[1]] <- "running"
  file <- tempfile(fileext = ".json")
  on.exit(unlink(file))
  write_analysis_project(state, list(), file, APP_VERSION)
  project <- read_analysis_project(file)
  expect_false(any(project$state$run_status$status %in% c("queued", "running")))
  expect_match(project$state$run_status$message[[1]], "rerun")
  expect_match(project$state$chemical_results$a$warnings, "incomplete")
})

test_that("Shiny loads projects only after replacement confirmation and can replot", {
  app <- shiny::shinyAppDir(".")
  shiny::testServer(app$serverFuncSource(), {
    terms <- tibble::tibble(id = "GO:0000070", description = "Segregation",
                            gene_ratio = "2/10", count = 2, p_adjust = .01, pvalue = .001,
                            pathway_namespace = "GO", pathway_ontology = "BP", pathway_direction = "all")
    results <- list(a = empty_chemical_result("a", "A"), b = empty_chemical_result("b", "B"))
    for (key in names(results)) {
      results[[key]]$pathway_table <- terms
      results[[key]]$scored_targets <- tibble::tibble(target = "TP53", final_score = .8)
    }
    rv$chemical_results <- results
    rv$comparative_results <- list(pathway_long = group_comparative_pathways(combine_pathway_results(results)))
    session$setInputs(comparative_pathway_top_n = 1, comparative_pathway_mode = "all",
                      comparative_pathway_significance = "p.adjust")
    saved <- output$save_project
    expect_gt(file.info(saved)$size, 0)
    rv$chemical_results <- list()
    rv$comparative_results <- list()
    session$setInputs(project_file = data.frame(name = "project.json", datapath = saved))
    session$setInputs(load_project = 1)
    expect_length(rv$chemical_results, 0)
    session$setInputs(confirm_project_load = 1)
    expect_equal(names(rv$chemical_results), c("a", "b"))
    expect_equal(nrow(comparative_pathway_plot_data()), 2)
    expect_true(is.list(output$comparative_pathway_plot))
    expect_gt(file.info(output$download_pathway_png)$size, 0)
    invalid <- tempfile(fileext = ".json")
    jsonlite::write_json(list(format = "wrong", version = 99), invalid, auto_unbox = TRUE)
    session$setInputs(project_file = data.frame(name = "bad.json", datapath = invalid), load_project = 2)
    session$setInputs(confirm_project_load = 2)
    expect_equal(names(rv$chemical_results), c("a", "b"))
    session$setInputs(project_file = data.frame(name = "project.json", datapath = saved), load_project = 3)
    session$setInputs(project_file = data.frame(name = "bad.json", datapath = invalid))
    session$setInputs(confirm_project_load = 3)
    expect_equal(names(rv$chemical_results), c("a", "b"))
    truncated <- tempfile(fileext = ".json.gz")
    connection <- gzfile(truncated, "wb")
    writeLines('{"partial":', connection)
    close(connection)
    session$setInputs(project_file = data.frame(name = "partial.json.gz", datapath = truncated), load_project = 4)
    session$setInputs(confirm_project_load = 4)
    expect_equal(names(rv$chemical_results), c("a", "b"))
    expect_equal(nrow(comparative_pathway_plot_data()), 2)
    unlink(truncated)
    unlink(invalid)
    session$setInputs(replot_comparative_pathways = 1)
    expect_equal(nrow(comparative_pathway_plot_data()), 2)
  })

  test_that("invalid and truncated projects are rejected without exposing their contents", {
    for (compressed in c(FALSE, TRUE)) {
      file <- tempfile()
      connection <- if (compressed) gzfile(file, "wb") else file(file, "wb")
      writeLines('{"private":"sensitive partial', connection)
      close(connection)
      expect_error(read_analysis_project(file), "incomplete or corrupt")
      message <- tryCatch(read_analysis_project(file), error = conditionMessage)
      expect_false(grepl("sensitive partial", message, fixed = TRUE))
      unlink(file)
    }
    file <- tempfile()
    connection <- gzfile(file, "wb")
    writeLines('{"format":"chemical-target-FindR-project","version":1}', connection)
    close(connection)
    bytes <- readBin(file, "raw", n = file.info(file)$size)
    writeBin(bytes[-length(bytes)], file)
    expect_error(suppressWarnings(read_analysis_project(file)), "incomplete or corrupt")
    unlink(file)
  })
})

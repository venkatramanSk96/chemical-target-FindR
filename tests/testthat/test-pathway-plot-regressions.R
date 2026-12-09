library(testthat)
if (!file.exists("app.R")) withr::local_dir(file.path("..", ".."))
source("app.R", local = FALSE)

make_plot_fixture <- function() {
  requireNamespace("enrichplot")
  requireNamespace("clusterProfiler")
  table <- data.frame(
    ID = c("A", "B", "C", "D"),
    Description = c("Alpha", "Beta", "Gamma", "Delta"),
    GeneRatio = c("2/10", "3/10", "1/10", "2/10"),
    BgRatio = c("5/100", "6/100", "3/100", "4/100"),
    pvalue = c(.001, .002, .003, .003),
    p.adjust = c(.01, .02, .03, .03), qvalue = c(.01, .02, .03, .03),
    geneID = c("1/2", "1/2/3", "1", "1/2"), Count = c(2, 3, 1, 2)
  )
  object <- methods::new("enrichResult", result = table, pvalueCutoff = 1,
    qvalueCutoff = 1, pAdjustMethod = "BH", organism = "human",
    ontology = "BP", gene = c("1", "2", "3"), keytype = "ENTREZID",
    universe = as.character(1:100), geneSets = list(A = c("1", "2"),
    B = c("1", "2", "3"), C = "1", D = c("1", "2")), readable = FALSE)
  groups <- tibble::tibble(id = table$ID,
    pathway_group_id = c("g1", "g1", "g2", "g3"),
    pathway_group_label = c("Group A (2 terms)", "Group A (2 terms)",
                            "Group C (1 terms)", "Ungrouped D"),
    pathway_group_status = c("full reference", "full reference", "full reference", "reference unavailable"))
  list(object = object, table = dplyr::left_join(
    standardize_names(table), groups, by = "id"))
}

test_that("single-chemical dotplot retains enrichplot encodings with actual group facets", {
  fixture <- make_plot_fixture()
  original <- enrichplot::dotplot(fixture$object, showCategory = 4)
  plot <- make_individual_pathway_plot(fixture$object, fixture$table, 4)
  expect_equal(names(plot$mapping), names(original$mapping))
  expect_equal(rlang::as_label(plot$mapping$x), rlang::as_label(original$mapping$x))
  expect_equal(rlang::as_label(plot$mapping$fill), rlang::as_label(original$mapping$fill))
  expect_equal(nrow(ggplot2::ggplot_build(plot)$layout$layout), 3)
  expect_equal(length(unique(plot$data$pathway_group_panel[plot$data$ID %in% c("A", "B")])), 1)
  expect_true(any(grepl("reference unavailable", plot$data$pathway_group_panel)))
})

test_that("top N limits distinct pathway rows across chemicals and keeps their values", {
  fixture <- make_plot_fixture()
  first <- fixture$table
  second <- fixture$table
  second$id <- c("A", "E", "F", "G")
  second$description <- c("Alpha", "Epsilon", "Phi", "Gamma")
  results <- list(a = list(chemical_name = "A", pathway_table = first),
                  b = list(chemical_name = "B", pathway_table = second))
  long <- combine_pathway_results(results)
  long <- dplyr::bind_rows(long, long[1, ])
  chosen <- prepare_pathway_facet_data(long, top_n = 2)
  expect_equal(length(unique(chosen$pathway_key)), 2)
  expect_setequal(chosen$pathway_id, c("A", "B"))
  expect_equal(nrow(chosen), 3)
  expect_equal(chosen$pathway_id[chosen$chemical_key == "b"], "A")
  shuffled <- prepare_pathway_facet_data(long[rev(seq_len(nrow(long))), ], top_n = 2)
  expect_setequal(shuffled$pathway_key, chosen$pathway_key)
  plot <- make_pathway_facet_plot(chosen, free_x = FALSE)
  expect_equal(nrow(plot$data), 3)
  expect_equal(length(unique(plot$data$pathway_key)), 2)
  expect_error(prepare_pathway_facet_data(long, top_n = 1.5), "positive whole number")
  common <- prepare_pathway_facet_data(long, top_n = 2, mode = "common")
  expect_equal(unique(common$pathway_id), "A")
  specific <- prepare_pathway_facet_data(long, top_n = 2, mode = "specific")
  expect_equal(length(unique(specific$pathway_key)), 2)
  expect_equal(as.integer(table(specific$chemical_key)), c(1L, 1L))
})

test_that("three-chemical UI top N limits distinct rows across chemicals", {
  fixture <- make_plot_fixture()
  results <- lapply(c("a", "b", "c"), function(key) {
    result <- empty_chemical_result(key, toupper(key))
    result$pathway_table <- fixture$table
    if (key == "c") {
      result$pathway_table$id <- paste0("Other", result$pathway_table$id)
    }
    result
  })
  names(results) <- c("a", "b", "c")
  app <- shiny::shinyAppDir(".")
  shiny::testServer(app$serverFuncSource(), {
    rv$comparative_results <- list(pathway_long = group_comparative_pathways(combine_pathway_results(results)))
    session$flushReact()
    session$setInputs(comparative_pathway_mode = "all", comparative_pathway_significance = "p.adjust")
    # A is shared by a and b, so it outranks c-only OtherA at equal significance.
    expected_rows <- c(2, 3, 5)
    for (n in c(1, 2, 3)) {
      session$setInputs(comparative_pathway_top_n = n)
      data <- comparative_pathway_plot_data()
      expect_equal(length(unique(data$pathway_key)), n)
      expect_equal(nrow(data), expected_rows[n])
      plot <- comparative_pathway_plot()
      built <- ggplot2::ggplot_build(plot)
      expect_equal(nrow(built$data[[1]]), expected_rows[n])
      expect_equal(length(unique(plot$data$pathway_key)), n)
      if (n == 1) expect_lte(pathway_plot_height(data), 500)
      expect_true(is.list(output$comparative_pathway_plot))
      expect_gt(file.info(output$download_pathway_png)$size, 0)
    }
  })
})

test_that("server replot snapshots top N for screen and downloads", {
  fixture <- make_plot_fixture()
  results <- list(
    a = list(chemical_key = "a", chemical_name = "A", pathway_table = fixture$table,
             pathway_object = fixture$object),
    b = list(chemical_key = "b", chemical_name = "B", pathway_table = fixture$table,
             pathway_object = fixture$object))
  shiny::testServer(server, {
    rv$chemical_results <- results
    rv$comparative_results <- list(pathway_long = combine_pathway_results(results))
    session$flushReact()
    session$setInputs(display_chemical_key = "a", pathway_significance = "adjusted", dotplot_n = 4,
                      comparative_pathway_top_n = 1, comparative_pathway_mode = "all",
                      comparative_pathway_significance = "p.adjust", comparative_pathway_scale = "fixed")
    session$setInputs(replot_comparative_pathways = 1)
    expect_equal(nrow(comparative_pathway_plot_data()), 2)
    expect_equal(nrow(ggplot2::ggplot_build(comparative_pathway_plot())$layout$layout), 2)
    expect_true(is.list(output$pathway_dotplot))
    expect_true(is.list(output$comparative_pathway_plot))
    session$setInputs(comparative_pathway_top_n = 3, comparative_pathway_scale = "free")
    expect_equal(nrow(comparative_pathway_plot_data()), 6)
    session$setInputs(replot_comparative_pathways = 2)
    expect_equal(nrow(comparative_pathway_plot_data()), 6)
    expect_true(file.exists(output$download_pathway_png))
    expect_true(file.exists(output$download_pathway_pdf))
    expect_equal(nrow(ggplot2::ggplot_build(comparative_pathway_plot())$layout$layout), 6)
  })
})

test_that("local labels do not imply shared grouping without reference", {
  fixture <- make_plot_fixture()
  second <- fixture$table
  second$pathway_group_id <- c("other", "solo", "other", "unknown")
  second$pathway_group_label <- c("Group A-C (2 terms)", "Group B (1 terms)",
                                 "Group A-C (2 terms)", "Ungrouped D")
  long <- combine_pathway_results(list(
    a = list(chemical_name = "Chemical A", pathway_table = fixture$table),
    b = list(chemical_name = "Chemical B", pathway_table = second)))
  data <- prepare_pathway_facet_data(long, top_n = 3)
  plot <- make_pathway_facet_plot(data)
  layout <- ggplot2::ggplot_build(plot)$layout$layout
  expect_equal(nrow(layout), 6)
  expect_equal(length(unique(layout$chemical_panel)), 2)
  expect_equal(length(unique(layout$group_panel)), 3)
  expect_true(all(grepl("reference unavailable", layout$group_panel)))
  expect_equal(length(intersect(plot$data$group_panel[plot$data$chemical_key == "a"],
                                plot$data$group_panel[plot$data$chemical_key == "b"])), 3)
  expect_equal(as.integer(table(plot$data$chemical_key)), c(3L, 3L))
  one <- make_pathway_facet_plot(prepare_pathway_facet_data(long, top_n = 1))
  expect_true(all(grepl("reference unavailable", one$data$group_panel)))
})

test_that("comparison groups use full reference union and keep scopes distinct", {
  terms <- tibble::tibble(
    chemical = c("A", "A", "B", "B", "B", "A"),
    chemical_key = c("a", "a", "b", "b", "b", "a"),
    pathway_id = c("GO:0000070", "GO:0003677", "GO:0000280",
                   "GO:0000070", "GO:0000070", "unavailable"),
    description = c("Segregation", "Binding", "Division",
                    "Segregation", "Segregation", "Unknown"),
    pathway_namespace = c("GO", "GO", "GO", "GO", "GO", "KEGG"),
    pathway_ontology = c("BP", "BP", "BP", "BP", "BP", ""),
    pathway_direction = c("all", "all", "all", "all", "up", "all"),
    pathway_group_id = "same-local-label", pathway_group_label = "misleading",
    pathway_group_status = "full reference",
    gene_ratio_numeric = c(.2, .1, .3, .2, .4, .1),
    Count = 2, p.adjust = c(.01, .04, .02, .03, .04, .05),
    pvalue = .01, qvalue = .01
  )
  full <- prepare_pathway_facet_data(terms, top_n = 10)
  narrow <- prepare_pathway_facet_data(terms, top_n = 1)
  go <- full[full$pathway_id %in% c("GO:0000070", "GO:0000280") &
               full$pathway_direction == "all", ]
  expect_equal(length(unique(go$comparison_group_id)), 1)
  expect_true(all(go$comparison_group_status == "full reference"))
  expect_false(full$comparison_group_id[full$pathway_direction == "up"] %in%
                 go$comparison_group_id)
  expect_equal(full$comparison_group_status[full$pathway_id == "unavailable"],
               "reference unavailable")
  expect_equal(narrow$comparison_group_id,
               full$comparison_group_id[match(paste(narrow$chemical_key, narrow$pathway_key),
                                                paste(full$chemical_key, full$pathway_key))])
  expect_equal(as.integer(table(narrow$chemical_key)), c(1L, 1L))
  plot <- make_pathway_facet_plot(full)
  layout <- ggplot2::ggplot_build(plot)$layout$layout
  expect_equal(length(unique(layout$chemical_panel)), 2)
  expect_equal(nrow(layout), 2 * length(unique(full$comparison_group_id)))
  expect_true(all(grepl("reference unavailable",
                        plot$data$group_panel[plot$data$pathway_id == "unavailable"])))
  expect_gte(plot$theme$axis.text.y$size, 10)
  heatmap <- make_connectivity_heatmap(matrix(c(.8, .7), nrow = 1,
                                              dimnames = list("A", c("D1", "D2"))))
  expect_gte(heatmap$theme$axis.text.x$size, 10)
  expect_gte(heatmap$theme$axis.text.y$size, 10)
  expect_equal(connectivity_heatmap_width(matrix(0, nrow = 2, ncol = 20)), 1500)
})

test_that("comparative group strips fit their allocated PNG and PDF viewports", {
  data <- tibble::tibble(
    chemical = c("A", "B", "A", "B"), chemical_key = c("a", "b", "a", "b"),
    pathway_id = c("GO:0001525", "GO:0001525", "R-HSA-12345678901234567890",
                   "R-HSA-12345678901234567890"),
    pathway_key = pathway_id, description = c("Vascular development", "Vascular development",
                                              "Other pathway", "Other pathway"),
    gene_ratio_numeric = c(.1, .2, .15, .12), Count = 2,
    neg_log10_significance = 3,
    comparison_group_id = c("one", "one", "two", "two"),
    comparison_group_label = c(
      "GO / BP / all: Group GO:0001525 (8 terms)",
      "GO / BP / all: Group GO:0001525 (8 terms)",
      "Reactome / unspecified ontology / all: Ungrouped R-HSA-12345678901234567890 - reference unavailable",
      "Reactome / unspecified ontology / all: Ungrouped R-HSA-12345678901234567890 - reference unavailable")
  )
  expect_match(wrap_comparative_group_labels(data$comparison_group_label[[1]]),
               "\n\\(8 terms\\)$")
  plot <- make_pathway_facet_plot(data)
  height <- pathway_plot_height(data) / 100
  for (format in c("png", "pdf")) {
    file <- tempfile(fileext = paste0(".", format))
    if (format == "png") {
      grDevices::png(file, width = 12, height = height, units = "in", res = 150)
    } else {
      grDevices::pdf(file, width = 12, height = height)
    }
    tryCatch({
      grob <- ggplot2::ggplotGrob(plot)
      grid::grid.draw(grob)
      grid::grid.force()
      viewports <- grid::grid.ls(viewports = TRUE, grobs = FALSE, print = FALSE)$name
      for (i in grep("^strip-r-", grob$layout$name)) {
        viewport <- viewports[startsWith(viewports, paste0(grob$layout$name[[i]], "."))][[1]]
        grid::seekViewport(viewport)
        text <- grob$grobs[[i]]$grobs[[1]]$children[[2]]$children[[1]]
        expect_lte(grid::convertWidth(grid::grobWidth(text), "mm", valueOnly = TRUE),
                   grid::convertWidth(grid::unit(1, "npc"), "mm", valueOnly = TRUE))
        expect_lte(grid::convertHeight(grid::grobHeight(text), "mm", valueOnly = TRUE),
                   grid::convertHeight(grid::unit(1, "npc"), "mm", valueOnly = TRUE))
        grid::upViewport(0)
      }
    }, finally = grDevices::dev.off())
    expect_gt(file.info(file)$size, 0)
    unlink(file)
  }
})

test_that("comparative build reaches pathway storage before actual replot and downloads", {
  fixture <- make_plot_fixture()
  results <- lapply(c("a", "b"), function(key) {
    result <- empty_chemical_result(key, paste("Chemical", toupper(key)))
    result$pathway_table <- fixture$table
    result$scored_targets <- tibble::tibble(
      target = c("TP53", "EGFR"), final_score = c(.9, .7), logFC = c(1, -1),
      FDR = c(.01, .02), BMD = c(1, 2), direction = c("up", "down"),
      connectivity_component = c(.5, .2), pathway_component = c(.9, .7),
      ctd_component = c(.2, .3), transcriptomic_component = c(.8, .6))
    result$connectivity <- tibble::tibble(target = c("Shared", paste("Only", key)),
                                         similarity = c(.8, .9))
    result
  })
  names(results) <- c("a", "b")
  app <- shiny::shinyAppDir(".")
  app_server <- app$serverFuncSource()
  app_env <- environment(app_server)
  expect_true("min_shared_chemicals" %in%
    names(formals(get("connectivity_matrix", envir = app_env))))
  alternate <- new.env(parent = globalenv())
  sys.source("R/comparitive_analysis.R", envir = alternate)
  original <- get("connectivity_matrix", envir = .GlobalEnv)
  withr::defer(assign("connectivity_matrix", original, envir = .GlobalEnv))
  assign("connectivity_matrix", alternate$connectivity_matrix, envir = .GlobalEnv)
  shiny::testServer(app_server, {
    rv$chemical_results <- results
    session$flushReact()
    session$setInputs(
      compare_chemical_keys = c("a", "b"), compare_min_final_score = 0,
      compare_include_exploratory = TRUE, compare_top_n_targets = 20,
      compare_min_chemicals = 2, compare_common_only = FALSE, compare_specific_only = FALSE,
      compare_direction_consistent = FALSE, moa_similarity_basis = "final_score",
      moa_signed_mode = "unsigned", moa_unspecified_direction = "unsigned",
      moa_cluster = FALSE, moa_print_values = FALSE, connectivity_top_n_common = 20,
      connectivity_similarity_cutoff = 0, connectivity_missing_as = "zero",
      comparative_pathway_top_n = 3, comparative_pathway_mode = "all",
      comparative_pathway_significance = "p.adjust", comparative_pathway_scale = "fixed")
    session$setInputs(run_comparative_analysis = 1)
    expect_match(rv$comparative_log, "Comparative analysis completed", fixed = TRUE)
    expect_equal(nrow(rv$comparative_results$pathway_long), 8)
    expect_equal(colnames(rv$comparative_results$connectivity_matrix), "Shared")
    session$setInputs(replot_connectivity_heatmap = 1)
    expect_equal(connectivity_heatmap_matrix(), rv$comparative_results$connectivity_matrix)
    expect_match(output$comparative_connectivity_heatmap_container$html, "1000px")
    expect_true(is.list(output$comparative_connectivity_heatmap))
    session$setInputs(replot_comparative_pathways = 1)
    expect_equal(nrow(comparative_pathway_plot_data()), 6)
    expect_equal(nrow(ggplot2::ggplot_build(comparative_pathway_plot())$layout$layout), 6)
    expect_true(is.list(output$comparative_pathway_plot))
    expect_gt(file.info(output$download_pathway_png)$size, 0)
    expect_gt(file.info(output$download_pathway_pdf)$size, 0)
    for (key in c("a", "b")) {
      result <- rv$chemical_results[[key]]
      result$connectivity <- result$connectivity[2, ]
      rv$chemical_results[[key]] <- result
    }
    session$flushReact()
    session$setInputs(compare_chemical_keys = c("a", "b"))
    session$setInputs(run_comparative_analysis = 2)
    expect_match(rv$comparative_log, "Comparative analysis completed", fixed = TRUE)
    expect_setequal(colnames(rv$comparative_results$connectivity_matrix), c("Only a", "Only b"))
    session$setInputs(replot_connectivity_heatmap = 2)
    expect_equal(connectivity_heatmap_matrix(), rv$comparative_results$connectivity_matrix)
    for (key in c("a", "b")) {
      result <- rv$chemical_results[[key]]
      result$connectivity <- NULL
      rv$chemical_results[[key]] <- result
    }
    session$flushReact()
    session$setInputs(compare_chemical_keys = c("a", "b"))
    session$setInputs(run_comparative_analysis = 3)
    expect_match(rv$comparative_log, "Comparative analysis completed", fixed = TRUE)
    expect_equal(nrow(rv$comparative_results$connectivity_long), 0)
    session$setInputs(replot_comparative_pathways = 2)
    expect_equal(nrow(comparative_pathway_plot_data()), 6)
  })
})

test_that("connectivity matrix CSV downloads without a manual heatmap replot", {
  app <- shiny::shinyAppDir(".")
  shiny::testServer(app$serverFuncSource(), {
    rv$comparative_results <- list(
      connectivity_long = tibble::tibble(
        experimental_chemical = c("A", "A", "B", "B"), chemical_key = c("a", "a", "b", "b"),
        connectivity_target = c("Shared", "Only A", "Shared", "Only B"),
        similarity = c(.8, .7, .9, .6)),
      completed_at = Sys.time())
    session$setInputs(connectivity_top_n_common = 20, connectivity_similarity_cutoff = 0,
                      connectivity_missing_as = "zero")
    csv <- readr::read_csv(output$download_connectivity_matrix, show_col_types = FALSE)
    expect_equal(csv$chemical_key, c("a", "b"))
    expect_true("Shared" %in% names(csv))
  })
})

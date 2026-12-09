library(testthat)
if (!file.exists("app.R")) withr::local_dir(file.path("..", ".."))
source("app.R", local = FALSE)

test_that("reference overlap forms deterministic complete-linkage groups", {
  members <- data.frame(
    id = c(rep("A", 4), rep("B", 4), rep("C", 4), "D"),
    gene = c("1", "2", "3", "4", "1", "2", "5", "6",
             "5", "6", "7", "8", "9")
  )
  group <- group_pathway_terms(c("D", "C", "B", "A", "E"), members,
                               "GO", "BP", "all", "test")
  permuted <- group_pathway_terms(c("A", "E", "B", "C", "D"),
                                  members[nrow(members):1, ], "GO", "BP", "all", "test")
  expect_equal(group, permuted)
  expect_equal(group$pathway_group_id[group$id == "A"], group$pathway_group_id[group$id == "B"])
  expect_false(group$pathway_group_id[group$id == "A"] == group$pathway_group_id[group$id == "C"])
  expect_equal(group$pathway_group_status[group$id == "E"], "reference unavailable")
  another <- group_pathway_terms("A", members, "GO", "MF", "down", "test")
  expect_false(another$pathway_group_id == group$pathway_group_id[group$id == "A"])
})

test_that("pathway score averages within supported groups and preserves details", {
  x <- tibble::tibble(target = c("G", "G", "G", "G", "G", "H"),
    pathway_id = c("A", "B", "C", "D", "A", "A"),
    pathway_namespace = "GO", pathway_name = c("a", "b", "c", "d", "a", "a"),
    pathway_group_id = c("group1", "group1", "group1", "group2", "group1", "group1"),
    pathway_group_reference = "snapshot",
    pathway_fdr = c(1e-2, 1e-4, 1e-6, 1e-3, 1e-2, NA_real_),
    pathway_pvalue = NA_real_)
  result <- summarize_pathway_evidence(x)
  g <- dplyr::filter(result, target == "G")
  expect_equal(g$n_enriched_pathways, 4)
  expect_equal(g$n_pathway_groups, 2)
  expect_equal(g$legacy_raw_pathway_component, 15)
  expect_equal(g$raw_pathway_component, 7)
  expect_match(g$pathway_group_details, "3 terms")
  expect_equal(dplyr::filter(result, target == "H")$n_unscored_pathways, 1)
  expect_equal(dplyr::filter(result, target == "H")$raw_pathway_component, 0)
  pathways <- tibble::tibble(id = c("A", "B", "C", "D"),
    description = c("a", "b", "c", "d"), geneid = "G",
    p_adjust = c(1e-2, 1e-4, 1e-6, 1e-3), pathway_namespace = "GO",
    pathway_group_id = c("group1", "group1", "group1", "group2"),
    pathway_group_reference = "snapshot")
  signature <- tibble::tibble(gene = "G", BMD = 1, logFC = 1, FDR = 0.01, direction = "up")
  score <- score_targets(signature, pathway_targets = extract_pathway_targets(pathways))
  expect_equal(score$raw_pathway_component, 7)
  expect_equal(score$n_pathway_groups, 2)
})

test_that("unsupported sources remain separate and grouped plots retain metadata", {
  terms <- tibble::tibble(id = c("A", "B"), description = c("alpha", "beta"),
    gene_ratio = c("2/10", "3/10"), count = c(2, 3),
    p_adjust = c(0.01, 0), geneid = c("TP53", "TP53"))
  expect_warning(annotated <- annotate_pathway_groups(terms, "KEGG", "", "all"),
                 "remain distinct")
  expect_equal(length(unique(annotated$pathway_group_id)), 2)
  expect_true(all(annotated$pathway_group_status == "reference unavailable"))
  results <- list(a = list(chemical_name = "A", pathway_table = annotated),
                  b = list(chemical_name = "B", pathway_table = annotated))
  long <- combine_pathway_results(results)
  all <- prepare_pathway_facet_data(long, top_n = 10)
  top <- prepare_pathway_facet_data(long, top_n = 1)
  expect_equal(top$pathway_group_id, all$pathway_group_id[match(
    paste(top$chemical_key, top$pathway_id), paste(all$chemical_key, all$pathway_id))])
  p <- make_pathway_facet_plot(all)
  expect_s3_class(p, "ggplot")
  expect_silent(ggplot2::ggplot_build(p))
  expect_equal(nrow(ggplot2::ggplot_build(p)$layout$layout), 4)
  expect_true(all(p$data$pathway_group_tag == "?"))
})

test_that("GO reference lookup retains full snapshot provenance", {
  terms <- tibble::tibble(id = c("GO:0000070", "GO:0000280"))
  out <- annotate_pathway_groups(terms, "GO", "BP", "up")
  expect_true(all(out$pathway_group_status == "full reference"))
  expect_true(all(grepl("org.Hs.eg.db", out$pathway_group_reference, fixed = TRUE)))
  expect_equal(out$pathway_group_id[[1]], out$pathway_group_id[[2]])
  mixed <- annotate_pathway_groups(
    tibble::tibble(id = c("GO:0000070", "GO:0003677")), "GO", "ALL", "up")
  expect_true(all(mixed$pathway_group_status == "full reference"))
  expect_match(mixed$pathway_group_id[[1]], "GO:BP:up")
  expect_match(mixed$pathway_group_id[[2]], "GO:MF:up")
})

test_that("selected and comparative pathway views render grouped stored results", {
  terms <- tibble::tibble(
    id = c("GO:0000070", "GO:0000280"), description = c("segregation", "division"),
    gene_ratio = c("2/10", "3/10"), count = c(2, 3),
    p_adjust = c(0.01, 0.02), pvalue = c(0.001, 0.002),
    geneid = c("TP53", "TP53"), pathway_namespace = "GO")
  terms <- annotate_pathway_groups(terms, "GO", "BP", "all")
  shiny::testServer(server, {
    result <- empty_chemical_result("a", "Chemical A")
    result$pathway_table <- terms
    result$pathway_available <- TRUE
    rv$chemical_results <- list(a = result)
    session$flushReact()
    session$setInputs(display_chemical_key = "a", pathway_significance = "adjusted", dotplot_n = 10)
    session$setInputs(display_chemical_key = "__all__")
    expect_true(is.list(output$pathway_dotplot))
    rv$comparative_results <- list(pathway_long = combine_pathway_results(rv$chemical_results))
    session$setInputs(comparative_pathway_top_n = 10, comparative_pathway_mode = "all",
                      comparative_pathway_significance = "p.adjust",
                      comparative_pathway_scale = "fixed")
    session$setInputs(replot_comparative_pathways = 1)
    expect_true(is.list(output$comparative_pathway_plot))
  })
})

test_that("selected and all-chemical scoring use identical grouped pathway evidence", {
  terms <- annotate_pathway_groups(tibble::tibble(
    id = c("GO:0000070", "GO:0000280"), description = c("segregation", "division"),
    geneid = c("TP53", "TP53"), p_adjust = c(0.01, 0.0001),
    pathway_namespace = "GO"), "GO", "BP", "all")
  shiny::testServer(server, {
    rv$chemical_manifest <- tibble::tibble(
      chemical_key = c("a", "b"), deseq2_sheet_name = c("A", "B"),
      bmdexpress_sheet_name = NA_character_, ctd_sheet_name = NA_character_,
      has_deseq2 = TRUE, has_bmdexpress = FALSE, has_ctd = FALSE,
      ready_for_signature = TRUE, ready_for_bmd_signature = FALSE,
      validation_status = "ready_deg_only", warning = NA_character_)
    for (key in c("a", "b")) {
      result <- empty_chemical_result(key)
      result$signature <- tibble::tibble(gene = "TP53", BMD = 1, logFC = 1,
                                         FDR = 0.01, direction = "up")
      result$signature_mode <- "BMD-filtered DESeq2"
      result$pathway_table <- terms
      result$pathway_available <- TRUE
      rv$chemical_results[[key]] <- result
    }
    session$setInputs(chemical_selection_mode = "single", chemical_single = "a",
                      w_connectivity = 0, w_pathway = 1, w_ctd = 0, w_transcriptomic = 0)
    session$setInputs(extract_targets = 1, score_targets = 1)
    selected <- rv$chemical_results$a$scored_targets
    expect_equal(selected$raw_pathway_component, 3)
    expect_equal(selected$n_pathway_groups, 1)
    session$setInputs(extract_targets_all = 1, score_targets_all = 1)
    expect_equal(rv$chemical_results$a$scored_targets, selected)
    expect_equal(rv$chemical_results$b$scored_targets$raw_pathway_component, 3)
  })
})

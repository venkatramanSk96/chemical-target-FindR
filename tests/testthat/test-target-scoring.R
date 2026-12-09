library(testthat)
if (!file.exists("app.R")) withr::local_dir(file.path("..", ".."))
source("app.R", local = FALSE)

test_that("pathways use distinct identifiers and usable probabilities", {
  pathways <- tibble::tibble(
    id = c("P1", "P1", "P2", "P3", "P4", "P5"),
    description = c("one", "one", "two", "three", "four", "five"),
    geneID = rep("TP53", 6),
    p_adjust = c(0.01, 0.01, NA, NA, 2, "bad"),
    pvalue = c(0.02, 0.02, 0.001, NA, 0.001, 0.001),
    pathway_namespace = "test"
  )
  targets <- extract_pathway_targets(pathways)
  expect_warning(scored <- summarize_pathway_evidence(targets), "Invalid pathway")
  expect_equal(scored$n_enriched_pathways, 2)
  expect_equal(scored$n_unscored_pathways, 3)
  expect_equal(scored$raw_pathway_component, 5)
  expect_warning(summarize_pathway_evidence(dplyr::bind_rows(
    targets[1, ], dplyr::mutate(targets[1, ], pathway_fdr = 0.001)
  )), "Conflicting duplicate")
  zero <- dplyr::mutate(targets[1, ], pathway_fdr = 0)
  expect_warning(zero_score <- summarize_pathway_evidence(zero), "Zero or underflowed")
  expect_equal(zero_score$raw_pathway_component, -log10(.Machine$double.xmin))
})

test_that("connectivity counts distinct positive compound similarities", {
  x <- tibble::tibble(
    target = c("TP53", "TP53", "TP53", "TP53", "EGFR"),
    perturbagen = c("A", "A", "B", "B", "C"),
    connectivity_score = c(0.2, 0.8, 0.4, -1, 0.5)
  )
  scores <- summarize_connectivity_evidence(x)
  tp53 <- dplyr::filter(scores, target == "TP53")
  expect_equal(tp53$n_connectivity_hits, 2)
  expect_equal(tp53$raw_connectivity_component, 1.2)
})

test_that("scaling and source availability apply across targets", {
  expect_equal(log_scale_component(c(0, 0)), c(0, 0))
  expect_equal(log_scale_component(c(2, 2, 0)), c(1, 1, 0))
  expect_equal(log_scale_component(c(1, 3)), log1p(c(1, 3)) / log1p(3))
  signature <- tibble::tibble(
    gene = c("TP53", "EGFR"), BMD = c(1, 2), logFC = c(2, 1),
    FDR = c(0.01, 0.1), direction = c("up", "up")
  )
  connectivity <- tibble::tibble(target = "TP53", perturbagen = "A", connectivity_score = 0.5)
  available <- c(connectivity = TRUE, pathway = TRUE, ctd = FALSE, transcriptomic = TRUE)
  scored <- score_targets(signature, connectivity_targets = connectivity, available = available)
  expect_equal(unique(scored$effective_weight_connectivity), 1 / 3)
  expect_equal(unique(scored$effective_weight_pathway), 1 / 3)
  expect_equal(dplyr::filter(scored, target == "EGFR")$connectivity_component, 0)
  expect_equal(scored$pathway_component, c(0, 0))
  combined <- combine_chemical_targets(list(test = list(
    chemical_name = "Test", scored_targets = scored, exploratory = FALSE
  )))
  expect_false(grepl("reference_component", combined$available_components[[1]]))
  expect_true(grepl("pathway_component", combined$available_components[[1]]))
  expect_equal(combined$effective_weight_ctd[[1]], 0)
  omitted <- score_targets(signature, connectivity_targets = connectivity,
                           available = c(connectivity = FALSE, pathway = TRUE,
                                         ctd = FALSE, transcriptomic = TRUE))
  expect_true(all(omitted$connectivity_component == 0))
  expect_error(score_targets(signature, w_connectivity = 0, w_pathway = 0,
                             w_ctd = 1, w_transcriptomic = 0, available = available),
               "No positively weighted")
})

test_that("experimental CTD identity is resolved conservatively", {
  records <- tibble::tibble(
    target = c("TP53", "EGFR", "JUN", "MAPK1"),
    chemical = c("Experimental", "Synonym", "Ambiguous", "Connectivity drug"),
    chemical_id = c("D1", "D1", "D1", "D2"),
    cas = c("123-45-6", NA, NA, NA), reference_count = 1, curated_flag = TRUE
  )
  mock <- function(path) {
    if (grepl("/synonyms/", path, fixed = TRUE)) {
      return(list(InformationList = list(Information = list(list(
        Synonym = list("Experimental", "Synonym", "Ambiguous", "123-45-6")
      )))))
    }
    if (grepl("Ambiguous", path, fixed = TRUE)) return(list(IdentifierList = list(CID = list(1, 2))))
    if (grepl("fail", path, fixed = TRUE)) stop("offline")
    list(IdentifierList = list(CID = list(1)))
  }
  identity <- pubchem_identity("Experimental", mock)
  found <- resolve_ctd_identity(records, "Experimental", identity, mock)
  expect_setequal(found$records$target, c("TP53", "EGFR"))
  expect_true(found$unresolved)
  expect_match(found$records$match_provenance[found$records$target == "EGFR"], "PubChem CID 1")
  expect_equal(resolve_ctd_identity(records, "123-45-6")$records$target, "TP53")
  expect_error(pubchem_identity("Ambiguous", mock), "multiple")
  expect_error(pubchem_identity("fail", mock), "offline")
  expect_equal(pubchem_identity("123-45-6", mock)$cid, "1")
  conflict <- dplyr::bind_rows(records[1, ], dplyr::mutate(records[1, ], chemical_id = "D9"))
  expect_equal(nrow(resolve_ctd_identity(conflict, "Experimental")$records), 0)
  conflict_alias <- dplyr::mutate(records, chemical_id = ifelse(chemical == "Synonym", "D9", chemical_id))
  expect_false("EGFR" %in% resolve_ctd_identity(conflict_alias, "Experimental", identity, mock)$records$target)
  fallback <- resolve_ctd_identity(records, "Experimental")
  expect_equal(fallback$records$target, "TP53")
  signature <- tibble::tibble(gene = "TP53", BMD = 1, logFC = 1, FDR = 0.01, direction = "up")
  scored <- score_targets(signature, ctd_targets = fallback$records)
  expect_equal(scored$ctd_chemicals, "Experimental")
  expect_false("Connectivity drug" %in% scored$ctd_chemicals)
})

test_that("lookup failure remains visible and retains exact CTD records", {
  original_lookup <- get("pubchem_identity", envir = globalenv())
  assign("pubchem_identity", function(...) stop("simulated offline"), envir = globalenv())
  withr::defer(assign("pubchem_identity", original_lookup, envir = globalenv()))
  shiny::testServer(server, {
    rv$chemical_manifest <- tibble::tibble(
      chemical_key = "exp", deseq2_sheet_name = "Experimental",
      bmdexpress_sheet_name = NA_character_, ctd_sheet_name = NA_character_,
      has_deseq2 = TRUE, has_bmdexpress = FALSE, has_ctd = FALSE,
      ready_for_signature = TRUE, ready_for_bmd_signature = FALSE,
      validation_status = "ready_deg_only", warning = NA_character_
    )
    rv$ctd_input <- list(tables = list(unmatched = tibble::tibble(
      ChemicalName = "Experimental", GeneSymbol = "TP53"
    )))
    result <- empty_chemical_result("exp")
    result$signature <- tibble::tibble(gene = "TP53", BMD = 1, logFC = 1, FDR = 0.01, direction = "up")
    rv$chemical_results$exp <- result
    session$setInputs(chemical_selection_mode = "single", chemical_single = "exp")
    session$setInputs(lookup_pubchem = 1)
    expect_true(rv$identity_matches$exp$unresolved)
    expect_match(paste(rv$identity_matches$exp$warnings, collapse = " "), "simulated offline")
    expect_equal(rv$identity_matches$exp$records$target, "TP53")
    session$setInputs(extract_targets = 1)
    expect_true(rv$chemical_results$exp$exploratory)
    expect_equal(rv$chemical_results$exp$user_ctd_evidence$target, "TP53")
    assign("pubchem_identity", function(...) stop(structure(
      list(message = "multiple candidates", call = NULL),
      class = c("pubchem_ambiguous", "error", "condition")
    )), envir = globalenv())
    session$setInputs(lookup_pubchem = 2)
    expect_true(rv$identity_matches$exp$unresolved)
    expect_equal(nrow(rv$identity_matches$exp$records), 0)
    expect_match(paste(rv$identity_matches$exp$warnings, collapse = " "), "multiple candidates")
  })
})

test_that("selected and all-chemical actions use unmatched CTD sheets and the same scores", {
  shiny::testServer(server, {
    sig <- tibble::tibble(
      gene = c("TP53", "EGFR"), BMD = c(1, 2), logFC = c(2, 1),
      FDR = c(0.01, 0.1), direction = c("up", "up")
    )
    rv$chemical_manifest <- tibble::tibble(
      chemical_key = c("exp", "other"),
      deseq2_sheet_name = c("Experimental", "Other"),
      bmdexpress_sheet_name = NA_character_, ctd_sheet_name = NA_character_,
      has_deseq2 = TRUE, has_bmdexpress = FALSE, has_ctd = FALSE,
      ready_for_signature = TRUE, ready_for_bmd_signature = FALSE,
      validation_status = "ready_deg_only", warning = NA_character_
    )
    rv$ctd_input <- list(tables = list(unmatched = tibble::tibble(
      ChemicalName = c("Experimental", "Connectivity drug"),
      GeneSymbol = c("TP53", "EGFR"), ChemicalID = c("D1", "D2")
    )))
    for (key in c("exp", "other")) {
      result <- empty_chemical_result(key)
      result$signature <- sig
      result$signature_mode <- "BMD-filtered DESeq2"
      rv$chemical_results[[key]] <- result
    }
    session$setInputs(chemical_selection_mode = "single", chemical_single = "exp",
                      display_chemical_key = "exp",
                      w_connectivity = 0.25, w_pathway = 0.25,
                      w_ctd = 0.25, w_transcriptomic = 0.25)
    csv <- tempfile(fileext = ".csv")
    readr::write_csv(tibble::tibble(target = "Drug", similarity = -0.5), csv)
    session$setInputs(connectivity_upload = list(datapath = csv, name = "connectivity.csv"))
    expect_true(rv$chemical_results$exp$connectivity_available)
    expect_equal(nrow(rv$chemical_results$exp$connectivity), 0)
    session$setInputs(extract_targets = 1, score_targets = 1)
    selected <- rv$chemical_results$exp$scored_targets
    expect_true(nrow(selected) > 0)
    expect_equal(sum(selected$n_ctd_records), 1)
    expect_equal(dplyr::filter(selected, target == "TP53")$ctd_chemicals, "Experimental")
    expect_equal(dplyr::filter(selected, target == "EGFR")$n_ctd_records, 0)
    expect_true(all(selected$available_connectivity))
    expect_equal(unique(selected$effective_weight_connectivity), 1 / 3)
    expect_equal(rv$chemical_results$exp$user_ctd_evidence$ctd_worksheet, "unmatched")
    session$setInputs(extract_targets_all = 1, score_targets_all = 1)
    expect_equal(rv$chemical_results$exp$scored_targets, selected)
    expect_true(nrow(rv$chemical_results$other$scored_targets) > 0)
    expect_true(rv$chemical_results$other$exploratory)
  })

  test_that("version 0.7 harmonization feeds the revised scoring workflow", {
    shiny::testServer(server, {
      rv$deg_input <- list(tables = list(exp = tibble::tibble(
        gene = c("TP53", "EGFR"), log2FoldChange = c(2, 1),
        pvalue = c(0.001, 0.01), padj = c(0.01, 0.02)
      )))
      rv$chemical_manifest <- tibble::tibble(
        chemical_key = "exp", deseq2_sheet_name = "Experimental",
        bmdexpress_sheet_name = NA_character_, ctd_sheet_name = NA_character_,
        has_deseq2 = TRUE, has_bmdexpress = FALSE, has_ctd = FALSE,
        ready_for_signature = TRUE, ready_for_bmd_signature = FALSE,
        validation_status = "ready_deg_only", warning = NA_character_
      )
      session$setInputs(chemical_selection_mode = "single", chemical_single = "exp",
                        deg_id_type = "symbol", bmd_id_type = "symbol",
                        signature_mode = "deg_only", deg_fdr_cutoff = 0.05,
                        min_abs_logfc = 0, max_genes = 100,
                        w_connectivity = 0.25, w_pathway = 0.25,
                        w_ctd = 0.25, w_transcriptomic = 0.25)
      session$setInputs(harmonize_gene_ids = 1)
      expect_equal(nrow(rv$harmonized_inputs$deg$exp), 2)
      session$setInputs(build_signature = 1)
      expect_equal(nrow(rv$chemical_results$exp$signature), 2)
      session$setInputs(extract_targets = 1, score_targets = 1)
      expect_equal(nrow(rv$chemical_results$exp$scored_targets), 2)
      expect_equal(unique(rv$chemical_results$exp$scored_targets$effective_weight_transcriptomic), 1)
    })
  })
})

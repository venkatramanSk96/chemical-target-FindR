library(testthat)
library(tibble)
library(dplyr)
library(tidyr)
library(purrr)

`%||%` <- function(x, y) {
  if (is.null(x) || length(x) == 0) y else x
}

source(file.path("R", "comparative_analysis.R"))
source(file.path("R", "pathway_groups.R"))

make_results <- function() {
  list(
    chem_a = list(
      chemical_name = "Chemical A",
      exploratory = FALSE,
      scored_targets = tibble(
        target = c("TP53", "EGFR", "JUN"),
        final_score = c(0.9, 0.7, 0.4),
        BMD = c(10, 20, 30),
        logFC = c(1.5, -1.2, 0.5),
        FDR = c(0.01, 0.02, 0.05),
        direction = c("up", "down", "up"),
        connectivity_component = c(0.4, 0.2, 0),
        pathway_component = c(0.2, 0.3, 0.2),
        ctd_component = c(0.1, 0.1, 0),
        transcriptomic_component = c(0.9, 0.7, 0.4)
      ),
      connectivity = tibble(
        target = c("Drug1", "Drug2"),
        similarity = c(0.8, 0.6)
      ),
      pathway_table = tibble(
        id = c("GO:001", "GO:002"),
        description = c("Pathway A", "Pathway B"),
        gene_ratio = c("2/20", "1/20"),
        count = c(2, 1),
        pvalue = c(0.001, 0.02),
        p_adjust = c(0.01, 0.04),
        qvalue = c(0.02, 0.05),
        geneid = c("TP53/EGFR", "JUN")
      )
    ),
    chem_b = list(
      chemical_name = "Chemical B",
      exploratory = FALSE,
      scored_targets = tibble(
        target = c("TP53", "EGFR", "MYC"),
        final_score = c(0.8, 0.5, 0.6),
        BMD = c(11, 18, 25),
        logFC = c(1.2, -0.9, -1.1),
        FDR = c(0.01, 0.03, 0.02),
        direction = c("up", "down", "down"),
        connectivity_component = c(0.3, 0.2, 0.1),
        pathway_component = c(0.2, 0.2, 0.4),
        ctd_component = c(0.1, 0, 0.1),
        transcriptomic_component = c(0.8, 0.5, 0.6)
      ),
      connectivity = tibble(
        target = c("Drug1", "Drug3"),
        similarity = c(0.7, 0.5)
      ),
      pathway_table = tibble(
        id = c("GO:001", "GO:003"),
        description = c("Pathway A", "Pathway C"),
        gene_ratio = c("3/20", "2/20"),
        count = c(3, 2),
        pvalue = c(0.002, 0.01),
        p_adjust = c(0.02, 0.03),
        qvalue = c(0.03, 0.04),
        geneid = c("TP53/EGFR/MYC", "MYC/JUN")
      )
    )
  )
}

test_that("common and chemical-specific targets are identified", {
  combined <- combine_chemical_targets(make_results())

  common <- common_target_table(combined, min_chemicals = 2)
  specific <- chemical_specific_target_table(combined)

  expect_setequal(common$target, c("TP53", "EGFR"))
  expect_setequal(specific$target, c("JUN", "MYC"))
})

test_that("union and intersection target filtering work", {
  combined <- combine_chemical_targets(make_results())

  union <- filter_comparative_targets(
    combined,
    set_mode = "union",
    min_chemicals = 1
  )

  intersection <- filter_comparative_targets(
    combined,
    set_mode = "intersection"
  )

  expect_setequal(
    union$target,
    c("TP53", "EGFR", "JUN", "MYC")
  )

  expect_setequal(
    intersection$target,
    c("TP53", "EGFR")
  )
})

test_that("target score matrix is built using zero for missing values", {
  combined <- combine_chemical_targets(make_results())

  matrix <- target_score_matrix(combined)

  expect_equal(matrix["chem_a", "MYC"], 0)
  expect_equal(matrix["chem_b", "JUN"], 0)
  expect_equal(matrix["chem_a", "TP53"], 0.9)
})

test_that("unsigned and signed cosine similarity are calculated", {
  combined <- combine_chemical_targets(make_results())

  unsigned <- cosine_similarity_matrix(
    target_profile_matrix(
      combined,
      similarity_basis = "final_score",
      signed = FALSE
    )
  )

  signed <- cosine_similarity_matrix(
    target_profile_matrix(
      combined,
      similarity_basis = "final_score",
      signed = TRUE,
      unspecified_direction = "zero"
    )
  )

  expect_equal(unsigned["chem_a", "chem_a"], 1)
  expect_equal(signed["chem_b", "chem_b"], 1)
  expect_true(unsigned["chem_a", "chem_b"] > 0)
})

test_that("zero-vector cosine similarity returns NA", {
  matrix <- matrix(
    c(0, 0, 1, 0),
    nrow = 2,
    byrow = TRUE,
    dimnames = list(
      c("zero", "nonzero"),
      c("A", "B")
    )
  )

  cosine <- cosine_similarity_matrix(matrix)

  expect_true(is.na(cosine["zero", "zero"]))
  expect_true(is.na(cosine["zero", "nonzero"]))
})

test_that("GeneRatio parsing and pathway facet preparation work", {
  expect_equal(parse_gene_ratio("2/20"), 0.1)
  expect_equal(parse_gene_ratio("0.25"), 0.25)

  pathways <- combine_pathway_results(make_results())

  facet <- prepare_pathway_facet_data(
    pathways,
    top_n = 1,
    mode = "all",
    significance = "p.adjust"
  )

  expect_equal(
    nrow(facet),
    2
  )

  expect_true(all(facet$gene_ratio_numeric > 0))
})
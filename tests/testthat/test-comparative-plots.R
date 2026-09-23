library(testthat)
library(tibble)
library(dplyr)
library(tidyr)
library(ggplot2)

source(file.path("R", "comparative_analysis.R"))
source(file.path("R", "comparative_plots.R"))

test_that("connectivity matrix supports NA and zero missing-value modes", {
  connectivity <- tibble(
    experimental_chemical = c("A", "A", "B"),
    chemical_key = c("a", "a", "b"),
    connectivity_target = c("Drug1", "Drug2", "Drug1"),
    similarity = c(0.8, 0.6, 0.7)
  )

  matrix_na <- connectivity_matrix(
    connectivity,
    missing_as = "NA"
  )

  matrix_zero <- connectivity_matrix(
    connectivity,
    missing_as = "zero"
  )

  expect_true(is.na(matrix_na["b", "Drug2"]))
  expect_equal(matrix_zero["b", "Drug2"], 0)
})

test_that("connectivity top-N filtering is applied", {
  connectivity <- tibble(
    experimental_chemical = rep("A", 3),
    chemical_key = rep("a", 3),
    connectivity_target = c("Drug1", "Drug2", "Drug3"),
    similarity = c(0.9, 0.8, 0.1)
  )

  matrix <- connectivity_matrix(
    connectivity,
    top_n_global = 2,
    missing_as = "zero"
  )

  expect_equal(ncol(matrix), 2)
  expect_setequal(colnames(matrix), c("Drug1", "Drug2"))
})

test_that("plot helpers return ggplot objects", {
  similarity <- matrix(
    c(1, 0.5, 0.5, 1),
    nrow = 2,
    dimnames = list(
      c("a", "b"),
      c("a", "b")
    )
  )

  connectivity <- matrix(
    c(0.8, 0.2, 0.7, 0),
    nrow = 2,
    dimnames = list(
      c("a", "b"),
      c("Drug1", "Drug2")
    )
  )

  expect_s3_class(
    make_similarity_heatmap(similarity),
    "ggplot"
  )

  expect_s3_class(
    make_connectivity_heatmap(connectivity),
    "ggplot"
  )
})
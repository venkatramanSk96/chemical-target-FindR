# R/comparative_analysis.R
# Framework-independent Phase 3 comparative analysis helpers.

empty_comparative_targets <- function() {
  tibble::tibble(
    chemical = character(),
    chemical_key = character(),
    target = character(),
    final_score = numeric(),
    BMD = numeric(),
    logFC = numeric(),
    FDR = numeric(),
    direction = character(),
    connectivity_component = numeric(),
    pathway_component = numeric(),
    reference_component = numeric(),
    transcriptomic_component = numeric(),
    available_components = character(),
    exploratory_score = logical()
  )
}

safe_column <- function(df, candidates, default = NA) {
  hit <- intersect(candidates, names(df))[1]

  if (is.na(hit) || length(hit) == 0) {
    rep(default, nrow(df))
  } else {
    df[[hit]]
  }
}

combine_chemical_targets <- function(
  chemical_results,
  chemical_keys = names(chemical_results),
  min_final_score = 0,
  include_exploratory = TRUE,
  top_n_per_chemical = NULL
) {
  chemical_keys <- intersect(chemical_keys, names(chemical_results))

  combined <- purrr::imap_dfr(
    chemical_results[chemical_keys],
    function(result, chemical_key) {
      scored <- result$scored_targets

      if (is.null(scored) || nrow(scored) == 0) {
        return(empty_comparative_targets())
      }

      exploratory <- isTRUE(result$exploratory)

      if (!include_exploratory && exploratory) {
        return(empty_comparative_targets())
      }

      out <- tibble::as_tibble(scored) |>
        dplyr::transmute(
          chemical = result$chemical_name %||% chemical_key,
          chemical_key = chemical_key,
          target = as.character(safe_column(scored, c("target"), "")),
          final_score = as.numeric(safe_column(
            scored,
            c("final_score"),
            NA_real_
          )),
          BMD = as.numeric(safe_column(scored, c("BMD", "bmd"), NA_real_)),
          logFC = as.numeric(safe_column(
            scored,
            c("logFC", "log_fc"),
            NA_real_
          )),
          FDR = as.numeric(safe_column(scored, c("FDR", "fdr"), NA_real_)),
          direction = as.character(safe_column(
            scored,
            c("direction"),
            NA_character_
          )),
          connectivity_component = as.numeric(safe_column(
            scored,
            c("connectivity_component"),
            NA_real_
          )),
          pathway_component = as.numeric(safe_column(
            scored,
            c("pathway_component"),
            NA_real_
          )),
          reference_component = as.numeric(safe_column(
            scored,
            c("reference_component", "ctd_component"),
            NA_real_
          )),
          reference_evidence_available = as.logical(safe_column(
            scored,
            c("reference_evidence_available"),
            FALSE
          )),
          exploratory_score = as.logical(safe_column(
            scored,
            c("exploratory_score"),
            TRUE
          )),
          available_components = as.character(safe_column(
            scored,
            c("available_components"),
            ""
          )),
          available_component_count = as.integer(safe_column(
            scored,
            c("available_component_count"),
            0L
          )),
          transcriptomic_component = as.numeric(safe_column(
            scored,
            c("transcriptomic_component"),
            NA_real_
          )),
          exploratory_score = exploratory
        ) |>
        dplyr::filter(
          !is.na(target),
          target != "",
          !is.na(final_score),
          final_score >= min_final_score
        ) |>
        dplyr::mutate(
          direction = dplyr::case_when(
            direction %in% c("up", "increase", "increases") ~ "up",
            direction %in% c("down", "decrease", "decreases") ~ "down",
            TRUE ~ "unspecified"
          ),
          available_components = vapply(
            seq_len(dplyr::n()),
            function(i) {
              names <- c(
                connectivity_component = connectivity_component[[i]],
                pathway_component = pathway_component[[i]],
                reference_component = reference_component[[i]],
                transcriptomic_component = transcriptomic_component[[i]]
              )

              paste(names[!is.na(names)], collapse = ";")
            },
            character(1)
          )
        ) |>
        dplyr::arrange(dplyr::desc(final_score)) |>
        dplyr::distinct(target, .keep_all = TRUE)

      if (
        !is.null(top_n_per_chemical) &&
          is.finite(top_n_per_chemical) &&
          top_n_per_chemical > 0
      ) {
        out <- dplyr::slice_head(out, n = top_n_per_chemical)
      }

      out
    }
  )

  combined
}

common_target_table <- function(
  combined_targets,
  min_chemicals = 2,
  direction_consistent = FALSE
) {
  if (is.null(combined_targets) || nrow(combined_targets) == 0) {
    return(tibble::tibble())
  }

  out <- combined_targets |>
    dplyr::group_by(target) |>
    dplyr::summarise(
      n_chemicals = dplyr::n_distinct(chemical_key),
      chemicals = paste(sort(unique(chemical)), collapse = "; "),
      median_score = stats::median(final_score, na.rm = TRUE),
      min_score = min(final_score, na.rm = TRUE),
      max_score = max(final_score, na.rm = TRUE),
      direction_agreement = {
        directions <- unique(direction[direction %in% c("up", "down")])

        if (length(directions) == 0) {
          "unspecified"
        } else if (length(directions) == 1) {
          directions[[1]]
        } else {
          "conflicting"
        }
      },
      evidence_source_agreement = {
        sources <- unique(unlist(
          strsplit(
            available_components[
              !is.na(available_components) &
                available_components != ""
            ],
            ";",
            fixed = TRUE
          )
        ))

        paste(sort(sources), collapse = ";")
      },
      .groups = "drop"
    ) |>
    dplyr::filter(n_chemicals >= min_chemicals)

  if (isTRUE(direction_consistent)) {
    out <- out |>
      dplyr::filter(direction_agreement %in% c("up", "down"))
  }

  out |>
    dplyr::arrange(dplyr::desc(n_chemicals), dplyr::desc(median_score))
}

chemical_specific_target_table <- function(
  combined_targets,
  all_chemical_keys = unique(combined_targets$chemical_key)
) {
  if (is.null(combined_targets) || nrow(combined_targets) == 0) {
    return(tibble::tibble())
  }

  combined_targets |>
    dplyr::add_count(target, name = "n_chemicals") |>
    dplyr::filter(n_chemicals == 1) |>
    dplyr::select(-n_chemicals) |>
    dplyr::arrange(chemical, dplyr::desc(final_score))
}


filter_comparative_targets <- function(
  combined_targets,
  set_mode = c("union", "intersection"),
  min_chemicals = 2,
  common_only = FALSE,
  chemical_specific_only = FALSE,
  direction_consistent = FALSE
) {
  set_mode <- match.arg(set_mode)

  if (is.null(combined_targets) || nrow(combined_targets) == 0) {
    return(tibble::tibble())
  }

  n_available_chemicals <- dplyr::n_distinct(combined_targets$chemical_key)

  target_counts <- combined_targets |>
    dplyr::count(target, name = "n_chemicals")

  out <- combined_targets |>
    dplyr::inner_join(target_counts, by = "target")

  if (set_mode == "intersection") {
    out <- out |>
      dplyr::filter(n_chemicals == n_available_chemicals)
  } else {
    out <- out |>
      dplyr::filter(n_chemicals >= min_chemicals)
  }

  if (isTRUE(common_only)) {
    out <- out |>
      dplyr::filter(n_chemicals >= min_chemicals)
  }

  if (isTRUE(chemical_specific_only)) {
    out <- out |>
      dplyr::filter(n_chemicals == 1)
  }

  if (isTRUE(direction_consistent)) {
    consistent_targets <- common_target_table(
      combined_targets,
      min_chemicals = min_chemicals,
      direction_consistent = TRUE
    ) |>
      dplyr::pull(target)

    out <- out |>
      dplyr::filter(target %in% consistent_targets)
  }

  out |>
    dplyr::select(-n_chemicals)
}

target_score_matrix <- function(
  combined_targets,
  score_column = "final_score",
  missing_value = 0
) {
  if (is.null(combined_targets) || nrow(combined_targets) == 0) {
    return(matrix(
      numeric(),
      nrow = 0,
      ncol = 0
    ))
  }

  if (!score_column %in% names(combined_targets)) {
    stop("score_column was not found: ", score_column)
  }

  wide <- combined_targets |>
    dplyr::select(
      chemical_key,
      target,
      score = dplyr::all_of(score_column)
    ) |>
    dplyr::group_by(chemical_key, target) |>
    dplyr::summarise(score = max(score, na.rm = TRUE), .groups = "drop") |>
    tidyr::pivot_wider(
      names_from = target,
      values_from = score,
      values_fill = list(score = missing_value)
    )

  mat <- as.matrix(wide[, setdiff(names(wide), "chemical_key"), drop = FALSE])
  rownames(mat) <- wide$chemical_key
  storage.mode(mat) <- "numeric"

  mat
}

direction_multiplier <- function(
  direction,
  unspecified = c("unsigned", "zero", "exclude")
) {
  unspecified <- match.arg(unspecified)

  direction <- tolower(as.character(direction))

  out <- ifelse(
    direction %in% c("up", "increase", "increases"),
    1,
    ifelse(
      direction %in% c("down", "decrease", "decreases"),
      -1,
      NA_real_
    )
  )

  if (unspecified == "unsigned") {
    out[is.na(out)] <- 1
  }

  if (unspecified == "zero") {
    out[is.na(out)] <- 0
  }

  out
}

target_profile_matrix <- function(
  combined_targets,
  similarity_basis = c(
    "final_score",
    "transcriptomic_component",
    "pathway_component",
    "connectivity_component",
    "reference_component"
  ),
  signed = FALSE,
  unspecified_direction = c("unsigned", "zero", "exclude")
) {
  similarity_basis <- match.arg(similarity_basis)
  # Backward compatibility: current Phase 3/rolled-back scoring uses
# ctd_component, while comparative analysis uses the standardized
# reference_component name.
if (
  identical(similarity_basis, "reference_component") &&
    !"reference_component" %in% names(combined_targets) &&
    "ctd_component" %in% names(combined_targets)
) {
  combined_targets$reference_component <-
    combined_targets$ctd_component
}
  unspecified_direction <- match.arg(unspecified_direction)

  data <- combined_targets

  if (isTRUE(signed) && unspecified_direction == "exclude") {
    direction_ok <- tolower(data$direction) %in% c("up", "down")
    data <- data[direction_ok, , drop = FALSE]
  }

  if (nrow(data) == 0) {
    return(matrix(numeric(), 0, 0))
  }

  if (isTRUE(signed)) {
    data$profile_score <- as.numeric(data[[similarity_basis]]) *
      direction_multiplier(
        data$direction,
        unspecified = unspecified_direction
      )
  } else {
    data$profile_score <- pmax(
      as.numeric(data[[similarity_basis]]),
      0
    )
  }

  target_score_matrix(
    data,
    score_column = "profile_score",
    missing_value = 0
  )
}

cosine_similarity_matrix <- function(profile_matrix) {
  if (
    is.null(profile_matrix) ||
      nrow(profile_matrix) == 0 ||
      ncol(profile_matrix) == 0
  ) {
    return(matrix(numeric(), nrow = 0, ncol = 0))
  }

  n <- nrow(profile_matrix)
  out <- matrix(
    NA_real_,
    nrow = n,
    ncol = n,
    dimnames = list(
      rownames(profile_matrix),
      rownames(profile_matrix)
    )
  )

  for (i in seq_len(n)) {
    for (j in seq_len(n)) {
      a <- profile_matrix[i, ]
      b <- profile_matrix[j, ]

      denominator <- sqrt(sum(a^2)) * sqrt(sum(b^2))

      if (denominator > 0) {
        out[i, j] <- sum(a * b) / denominator
      }
    }
  }

  out
}

combine_connectivity_results <- function(
  chemical_results,
  chemical_keys = names(chemical_results)
) {
  chemical_keys <- intersect(chemical_keys, names(chemical_results))

  purrr::imap_dfr(
    chemical_results[chemical_keys],
    function(result, chemical_key) {
      data <- result$connectivity

      if (is.null(data) || nrow(data) == 0) {
        return(tibble::tibble())
      }

      target_col <- intersect(
        c("target", "perturbagen", "compound", "chemical"),
        names(data)
      )[1]

      similarity_col <- intersect(
        c("similarity", "similarity_score", "connectivity_score"),
        names(data)
      )[1]

      if (is.na(target_col) || is.na(similarity_col)) {
        return(tibble::tibble())
      }

      tibble::as_tibble(data) |>
        dplyr::transmute(
          experimental_chemical = result$chemical_name %||% chemical_key,
          chemical_key = chemical_key,
          connectivity_target = as.character(.data[[target_col]]),
          similarity = as.numeric(.data[[similarity_col]]),
          cell_line = as.character(safe_column(
            data,
            c("cell_line", "cellline"),
            NA_character_
          )),
          assay = as.character(safe_column(
            data,
            c("assay", "library", "ilincs_library"),
            NA_character_
          ))
        ) |>
        dplyr::filter(
          !is.na(connectivity_target),
          connectivity_target != "",
          !is.na(similarity),
          similarity > 0
        )
    }
  )
}

connectivity_matrix <- function(
  connectivity_long,
  chemical_keys,
  top_n_common = 20,
  fallback_n = 20,
  similarity_cutoff = 0,
  missing_as = c("NA", "zero")
) {
  missing_as <- match.arg(missing_as)

  chemical_keys <- unique(as.character(chemical_keys))
  chemical_keys <- chemical_keys[
    !is.na(chemical_keys) & chemical_keys != ""
  ]

  empty_matrix <- function() {
    matrix(
      numeric(),
      nrow = length(chemical_keys),
      ncol = 0,
      dimnames = list(chemical_keys, character())
    )
  }

  if (
    length(chemical_keys) == 0 ||
      is.null(connectivity_long) ||
      nrow(connectivity_long) == 0
  ) {
    return(empty_matrix())
  }

  required <- c(
    "chemical_key",
    "connectivity_target",
    "similarity"
  )
  missing_columns <- setdiff(required, names(connectivity_long))

  if (length(missing_columns) > 0) {
    stop(
      "Connectivity data are missing: ",
      paste(missing_columns, collapse = ", ")
    )
  }

  eligible <- connectivity_long |>
    dplyr::transmute(
      chemical_key = as.character(.data$chemical_key),
      display_name = stringr::str_squish(
        as.character(.data$connectivity_target)
      ),
      similarity = suppressWarnings(
        as.numeric(as.character(.data$similarity))
      )
    ) |>
    dplyr::filter(
      chemical_key %in% chemical_keys,
      !is.na(display_name),
      display_name != "",
      is.finite(similarity),
      similarity > 0,
      similarity >= similarity_cutoff
    ) |>
    dplyr::mutate(
      # Match differences in case and whitespace only.
      # Do not automatically equate different drug synonyms.
      perturbagen_key = stringr::str_to_lower(display_name)
    )

  if (nrow(eligible) == 0) {
    return(empty_matrix())
  }

  # Complete, eligible scores: never truncate these before
  # populating the heatmap.
  full_scores <- eligible |>
    dplyr::group_by(chemical_key, perturbagen_key) |>
    dplyr::summarise(
      similarity = max(similarity),
      .groups = "drop"
    )

  ranked_hits <- full_scores |>
    dplyr::group_by(perturbagen_key) |>
    dplyr::summarise(
      n_chemicals = dplyr::n_distinct(chemical_key),
      best_similarity = max(similarity),
      mean_similarity = mean(similarity),
      .groups = "drop"
    )

  common_hits <- ranked_hits |>
    dplyr::filter(n_chemicals >= 2L) |>
    dplyr::arrange(
      dplyr::desc(n_chemicals),
      dplyr::desc(mean_similarity),
      dplyr::desc(best_similarity),
      perturbagen_key
    )

  if (nrow(common_hits) > 0) {
    if (
      length(top_n_common) != 1 ||
        is.na(top_n_common) ||
        top_n_common < 1
    ) {
      stop("top_n_common must be a positive number.")
    }

    selected <- common_hits |>
      dplyr::slice_head(n = as.integer(top_n_common)) |>
      dplyr::pull(perturbagen_key)

    selection_mode <- "common"
  } else {
    # No shared perturbagens: show the strongest 20 overall.
    selected <- ranked_hits |>
      dplyr::arrange(
        dplyr::desc(best_similarity),
        perturbagen_key
      ) |>
      dplyr::slice_head(n = as.integer(fallback_n)) |>
      dplyr::pull(perturbagen_key)

    selection_mode <- "fallback_top"
  }

  fill_value <- if (missing_as == "zero") 0 else NA_real_

  mat <- matrix(
    fill_value,
    nrow = length(chemical_keys),
    ncol = length(selected),
    dimnames = list(chemical_keys, selected)
  )

  selected_scores <- full_scores |>
    dplyr::filter(perturbagen_key %in% selected)

  mat[cbind(
    match(selected_scores$chemical_key, chemical_keys),
    match(selected_scores$perturbagen_key, selected)
  )] <- selected_scores$similarity

  # Give columns readable names, choosing the name associated
  # with the highest eligible score for each matching key.
  labels <- eligible |>
    dplyr::arrange(
      dplyr::desc(similarity),
      display_name
    ) |>
    dplyr::distinct(perturbagen_key, .keep_all = TRUE)

  colnames(mat) <- make.unique(
    labels$display_name[
      match(selected, labels$perturbagen_key)
    ]
  )

  attr(mat, "selection_mode") <- selection_mode
  mat
}

parse_gene_ratio <- function(x) {
  x <- as.character(x)

  numerator <- suppressWarnings(
    as.numeric(sub("/.*$", "", x))
  )

  denominator <- suppressWarnings(
    as.numeric(sub("^.*/", "", x))
  )

  out <- numerator / denominator
  out[!grepl("/", x, fixed = TRUE)] <- suppressWarnings(
    as.numeric(x[!grepl("/", x, fixed = TRUE)])
  )

  out
}

combine_pathway_results <- function(
  chemical_results,
  chemical_keys = names(chemical_results)
) {
  chemical_keys <- intersect(chemical_keys, names(chemical_results))

  purrr::imap_dfr(
    chemical_results[chemical_keys],
    function(result, chemical_key) {
      data <- result$pathway_table

      if (is.null(data) || nrow(data) == 0) {
        return(tibble::tibble())
      }

      data <- tibble::as_tibble(data)

      id <- safe_column(data, c("id", "pathway_id"), NA_character_)
      description <- safe_column(
        data,
        c("description", "pathway_name", "pathway"),
        NA_character_
      )

      tibble::tibble(
        chemical = result$chemical_name %||% chemical_key,
        chemical_key = chemical_key,
        pathway_id = as.character(id),
        description = as.character(description),
        GeneRatio = as.character(safe_column(
          data,
          c("gene_ratio", "generatio"),
          NA_character_
        )),
        gene_ratio_numeric = parse_gene_ratio(safe_column(
          data,
          c("gene_ratio", "generatio"),
          NA_character_
        )),
        Count = as.numeric(safe_column(data, c("count"), NA_real_)),
        pvalue = as.numeric(safe_column(data, c("pvalue"), NA_real_)),
        p.adjust = as.numeric(safe_column(
          data,
          c("p_adjust", "p.adjust"),
          NA_real_
        )),
        qvalue = as.numeric(safe_column(data, c("qvalue"), NA_real_)),
        geneID = as.character(safe_column(
          data,
          c("geneid", "gene_id"),
          NA_character_
        ))
      ) |>
        dplyr::filter(
          !is.na(pathway_id),
          pathway_id != ""
        )
    }
  )
}

prepare_pathway_facet_data <- function(
  pathway_long,
  top_n = 20,
  mode = c("all", "common", "specific"),
  significance = c("p.adjust", "qvalue", "pvalue")
) {
  mode <- match.arg(mode)
  significance <- match.arg(significance)

  if (is.null(pathway_long) || nrow(pathway_long) == 0) {
    return(tibble::tibble())
  }

  data <- pathway_long |>
    dplyr::mutate(
      significance_value = as.numeric(.data[[significance]])
    ) |>
    dplyr::filter(
      !is.na(gene_ratio_numeric),
      !is.na(significance_value),
      significance_value > 0
    )

  pathway_counts <- data |>
    dplyr::count(pathway_id, name = "n_chemicals")

  if (mode == "common") {
    data <- data |>
      dplyr::inner_join(pathway_counts, by = "pathway_id") |>
      dplyr::filter(n_chemicals >= 2)
  }

  if (mode == "specific") {
    data <- data |>
      dplyr::inner_join(pathway_counts, by = "pathway_id") |>
      dplyr::filter(n_chemicals == 1)
  }

  data |>
    dplyr::group_by(chemical_key, chemical) |>
    dplyr::arrange(significance_value, .by_group = TRUE) |>
    dplyr::slice_head(n = top_n) |>
    dplyr::ungroup() |>
    dplyr::mutate(
      neg_log10_significance = -log10(significance_value)
    )
}

pathway_score_matrix <- function(
  pathway_long,
  score_column = "neg_log10_significance",
  missing_value = 0
) {
  if (is.null(pathway_long) || nrow(pathway_long) == 0) {
    return(matrix(numeric(), 0, 0))
  }

  if (!score_column %in% names(pathway_long)) {
    stop("score_column was not found: ", score_column)
  }

  wide <- pathway_long |>
    dplyr::select(
      chemical_key,
      pathway_id,
      score = dplyr::all_of(score_column)
    ) |>
    dplyr::group_by(chemical_key, pathway_id) |>
    dplyr::summarise(score = max(score), .groups = "drop") |>
    tidyr::pivot_wider(
      names_from = pathway_id,
      values_from = score,
      values_fill = missing_value
    )

  mat <- as.matrix(wide[, setdiff(names(wide), "chemical_key"), drop = FALSE])
  rownames(mat) <- wide$chemical_key
  storage.mode(mat) <- "numeric"

  mat
}
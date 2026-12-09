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
    effective_weight_connectivity = numeric(),
    effective_weight_pathway = numeric(),
    effective_weight_ctd = numeric(),
    effective_weight_transcriptomic = numeric(),
    available_connectivity = logical(),
    available_pathway = logical(),
    available_ctd = logical(),
    available_transcriptomic = logical(),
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
            c("ctd_component", "reference_component"),
            NA_real_
          )),
          transcriptomic_component = as.numeric(safe_column(
            scored,
            c("transcriptomic_component"),
            NA_real_
          )),
          effective_weight_connectivity = as.numeric(safe_column(scored, "effective_weight_connectivity", NA_real_)),
          effective_weight_pathway = as.numeric(safe_column(scored, "effective_weight_pathway", NA_real_)),
          effective_weight_ctd = as.numeric(safe_column(scored, "effective_weight_ctd", NA_real_)),
          effective_weight_transcriptomic = as.numeric(safe_column(scored, "effective_weight_transcriptomic", NA_real_)),
          available_connectivity = as.logical(safe_column(scored, "available_connectivity", NA)),
          available_pathway = as.logical(safe_column(scored, "available_pathway", NA)),
          available_ctd = as.logical(safe_column(scored, "available_ctd", NA)),
          available_transcriptomic = as.logical(safe_column(scored, "available_transcriptomic", NA)),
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
              present <- c(
                connectivity_component = dplyr::coalesce(available_connectivity[[i]], !is.na(connectivity_component[[i]])),
                pathway_component = dplyr::coalesce(available_pathway[[i]], !is.na(pathway_component[[i]])),
                reference_component = dplyr::coalesce(available_ctd[[i]], !is.na(reference_component[[i]])),
                transcriptomic_component = dplyr::coalesce(available_transcriptomic[[i]], !is.na(transcriptomic_component[[i]]))
              )

              paste(names(present)[present], collapse = ";")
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
  top_n_global = NULL,
  top_n_per_chemical = NULL,
  min_shared_chemicals = 1,
  set_mode = c("union", "intersection"),
  similarity_cutoff = 0,
  missing_as = c("NA", "zero")
) {
  set_mode <- match.arg(set_mode)
  missing_as <- match.arg(missing_as)

  if (is.null(connectivity_long) || nrow(connectivity_long) == 0) {
    return(matrix(numeric(), 0, 0))
  }

  data <- connectivity_long |>
    dplyr::filter(similarity >= similarity_cutoff) |>
    dplyr::group_by(chemical_key, connectivity_target) |>
    dplyr::summarise(similarity = max(similarity), .groups = "drop")

  if (!is.null(top_n_per_chemical) && top_n_per_chemical > 0) {
    data <- data |>
      dplyr::group_by(chemical_key) |>
      dplyr::arrange(dplyr::desc(similarity), .by_group = TRUE) |>
      dplyr::slice_head(n = top_n_per_chemical) |>
      dplyr::ungroup()
  }

  if (!is.null(top_n_global) && top_n_global > 0) {
    allowed <- data |>
      dplyr::group_by(connectivity_target) |>
      dplyr::summarise(similarity = max(similarity), .groups = "drop") |>
      dplyr::arrange(dplyr::desc(similarity)) |>
      dplyr::slice_head(n = top_n_global) |>
      dplyr::pull(connectivity_target)

    data <- data |>
      dplyr::filter(connectivity_target %in% allowed)
  }

  n_chemicals <- dplyr::n_distinct(data$chemical_key)

  target_counts <- data |>
    dplyr::count(connectivity_target, name = "n_chemicals")

  if (set_mode == "intersection") {
    keep_targets <- target_counts |>
      dplyr::filter(n_chemicals == n_chemicals) |>
      dplyr::pull(connectivity_target)
  } else {
    keep_targets <- target_counts |>
      dplyr::filter(n_chemicals >= min_shared_chemicals) |>
      dplyr::pull(connectivity_target)
  }

  data <- data |>
    dplyr::filter(connectivity_target %in% keep_targets)

  fill_value <- if (missing_as == "zero") 0 else NA_real_

  wide <- data |>
    tidyr::pivot_wider(
      names_from = connectivity_target,
      values_from = similarity,
      values_fill = fill_value
    )

  mat <- as.matrix(wide[, setdiff(names(wide), "chemical_key"), drop = FALSE])
  rownames(mat) <- wide$chemical_key
  storage.mode(mat) <- "numeric"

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
        pathway_group_id = as.character(safe_column(data, c("pathway_group_id"), NA_character_)),
        pathway_group_label = as.character(safe_column(data, c("pathway_group_label"), NA_character_)),
        pathway_group_status = as.character(safe_column(data, c("pathway_group_status"), NA_character_)),
        pathway_group_reference = as.character(safe_column(data, c("pathway_group_reference"), NA_character_)),
        pathway_namespace = as.character(safe_column(data, c("pathway_namespace"), NA_character_)),
        pathway_ontology = as.character(safe_column(data, c("pathway_ontology"), NA_character_)),
        pathway_direction = as.character(safe_column(data, c("pathway_direction"), NA_character_)),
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

  if (length(top_n) != 1L || is.na(top_n) || !is.finite(top_n) ||
      top_n < 1 || top_n != floor(top_n)) {
    stop("Top N pathways must be a positive whole number.")
  }
  pathway_long <- add_pathway_group_tags(pathway_long)
  for (column in c("pathway_namespace", "pathway_ontology", "pathway_direction")) {
    if (!column %in% names(pathway_long)) pathway_long[[column]] <- ""
    pathway_long[[column]][is.na(pathway_long[[column]])] <- ""
  }
  if (!"comparison_group_id" %in% names(pathway_long)) {
    pathway_long <- group_comparative_pathways(pathway_long)
  }
  data <- pathway_long |>
    dplyr::mutate(
      pathway_key = paste(pathway_namespace, pathway_ontology, pathway_direction, pathway_id, sep = "::"),
      significance_value = as.numeric(.data[[significance]])
    ) |>
    dplyr::filter(
      !is.na(gene_ratio_numeric),
      !is.na(significance_value),
      is.finite(significance_value),
      significance_value >= 0,
      significance_value <= 1
    )

  pathway_counts <- data |>
    dplyr::distinct(pathway_key, chemical_key) |>
    dplyr::count(pathway_key, name = "n_chemicals")

  if (mode == "common") {
    data <- data |>
      dplyr::inner_join(pathway_counts, by = "pathway_key") |>
      dplyr::filter(n_chemicals >= 2)
  }

  if (mode == "specific") {
    data <- data |>
      dplyr::inner_join(pathway_counts, by = "pathway_key") |>
      dplyr::filter(n_chemicals == 1)
  }

  data <- data |>
    dplyr::arrange(chemical_key, pathway_key, significance_value, description) |>
    dplyr::distinct(chemical_key, pathway_key, .keep_all = TRUE)
  # Global row limit: rank distinct terms by their best significance in any chemical,
  # then keep every chemical's qualifying observation for the selected terms.
  selected <- data |>
    dplyr::group_by(pathway_key) |>
    dplyr::summarise(best_significance = min(significance_value),
                     n_chemicals_observed = dplyr::n_distinct(chemical_key), .groups = "drop") |>
    dplyr::arrange(best_significance, dplyr::desc(n_chemicals_observed), pathway_key) |>
    dplyr::slice_head(n = top_n) |>
    dplyr::pull(pathway_key)
  data |>
    dplyr::filter(pathway_key %in% selected) |>
    dplyr::arrange(chemical_key, significance_value, pathway_key) |>
    dplyr::mutate(
      neg_log10_significance = -log10(pmax(significance_value, .Machine$double.xmin))
    )
}

add_pathway_group_tags <- function(data) {
  for (column in c("pathway_group_id", "pathway_group_label", "pathway_group_status")) {
    if (!column %in% names(data)) data[[column]] <- NA_character_
  }
  counts <- suppressWarnings(as.integer(sub(".*\\(([0-9]+) terms\\).*", "\\1",
                                            data$pathway_group_label)))
  grouped <- !is.na(data$pathway_group_id) & nzchar(data$pathway_group_id) &
    !is.na(counts) & counts > 1 & !is.na(data$pathway_group_status) &
    data$pathway_group_status == "full reference"
  data$pathway_group_tag <- NA_character_
  for (key in unique(data$chemical_key)) {
    rows <- which(!is.na(data$chemical_key) & data$chemical_key == key & grouped)
    if (length(rows)) {
      ids <- sort(unique(data$pathway_group_id[rows]))
      data$pathway_group_tag[rows] <- paste0("G", match(data$pathway_group_id[rows], ids))
    }
  }
  unavailable <- is.na(data$pathway_group_status) |
    data$pathway_group_status != "full reference"
  data$pathway_group_tag[unavailable] <- "?"
  data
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
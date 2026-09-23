# R/final_scoring.R
# Final dynamic evidence scoring and uploaded-evidence integration.

reference_tier_rank <- function(x) {
  dplyr::recode(
    as.character(x),
    "Tier 1" = 1L,
    "Tier 2" = 2L,
    "Tier 3" = 3L,
    "Tier 4" = 4L,
    "Tier 5" = 5L,
    .default = 5L
  )
}

empty_reference_target_table <- function() {
  tibble::tibble(
    target = character(),
    reference_component = numeric(),
    reference_evidence_available = logical(),
    n_reference_records = integer(),
    n_reference_sources = integer(),
    n_reference_publications = integer(),
    highest_reference_quality_tier = character(),
    has_direct_binding_evidence = logical(),
    has_functional_evidence = logical(),
    has_expression_evidence = logical(),
    has_network_context_evidence = logical(),
    has_preliminary_screening = logical(),
    has_possible_duplicate = logical(),
    has_ambiguous_target_mapping = logical(),
    has_conflicting_reference_direction = logical()
  )
}

build_reference_evidence_component <- function(
  evidence,
  include_tier4 = FALSE,
  include_tier5 = FALSE
) {
  if (is.null(evidence) || nrow(evidence) == 0) {
    return(empty_reference_target_table())
  }

  evidence <- as_evidence_table(evidence) |>
    dplyr::mutate(
      target = dplyr::coalesce(
        dplyr::na_if(gene_symbol, ""),
        dplyr::na_if(protein_id, ""),
        dplyr::na_if(target_name, "")
      ),
      tier_rank = reference_tier_rank(quality_tier),
      publication_key = dplyr::coalesce(
        dplyr::na_if(publication_id, ""),
        dplyr::na_if(doi, ""),
        dplyr::na_if(document_id, "")
      ),
      direct_binding = interaction %in%
        c(
          "binding",
          "binding/displacement"
        ) &
        experimentally_validated,
      functional = interaction %in%
        c(
          "inhibition",
          "activation",
          "activity",
          "functional activity"
        ) &
        experimentally_validated,
      expression = interaction %in%
        c(
          "expression",
          "abundance",
          "localization",
          "phosphorylation",
          "metabolism"
        ) &
        experimentally_validated,
      network_context = interaction == "protein interaction/network context"
    ) |>
    dplyr::filter(!is.na(target), target != "")

  eligible_tiers <- c("Tier 1", "Tier 2", "Tier 3")

  if (isTRUE(include_tier4)) {
    eligible_tiers <- c(eligible_tiers, "Tier 4")
  }

  if (isTRUE(include_tier5)) {
    eligible_tiers <- c(eligible_tiers, "Tier 5")
  }

  validated <- evidence |>
    dplyr::filter(
      quality_tier %in% eligible_tiers,
      experimentally_validated |
        (quality_tier == "Tier 4" && include_tier4) |
        (quality_tier == "Tier 5" && include_tier5)
    )

  if (nrow(validated) == 0) {
    return(empty_reference_target_table())
  }

  validated |>
    dplyr::group_by(target) |>
    dplyr::summarise(
      n_reference_records = dplyr::n(),
      n_reference_sources = dplyr::n_distinct(source),
      n_reference_publications = dplyr::n_distinct(
        publication_key[!is.na(publication_key) & publication_key != ""]
      ),
      highest_reference_quality_tier = quality_tier[
        which.min(tier_rank)
      ][1],
      has_direct_binding_evidence = any(direct_binding),
      has_functional_evidence = any(functional),
      has_expression_evidence = any(expression),
      has_network_context_evidence = any(network_context),
      has_preliminary_screening = any(preliminary_screening),
      has_possible_duplicate = any(possible_cross_source_duplicate),
      has_ambiguous_target_mapping = any(ambiguous_target_mapping),
      has_conflicting_reference_direction = any(direction == "conflicting") ||
        (any(direction == "increase") && any(direction == "decrease")),
      best_potency_nm = suppressWarnings(
        min(normalized_value_nm, na.rm = TRUE)
      ),
      median_pchembl = suppressWarnings(
        stats::median(pchembl_value, na.rm = TRUE)
      ),
      .groups = "drop"
    ) |>
    dplyr::mutate(
      best_potency_nm = dplyr::if_else(
        is.infinite(best_potency_nm),
        NA_real_,
        best_potency_nm
      ),
      median_pchembl = dplyr::if_else(
        is.nan(median_pchembl),
        NA_real_,
        median_pchembl
      ),

      # Conservative bounded component:
      # tier strength is dominant; independent sources/publications
      # provide modest support; raw row count is deliberately omitted.
      tier_strength = dplyr::recode(
        highest_reference_quality_tier,
        "Tier 1" = 1.00,
        "Tier 2" = 0.80,
        "Tier 3" = 0.55,
        "Tier 4" = 0.30,
        "Tier 5" = 0.10,
        .default = 0.10
      ),
      source_support = pmin(log1p(n_reference_sources) / log(4), 1),
      publication_support = pmin(
        log1p(n_reference_publications) / log(6),
        1
      ),
      potency_support = dplyr::case_when(
        !is.na(median_pchembl) ~ pmin(
          pmax(
            (median_pchembl - 5) / 4,
            0
          ),
          1
        ),
        !is.na(best_potency_nm) ~ pmin(
          pmax(
            (9 - log10(best_potency_nm)) / 4,
            0
          ),
          1
        ),
        TRUE ~ 0
      ),
      mechanistic_support = pmax(
        ifelse(has_direct_binding_evidence, 1, 0),
        ifelse(has_functional_evidence, 0.8, 0),
        ifelse(has_expression_evidence, 0.5, 0)
      ),
      duplicate_penalty = ifelse(has_possible_duplicate, 0.90, 1),
      preliminary_penalty = ifelse(has_preliminary_screening, 0.80, 1),
      conflicting_penalty = ifelse(
        has_conflicting_reference_direction,
        0.85,
        1
      ),
      reference_component = pmin(
        1,
        (0.45 *
          tier_strength +
          0.20 * mechanistic_support +
          0.15 * source_support +
          0.10 * publication_support +
          0.10 * potency_support) *
          duplicate_penalty *
          preliminary_penalty *
          conflicting_penalty
      ),
      reference_evidence_available = TRUE
    ) |>
    dplyr::select(
      target,
      reference_component,
      reference_evidence_available,
      n_reference_records,
      n_reference_sources,
      n_reference_publications,
      highest_reference_quality_tier,
      has_direct_binding_evidence,
      has_functional_evidence,
      has_expression_evidence,
      has_network_context_evidence,
      has_preliminary_screening,
      has_possible_duplicate,
      has_ambiguous_target_mapping,
      has_conflicting_reference_direction
    )
}

score_targets_dynamic <- function(
  signature_df,
  connectivity_targets = tibble::tibble(),
  pathway_targets = tibble::tibble(),
  experimental_reference_evidence = tibble::tibble(),
  w_connectivity = 0.25,
  w_pathway = 0.25,
  w_reference = 0.25,
  w_transcriptomic = 0.25,
  missing_evidence_mode = c(
    "renormalize_available",
    "unavailable_as_zero"
  ),
  include_tier4 = FALSE,
  include_tier5 = FALSE
) {
  missing_evidence_mode <- match.arg(
    missing_evidence_mode
  )

  required_weights <- list(
    connectivity = w_connectivity,
    pathway = w_pathway,
    reference = w_reference,
    transcriptomic = w_transcriptomic
  )

  invalid_weights <- names(required_weights)[
    vapply(
      required_weights,
      function(x) {
        is.null(x) ||
          length(x) != 1 ||
          is.na(x) ||
          !is.finite(x) ||
          x < 0
      },
      logical(1)
    )
  ]

  if (length(invalid_weights) > 0) {
    stop(
      "Invalid or missing scoring weight(s): ",
      paste(invalid_weights, collapse = ", ")
    )
  }

  selected_weights <- c(
    connectivity = w_connectivity,
    pathway = w_pathway,
    reference = w_reference,
    transcriptomic = w_transcriptomic
  )

  if (all(selected_weights <= 0)) {
    stop(
      "At least one evidence-component weight must be greater than zero."
    )
  }

  signature_df <- tibble::as_tibble(
    signature_df
  )

  signature_gene_column <- intersect(
    c(
      "gene",
      "target",
      "gene_symbol",
      "genesymbol",
      "symbol",
      "Gene",
      "GeneSymbol"
    ),
    names(signature_df)
  )[1]

  if (
    length(signature_gene_column) == 0 ||
      is.na(signature_gene_column) ||
      !nzchar(signature_gene_column)
  ) {
    stop(
      "The stored signature has no recognized gene identifier column. ",
      "Expected one of: gene, target, gene_symbol, genesymbol, symbol, ",
      "Gene, GeneSymbol. Available columns: ",
      paste(names(signature_df), collapse = ", ")
    )
  }

  if (!"BMD" %in% names(signature_df)) {
    bmd_column <- intersect(
      c(
        "bmd",
        "best_bmd",
        "bmd_value"
      ),
      names(signature_df)
    )[1]

    if (!is.na(bmd_column)) {
      signature_df$BMD <- suppressWarnings(
        as.numeric(signature_df[[bmd_column]])
      )
    }
  }

  if (!"logFC" %in% names(signature_df)) {
    logfc_column <- intersect(
      c(
        "logfc",
        "log_fc",
        "log2foldchange",
        "log2_fold_change",
        "log2fc",
        "log2_fc"
      ),
      names(signature_df)
    )[1]

    if (!is.na(logfc_column)) {
      signature_df$logFC <- suppressWarnings(
        as.numeric(signature_df[[logfc_column]])
      )
    }
  }

  if (!"FDR" %in% names(signature_df)) {
    fdr_column <- intersect(
      c(
        "fdr",
        "padj",
        "p_adjust",
        "adjusted_pvalue",
        "qvalue",
        "q_value"
      ),
      names(signature_df)
    )[1]

    if (!is.na(fdr_column)) {
      signature_df$FDR <- suppressWarnings(
        as.numeric(signature_df[[fdr_column]])
      )
    }
  }

  if (!"direction" %in% names(signature_df)) {
    if ("logFC" %in% names(signature_df)) {
      signature_df$direction <- dplyr::case_when(
        signature_df$logFC > 0 ~ "up",
        signature_df$logFC < 0 ~ "down",
        TRUE ~ "neutral"
      )
    }
  }

  required_signature_columns <- c(
    "BMD",
    "logFC",
    "FDR",
    "direction"
  )

  missing_signature_columns <- setdiff(
    required_signature_columns,
    names(signature_df)
  )

  if (length(missing_signature_columns) > 0) {
    stop(
      "The stored signature is missing required scoring column(s): ",
      paste(missing_signature_columns, collapse = ", "),
      ". Available columns: ",
      paste(names(signature_df), collapse = ", ")
    )
  }

  signature_df <- signature_df |>
    dplyr::mutate(
      target = normalize_gene_symbol(
        .data[[signature_gene_column]]
      )
    )

  transcriptomic <- signature_df |>
    dplyr::filter(!is.na(target), target != "") |>
    dplyr::group_by(target) |>
    dplyr::summarise(
      BMD = min(BMD, na.rm = TRUE),
      logFC = logFC[which.max(abs(logFC))],
      FDR = min(FDR, na.rm = TRUE),
      direction = direction[which.max(abs(logFC))],
      raw_transcriptomic_component = max(
        abs(logFC) * safe_neglog10(FDR),
        na.rm = TRUE
      ),
      transcriptomic_evidence_available = TRUE,
      .groups = "drop"
    ) |>
    dplyr::mutate(
      transcriptomic_component = norm01(
        raw_transcriptomic_component
      )
    )

  connectivity <- if (
    !is.null(connectivity_targets) &&
      nrow(connectivity_targets) > 0 &&
      "target" %in% names(connectivity_targets)
  ) {
    connectivity_targets |>
      dplyr::mutate(
        target = normalize_gene_symbol(target),
        connectivity_score = dplyr::coalesce(
          suppressWarnings(as.numeric(connectivity_score)),
          0
        )
      ) |>
      dplyr::group_by(target) |>
      dplyr::summarise(
        n_connectivity_hits = dplyr::n(),
        best_abs_connectivity = max(
          abs(connectivity_score),
          na.rm = TRUE
        ),
        raw_connectivity_component = max(
          abs(connectivity_score),
          na.rm = TRUE
        ),
        connectivity_evidence_available = TRUE,
        .groups = "drop"
      ) |>
      dplyr::mutate(
        connectivity_component = norm01(
          raw_connectivity_component
        )
      )
  } else {
    tibble::tibble(
      target = character(),
      n_connectivity_hits = integer(),
      best_abs_connectivity = numeric(),
      connectivity_component = numeric(),
      connectivity_evidence_available = logical()
    )
  }

  pathway <- if (
    !is.null(pathway_targets) &&
      nrow(pathway_targets) > 0 &&
      "target" %in% names(pathway_targets)
  ) {
    pathway_targets |>
      dplyr::mutate(
        target = normalize_gene_symbol(target),
        pathway_strength = dplyr::case_when(
          !is.na(pathway_fdr) ~ safe_neglog10(pathway_fdr),
          !is.na(pathway_pvalue) ~ safe_neglog10(pathway_pvalue),
          TRUE ~ 1
        )
      ) |>
      dplyr::group_by(target) |>
      dplyr::summarise(
        n_enriched_pathways = dplyr::n_distinct(pathway_name),
        raw_pathway_component = max(
          pathway_strength,
          na.rm = TRUE
        ),
        pathway_evidence_available = TRUE,
        .groups = "drop"
      ) |>
      dplyr::mutate(
        pathway_component = norm01(raw_pathway_component)
      )
  } else {
    tibble::tibble(
      target = character(),
      n_enriched_pathways = integer(),
      pathway_component = numeric(),
      pathway_evidence_available = logical()
    )
  }

  reference <- build_reference_evidence_component(
    experimental_reference_evidence,
    include_tier4 = include_tier4,
    include_tier5 = include_tier5
  )

  all_targets <- unique(c(
    transcriptomic$target,
    connectivity$target,
    pathway$target,
    reference$target
  ))

  all_targets <- all_targets[
    !is.na(all_targets) & all_targets != ""
  ]

  if (length(all_targets) == 0) {
    return(tibble::tibble())
  }

  out <- tibble::tibble(target = all_targets) |>
    dplyr::left_join(transcriptomic, by = "target") |>
    dplyr::left_join(connectivity, by = "target") |>
    dplyr::left_join(pathway, by = "target") |>
    dplyr::left_join(reference, by = "target") |>
    dplyr::mutate(
      connectivity_evidence_available = dplyr::coalesce(
        connectivity_evidence_available,
        FALSE
      ),
      pathway_evidence_available = dplyr::coalesce(
        pathway_evidence_available,
        FALSE
      ),
      reference_evidence_available = dplyr::coalesce(
        reference_evidence_available,
        FALSE
      ),
      transcriptomic_evidence_available = dplyr::coalesce(
        transcriptomic_evidence_available,
        FALSE
      ),

      connectivity_component = dplyr::coalesce(
        connectivity_component,
        0
      ),
      pathway_component = dplyr::coalesce(
        pathway_component,
        0
      ),
      reference_component = dplyr::coalesce(
        reference_component,
        0
      ),
      transcriptomic_component = dplyr::coalesce(
        transcriptomic_component,
        0
      ),

      available_component_count = as.integer(connectivity_evidence_available) +
        as.integer(pathway_evidence_available) +
        as.integer(reference_evidence_available) +
        as.integer(transcriptomic_evidence_available),

      available_components = pmap_chr(
        list(
          connectivity_evidence_available,
          pathway_evidence_available,
          reference_evidence_available,
          transcriptomic_evidence_available
        ),
        function(conn, path, ref, trans) {
          paste(
            c(
              if (conn) "connectivity",
              if (path) "pathway",
              if (ref) "experimental_reference_evidence",
              if (trans) "transcriptomic"
            ),
            collapse = "; "
          )
        }
      ),

      exploratory_score = !reference_evidence_available,
      missing_evidence_mode = missing_evidence_mode,

      effective_connectivity_weight = dplyr::case_when(
        missing_evidence_mode == "unavailable_as_zero" ~ w_connectivity,
        connectivity_evidence_available ~ w_connectivity /
          (ifelse(connectivity_evidence_available, w_connectivity, 0) +
            ifelse(pathway_evidence_available, w_pathway, 0) +
            ifelse(reference_evidence_available, w_reference, 0) +
            ifelse(transcriptomic_evidence_available, w_transcriptomic, 0)),
        TRUE ~ 0
      ),

      effective_pathway_weight = dplyr::case_when(
        missing_evidence_mode == "unavailable_as_zero" ~ w_pathway,
        pathway_evidence_available ~ w_pathway /
          (ifelse(connectivity_evidence_available, w_connectivity, 0) +
            ifelse(pathway_evidence_available, w_pathway, 0) +
            ifelse(reference_evidence_available, w_reference, 0) +
            ifelse(transcriptomic_evidence_available, w_transcriptomic, 0)),
        TRUE ~ 0
      ),

      effective_reference_weight = dplyr::case_when(
        missing_evidence_mode == "unavailable_as_zero" ~ w_reference,
        reference_evidence_available ~ w_reference /
          (ifelse(connectivity_evidence_available, w_connectivity, 0) +
            ifelse(pathway_evidence_available, w_pathway, 0) +
            ifelse(reference_evidence_available, w_reference, 0) +
            ifelse(transcriptomic_evidence_available, w_transcriptomic, 0)),
        TRUE ~ 0
      ),

      effective_transcriptomic_weight = dplyr::case_when(
        missing_evidence_mode == "unavailable_as_zero" ~ w_transcriptomic,
        transcriptomic_evidence_available ~ w_transcriptomic /
          (ifelse(connectivity_evidence_available, w_connectivity, 0) +
            ifelse(pathway_evidence_available, w_pathway, 0) +
            ifelse(reference_evidence_available, w_reference, 0) +
            ifelse(transcriptomic_evidence_available, w_transcriptomic, 0)),
        TRUE ~ 0
      )
    ) |>
    dplyr::mutate(
      final_score = dplyr::case_when(
        missing_evidence_mode == "renormalize_available" ~
          effective_connectivity_weight *
          connectivity_component +
          effective_pathway_weight * pathway_component +
          effective_reference_weight * reference_component +
          effective_transcriptomic_weight * transcriptomic_component,

        TRUE ~
          (w_connectivity *
            connectivity_component +
            w_pathway * pathway_component +
            w_reference * reference_component +
            w_transcriptomic * transcriptomic_component) /
          sum(selected_weights)
      )
    ) |>
    dplyr::arrange(dplyr::desc(final_score))

  out
}
score_targets_dynamic_v2 <- function(
  signature_df,
  connectivity_targets = tibble::tibble(),
  pathway_targets = tibble::tibble(),
  experimental_reference_evidence = tibble::tibble(),
  w_connectivity = 0.25,
  w_pathway = 0.25,
  w_reference = 0.25,
  w_transcriptomic = 0.25,
  missing_evidence_mode = c(
    "renormalize_available",
    "unavailable_as_zero"
  ),
  include_tier4 = FALSE,
  include_tier5 = FALSE
) {
  missing_evidence_mode <- match.arg(
    missing_evidence_mode
  )

  selected_weights <- c(
    connectivity = as.numeric(w_connectivity),
    pathway = as.numeric(w_pathway),
    reference = as.numeric(w_reference),
    transcriptomic = as.numeric(w_transcriptomic)
  )

  if (
    length(selected_weights) != 4 ||
      any(is.na(selected_weights)) ||
      any(!is.finite(selected_weights)) ||
      any(selected_weights < 0)
  ) {
    stop(
      "Scoring weights must be finite non-negative numeric values."
    )
  }

  if (all(selected_weights == 0)) {
    stop(
      "At least one evidence-component weight must be greater than zero."
    )
  }

  # ----------------------------------------------------------------
  # Signature preparation.
  #
  # This deliberately uses base indexing rather than dplyr .data[[]]
  # so it cannot fail because of an old hard-coded .data[['gene']]
  # expression.
  # ----------------------------------------------------------------

  signature_df <- tibble::as_tibble(
    signature_df
  )

  signature_gene_column <- intersect(
    c(
      "gene",
      "target",
      "gene_symbol",
      "genesymbol",
      "symbol",
      "Gene",
      "GeneSymbol"
    ),
    names(signature_df)
  )[1]

  if (
    length(signature_gene_column) == 0 ||
      is.na(signature_gene_column) ||
      !nzchar(signature_gene_column)
  ) {
    stop(
      "Stored signature has no recognized gene identifier column. ",
      "Available columns: ",
      paste(names(signature_df), collapse = ", ")
    )
  }

  signature_df$target <- normalize_gene_symbol(
    signature_df[[signature_gene_column]]
  )

  if (!"BMD" %in% names(signature_df)) {
    bmd_column <- intersect(
      c("bmd", "best_bmd", "bmd_value"),
      names(signature_df)
    )[1]

    if (!is.na(bmd_column)) {
      signature_df$BMD <- suppressWarnings(
        as.numeric(signature_df[[bmd_column]])
      )
    }
  }

  if (!"logFC" %in% names(signature_df)) {
    logfc_column <- intersect(
      c(
        "logfc",
        "log_fc",
        "log2foldchange",
        "log2_fold_change",
        "log2fc",
        "log2_fc"
      ),
      names(signature_df)
    )[1]

    if (!is.na(logfc_column)) {
      signature_df$logFC <- suppressWarnings(
        as.numeric(signature_df[[logfc_column]])
      )
    }
  }

  if (!"FDR" %in% names(signature_df)) {
    fdr_column <- intersect(
      c(
        "fdr",
        "padj",
        "p_adjust",
        "adjusted_pvalue",
        "qvalue",
        "q_value"
      ),
      names(signature_df)
    )[1]

    if (!is.na(fdr_column)) {
      signature_df$FDR <- suppressWarnings(
        as.numeric(signature_df[[fdr_column]])
      )
    }
  }

  if (
    !"direction" %in% names(signature_df) &&
      "logFC" %in% names(signature_df)
  ) {
    signature_df$direction <- dplyr::case_when(
      signature_df$logFC > 0 ~ "up",
      signature_df$logFC < 0 ~ "down",
      TRUE ~ "neutral"
    )
  }

  required_signature_columns <- c(
    "target",
    "BMD",
    "logFC",
    "FDR",
    "direction"
  )

  missing_signature_columns <- setdiff(
    required_signature_columns,
    names(signature_df)
  )

  if (length(missing_signature_columns) > 0) {
    stop(
      "Stored signature is missing required scoring column(s): ",
      paste(missing_signature_columns, collapse = ", "),
      ". Available columns: ",
      paste(names(signature_df), collapse = ", ")
    )
  }

  transcriptomic <- signature_df |>
    dplyr::filter(
      !is.na(target),
      target != ""
    ) |>
    dplyr::group_by(target) |>
    dplyr::summarise(
      BMD = min(BMD, na.rm = TRUE),
      logFC = logFC[which.max(abs(logFC))],
      FDR = min(FDR, na.rm = TRUE),
      direction = direction[which.max(abs(logFC))],
      raw_transcriptomic_component = max(
        abs(logFC) * safe_neglog10(FDR),
        na.rm = TRUE
      ),
      transcriptomic_evidence_available = TRUE,
      .groups = "drop"
    ) |>
    dplyr::mutate(
      transcriptomic_component = norm01(
        raw_transcriptomic_component
      )
    )

  # ----------------------------------------------------------------
  # Connectivity component.
  # ----------------------------------------------------------------

  connectivity <- if (
    !is.null(connectivity_targets) &&
      nrow(connectivity_targets) > 0 &&
      "target" %in% names(connectivity_targets)
  ) {
    tmp <- tibble::as_tibble(connectivity_targets)

    if (!"connectivity_score" %in% names(tmp)) {
      tmp$connectivity_score <- 0
    }

    tmp |>
      dplyr::mutate(
        target = normalize_gene_symbol(target),
        connectivity_score = dplyr::coalesce(
          suppressWarnings(as.numeric(connectivity_score)),
          0
        )
      ) |>
      dplyr::filter(!is.na(target), target != "") |>
      dplyr::group_by(target) |>
      dplyr::summarise(
        n_connectivity_hits = dplyr::n(),
        best_abs_connectivity = max(
          abs(connectivity_score),
          na.rm = TRUE
        ),
        raw_connectivity_component = max(
          abs(connectivity_score),
          na.rm = TRUE
        ),
        connectivity_evidence_available = TRUE,
        .groups = "drop"
      ) |>
      dplyr::mutate(
        connectivity_component = norm01(
          raw_connectivity_component
        )
      )
  } else {
    tibble::tibble(
      target = character(),
      n_connectivity_hits = integer(),
      best_abs_connectivity = numeric(),
      connectivity_component = numeric(),
      connectivity_evidence_available = logical()
    )
  }

  # ----------------------------------------------------------------
  # Pathway component.
  # ----------------------------------------------------------------

  pathway <- if (
    !is.null(pathway_targets) &&
      nrow(pathway_targets) > 0 &&
      "target" %in% names(pathway_targets)
  ) {
    tmp <- tibble::as_tibble(pathway_targets)

    if (!"pathway_fdr" %in% names(tmp)) {
      tmp$pathway_fdr <- NA_real_
    }

    if (!"pathway_pvalue" %in% names(tmp)) {
      tmp$pathway_pvalue <- NA_real_
    }

    if (!"pathway_name" %in% names(tmp)) {
      tmp$pathway_name <- NA_character_
    }

    tmp |>
      dplyr::mutate(
        target = normalize_gene_symbol(target),
        pathway_strength = dplyr::case_when(
          !is.na(pathway_fdr) ~ safe_neglog10(pathway_fdr),
          !is.na(pathway_pvalue) ~ safe_neglog10(pathway_pvalue),
          TRUE ~ 1
        )
      ) |>
      dplyr::filter(!is.na(target), target != "") |>
      dplyr::group_by(target) |>
      dplyr::summarise(
        n_enriched_pathways = dplyr::n_distinct(pathway_name),
        raw_pathway_component = max(
          pathway_strength,
          na.rm = TRUE
        ),
        pathway_evidence_available = TRUE,
        .groups = "drop"
      ) |>
      dplyr::mutate(
        pathway_component = norm01(
          raw_pathway_component
        )
      )
  } else {
    tibble::tibble(
      target = character(),
      n_enriched_pathways = integer(),
      pathway_component = numeric(),
      pathway_evidence_available = logical()
    )
  }

  # ----------------------------------------------------------------
  # Experimental reference-evidence component.
  # ----------------------------------------------------------------

  reference <- build_reference_evidence_component(
    experimental_reference_evidence,
    include_tier4 = include_tier4,
    include_tier5 = include_tier5
  )

  all_targets <- unique(c(
    transcriptomic$target,
    connectivity$target,
    pathway$target,
    reference$target
  ))

  all_targets <- all_targets[
    !is.na(all_targets) &
      all_targets != ""
  ]

  if (length(all_targets) == 0) {
    return(tibble::tibble())
  }

  out <- tibble::tibble(
    target = all_targets
  ) |>
    dplyr::left_join(
      transcriptomic,
      by = "target"
    ) |>
    dplyr::left_join(
      connectivity,
      by = "target"
    ) |>
    dplyr::left_join(
      pathway,
      by = "target"
    ) |>
    dplyr::left_join(
      reference,
      by = "target"
    ) |>
    dplyr::mutate(
      connectivity_evidence_available = dplyr::coalesce(
        connectivity_evidence_available,
        FALSE
      ),
      pathway_evidence_available = dplyr::coalesce(
        pathway_evidence_available,
        FALSE
      ),
      reference_evidence_available = dplyr::coalesce(
        reference_evidence_available,
        FALSE
      ),
      transcriptomic_evidence_available = dplyr::coalesce(
        transcriptomic_evidence_available,
        FALSE
      ),

      connectivity_component = dplyr::coalesce(
        connectivity_component,
        0
      ),
      pathway_component = dplyr::coalesce(
        pathway_component,
        0
      ),
      reference_component = dplyr::coalesce(
        reference_component,
        0
      ),
      transcriptomic_component = dplyr::coalesce(
        transcriptomic_component,
        0
      ),

      available_component_count = as.integer(connectivity_evidence_available) +
        as.integer(pathway_evidence_available) +
        as.integer(reference_evidence_available) +
        as.integer(transcriptomic_evidence_available),

      available_components = purrr::pmap_chr(
        list(
          connectivity_evidence_available,
          pathway_evidence_available,
          reference_evidence_available,
          transcriptomic_evidence_available
        ),
        function(conn, path, ref, trans) {
          paste(
            c(
              if (conn) "connectivity",
              if (path) "pathway",
              if (ref) "experimental_reference_evidence",
              if (trans) "transcriptomic"
            ),
            collapse = "; "
          )
        }
      ),

      exploratory_score = !reference_evidence_available,
      missing_evidence_mode = missing_evidence_mode
    )

  availability_weight_sum <- function(
    conn_available,
    pathway_available,
    ref_available,
    transcript_available
  ) {
    sum(
      if (conn_available) w_connectivity else 0,
      if (pathway_available) w_pathway else 0,
      if (ref_available) w_reference else 0,
      if (transcript_available) w_transcriptomic else 0
    )
  }

  out <- out |>
    dplyr::rowwise() |>
    dplyr::mutate(
      .available_weight_sum = availability_weight_sum(
        connectivity_evidence_available,
        pathway_evidence_available,
        reference_evidence_available,
        transcriptomic_evidence_available
      ),

      effective_connectivity_weight = dplyr::case_when(
        missing_evidence_mode == "unavailable_as_zero" ~
          w_connectivity / sum(selected_weights),
        connectivity_evidence_available &&
          .available_weight_sum > 0 ~
          w_connectivity / .available_weight_sum,
        TRUE ~ 0
      ),

      effective_pathway_weight = dplyr::case_when(
        missing_evidence_mode == "unavailable_as_zero" ~
          w_pathway / sum(selected_weights),
        pathway_evidence_available &&
          .available_weight_sum > 0 ~
          w_pathway / .available_weight_sum,
        TRUE ~ 0
      ),

      effective_reference_weight = dplyr::case_when(
        missing_evidence_mode == "unavailable_as_zero" ~
          w_reference / sum(selected_weights),
        reference_evidence_available &&
          .available_weight_sum > 0 ~
          w_reference / .available_weight_sum,
        TRUE ~ 0
      ),

      effective_transcriptomic_weight = dplyr::case_when(
        missing_evidence_mode == "unavailable_as_zero" ~
          w_transcriptomic / sum(selected_weights),
        transcriptomic_evidence_available &&
          .available_weight_sum > 0 ~
          w_transcriptomic / .available_weight_sum,
        TRUE ~ 0
      ),

      final_score = effective_connectivity_weight *
        connectivity_component +
        effective_pathway_weight * pathway_component +
        effective_reference_weight * reference_component +
        effective_transcriptomic_weight * transcriptomic_component
    ) |>
    dplyr::ungroup() |>
    dplyr::select(-.available_weight_sum) |>
    dplyr::arrange(
      dplyr::desc(final_score)
    )

  out
}
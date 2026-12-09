parse_pathway_probability <- function(x) {
  text <- trimws(as.character(x))
  missing <- is.na(x) | is.na(text) | text == "" | toupper(text) == "NA"
  value <- suppressWarnings(as.numeric(text))
  value[!missing & is.na(value)] <- Inf
  value[missing] <- NA_real_
  value
}

log_scale_component <- function(x) {
  x[is.na(x) | !is.finite(x) | x < 0] <- 0
  x <- log1p(x)
  if (!length(x) || max(x) == 0) return(rep(0, length(x)))
  x / max(x)
}

effective_scoring_weights <- function(weights, available) {
  if (any(!is.finite(weights) | weights < 0)) {
    stop("Scoring weights must be finite and non-negative.")
  }
  if (!all(names(weights) %in% names(available)) || anyNA(available[names(weights)])) {
    stop("Availability must be specified for every scoring source.")
  }
  weights[!available[names(weights)]] <- 0
  if (sum(weights) <= 0) {
    stop("No positively weighted scoring source is available.")
  }
  weights / sum(weights)
}

summarize_connectivity_evidence <- function(x) {
  empty <- tibble::tibble(
    target = character(), n_connectivity_hits = integer(),
    best_abs_connectivity = numeric(), raw_connectivity_component = numeric(),
    connectivity_perturbagens = character()
  )
  if (is.null(x) || !nrow(x)) return(empty)
  x |>
    dplyr::mutate(
      compound_key = identity_key(perturbagen),
      connectivity_score = suppressWarnings(as.numeric(connectivity_score))
    ) |>
    dplyr::filter(
      !is.na(target), target != "", !is.na(compound_key), compound_key != "",
      is.finite(connectivity_score), connectivity_score > 0
    ) |>
    dplyr::group_by(target, compound_key) |>
    dplyr::summarise(
      connectivity_score = max(connectivity_score),
      perturbagen = dplyr::first(perturbagen),
      .groups = "drop"
    ) |>
    dplyr::group_by(target) |>
    dplyr::summarise(
      n_connectivity_hits = dplyr::n(),
      best_abs_connectivity = max(connectivity_score),
      raw_connectivity_component = dplyr::n() * mean(connectivity_score),
      connectivity_perturbagens = paste(perturbagen, collapse = "; "),
      .groups = "drop"
    )
}

summarize_pathway_evidence <- function(x) {
  empty <- tibble::tibble(
    target = character(), n_enriched_pathways = integer(),
    n_unscored_pathways = integer(), raw_pathway_component = numeric(),
    n_pathway_groups = integer(), legacy_raw_pathway_component = numeric(),
    pathway_group_details = character(), pathway_group_reference = character(),
    pathways = character()
  )
  if (is.null(x) || !nrow(x)) return(empty)
  for (col in c("pathway_id", "pathway_namespace", "pathway_name")) {
    if (!col %in% names(x)) x[[col]] <- NA_character_
  }
  for (col in c("pathway_fdr", "pathway_pvalue")) {
    if (!col %in% names(x)) x[[col]] <- NA_real_
    x[[col]] <- parse_pathway_probability(x[[col]])
  }
  x$pathway_id[is.na(x$pathway_id) | !nzchar(x$pathway_id)] <-
    x$pathway_name[is.na(x$pathway_id) | !nzchar(x$pathway_id)]
  unidentified <- is.na(x$pathway_id) | !nzchar(x$pathway_id)
  if (any(unidentified)) {
    warning("Pathways without an ID or name were excluded from scoring.")
    x$pathway_id[unidentified] <- paste0("__unidentified_", which(unidentified))
  }
  x$pathway_namespace[is.na(x$pathway_namespace)] <- ""
  if (!"pathway_group_id" %in% names(x)) x$pathway_group_id <- NA_character_
  if (!"pathway_group_reference" %in% names(x)) x$pathway_group_reference <- NA_character_
  missing_group <- is.na(x$pathway_group_id) | !nzchar(x$pathway_group_id)
  x$pathway_group_id[missing_group] <- paste(x$pathway_namespace[missing_group],
                                              x$pathway_id[missing_group], sep = "::")
  invalid <- (!is.na(x$pathway_fdr) & (!is.finite(x$pathway_fdr) | x$pathway_fdr < 0 | x$pathway_fdr > 1)) |
    (is.na(x$pathway_fdr) & !is.na(x$pathway_pvalue) & (!is.finite(x$pathway_pvalue) | x$pathway_pvalue < 0 | x$pathway_pvalue > 1))
  if (any(invalid)) warning("Invalid pathway probabilities were excluded from scoring.")
  probability <- ifelse(is.na(x$pathway_fdr), x$pathway_pvalue, x$pathway_fdr)
  probability[invalid] <- NA_real_
  if (any(probability < .Machine$double.xmin, na.rm = TRUE)) {
    warning("Zero or underflowed pathway probabilities were capped at the smallest positive normal number.")
  }
  x$pathway_sig <- -log10(pmax(probability, .Machine$double.xmin))
  x$pathway_sig[unidentified] <- NA_real_
  x <- x |>
    dplyr::filter(!is.na(target), target != "", !is.na(pathway_id), pathway_id != "")
  conflicts <- x |>
    dplyr::group_by(target, pathway_namespace, pathway_id) |>
    dplyr::summarise(n_values = dplyr::n_distinct(pathway_sig, na.rm = TRUE), .groups = "drop")
  if (any(conflicts$n_values > 1)) {
    warning("Conflicting duplicate pathway significance values: the strongest usable value was retained.")
  }
  terms <- x |>
    dplyr::group_by(target, pathway_namespace, pathway_id) |>
    dplyr::summarise(
      pathway_sig = if (all(is.na(pathway_sig))) NA_real_ else max(pathway_sig, na.rm = TRUE),
      pathway_name = dplyr::first(pathway_name),
      pathway_group_id = dplyr::first(pathway_group_id),
      pathway_group_reference = dplyr::first(pathway_group_reference),
      .groups = "drop"
    )
  groups <- terms |>
    dplyr::filter(!is.na(pathway_sig)) |>
    dplyr::group_by(target, pathway_namespace, pathway_group_id) |>
    dplyr::summarise(n_supported = dplyr::n(), contribution = mean(pathway_sig), .groups = "drop") |>
    dplyr::group_by(target) |>
    dplyr::summarise(
      n_pathway_groups = dplyr::n(),
      raw_pathway_component = sum(contribution),
      pathway_group_details = paste(paste0(pathway_group_id, " [", n_supported,
                                           " terms; mean=", signif(contribution, 5), "]"), collapse = "; "),
      .groups = "drop"
    )
  terms |>
    dplyr::group_by(target) |>
    dplyr::summarise(
      n_enriched_pathways = sum(!is.na(pathway_sig)),
      n_unscored_pathways = sum(is.na(pathway_sig)),
      legacy_raw_pathway_component = sum(pathway_sig, na.rm = TRUE),
      pathway_group_reference = paste(unique(stats::na.omit(pathway_group_reference)), collapse = "; "),
      pathways = paste(unique(stats::na.omit(pathway_name)), collapse = "; "),
      .groups = "drop"
    ) |>
    dplyr::left_join(groups, by = "target") |>
    dplyr::mutate(n_pathway_groups = tidyr::replace_na(n_pathway_groups, 0L),
                  raw_pathway_component = tidyr::replace_na(raw_pathway_component, 0),
                  pathway_group_details = tidyr::replace_na(pathway_group_details, ""))
}

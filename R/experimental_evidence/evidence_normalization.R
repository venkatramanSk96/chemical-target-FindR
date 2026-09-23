# R/experimental_evidence/evidence_normalization.R

evidence_null_coalesce <- function(x, y) {
  if (is.null(x) || length(x) == 0) y else x
}

standardize_evidence_names <- function(df) {
  df <- tibble::as_tibble(df)

  names(df) <- names(df) |>
    tolower() |>
    stringr::str_replace_all("[^a-z0-9]+", "_") |>
    stringr::str_replace_all("^_+|_+$", "")

  df
}

normalize_evidence_gene_symbol <- function(x) {
  x |>
    as.character() |>
    stringr::str_trim() |>
    stringr::str_to_upper()
}

normalize_evidence_chemical_key <- function(x) {
  x |>
    as.character() |>
    stringr::str_trim() |>
    stringr::str_to_lower() |>
    stringr::str_replace_all("[^a-z0-9]+", "_") |>
    stringr::str_replace_all("^_+|_+$", "")
}

safe_evidence_column <- function(df, column_name, default = NA_character_) {
  if (
    is.null(column_name) ||
      is.na(column_name) ||
      !column_name %in% names(df)
  ) {
    return(rep(default, nrow(df)))
  }

  df[[column_name]]
}

first_matching_column <- function(df, candidates) {
  found <- intersect(candidates, names(df))[1]

  if (length(found) == 0 || is.na(found)) {
    NA_character_
  } else {
    found
  }
}

detect_evidence_columns <- function(df, source) {
  df <- standardize_evidence_names(df)

  common <- list(
    chemical_name = first_matching_column(
      df,
      c(
        "chemical_name",
        "chemicalname",
        "chemical",
        "compound",
        "compound_name",
        "compoundname",
        "molecule_name",
        "moleculename",
        "ligand_name",
        "ligandname",
        "substance_name",
        "substancename"
      )
    ),
    chemical_id = first_matching_column(
      df,
      c(
        "chemical_id",
        "chembl_id",
        "molecule_chembl_id",
        "pubchem_cid",
        "cid",
        "cas_rn",
        "cas"
      )
    ),
    gene_symbol = first_matching_column(
      df,
      c(
        "gene_symbol",
        "genesymbol",
        "gene",
        "target_gene",
        "targetgene",
        "hgnc_symbol",
        "hgncsymbol",
        "symbol"
      )
    ),
    protein_id = first_matching_column(
      df,
      c(
        "uniprot_id",
        "protein_id",
        "accession",
        "target_accession",
        "protein_accession"
      )
    ),
    target_name = first_matching_column(
      df,
      c(
        "target_name",
        "target",
        "protein_name",
        "preferred_name",
        "target_pref_name"
      )
    ),
    organism = first_matching_column(
      df,
      c(
        "organism",
        "species",
        "target_organism",
        "targetorganism"
      )
    ),
    interaction = first_matching_column(
      df,
      c(
        "interaction",
        "interaction_type",
        "action_type",
        "mechanism_of_action",
        "assay_description"
      )
    ),
    endpoint = first_matching_column(
      df,
      c(
        "standard_type",
        "endpoint",
        "activity_type",
        "assay_type",
        "measure_type"
      )
    ),
    value = first_matching_column(
      df,
      c(
        "standard_value",
        "value",
        "activity_value",
        "measurement_value",
        "result_value"
      )
    ),
    units = first_matching_column(
      df,
      c(
        "standard_units",
        "units",
        "unit",
        "activity_units",
        "measurement_unit"
      )
    ),
    pchembl_value = first_matching_column(
      df,
      c("pchembl_value", "pchembl", "pchembl_score")
    ),
    publication_id = first_matching_column(
      df,
      c("pubmed_id", "pmid", "pubmedids", "publication_id")
    ),
    doi = first_matching_column(
      df,
      c("doi")
    ),
    document_id = first_matching_column(
      df,
      c(
        "document_chembl_id",
        "document_id",
        "article_id",
        "reference_id"
      )
    ),
    assay_id = first_matching_column(
      df,
      c(
        "assay_chembl_id",
        "assay_id",
        "aid",
        "bioassay_id"
      )
    ),
    source_record_id = first_matching_column(
      df,
      c(
        "source_record_id",
        "record_id",
        "activity_id",
        "bindingdb_reactant_set_id",
        "interaction_id",
        "chemical_gene_interaction_id"
      )
    )
  )

  source_specific <- switch(
    tolower(source),
    chembl = list(
      confidence_score = first_matching_column(
        df,
        c("assay_confidence_score", "confidence_score")
      ),
      target_type = first_matching_column(
        df,
        c("target_type")
      ),
      relation = first_matching_column(
        df,
        c("standard_relation", "relation")
      ),
      validity_comment = first_matching_column(
        df,
        c("data_validity_comment", "validity_comment")
      ),
      potential_duplicate = first_matching_column(
        df,
        c("potential_duplicate")
      )
    ),
    pubchem = list(
      activity_outcome = first_matching_column(
        df,
        c("activity_outcome", "outcome", "activity")
      ),
      assay_mode = first_matching_column(
        df,
        c(
          "assay_mode",
          "assay_category",
          "screen_type",
          "dose_response"
        )
      )
    ),
    stitch = list(
      experimental_score = first_matching_column(
        df,
        c("experimental", "experimental_score")
      ),
      database_score = first_matching_column(
        df,
        c("database", "database_score")
      ),
      textmining_score = first_matching_column(
        df,
        c("textmining", "text_mining", "textmining_score")
      ),
      prediction_score = first_matching_column(
        df,
        c("prediction", "prediction_score")
      ),
      combined_score = first_matching_column(
        df,
        c("combined_score", "score")
      )
    ),
    string = list(
      experimental_score = first_matching_column(
        df,
        c("experimental", "experimental_score")
      ),
      database_score = first_matching_column(
        df,
        c("database", "database_score")
      ),
      textmining_score = first_matching_column(
        df,
        c("textmining", "text_mining", "textmining_score")
      ),
      combined_score = first_matching_column(
        df,
        c("combined_score", "score")
      )
    ),
    list()
  )

  c(common, source_specific)
}

apply_mapping_override <- function(mapping, overrides) {
  if (is.null(overrides)) {
    return(mapping)
  }

  overrides <- overrides[!is.na(overrides) & overrides != ""]

  for (name in intersect(names(overrides), names(mapping))) {
    mapping[[name]] <- overrides[[name]]
  }

  mapping
}

normalize_concentration_nm <- function(value, units) {
  value <- suppressWarnings(
    as.numeric(value)
  )

  units <- units |>
    as.character() |>
    stringr::str_trim() |>
    stringr::str_to_lower()

  multipliers <- c(
    "m" = 1e9,
    "mm" = 1e6,
    "mmol_l" = 1e6,
    "mmol/l" = 1e6,
    "um" = 1e3,
    "µm" = 1e3,
    "μm" = 1e3,
    "umol_l" = 1e3,
    "umol/l" = 1e3,
    "nm" = 1,
    "nmol_l" = 1,
    "nmol/l" = 1,
    "pm" = 1e-3,
    "pmol_l" = 1e-3,
    "pmol/l" = 1e-3
  )

  normalized_units <- units |>
    stringr::str_replace_all("\\s+", "") |>
    stringr::str_replace_all("μ", "µ")

  multiplier <- unname(multipliers[normalized_units])

  out <- value * multiplier
  out[is.na(multiplier)] <- NA_real_

  out
}

calculate_pchembl <- function(normalized_value_nm) {
  value <- as.numeric(normalized_value_nm)

  out <- rep(NA_real_, length(value))

  valid <- !is.na(value) & is.finite(value) & value > 0

  # pChEMBL = -log10(molar concentration)
  # nM -> M: nM * 1e-9
  out[valid] <- -log10(value[valid] * 1e-9)

  out
}

normalize_endpoint <- function(x) {
  x |>
    as.character() |>
    stringr::str_trim() |>
    stringr::str_to_upper() |>
    dplyr::recode(
      "KD" = "Kd",
      "KI" = "Ki",
      "IC50" = "IC50",
      "EC50" = "EC50",
      .default = NA_character_
    )
}

map_interaction_direction <- function(
  interaction_text = NA_character_,
  endpoint = NA_character_,
  source = NULL
) {
  text <- interaction_text |>
    as.character() |>
    stringr::str_to_lower() |>
    stringr::str_trim()

  endpoint <- normalize_endpoint(endpoint)

  interaction <- rep("unspecified", length(text))
  direction <- rep("unspecified", length(text))

  inhibition <- stringr::str_detect(
    text,
    "inhibit|antagon|block|suppress|decreas.*activity"
  )

  activation <- stringr::str_detect(
    text,
    "activat|agonist|stimulat|increase.*activity"
  )

  increased_expression <- stringr::str_detect(
    text,
    "increase.*expression|induces? expression|upregulat"
  )

  decreased_expression <- stringr::str_detect(
    text,
    "decrease.*expression|repress.*expression|downregulat"
  )

  increased_abundance <- stringr::str_detect(
    text,
    "increase.*abundance|increase.*protein"
  )

  decreased_abundance <- stringr::str_detect(
    text,
    "decrease.*abundance|decrease.*protein"
  )

  binding_displacement <- stringr::str_detect(
    text,
    "displacement|displace"
  )

  binding <- stringr::str_detect(
    text,
    "bind|affinity|target engagement"
  )

  interaction[inhibition] <- "inhibition"
  direction[inhibition] <- "decrease"

  interaction[activation] <- "activation"
  direction[activation] <- "increase"

  interaction[increased_expression] <- "expression"
  direction[increased_expression] <- "increase"

  interaction[decreased_expression] <- "expression"
  direction[decreased_expression] <- "decrease"

  interaction[increased_abundance] <- "abundance"
  direction[increased_abundance] <- "increase"

  interaction[decreased_abundance] <- "abundance"
  direction[decreased_abundance] <- "decrease"

  interaction[binding_displacement] <- "binding/displacement"

  interaction[binding & !binding_displacement] <- "binding"

  # Conservative endpoint-only behavior.
  endpoint_only <- is.na(text) | text == ""

  interaction[
    endpoint_only &
      endpoint %in% c("Ki", "Kd")
  ] <- "binding"

  interaction[
    endpoint_only &
      endpoint == "IC50"
  ] <- "binding/displacement"

  list(
    interaction = interaction,
    direction = direction
  )
}

quality_tier_from_fields <- function(
  interaction,
  endpoint,
  normalized_value_nm,
  experimentally_validated = FALSE,
  preliminary_screening = FALSE,
  network_context = FALSE,
  computational_or_text = FALSE
) {
  tier <- rep("Tier 5", length(interaction))

  direct_binding <- interaction %in%
    c(
      "binding",
      "binding/displacement"
    ) &
    !is.na(normalized_value_nm)

  functional <- interaction %in%
    c(
      "inhibition",
      "activation",
      "activity",
      "functional activity"
    ) &
    !is.na(normalized_value_nm)

  response_evidence <- interaction %in%
    c(
      "expression",
      "abundance",
      "localization",
      "phosphorylation",
      "metabolism"
    )

  tier[network_context & !computational_or_text] <- "Tier 4"
  tier[computational_or_text] <- "Tier 5"
  tier[response_evidence & experimentally_validated] <- "Tier 3"
  tier[functional & experimentally_validated] <- "Tier 2"
  tier[direct_binding & experimentally_validated] <- "Tier 1"
  tier[preliminary_screening] <- "Tier 4"

  tier
}

split_publications <- function(x) {
  x <- as.character(x)

  unlist(
    strsplit(
      x[!is.na(x) & x != ""],
      "[|;, ]+"
    )
  )
}

make_evidence_record <- function(
  n,
  chemical_id = NA_character_,
  chemical_name = NA_character_,
  chemical_form = "unknown",
  inchikey = NA_character_,
  pubchem_cid = NA_character_,
  source,
  source_record_id = NA_character_,
  gene_id = NA_character_,
  gene_symbol = NA_character_,
  protein_id = NA_character_,
  target_name = NA_character_,
  organism = NA_character_,
  interaction = "unspecified",
  direction = "unspecified",
  endpoint = NA_character_,
  value = NA_real_,
  units = NA_character_,
  normalized_value_nm = NA_real_,
  pchembl_value = NA_real_,
  assay_id = NA_character_,
  assay_type = NA_character_,
  publication_id = NA_character_,
  doi = NA_character_,
  document_id = NA_character_,
  evidence_type = "uploaded local evidence",
  quality_tier = "Tier 5",
  experimentally_validated = FALSE,
  source_url = NA_character_,
  retrieval_date = Sys.Date(),
  possible_cross_source_duplicate = FALSE,
  ambiguous_target_mapping = FALSE,
  preliminary_screening = FALSE,
  uploaded_filename = NA_character_,
  uploaded_sheet = NA_character_,
  database_release = NA_character_,
  parser_version = "0.1.0"
) {
  recycle_character <- function(x) {
    rep(
      as.character(x),
      length.out = n
    )
  }

  recycle_numeric <- function(x) {
    suppressWarnings(
      as.numeric(
        rep(x, length.out = n)
      )
    )
  }

  recycle_logical <- function(x) {
    as.logical(
      rep(x, length.out = n)
    )
  }

  recycle_date <- function(x) {
    as.Date(
      rep(x, length.out = n)
    )
  }

  tibble::tibble(
    chemical_id = recycle_character(chemical_id),
    chemical_name = recycle_character(chemical_name),
    chemical_form = recycle_character(chemical_form),
    inchikey = recycle_character(inchikey),
    pubchem_cid = recycle_character(pubchem_cid),
    source = recycle_character(source),
    source_record_id = recycle_character(source_record_id),
    gene_id = recycle_character(gene_id),
    gene_symbol = recycle_character(gene_symbol),
    protein_id = recycle_character(protein_id),
    target_name = recycle_character(target_name),
    organism = recycle_character(organism),
    interaction = recycle_character(interaction),
    direction = recycle_character(direction),
    endpoint = recycle_character(endpoint),
    value = recycle_numeric(value),
    units = recycle_character(units),
    normalized_value_nm = recycle_numeric(normalized_value_nm),
    pchembl_value = recycle_numeric(pchembl_value),
    assay_id = recycle_character(assay_id),
    assay_type = recycle_character(assay_type),
    publication_id = recycle_character(publication_id),
    doi = recycle_character(doi),
    document_id = recycle_character(document_id),
    evidence_type = recycle_character(evidence_type),
    quality_tier = recycle_character(quality_tier),
    experimentally_validated = recycle_logical(
      experimentally_validated
    ),
    source_url = recycle_character(source_url),
    retrieval_date = recycle_date(retrieval_date),
    possible_cross_source_duplicate = recycle_logical(
      possible_cross_source_duplicate
    ),
    ambiguous_target_mapping = recycle_logical(
      ambiguous_target_mapping
    ),
    preliminary_screening = recycle_logical(
      preliminary_screening
    ),
    uploaded_filename = recycle_character(uploaded_filename),
    uploaded_sheet = recycle_character(uploaded_sheet),
    database_release = recycle_character(database_release),
    parser_version = recycle_character(parser_version)
  )
}

deduplicate_within_source <- function(evidence) {
  if (nrow(evidence) == 0) {
    return(evidence)
  }

  evidence |>
    dplyr::mutate(
      .dedup_key = dplyr::coalesce(
        dplyr::na_if(source_record_id, ""),
        paste(
          source,
          chemical_name,
          gene_symbol,
          protein_id,
          endpoint,
          value,
          units,
          assay_id,
          publication_id,
          sep = "|"
        )
      )
    ) |>
    dplyr::distinct(
      source,
      .dedup_key,
      .keep_all = TRUE
    ) |>
    dplyr::select(-.dedup_key)
}

flag_possible_cross_source_duplicates <- function(evidence) {
  if (nrow(evidence) == 0) {
    return(evidence)
  }

  evidence |>
    dplyr::mutate(
      .chemical_identifier = dplyr::coalesce(
        dplyr::na_if(inchikey, ""),
        dplyr::na_if(pubchem_cid, ""),
        normalize_evidence_chemical_key(chemical_name)
      ),
      .target_identifier = dplyr::coalesce(
        dplyr::na_if(protein_id, ""),
        dplyr::na_if(gene_id, ""),
        dplyr::na_if(gene_symbol, ""),
        dplyr::na_if(target_name, "")
      ),
      .document_identifier = dplyr::coalesce(
        dplyr::na_if(publication_id, ""),
        dplyr::na_if(doi, ""),
        dplyr::na_if(document_id, "")
      ),
      .duplicate_key = paste(
        .chemical_identifier,
        .target_identifier,
        .document_identifier,
        endpoint,
        round(normalized_value_nm, 4),
        assay_id,
        sep = "|"
      )
    ) |>
    dplyr::group_by(.duplicate_key) |>
    dplyr::mutate(
      possible_cross_source_duplicate = dplyr::n_distinct(source) > 1
    ) |>
    dplyr::ungroup() |>
    dplyr::select(
      -.chemical_identifier,
      -.target_identifier,
      -.document_identifier,
      -.duplicate_key
    )
}

summarize_uploaded_evidence <- function(evidence) {
  evidence <- as_evidence_table(evidence)

  if (nrow(evidence) == 0) {
    return(tibble::tibble())
  }

  evidence |>
    dplyr::mutate(
      target = dplyr::coalesce(
        dplyr::na_if(gene_symbol, ""),
        dplyr::na_if(protein_id, ""),
        dplyr::na_if(target_name, "")
      ),
      .document = dplyr::coalesce(
        dplyr::na_if(publication_id, ""),
        dplyr::na_if(doi, ""),
        dplyr::na_if(document_id, "")
      )
    ) |>
    dplyr::filter(
      !is.na(target),
      target != ""
    ) |>
    dplyr::group_by(
      chemical_id,
      chemical_name,
      gene_id,
      gene_symbol,
      protein_id,
      target_name,
      organism,
      interaction,
      direction
    ) |>
    dplyr::summarise(
      n_source_records = dplyr::n_distinct(source_record_id),
      n_evidence = dplyr::n(),
      n_assays = dplyr::n_distinct(assay_id[!is.na(assay_id) & assay_id != ""]),
      n_documents = dplyr::n_distinct(.document[
        !is.na(.document) & .document != ""
      ]),
      n_publications = dplyr::n_distinct(
        publication_id[
          !is.na(publication_id) &
            publication_id != ""
        ]
      ),
      n_independent_sources = dplyr::n_distinct(source),
      sources = paste(sort(unique(source)), collapse = "; "),
      evidence_types = paste(
        sort(unique(evidence_type)),
        collapse = "; "
      ),
      highest_quality_tier = {
        tier_rank <- dplyr::recode(
          quality_tier,
          "Tier 1" = 1L,
          "Tier 2" = 2L,
          "Tier 3" = 3L,
          "Tier 4" = 4L,
          "Tier 5" = 5L,
          .default = 5L
        )

        quality_tier[which.min(tier_rank)]
      },
      median_pchembl = if (all(is.na(pchembl_value))) {
        NA_real_
      } else {
        stats::median(pchembl_value, na.rm = TRUE)
      },
      best_potency_nm = if (all(is.na(normalized_value_nm))) {
        NA_real_
      } else {
        min(normalized_value_nm, na.rm = TRUE)
      },
      has_direct_binding_evidence = any(
        interaction %in%
          c(
            "binding",
            "binding/displacement"
          ) &
          experimentally_validated
      ),
      has_functional_evidence = any(
        interaction %in%
          c(
            "inhibition",
            "activation",
            "activity",
            "functional activity"
          ) &
          experimentally_validated
      ),
      has_expression_evidence = any(
        interaction %in%
          c(
            "expression",
            "abundance",
            "localization",
            "phosphorylation",
            "metabolism"
          ) &
          experimentally_validated
      ),
      has_network_context_evidence = any(
        interaction == "protein interaction/network context"
      ),
      has_conflicting_direction = any(
        direction == "conflicting"
      ) ||
        (any(direction == "increase") &&
          any(direction == "decrease")),
      retrieval_import_date = Sys.Date(),
      .groups = "drop"
    )
}

filter_uploaded_evidence <- function(evidence, filters = list()) {
  if (nrow(evidence) == 0) {
    return(evidence)
  }

  minimum_pchembl <- filters$minimum_pchembl %||% 6
  endpoints <- filters$endpoints %||% c("Ki", "Kd", "IC50", "EC50")
  organism <- filters$organism %||% ""
  include_hts <- isTRUE(filters$include_hts)
  quantitative_only <- isTRUE(filters$quantitative_only)
  high_confidence_only <- isTRUE(filters$high_confidence_only)

  out <- evidence

  if (!is.null(endpoints) && length(endpoints) > 0) {
    out <- out |>
      dplyr::filter(
        is.na(endpoint) |
          endpoint == "" |
          endpoint %in% endpoints
      )
  }

  if (!is.null(organism) && nzchar(organism)) {
    out <- out |>
      dplyr::filter(
        is.na(organism) |
          organism == "" |
          stringr::str_detect(
            organism,
            stringr::fixed(organism, ignore_case = TRUE)
          )
      )
  }

  if (!include_hts) {
    out <- out |>
      dplyr::filter(!preliminary_screening)
  }

  if (quantitative_only) {
    out <- out |>
      dplyr::filter(
        !is.na(normalized_value_nm) |
          !is.na(pchembl_value)
      )
  }

  if (high_confidence_only) {
    out <- out |>
      dplyr::filter(
        quality_tier %in% c("Tier 1", "Tier 2")
      )
  }

  out |>
    dplyr::filter(
      is.na(pchembl_value) |
        pchembl_value >= minimum_pchembl |
        is.na(normalized_value_nm)
    )
}
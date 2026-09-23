# BMDExpress3 + DESeq2 -> drugfindR -> clusterProfiler -> CTD Shiny App
# Version: 0.5.2
# Date: 2026-09-10
#
# Workflow:
#   DESeq2 results + BMDExpress3 gene-level results
#   -> filter DESeq2 genes to BMD-responsive genes
#   -> build ranked signature using DESeq2 gene/logFC/pValue
#   -> drugfindR connectivity mapping
#   -> retain positive connectivity hits only
#   -> clusterProfiler pathway enrichment using DESeq2-tested universe
#   -> map connectivity compounds to CTD chemical-gene interactions
#   -> weight-of-evidence target scoring

# ============================================================
# Libraries and app settings
# ============================================================

suppressPackageStartupMessages({
  library(shiny)
  library(shinydashboard)
  library(DT)
  library(readr)
  library(dplyr)
  library(tidyr)
  library(stringr)
  library(ggplot2)
  library(plotly)
  library(purrr)
  library(tibble)
})

APP_VERSION <- "0.5.1"
MAX_UPLOAD_SIZE_MB <- 200

options(
  shiny.maxRequestSize = MAX_UPLOAD_SIZE_MB * 1024^2
)

# Optional/analysis packages:
#
# drugfindR
# clusterProfiler
# enrichplot
# AnnotationDbi
# org.Hs.eg.db
# ReactomePA
# msigdbr

# ============================================================
# General utilities
# ============================================================

standardize_names <- function(df) {
  names(df) <- names(df) |>
    tolower() |>
    stringr::str_replace_all("[^a-z0-9]+", "_") |>
    stringr::str_replace_all("^_|_$", "")

  df
}


safe_read_csv <- function(path) {
  readr::read_csv(
    path,
    show_col_types = FALSE,
    trim_ws = TRUE
  ) |>
    standardize_names()
}


safe_read_ctd <- function(path) {
  lines <- readLines(
    path,
    warn = FALSE,
    encoding = "UTF-8"
  )

  if (length(lines) == 0) {
    stop("The CTD file is empty.")
  }

  noncomment_lines <- lines[
    !stringr::str_detect(lines, "^\\s*#") &
      stringr::str_trim(lines) != ""
  ]

  if (length(noncomment_lines) == 0) {
    stop("The CTD file contains no readable data rows.")
  }

  delimiter <- if (
    stringr::str_count(noncomment_lines[1], "\t") >
      stringr::str_count(noncomment_lines[1], ",")
  ) {
    "\t"
  } else {
    ","
  }

  # Official CTD files may place the field names in a commented line.
  possible_headers <- lines[
    stringr::str_detect(
      stringr::str_to_lower(lines),
      "chemical.?name"
    ) &
      stringr::str_detect(
        stringr::str_to_lower(lines),
        "gene.?symbol"
      )
  ]

  if (length(possible_headers) > 0) {
    header <- possible_headers[length(possible_headers)] |>
      stringr::str_replace("^\\s*#+\\s*", "") |>
      stringr::str_replace(
        stringr::regex(
          "^fields\\s*:\\s*",
          ignore_case = TRUE
        ),
        ""
      )

    input_text <- paste(
      c(header, noncomment_lines),
      collapse = "\n"
    )

    out <- readr::read_delim(
      I(input_text),
      delim = delimiter,
      show_col_types = FALSE,
      trim_ws = TRUE
    )
  } else {
    out <- readr::read_delim(
      path,
      delim = delimiter,
      comment = "#",
      show_col_types = FALSE,
      trim_ws = TRUE
    )
  }

  out |>
    standardize_names()
}


pick_col <- function(
  df,
  candidates,
  label,
  required = TRUE
) {
  found <- intersect(candidates, names(df))[1]

  if (is.na(found) || length(found) == 0) {
    if (required) {
      stop(
        "Could not find required column for ",
        label,
        ". Tried: ",
        paste(candidates, collapse = ", "),
        ". Available columns: ",
        paste(names(df), collapse = ", ")
      )
    }

    return(NA_character_)
  }

  found
}


find_first_col <- function(df, candidates) {
  found <- intersect(candidates, names(df))[1]

  if (is.na(found) || length(found) == 0) {
    return(NA_character_)
  }

  found
}


parse_num_safe <- function(x) {
  suppressWarnings(
    readr::parse_number(as.character(x))
  )
}


safe_neglog10 <- function(p) {
  p <- as.numeric(p)

  if (length(p) == 0) {
    return(numeric(0))
  }

  positive_p <- p[
    !is.na(p) &
      is.finite(p) &
      p > 0
  ]

  replacement <- if (length(positive_p) > 0) {
    min(positive_p)
  } else {
    .Machine$double.xmin
  }

  p[is.na(p) | !is.finite(p) | p <= 0] <- replacement
  p[p > 1] <- 1

  -log10(p)
}


norm01 <- function(x) {
  x <- as.numeric(x)

  if (length(x) == 0) {
    return(numeric(0))
  }

  if (all(is.na(x))) {
    return(rep(0, length(x)))
  }

  rng <- range(x, na.rm = TRUE)

  if (
    !is.finite(rng[1]) ||
      !is.finite(rng[2]) ||
      diff(rng) == 0
  ) {
    return(rep(0, length(x)))
  }

  (x - rng[1]) / diff(rng)
}


as_tibble_flexible <- function(x) {
  out <- tryCatch(
    tibble::as_tibble(x),
    error = function(e) NULL
  )

  if (!is.null(out)) {
    return(out)
  }

  out <- tryCatch(
    tibble::as_tibble(as.data.frame(x)),
    error = function(e) NULL
  )

  if (!is.null(out)) {
    return(out)
  }

  tibble::tibble(
    raw_result = paste(
      capture.output(str(x)),
      collapse = "\n"
    )
  )
}


normalize_gene_symbol <- function(x) {
  x |>
    as.character() |>
    stringr::str_trim() |>
    stringr::str_to_upper()
}


normalize_chemical_name <- function(x) {
  x |>
    as.character() |>
    stringr::str_to_lower() |>
    stringr::str_replace_all("[^a-z0-9]", "")
}


parse_logical_safe <- function(x, default = TRUE) {
  if (is.logical(x)) {
    x[is.na(x)] <- default
    return(x)
  }

  value <- x |>
    as.character() |>
    stringr::str_trim() |>
    stringr::str_to_lower()

  dplyr::case_when(
    value %in%
      c(
        "true",
        "t",
        "yes",
        "y",
        "1",
        "curated"
      ) ~ TRUE,

    value %in%
      c(
        "false",
        "f",
        "no",
        "n",
        "0",
        "inferred"
      ) ~ FALSE,

    TRUE ~ default
  )
}


count_pubmed_ids <- function(x) {
  value <- as.character(x)

  ifelse(
    is.na(value) |
      stringr::str_trim(value) == "",
    0,
    stringr::str_count(value, "\\|") + 1
  )
}

# ============================================================
# DESeq2 parser
# ============================================================

normalize_deseq2_deg <- function(deg_df) {
  df <- deg_df |>
    standardize_names()

  gene_col <- find_first_col(
    df,
    c(
      "gene",
      "genes",
      "gene_symbol",
      "gene_symbols",
      "genes_symbols",
      "symbol",
      "hgnc_symbol",
      "ensembl",
      "ensembl_id",
      "id",
      "x",
      "x1",
      "unnamed_0"
    )
  )

  if (is.na(gene_col)) {
    gene_col <- names(df)[1]
  }

  logfc_col <- pick_col(
    df,
    c(
      "log2foldchange",
      "log2_fold_change",
      "log2fc",
      "log2_fc",
      "logfc",
      "log_fc",
      "fold_change_log2"
    ),
    "DESeq2 log2FoldChange"
  )

  pvalue_col <- pick_col(
    df,
    c(
      "pvalue",
      "p_value",
      "pval",
      "p"
    ),
    "DESeq2 raw p-value"
  )

  padj_col <- pick_col(
    df,
    c(
      "padj",
      "adj_pvalue",
      "adjusted_pvalue",
      "adjusted_p_value",
      "fdr",
      "qvalue",
      "q_value"
    ),
    "DESeq2 adjusted p-value",
    required = FALSE
  )

  out <- df |>
    dplyr::transmute(
      gene = normalize_gene_symbol(
        .data[[gene_col]]
      ),

      deg_logFC = parse_num_safe(
        .data[[logfc_col]]
      ),

      deg_pvalue = parse_num_safe(
        .data[[pvalue_col]]
      ),

      deg_FDR = if (!is.na(padj_col)) {
        parse_num_safe(.data[[padj_col]])
      } else {
        NA_real_
      }
    ) |>
    dplyr::filter(
      !is.na(gene),
      gene != "",
      !is.na(deg_logFC),
      !is.na(deg_pvalue)
    ) |>
    dplyr::mutate(
      deg_pvalue = pmin(
        pmax(deg_pvalue, .Machine$double.xmin),
        1
      ),

      deg_FDR = ifelse(
        is.na(deg_FDR),
        NA_real_,
        pmin(
          pmax(deg_FDR, .Machine$double.xmin),
          1
        )
      )
    ) |>
    dplyr::arrange(
      deg_pvalue,
      dplyr::desc(abs(deg_logFC))
    ) |>
    dplyr::distinct(
      gene,
      .keep_all = TRUE
    )

  if (all(is.na(out$deg_FDR))) {
    out <- out |>
      dplyr::mutate(
        deg_FDR = p.adjust(
          deg_pvalue,
          method = "BH"
        )
      )
  }

  attr(out, "selected_columns") <- list(
    gene_col = gene_col,
    logfc_col = logfc_col,
    pvalue_col = pvalue_col,
    padj_col = padj_col
  )

  out
}

# ============================================================
# Build BMD-filtered DESeq2 signature
# ============================================================

build_ranked_signature <- function(
  bmd_df,
  deg_df,
  fdr_cutoff = 0.05,
  p_cutoff = 0.05,
  min_abs_logfc = 0,
  max_genes = 500
) {
  bmd <- bmd_df |>
    standardize_names()

  deg <- normalize_deseq2_deg(deg_df)

  gene_col <- pick_col(
    bmd,
    c(
      "gene",
      "genes",
      "gene_symbol",
      "gene_symbols",
      "genes_symbol",
      "genes_symbols",
      "genesymbol",
      "genesymbols",
      "symbol",
      "symbols",
      "hgnc_symbol",
      "hgnc_symbols",
      "official_gene_symbol",
      "official_gene_symbols"
    ),
    "BMDExpress gene"
  )

  bmd_col <- pick_col(
    bmd,
    c(
      "best_bmd",
      "ma_bmd",
      "bmd",
      "hill_bmd",
      "power_bmd",
      "exp_3_bmd",
      "exp_5_bmd",
      "benchmark_dose",
      "bmd_value"
    ),
    "BMD"
  )

  bmdl_col <- pick_col(
    bmd,
    c(
      "best_bmdl",
      "ma_bmdl",
      "bmdl",
      "hill_bmdl",
      "power_bmdl",
      "exp_3_bmdl",
      "exp_5_bmdl"
    ),
    "BMDL",
    required = FALSE
  )

  bmdu_col <- pick_col(
    bmd,
    c(
      "best_bmdu",
      "ma_bmdu",
      "bmdu",
      "hill_bmdu",
      "power_bmdu",
      "exp_3_bmdu",
      "exp_5_bmdu"
    ),
    "BMDU",
    required = FALSE
  )

  bmd_pvalue_col <- pick_col(
    bmd,
    c(
      "prefilter_p_value",
      "williams_trend_test_prefilter_p_value",
      "williams_trend_testprefilter_p_value",
      "one_way_anova_prefilter_p_value",
      "oriogen_prefilter_p_value",
      "pvalue",
      "p_value",
      "pval",
      "p"
    ),
    "BMDExpress prefilter p-value",
    required = FALSE
  )

  bmd_fdr_col <- pick_col(
    bmd,
    c(
      "prefilter_adjusted_p_value",
      "williams_trend_test_prefilter_adjusted_p_value",
      "williams_trend_testprefilter_adjusted_p_value",
      "one_way_anova_prefilter_adjusted_p_value",
      "oriogen_prefilter_adjusted_p_value",
      "fdr",
      "qvalue",
      "q_value",
      "adj_pvalue",
      "adjusted_pvalue",
      "adjusted_p_value",
      "adj_p_value",
      "padj"
    ),
    "BMDExpress prefilter FDR",
    required = FALSE
  )

  best_model_col <- pick_col(
    bmd,
    c("best_model"),
    "best model",
    required = FALSE
  )

  fit_col <- pick_col(
    bmd,
    c(
      "best_fitpvalue",
      "best_fit_pvalue",
      "hill_fitpvalue",
      "power_fitpvalue",
      "exp_3_fitpvalue",
      "exp_5_fitpvalue"
    ),
    "model fit p-value",
    required = FALSE
  )

  bmd_gene_tbl <- bmd |>
    dplyr::transmute(
      gene_raw = as.character(
        .data[[gene_col]]
      ),

      BMD = parse_num_safe(
        .data[[bmd_col]]
      ),

      BMDL = if (!is.na(bmdl_col)) {
        parse_num_safe(.data[[bmdl_col]])
      } else {
        NA_real_
      },

      BMDU = if (!is.na(bmdu_col)) {
        parse_num_safe(.data[[bmdu_col]])
      } else {
        NA_real_
      },

      bmd_pvalue = if (!is.na(bmd_pvalue_col)) {
        parse_num_safe(.data[[bmd_pvalue_col]])
      } else {
        NA_real_
      },

      bmd_FDR = if (!is.na(bmd_fdr_col)) {
        parse_num_safe(.data[[bmd_fdr_col]])
      } else {
        NA_real_
      },

      best_model = if (!is.na(best_model_col)) {
        as.character(.data[[best_model_col]])
      } else {
        NA_character_
      },

      model_fit_pvalue = if (!is.na(fit_col)) {
        parse_num_safe(.data[[fit_col]])
      } else {
        NA_real_
      }
    ) |>
    dplyr::filter(
      !is.na(gene_raw),
      gene_raw != "",
      !is.na(BMD),
      is.finite(BMD)
    ) |>
    dplyr::mutate(
      gene = stringr::str_split(
        gene_raw,
        pattern = "[,;|/]+"
      )
    ) |>
    tidyr::unnest(gene) |>
    dplyr::mutate(
      gene = normalize_gene_symbol(gene)
    ) |>
    dplyr::filter(
      !is.na(gene),
      gene != ""
    )

  # If a prefilter field is unavailable, do not discard all genes.
  if (all(is.na(bmd_gene_tbl$bmd_pvalue))) {
    bmd_gene_tbl$bmd_pvalue <- 0
  }

  if (all(is.na(bmd_gene_tbl$bmd_FDR))) {
    bmd_gene_tbl$bmd_FDR <- p.adjust(
      bmd_gene_tbl$bmd_pvalue,
      method = "BH"
    )
  }

  bmd_gene_tbl <- bmd_gene_tbl |>
    dplyr::mutate(
      bmd_pvalue = pmin(
        pmax(bmd_pvalue, .Machine$double.xmin),
        1
      ),

      bmd_FDR = pmin(
        pmax(bmd_FDR, .Machine$double.xmin),
        1
      )
    )

  bmd_filtered <- bmd_gene_tbl |>
    dplyr::filter(
      bmd_pvalue <= p_cutoff,
      bmd_FDR <= fdr_cutoff
    ) |>
    dplyr::arrange(
      bmd_FDR,
      bmd_pvalue,
      BMD
    ) |>
    dplyr::distinct(
      gene,
      .keep_all = TRUE
    )

  joined <- bmd_filtered |>
    dplyr::inner_join(
      deg,
      by = "gene"
    )

  sig <- joined |>
    dplyr::transmute(
      gene = as.character(gene),
      BMD = as.numeric(BMD),
      BMDL = as.numeric(BMDL),
      BMDU = as.numeric(BMDU),
      logFC = as.numeric(deg_logFC),
      pvalue = as.numeric(deg_pvalue),
      FDR = as.numeric(deg_FDR),
      bmd_pvalue = as.numeric(bmd_pvalue),
      bmd_FDR = as.numeric(bmd_FDR),
      best_model = best_model,
      model_fit_pvalue = model_fit_pvalue
    ) |>
    dplyr::filter(
      !is.na(gene),
      gene != "",
      !is.na(BMD),
      !is.na(logFC),
      !is.na(pvalue),
      abs(logFC) >= min_abs_logfc
    ) |>
    dplyr::mutate(
      pvalue = pmin(
        pmax(pvalue, .Machine$double.xmin),
        1
      ),

      FDR = ifelse(
        is.na(FDR),
        p.adjust(pvalue, method = "BH"),
        FDR
      ),

      FDR = pmin(
        pmax(FDR, .Machine$double.xmin),
        1
      ),

      direction = dplyr::case_when(
        logFC > 0 ~ "up",
        logFC < 0 ~ "down",
        TRUE ~ "neutral"
      ),

      rank_score = sign(logFC) * safe_neglog10(FDR),

      abs_rank_score = abs(rank_score)
    ) |>
    dplyr::filter(
      direction != "neutral"
    ) |>
    dplyr::arrange(
      dplyr::desc(abs_rank_score)
    )

  if (
    !is.null(max_genes) &&
      nrow(sig) > max_genes
  ) {
    sig <- sig |>
      dplyr::slice_head(n = max_genes)
  }

  diagnostic_counts <- tibble::tibble(
    step = c(
      "bmd_total_rows",
      "bmd_rows_with_gene_and_BMD",
      "bmd_pass_pvalue_FDR_filter",
      "deseq2_total_rows",
      "joined_bmd_deg_genes",
      "final_signature_genes",
      "final_up_genes",
      "final_down_genes"
    ),

    n = c(
      nrow(bmd),
      nrow(bmd_gene_tbl),
      nrow(bmd_filtered),
      nrow(deg),
      nrow(joined),
      nrow(sig),
      sum(sig$direction == "up"),
      sum(sig$direction == "down")
    )
  )

  attr(sig, "diagnostic_counts") <- diagnostic_counts

  attr(sig, "selected_columns") <- list(
    bmd_gene_col = gene_col,
    bmd_col = bmd_col,
    bmdl_col = bmdl_col,
    bmdu_col = bmdu_col,
    bmd_pvalue_col = bmd_pvalue_col,
    bmd_fdr_col = bmd_fdr_col,
    deg_selected_columns = attr(
      deg,
      "selected_columns"
    )
  )

  sig
}

# ============================================================
# Connectivity input preparation
# ============================================================

prepare_connectivity_input <- function(
  signature_df,
  top_n_up = 150,
  top_n_down = 150
) {
  ranked_signature <- signature_df |>
    dplyr::arrange(
      dplyr::desc(abs(rank_score))
    ) |>
    dplyr::transmute(
      gene,
      logFC,
      pvalue,
      FDR,
      BMD,
      direction,
      score = rank_score
    )

  up_genes <- ranked_signature |>
    dplyr::filter(direction == "up") |>
    dplyr::arrange(dplyr::desc(score)) |>
    dplyr::slice_head(n = top_n_up) |>
    dplyr::pull(gene) |>
    unique()

  down_genes <- ranked_signature |>
    dplyr::filter(direction == "down") |>
    dplyr::arrange(score) |>
    dplyr::slice_head(n = top_n_down) |>
    dplyr::pull(gene) |>
    unique()

  list(
    ranked_signature = ranked_signature,
    up_genes = up_genes,
    down_genes = down_genes
  )
}

# ============================================================
# drugfindR helpers
# ============================================================

flatten_drugfindr_result <- function(x) {
  if (is.data.frame(x)) {
    return(tibble::as_tibble(x))
  }

  if (is.list(x)) {
    df_elements <- purrr::keep(
      x,
      is.data.frame
    )

    if (length(df_elements) > 0) {
      return(
        purrr::imap_dfr(
          df_elements,
          ~ tibble::as_tibble(.x) |>
            dplyr::mutate(
              result_component = .y
            )
        )
      )
    }

    as_tbl <- tryCatch(
      tibble::as_tibble(x),
      error = function(e) NULL
    )

    if (!is.null(as_tbl)) {
      return(as_tbl)
    }
  }

  as_df <- tryCatch(
    as.data.frame(x),
    error = function(e) NULL
  )

  if (!is.null(as_df)) {
    return(tibble::as_tibble(as_df))
  }

  tibble::tibble(
    raw_result = paste(
      capture.output(str(x)),
      collapse = "\n"
    )
  )
}


duplicate_single_query_signature <- function(sig) {
  if (
    is.list(sig) &&
      !is.data.frame(sig)
  ) {
    if (length(sig) == 1) {
      out <- c(sig, sig)

      names(out) <- c(
        "BMD_DESeq2_signature",
        "BMD_DESeq2_signature_duplicate"
      )

      return(out)
    }

    return(sig)
  }

  list(
    BMD_DESeq2_signature = sig,
    BMD_DESeq2_signature_duplicate = sig
  )
}

# ============================================================
# Positive connectivity-result filtering
# ============================================================

filter_positive_connectivity <- function(conn_df) {
  if (
    is.null(conn_df) ||
      nrow(conn_df) == 0
  ) {
    return(tibble::tibble())
  }

  original_attributes <- attributes(conn_df)

  df <- conn_df |>
    standardize_names()

  target_col <- find_first_col(
    df,
    c(
      "target",
      "target_name",
      "perturbagen",
      "pert_iname",
      "perturbagen_name",
      "drug",
      "drug_name",
      "compound",
      "compound_name",
      "chemical",
      "name"
    )
  )

  similarity_col <- find_first_col(
    df,
    c(
      "similarity",
      "similarity_score",
      "connectivity_score",
      "score",
      "tau",
      "normalized_score",
      "concordance",
      "median_concordance",
      "mean_concordance",
      "zscore",
      "z_score"
    )
  )

  if (is.na(target_col)) {
    stop(
      "Could not identify the target column in the connectivity results. ",
      "Available columns: ",
      paste(names(df), collapse = ", ")
    )
  }

  if (is.na(similarity_col)) {
    stop(
      "Could not identify the similarity column in the connectivity results. ",
      "Available columns: ",
      paste(names(df), collapse = ", ")
    )
  }

  out <- df |>
    dplyr::mutate(
      target = stringr::str_trim(
        as.character(.data[[target_col]])
      ),

      similarity = parse_num_safe(
        .data[[similarity_col]]
      )
    ) |>
    dplyr::filter(
      !is.na(target),
      target != "",
      !is.na(similarity),
      is.finite(similarity),
      similarity > 0
    ) |>
    dplyr::arrange(
      dplyr::desc(similarity)
    )

  custom_attributes <- setdiff(
    names(original_attributes),
    c("names", "row.names", "class")
  )

  for (attribute_name in custom_attributes) {
    attr(out, attribute_name) <-
      original_attributes[[attribute_name]]
  }

  attr(out, "connectivity_target_column") <-
    target_col

  attr(out, "connectivity_similarity_column") <-
    similarity_col

  attr(out, "positive_connections_only") <- TRUE

  out
}

# ============================================================
# drugfindR connectivity mapping
# ============================================================

run_drugfindr_connectivity <- function(
  signature_df,
  top_n_up = 150,
  top_n_down = 150,
  ilincs_library = "CP",
  filter_prop = 0.10,
  filter_threshold = NULL,
  similarity_threshold = 0.20,
  run_consensus = FALSE,
  consensus_cutoff = 0.321,
  consensus_cell_line = NULL,
  paired = FALSE,
  try_single_query_workaround = TRUE
) {
  if (!requireNamespace("drugfindR", quietly = TRUE)) {
    stop("Package 'drugfindR' is not installed.")
  }

  connectivity_input <- prepare_connectivity_input(
    signature_df = signature_df,
    top_n_up = top_n_up,
    top_n_down = top_n_down
  )

  ranked_signature <-
    connectivity_input$ranked_signature

  if (nrow(ranked_signature) == 0) {
    stop("No genes are available for drugfindR.")
  }

  # drugfindR receives only gene, logFC, and raw p-value.
  dge <- ranked_signature |>
    dplyr::select(
      gene,
      logFC,
      pvalue
    ) |>
    dplyr::transmute(
      Symbol = normalize_gene_symbol(gene),
      logFC = as.numeric(logFC),
      PValue = as.numeric(pvalue)
    ) |>
    dplyr::filter(
      !is.na(Symbol),
      Symbol != "",
      !is.na(logFC),
      !is.na(PValue)
    ) |>
    dplyr::mutate(
      PValue = pmin(
        pmax(PValue, .Machine$double.xmin),
        1
      )
    ) |>
    dplyr::arrange(
      PValue,
      dplyr::desc(abs(logFC))
    ) |>
    dplyr::distinct(
      Symbol,
      .keep_all = TRUE
    )

  if (nrow(dge) == 0) {
    stop(
      "The drugfindR input contains zero usable genes."
    )
  }

  n_up <- sum(dge$logFC > 0)
  n_down <- sum(dge$logFC < 0)

  if (nrow(dge) < 10) {
    warning(
      "Only ",
      nrow(dge),
      " genes are being submitted to drugfindR. ",
      "Connectivity results may be unstable."
    )
  }

  attempted <- character()

  try_step <- function(expr, label) {
    tryCatch(
      eval(expr, envir = parent.frame()),
      error = function(e) {
        attempted <<- c(
          attempted,
          paste0(
            label,
            " failed: ",
            e$message
          )
        )

        NULL
      }
    )
  }

  result <- NULL

  if (
    !is.null(filter_threshold) &&
      !is.na(filter_threshold) &&
      filter_threshold > 0
  ) {
    result <- try_step(
      quote(
        drugfindR::investigateSignature(
          expr = dge,
          outputLib = ilincs_library,
          filterThreshold = filter_threshold,
          filterProp = NULL,
          similarityThreshold = similarity_threshold,
          paired = paired,
          outputCellLines = NULL,
          geneColumn = "Symbol",
          logfcColumn = "logFC",
          pvalColumn = "PValue",
          sourceName = "BMD_DESeq2_signature",
          sourceCellLine = NA,
          sourceTime = NA,
          sourceConcentration = NA
        )
      ),
      "investigateSignature(filterThreshold)"
    )
  } else {
    result <- try_step(
      quote(
        drugfindR::investigateSignature(
          expr = dge,
          outputLib = ilincs_library,
          filterThreshold = NULL,
          filterProp = filter_prop,
          similarityThreshold = similarity_threshold,
          paired = paired,
          outputCellLines = NULL,
          geneColumn = "Symbol",
          logfcColumn = "logFC",
          pvalColumn = "PValue",
          sourceName = "BMD_DESeq2_signature",
          sourceCellLine = NA,
          sourceTime = NA,
          sourceConcentration = NA
        )
      ),
      "investigateSignature(filterProp)"
    )
  }

  # Fallback workflow.
  if (is.null(result)) {
    prepared_signature <- try_step(
      quote(
        drugfindR::prepareSignature(
          dge = dge,
          geneColumn = "Symbol",
          logfcColumn = "logFC",
          pvalColumn = "PValue"
        )
      ),
      "prepareSignature()"
    )

    if (
      !is.null(prepared_signature) &&
        "filterSignature" %in%
          getNamespaceExports("drugfindR")
    ) {
      filtered_signature <- NULL

      if (
        !is.null(filter_threshold) &&
          !is.na(filter_threshold) &&
          filter_threshold > 0
      ) {
        filtered_signature <- try_step(
          quote(
            drugfindR::filterSignature(
              prepared_signature,
              threshold = filter_threshold
            )
          ),
          "filterSignature(threshold)"
        )
      } else {
        filtered_signature <- try_step(
          quote(
            drugfindR::filterSignature(
              prepared_signature,
              prop = filter_prop
            )
          ),
          "filterSignature(prop)"
        )
      }

      if (!is.null(filtered_signature)) {
        result <- try_step(
          quote(
            drugfindR::getConcordants(
              signature = filtered_signature,
              ilincsLibrary = ilincs_library
            )
          ),
          "getConcordants(filtered_signature)"
        )

        if (
          is.null(result) &&
            isTRUE(try_single_query_workaround)
        ) {
          duplicated_signature <-
            duplicate_single_query_signature(
              filtered_signature
            )

          result <- try_step(
            quote(
              drugfindR::getConcordants(
                signature = duplicated_signature,
                ilincsLibrary = ilincs_library
              )
            ),
            "getConcordants(duplicated signature)"
          )
        }
      }
    }
  }

  if (is.null(result)) {
    stop(
      "drugfindR connectivity search failed.\n\n",
      "Input genes: ",
      nrow(dge),
      "\nUp genes: ",
      n_up,
      "\nDown genes: ",
      n_down,
      "\n\nAttempted calls:\n",
      paste(attempted, collapse = "\n")
    )
  }

  final_result <- result

  if (
    isTRUE(run_consensus) &&
      "consensusConcordants" %in%
        getNamespaceExports("drugfindR")
  ) {
    consensus_result <- try_step(
      quote(
        drugfindR::consensusConcordants(
          result,
          paired = paired,
          cutoff = consensus_cutoff,
          cellLine = consensus_cell_line
        )
      ),
      "consensusConcordants()"
    )

    if (!is.null(consensus_result)) {
      final_result <- consensus_result
    }
  }

  out <- flatten_drugfindr_result(
    final_result
  ) |>
    standardize_names()

  out$connectivity_backend <- "drugfindR"
  out$ilincs_library <- ilincs_library

  # Only positive similarity results are retained.
  out <- filter_positive_connectivity(out)

  if (nrow(out) == 0) {
    stop(
      "Connectivity mapping completed, but no positive ",
      "connections with similarity > 0 were returned."
    )
  }

  attr(out, "backend_function") <-
    "drugfindR::investigateSignature or filtered getConcordants"

  attr(out, "drugfindr_input_n") <- nrow(dge)
  attr(out, "drugfindr_input_up") <- n_up
  attr(out, "drugfindr_input_down") <- n_down
  attr(out, "drugfindr_attempted") <- attempted

  out
}

# ============================================================
# Connectivity visualization
# ============================================================

prepare_connectivity_plot_df <- function(
  conn_df,
  top_n = 25
) {
  df <- filter_positive_connectivity(
    conn_df
  )

  if (nrow(df) == 0) {
    return(tibble::tibble())
  }

  # Use the maximum positive similarity for duplicated targets.
  df |>
    dplyr::group_by(target) |>
    dplyr::summarise(
      similarity = max(
        similarity,
        na.rm = TRUE
      ),
      .groups = "drop"
    ) |>
    dplyr::arrange(
      dplyr::desc(similarity)
    ) |>
    dplyr::slice_head(n = top_n) |>
    dplyr::mutate(
      target_plot = factor(
        target,
        levels = rev(target)
      )
    )
}


make_connectivity_plot <- function(
  conn_df,
  top_n = 25
) {
  plot_df <- prepare_connectivity_plot_df(
    conn_df = conn_df,
    top_n = top_n
  )

  if (nrow(plot_df) == 0) {
    return(
      ggplot2::ggplot() +
        ggplot2::theme_void() +
        ggplot2::ggtitle(
          "No positive connectivity results are available"
        )
    )
  }

  ggplot2::ggplot(
    plot_df,
    ggplot2::aes(
      x = similarity,
      y = target_plot,
      text = paste0(
        "Target: ",
        target,
        "<br>Similarity: ",
        signif(similarity, 4)
      )
    )
  ) +
    ggplot2::geom_col(
      fill = "#2C7FB8",
      width = 0.75
    ) +
    ggplot2::theme_bw() +
    ggplot2::labs(
      x = "Similarity",
      y = "Target",
      title = "Top positive connectivity hits"
    ) +
    ggplot2::theme(
      axis.text.y = ggplot2::element_text(
        size = 9
      ),
      panel.grid.major.y = ggplot2::element_blank()
    )
}

# ============================================================
# clusterProfiler pathway enrichment
# ============================================================

convert_symbols_to_entrez <- function(symbols) {
  if (!requireNamespace("AnnotationDbi", quietly = TRUE)) {
    stop("Package 'AnnotationDbi' is required.")
  }

  if (!requireNamespace("org.Hs.eg.db", quietly = TRUE)) {
    stop("Package 'org.Hs.eg.db' is required.")
  }

  symbols <- normalize_gene_symbol(symbols)
  symbols <- unique(symbols[
    !is.na(symbols) &
      symbols != ""
  ])

  suppressMessages(
    AnnotationDbi::select(
      org.Hs.eg.db::org.Hs.eg.db,
      keys = symbols,
      columns = c("SYMBOL", "ENTREZID"),
      keytype = "SYMBOL"
    )
  ) |>
    tibble::as_tibble() |>
    dplyr::filter(
      !is.na(ENTREZID)
    ) |>
    dplyr::distinct(
      SYMBOL,
      ENTREZID
    )
}


get_msigdb_term2gene <- function(
  msig_category = "H",
  msig_subcategory = NULL
) {
  if (!requireNamespace("msigdbr", quietly = TRUE)) {
    stop("Package 'msigdbr' is required.")
  }

  msig <- tryCatch(
    {
      if (
        is.null(msig_subcategory) ||
          msig_subcategory == ""
      ) {
        msigdbr::msigdbr(
          species = "Homo sapiens",
          collection = msig_category
        )
      } else {
        msigdbr::msigdbr(
          species = "Homo sapiens",
          collection = msig_category,
          subcollection = msig_subcategory
        )
      }
    },
    error = function(e) {
      if (
        is.null(msig_subcategory) ||
          msig_subcategory == ""
      ) {
        msigdbr::msigdbr(
          species = "Homo sapiens",
          category = msig_category
        )
      } else {
        msigdbr::msigdbr(
          species = "Homo sapiens",
          category = msig_category,
          subcategory = msig_subcategory
        )
      }
    }
  )

  gene_col <- find_first_col(
    msig,
    c(
      "gene_symbol",
      "human_gene_symbol"
    )
  )

  if (is.na(gene_col)) {
    stop(
      "No gene-symbol column was found in msigdbr output."
    )
  }

  msig |>
    dplyr::transmute(
      term = as.character(gs_name),
      gene = normalize_gene_symbol(
        .data[[gene_col]]
      )
    ) |>
    dplyr::filter(
      !is.na(term),
      term != "",
      !is.na(gene),
      gene != ""
    ) |>
    dplyr::distinct()
}


filter_enrichment_result <- function(
  enrichment_object,
  significance_measure = c(
    "adjusted",
    "qvalue",
    "raw"
  ),
  significance_cutoff = 0.05
) {
  significance_measure <- match.arg(
    significance_measure
  )

  if (is.null(enrichment_object)) {
    return(enrichment_object)
  }

  result_tbl <- tryCatch(
    as.data.frame(enrichment_object),
    error = function(e) NULL
  )

  if (
    is.null(result_tbl) ||
      nrow(result_tbl) == 0
  ) {
    return(enrichment_object)
  }

  if (significance_measure == "raw") {
    keep <- !is.na(result_tbl$pvalue) &
      result_tbl$pvalue <= significance_cutoff
  } else if (significance_measure == "adjusted") {
    keep <- !is.na(result_tbl$p.adjust) &
      result_tbl$p.adjust <= significance_cutoff
  } else {
    if (!"qvalue" %in% names(result_tbl)) {
      keep <- rep(FALSE, nrow(result_tbl))
    } else {
      keep <- !is.na(result_tbl$qvalue) &
        result_tbl$qvalue <= significance_cutoff
    }
  }

  enrichment_object@result <-
    enrichment_object@result[
      keep,
      ,
      drop = FALSE
    ]

  enrichment_object
}


run_clusterprofiler_enrichment <- function(
  signature_df,
  deg_df,
  pathway_database = "GO",
  go_ontology = "BP",
  msig_category = "H",
  msig_subcategory = NULL,
  significance_measure = "adjusted",
  significance_cutoff = 0.05,
  use_direction = "all"
) {
  if (!requireNamespace("clusterProfiler", quietly = TRUE)) {
    stop("Package 'clusterProfiler' is required.")
  }

  pathway_database <- match.arg(
    pathway_database,
    c(
      "GO",
      "KEGG",
      "Reactome",
      "MSigDB"
    )
  )

  significance_measure <- match.arg(
    significance_measure,
    c(
      "adjusted",
      "qvalue",
      "raw"
    )
  )

  sig <- signature_df

  if (use_direction == "up") {
    sig <- sig |>
      dplyr::filter(direction == "up")
  } else if (use_direction == "down") {
    sig <- sig |>
      dplyr::filter(direction == "down")
  }

  query_symbols <- normalize_gene_symbol(
    sig$gene
  )

  query_symbols <- unique(
    query_symbols[
      !is.na(query_symbols) &
        query_symbols != ""
    ]
  )

  deg <- normalize_deseq2_deg(deg_df)

  universe_symbols <- unique(
    normalize_gene_symbol(deg$gene)
  )

  universe_symbols <- universe_symbols[
    !is.na(universe_symbols) &
      universe_symbols != ""
  ]

  query_symbols <- intersect(
    query_symbols,
    universe_symbols
  )

  if (length(query_symbols) == 0) {
    stop(
      "No pathway query genes were found in the DESeq2 universe."
    )
  }

  diagnostics <- list(
    input_genes = length(query_symbols),
    universe_genes = length(universe_symbols),
    mapped_query_entrez = NA_integer_,
    mapped_universe_entrez = NA_integer_,
    mapping_rate = NA_real_,
    database_overlap = NA_integer_
  )

  if (
    pathway_database %in%
      c("GO", "KEGG", "Reactome")
  ) {
    query_map <- convert_symbols_to_entrez(
      query_symbols
    )

    universe_map <- convert_symbols_to_entrez(
      universe_symbols
    )

    entrez <- unique(query_map$ENTREZID)
    universe_entrez <- unique(
      universe_map$ENTREZID
    )

    diagnostics$mapped_query_entrez <-
      length(entrez)

    diagnostics$mapped_universe_entrez <-
      length(universe_entrez)

    diagnostics$mapping_rate <-
      length(unique(query_map$SYMBOL)) /
      length(query_symbols)

    if (length(entrez) == 0) {
      stop(
        "No query genes could be mapped to Entrez IDs."
      )
    }
  }

  if (pathway_database == "GO") {
    enr <- clusterProfiler::enrichGO(
      gene = entrez,
      universe = universe_entrez,
      OrgDb = org.Hs.eg.db::org.Hs.eg.db,
      keyType = "ENTREZID",
      ont = go_ontology,
      pAdjustMethod = "BH",
      pvalueCutoff = 1,
      qvalueCutoff = 1,
      readable = TRUE
    )
  } else if (pathway_database == "KEGG") {
    enr <- clusterProfiler::enrichKEGG(
      gene = entrez,
      universe = universe_entrez,
      organism = "hsa",
      pvalueCutoff = 1,
      qvalueCutoff = 1
    )

    enr <- tryCatch(
      clusterProfiler::setReadable(
        enr,
        OrgDb = org.Hs.eg.db::org.Hs.eg.db,
        keyType = "ENTREZID"
      ),
      error = function(e) enr
    )
  } else if (pathway_database == "Reactome") {
    if (!requireNamespace("ReactomePA", quietly = TRUE)) {
      stop("Package 'ReactomePA' is required.")
    }

    enr <- ReactomePA::enrichPathway(
      gene = entrez,
      universe = universe_entrez,
      organism = "human",
      pvalueCutoff = 1,
      qvalueCutoff = 1,
      readable = TRUE
    )
  } else {
    term2gene <- get_msigdb_term2gene(
      msig_category = msig_category,
      msig_subcategory = msig_subcategory
    )

    database_genes <- unique(
      term2gene$gene
    )

    query_msig <- intersect(
      query_symbols,
      database_genes
    )

    universe_msig <- intersect(
      universe_symbols,
      database_genes
    )

    diagnostics$database_overlap <-
      length(query_msig)

    if (length(query_msig) == 0) {
      stop(
        "No query genes overlap the selected MSigDB collection."
      )
    }

    enr <- clusterProfiler::enricher(
      gene = query_msig,
      universe = universe_msig,
      TERM2GENE = term2gene,
      pvalueCutoff = 1,
      qvalueCutoff = 1,
      pAdjustMethod = "BH"
    )
  }

  diagnostics$unfiltered_terms <- tryCatch(
    nrow(as.data.frame(enr)),
    error = function(e) 0
  )

  enr <- filter_enrichment_result(
    enrichment_object = enr,
    significance_measure = significance_measure,
    significance_cutoff = significance_cutoff
  )

  diagnostics$filtered_terms <- tryCatch(
    nrow(as.data.frame(enr)),
    error = function(e) 0
  )

  diagnostics$significance_measure <-
    significance_measure

  diagnostics$significance_cutoff <-
    significance_cutoff

  attr(enr, "pathway_diagnostics") <-
    diagnostics

  enr
}


enrich_result_to_table <- function(enr) {
  if (is.null(enr)) {
    return(tibble::tibble())
  }

  tryCatch(
    as.data.frame(enr) |>
      tibble::as_tibble() |>
      standardize_names(),
    error = function(e) tibble::tibble()
  )
}

# ============================================================
# Target extraction and CTD mapping
# ============================================================

extract_connectivity_compounds <- function(conn_df) {
  df <- filter_positive_connectivity(
    conn_df
  )

  if (nrow(df) == 0) {
    return(tibble::tibble())
  }

  fdr_col <- find_first_col(
    df,
    c(
      "fdr",
      "qvalue",
      "q_value",
      "adjusted_pvalue",
      "adj_pvalue",
      "pvalue",
      "p_value"
    )
  )

  df |>
    dplyr::transmute(
      perturbagen = as.character(target),

      perturbagen_key = normalize_chemical_name(
        target
      ),

      connectivity_score = as.numeric(
        similarity
      ),

      connectivity_fdr = if (!is.na(fdr_col)) {
        parse_num_safe(.data[[fdr_col]])
      } else {
        NA_real_
      }
    ) |>
    dplyr::filter(
      !is.na(perturbagen),
      perturbagen != "",
      !is.na(perturbagen_key),
      perturbagen_key != "",
      !is.na(connectivity_score),
      connectivity_score > 0
    ) |>
    dplyr::arrange(
      dplyr::desc(connectivity_score)
    ) |>
    dplyr::distinct()
}


extract_pathway_targets <- function(pathway_tbl) {
  if (
    is.null(pathway_tbl) ||
      nrow(pathway_tbl) == 0
  ) {
    return(tibble::tibble())
  }

  df <- pathway_tbl |>
    standardize_names()

  pathway_col <- find_first_col(
    df,
    c(
      "description",
      "pathway_name",
      "pathway",
      "term",
      "id"
    )
  )

  gene_col <- find_first_col(
    df,
    c(
      "geneid",
      "gene_id",
      "genes",
      "overlap_genes",
      "core_enrichment",
      "leading_edge"
    )
  )

  fdr_col <- find_first_col(
    df,
    c(
      "p_adjust",
      "p_adjusted",
      "padj",
      "qvalue",
      "q_value",
      "fdr",
      "adjusted_pvalue"
    )
  )

  p_col <- find_first_col(
    df,
    c(
      "pvalue",
      "p_value",
      "pval"
    )
  )

  if (is.na(gene_col)) {
    return(tibble::tibble())
  }

  df |>
    dplyr::transmute(
      pathway_name = if (!is.na(pathway_col)) {
        as.character(.data[[pathway_col]])
      } else {
        NA_character_
      },

      pathway_fdr = if (!is.na(fdr_col)) {
        parse_num_safe(.data[[fdr_col]])
      } else {
        NA_real_
      },

      pathway_pvalue = if (!is.na(p_col)) {
        parse_num_safe(.data[[p_col]])
      } else {
        NA_real_
      },

      gene_string = as.character(
        .data[[gene_col]]
      )
    ) |>
    dplyr::mutate(
      target = stringr::str_split(
        gene_string,
        "[/;,| ]+"
      )
    ) |>
    tidyr::unnest(target) |>
    dplyr::mutate(
      target = normalize_gene_symbol(target)
    ) |>
    dplyr::filter(
      !is.na(target),
      target != ""
    ) |>
    dplyr::transmute(
      target,
      source = "clusterProfiler pathway",
      pathway_name,
      pathway_fdr,
      pathway_pvalue
    )
}


extract_ctd_targets <- function(ctd_df) {
  if (is.null(ctd_df) || nrow(ctd_df) == 0) {
    return(tibble::tibble())
  }

  df <- ctd_df |>
    standardize_names()

  # ----------------------------------------------------------
  # Identify CTD columns
  # ----------------------------------------------------------

  gene_col <- find_first_col(
    df,
    c(
      "genesymbol",
      "gene_symbol",
      "gene",
      "target_gene",
      "target"
    )
  )

  chemical_col <- find_first_col(
    df,
    c(
      "chemicalname",
      "chemical_name",
      "chemical",
      "compound_name",
      "compound",
      "drug"
    )
  )

  chemical_id_col <- find_first_col(
    df,
    c(
      "chemicalid",
      "chemical_id",
      "mesh_id",
      "mesh"
    )
  )

  interaction_col <- find_first_col(
    df,
    c(
      "interaction",
      "interaction_description"
    )
  )

  action_col <- find_first_col(
    df,
    c(
      "interactionactions",
      "interaction_actions",
      "action"
    )
  )

  pubmed_col <- find_first_col(
    df,
    c(
      "pubmedids",
      "pubmed_ids",
      "pubmedid",
      "pubmed_id",
      "references"
    )
  )

  ref_col <- find_first_col(
    df,
    c(
      "reference_count",
      "referencecount",
      "pubmed_count",
      "refs"
    )
  )

  curated_col <- find_first_col(
    df,
    c(
      "curated_flag",
      "curated",
      "is_curated"
    )
  )

  organism_col <- find_first_col(
    df,
    c(
      "organism",
      "species"
    )
  )

  # ----------------------------------------------------------
  # Validate required columns
  # ----------------------------------------------------------

  if (is.na(gene_col)) {
    stop(
      "No CTD gene-symbol column was found. ",
      "Expected one of: GeneSymbol, gene_symbol, gene. ",
      "Available columns: ",
      paste(names(df), collapse = ", ")
    )
  }

  if (is.na(chemical_col)) {
    stop(
      "No CTD chemical-name column was found. ",
      "Expected one of: ChemicalName, chemical_name, chemical. ",
      "Available columns: ",
      paste(names(df), collapse = ", ")
    )
  }

  n_records <- nrow(df)

  # ----------------------------------------------------------
  # Create optional vectors safely
  # ----------------------------------------------------------

  chemical_id <- if (!is.na(chemical_id_col)) {
    as.character(df[[chemical_id_col]])
  } else {
    rep(NA_character_, n_records)
  }

  interaction <- if (!is.na(interaction_col)) {
    as.character(df[[interaction_col]])
  } else {
    rep(NA_character_, n_records)
  }

  interaction_actions <- if (!is.na(action_col)) {
    as.character(df[[action_col]])
  } else {
    rep(NA_character_, n_records)
  }

  organism <- if (!is.na(organism_col)) {
    as.character(df[[organism_col]])
  } else {
    rep(NA_character_, n_records)
  }

  pubmed_ids <- if (!is.na(pubmed_col)) {
    as.character(df[[pubmed_col]])
  } else {
    rep(NA_character_, n_records)
  }

  # ----------------------------------------------------------
  # Calculate reference counts without case_when()
  # ----------------------------------------------------------

  if (!is.na(ref_col)) {
    reference_count <- parse_num_safe(
      df[[ref_col]]
    )
  } else if (!is.na(pubmed_col)) {
    reference_count <- as.numeric(
      count_pubmed_ids(df[[pubmed_col]])
    )
  } else {
    reference_count <- rep(1, n_records)
  }

  # If ReferenceCount exists but contains missing values,
  # use PubMedIDs as a fallback where available.
  if (
    any(is.na(reference_count)) &&
      !is.na(pubmed_col)
  ) {
    pubmed_count <- as.numeric(
      count_pubmed_ids(df[[pubmed_col]])
    )

    reference_count[is.na(reference_count)] <-
      pubmed_count[is.na(reference_count)]
  }

  # Remaining missing values default to one evidence record.
  reference_count[
    is.na(reference_count) |
      !is.finite(reference_count) |
      reference_count < 0
  ] <- 1

  # ----------------------------------------------------------
  # Parse curated status
  # ----------------------------------------------------------

  curated_flag <- if (!is.na(curated_col)) {
    parse_logical_safe(
      df[[curated_col]],
      default = TRUE
    )
  } else {
    rep(TRUE, n_records)
  }

  # ----------------------------------------------------------
  # Construct normalized CTD table
  # ----------------------------------------------------------

  out <- tibble::tibble(
    target = normalize_gene_symbol(
      df[[gene_col]]
    ),

    source = "CTD",

    chemical = as.character(
      df[[chemical_col]]
    ),

    chemical_key = normalize_chemical_name(
      df[[chemical_col]]
    ),

    chemical_id = chemical_id,

    interaction = interaction,

    interaction_actions = interaction_actions,

    organism = organism,

    pubmed_ids = pubmed_ids,

    reference_count = as.numeric(
      reference_count
    ),

    curated_flag = as.logical(
      curated_flag
    )
  ) |>
    dplyr::filter(
      !is.na(target),
      target != "",
      !is.na(chemical),
      stringr::str_trim(chemical) != "",
      !is.na(chemical_key),
      chemical_key != ""
    ) |>
    dplyr::mutate(
      chemical = stringr::str_trim(chemical)
    ) |>
    dplyr::distinct()

  if (nrow(out) == 0) {
    stop(
      "The CTD file was read, but no valid chemical-gene records remained. ",
      "Check the ChemicalName and GeneSymbol columns."
    )
  }

  out
}

map_connectivity_compounds_to_ctd <- function(
  connectivity_compounds,
  ctd_records
) {
  if (
    is.null(connectivity_compounds) ||
      nrow(connectivity_compounds) == 0 ||
      is.null(ctd_records) ||
      nrow(ctd_records) == 0
  ) {
    return(tibble::tibble())
  }

  connectivity_compounds |>
    dplyr::inner_join(
      ctd_records,
      by = c(
        "perturbagen_key" = "chemical_key"
      )
    ) |>
    dplyr::transmute(
      target,
      source = "drugfindR connectivity + CTD annotation",
      perturbagen,
      ctd_chemical = chemical,
      chemical_id,
      connectivity_score,
      connectivity_fdr,
      interaction,
      interaction_actions,
      organism,
      pubmed_ids,
      reference_count,
      curated_flag
    ) |>
    dplyr::distinct()
}

# ============================================================
# Weight-of-evidence scoring
# ============================================================

score_targets <- function(
  signature_df,
  connectivity_targets = tibble::tibble(),
  pathway_targets = tibble::tibble(),
  ctd_targets = tibble::tibble(),
  w_connectivity = 0.35,
  w_pathway = 0.25,
  w_ctd = 0.25,
  w_transcriptomic = 0.15
) {
  signature_df <- signature_df |>
    dplyr::mutate(
      gene = normalize_gene_symbol(gene)
    )

  if ("target" %in% names(connectivity_targets)) {
    connectivity_targets <- connectivity_targets |>
      dplyr::mutate(
        target = normalize_gene_symbol(target)
      )
  } else {
    connectivity_targets <- tibble::tibble(
      target = character()
    )
  }

  if ("target" %in% names(pathway_targets)) {
    pathway_targets <- pathway_targets |>
      dplyr::mutate(
        target = normalize_gene_symbol(target)
      )
  } else {
    pathway_targets <- tibble::tibble(
      target = character()
    )
  }

  if ("target" %in% names(ctd_targets)) {
    ctd_targets <- ctd_targets |>
      dplyr::mutate(
        target = normalize_gene_symbol(target)
      )
  } else {
    ctd_targets <- tibble::tibble(
      target = character()
    )
  }

  all_targets <- unique(
    c(
      connectivity_targets$target,
      pathway_targets$target,
      ctd_targets$target,
      signature_df$gene
    )
  )

  all_targets <- all_targets[
    !is.na(all_targets) &
      all_targets != ""
  ]

  if (length(all_targets) == 0) {
    return(tibble::tibble())
  }

  target_tbl <- tibble::tibble(
    target = all_targets
  )

  if (nrow(connectivity_targets) > 0) {
    tmp <- connectivity_targets

    if (!"connectivity_score" %in% names(tmp)) {
      tmp$connectivity_score <- NA_real_
    }

    if (!"connectivity_fdr" %in% names(tmp)) {
      tmp$connectivity_fdr <- NA_real_
    }

    if (!"perturbagen" %in% names(tmp)) {
      tmp$perturbagen <- NA_character_
    }

    conn_score <- tmp |>
      dplyr::mutate(
        connectivity_strength = abs(
          as.numeric(connectivity_score)
        ),

        connectivity_strength = ifelse(
          is.na(connectivity_strength),
          0,
          connectivity_strength
        ),

        connectivity_sig = ifelse(
          !is.na(connectivity_fdr),
          safe_neglog10(connectivity_fdr),
          1
        ),

        raw_connectivity_component = connectivity_strength *
          connectivity_sig
      ) |>
      dplyr::group_by(target) |>
      dplyr::summarise(
        n_connectivity_hits = dplyr::n(),

        best_abs_connectivity = max(
          connectivity_strength,
          na.rm = TRUE
        ),

        raw_connectivity_component = max(
          raw_connectivity_component,
          na.rm = TRUE
        ),

        connectivity_perturbagens = paste(
          unique(stats::na.omit(perturbagen)),
          collapse = "; "
        ),

        .groups = "drop"
      )
  } else {
    conn_score <- tibble::tibble(
      target = character(),
      n_connectivity_hits = integer(),
      best_abs_connectivity = numeric(),
      raw_connectivity_component = numeric(),
      connectivity_perturbagens = character()
    )
  }

  if (nrow(pathway_targets) > 0) {
    tmp <- pathway_targets

    pathway_score <- tmp |>
      dplyr::mutate(
        pathway_sig = dplyr::case_when(
          !is.na(pathway_fdr) ~
            safe_neglog10(pathway_fdr),

          !is.na(pathway_pvalue) ~
            safe_neglog10(pathway_pvalue),

          TRUE ~ 1
        )
      ) |>
      dplyr::group_by(target) |>
      dplyr::summarise(
        n_enriched_pathways = dplyr::n_distinct(pathway_name),

        raw_pathway_component = max(
          pathway_sig,
          na.rm = TRUE
        ),

        pathways = paste(
          unique(stats::na.omit(pathway_name)),
          collapse = "; "
        ),

        .groups = "drop"
      )
  } else {
    pathway_score <- tibble::tibble(
      target = character(),
      n_enriched_pathways = integer(),
      raw_pathway_component = numeric(),
      pathways = character()
    )
  }

  if (nrow(ctd_targets) > 0) {
    tmp <- ctd_targets

    if (!"chemical" %in% names(tmp)) {
      if ("ctd_chemical" %in% names(tmp)) {
        tmp$chemical <- tmp$ctd_chemical
      } else {
        tmp$chemical <- NA_character_
      }
    }

    if (!"reference_count" %in% names(tmp)) {
      tmp$reference_count <- 1
    }

    if (!"curated_flag" %in% names(tmp)) {
      tmp$curated_flag <- TRUE
    }

    ctd_score <- tmp |>
      dplyr::mutate(
        reference_count = ifelse(
          is.na(reference_count),
          1,
          as.numeric(reference_count)
        ),

        curated_bonus = ifelse(
          is.na(curated_flag) |
            curated_flag,
          1,
          0.25
        ),

        raw_ctd_component = curated_bonus *
          log1p(reference_count)
      ) |>
      dplyr::group_by(target) |>
      dplyr::summarise(
        n_ctd_records = dplyr::n(),

        n_ctd_chemicals = dplyr::n_distinct(chemical),

        ctd_reference_count = sum(
          reference_count,
          na.rm = TRUE
        ),

        raw_ctd_component = sum(
          raw_ctd_component,
          na.rm = TRUE
        ),

        ctd_chemicals = paste(
          unique(stats::na.omit(chemical)),
          collapse = "; "
        ),

        .groups = "drop"
      )
  } else {
    ctd_score <- tibble::tibble(
      target = character(),
      n_ctd_records = integer(),
      n_ctd_chemicals = integer(),
      ctd_reference_count = numeric(),
      raw_ctd_component = numeric(),
      ctd_chemicals = character()
    )
  }

  transcript_score <- signature_df |>
    dplyr::mutate(
      raw_transcriptomic_component = abs(logFC) *
        safe_neglog10(FDR)
    ) |>
    dplyr::group_by(
      target = gene
    ) |>
    dplyr::summarise(
      BMD = min(BMD, na.rm = TRUE),

      logFC = logFC[
        which.max(abs(logFC))
      ],

      FDR = min(FDR, na.rm = TRUE),

      direction = direction[
        which.max(abs(logFC))
      ],

      raw_transcriptomic_component = max(
        raw_transcriptomic_component,
        na.rm = TRUE
      ),

      .groups = "drop"
    )

  target_tbl |>
    dplyr::left_join(
      conn_score,
      by = "target"
    ) |>
    dplyr::left_join(
      pathway_score,
      by = "target"
    ) |>
    dplyr::left_join(
      ctd_score,
      by = "target"
    ) |>
    dplyr::left_join(
      transcript_score,
      by = "target"
    ) |>
    dplyr::mutate(
      raw_connectivity_component = tidyr::replace_na(
        raw_connectivity_component,
        0
      ),

      raw_pathway_component = tidyr::replace_na(
        raw_pathway_component,
        0
      ),

      raw_ctd_component = tidyr::replace_na(
        raw_ctd_component,
        0
      ),

      raw_transcriptomic_component = tidyr::replace_na(
        raw_transcriptomic_component,
        0
      ),

      connectivity_component = norm01(raw_connectivity_component),

      pathway_component = norm01(raw_pathway_component),

      ctd_component = norm01(raw_ctd_component),

      transcriptomic_component = norm01(
        raw_transcriptomic_component
      ),

      final_score = w_connectivity *
        connectivity_component +
        w_pathway *
          pathway_component +
        w_ctd *
          ctd_component +
        w_transcriptomic *
          transcriptomic_component
    ) |>
    dplyr::arrange(
      dplyr::desc(final_score)
    )
}

# ============================================================
# UI
# ============================================================

ui <- dashboardPage(
  dashboardHeader(
    title = span(
      class = "app-title",
      "Chemical-Target FindR"
    ),
    titleWidth = 320
  ),

  dashboardSidebar(
    width = 320,
    sidebarMenu(
      menuItem(
        "Upload",
        tabName = "upload",
        icon = icon("upload")
      ),

      menuItem(
        "Signature",
        tabName = "signature",
        icon = icon("dna")
      ),

      menuItem(
        "Connectivity",
        tabName = "connectivity",
        icon = icon("capsules")
      ),

      menuItem(
        "Pathways",
        tabName = "pathways",
        icon = icon("project-diagram")
      ),

      menuItem(
        "Targets",
        tabName = "targets",
        icon = icon("bullseye")
      ),

      menuItem(
        "Scoring",
        tabName = "scoring",
        icon = icon("star")
      ),

      menuItem(
        "Downloads",
        tabName = "downloads",
        icon = icon("download")
      ),

      menuItem(
        "Help",
        tabName = "help",
        icon = icon("circle-question")
      )
    )
  ),

  dashboardBody(
    tags$head(
      tags$style(
        HTML(
          ".main-header .logo { width: 320px; white-space: normal; line-height: 20px; padding-top: 5px; padding-bottom: 5px; }\n           .main-header .navbar { margin-left: 320px; }\n           .main-sidebar, .left-side { width: 320px; }\n           .content-wrapper, .right-side, .main-footer { margin-left: 320px; }\n           .app-title { display: inline-block; white-space: normal; line-height: 20px; }\n           .upload-subtitle { font-size: 18px; margin-bottom: 18px; }\n           .help-example { margin-bottom: 18px; }\n           @media (max-width: 767px) {\n             .main-header .logo { width: 100%; }\n             .main-header .navbar { margin-left: 0; }\n             .content-wrapper, .right-side, .main-footer { margin-left: 0; }\n           }"
        )
      )
    ),

    tabItems(
      tabItem(
        tabName = "upload",

        fluidRow(
          box(
            width = 12,
            status = "info",
            solidHeader = FALSE,
            p(
              class = "upload-subtitle",
              "Ranked Target Prioritization using BMD Analysis, Connectivity Mapping, Pathway Enrichment, CTD Weight of Evidence."
            )
          )
        ),

        fluidRow(
          box(
            width = 6,
            title = "Input files",
            status = "primary",
            solidHeader = TRUE,

            p(
              paste(
                "Maximum upload size:",
                MAX_UPLOAD_SIZE_MB,
                "MB"
              )
            ),

            fileInput(
              "deg_file",
              "DESeq2 results CSV",
              accept = ".csv"
            ),

            fileInput(
              "bmd_file",
              "BMDExpress3 gene-level results CSV",
              accept = ".csv"
            ),

            fileInput(
              "ctd_file",
              "CTD chemical-gene interactions file",
              accept = c(
                ".csv",
                ".tsv",
                ".txt",
                "text/csv",
                "text/tab-separated-values",
                "text/plain"
              )
            )
          ),

          box(
            width = 6,
            title = "App information",
            status = "info",
            solidHeader = TRUE,

            p(paste("Version:", APP_VERSION)),

            p(
              "drugfindR receives gene, DESeq2 log2FoldChange, ",
              "and DESeq2 raw p-value after BMD filtering."
            ),

            p(
              "Only positive connectivity hits with similarity > 0 ",
              "are retained."
            ),

            p(
              "Pathway enrichment uses all tested DESeq2 genes ",
              "as the statistical universe."
            )
          )
        ),

        fluidRow(
          box(
            width = 12,
            title = "Upload status",
            status = "info",
            solidHeader = TRUE,
            verbatimTextOutput("upload_status")
          )
        )
      ),

      tabItem(
        tabName = "signature",

        fluidRow(
          box(
            width = 4,
            title = "Signature filters",
            status = "primary",
            solidHeader = TRUE,

            numericInput(
              "fdr_cutoff",
              "BMDExpress FDR cutoff",
              value = 0.05,
              min = 0,
              max = 1,
              step = 0.01
            ),

            numericInput(
              "p_cutoff",
              "BMDExpress p-value cutoff",
              value = 0.05,
              min = 0,
              max = 1,
              step = 0.01
            ),

            numericInput(
              "min_abs_logfc",
              "Minimum absolute DESeq2 log2FC",
              value = 0,
              min = 0,
              step = 0.1
            ),

            numericInput(
              "max_genes",
              "Maximum ranked genes",
              value = 500,
              min = 10,
              step = 10
            ),

            actionButton(
              "build_signature",
              "Build signature",
              class = "btn-primary"
            )
          ),

          box(
            width = 8,
            title = "Signature summary",
            status = "info",
            solidHeader = TRUE,

            verbatimTextOutput(
              "signature_summary"
            ),

            plotlyOutput(
              "signature_plot"
            )
          )
        ),

        fluidRow(
          box(
            width = 12,
            title = "BMD-filtered DESeq2 signature",
            status = "info",
            solidHeader = TRUE,
            DTOutput("signature_table")
          )
        )
      ),

      tabItem(
        tabName = "connectivity",

        fluidRow(
          box(
            width = 4,
            title = "drugfindR connectivity mapping",
            status = "primary",
            solidHeader = TRUE,

            selectInput(
              "drugfindr_library",
              "iLINCS library",
              choices = c(
                "Compounds / drugs" = "CP",
                "Knockdown" = "KD",
                "Overexpression" = "OE"
              ),
              selected = "CP"
            ),

            numericInput(
              "top_n_up",
              "Top N up genes",
              value = 150,
              min = 10,
              step = 10
            ),

            numericInput(
              "top_n_down",
              "Top N down genes",
              value = 150,
              min = 10,
              step = 10
            ),

            numericInput(
              "drugfindr_filter_prop",
              "drugfindR filter proportion",
              value = 0.10,
              min = 0.01,
              max = 1,
              step = 0.01
            ),

            numericInput(
              "drugfindr_filter_threshold",
              "Filter threshold; 0 to ignore",
              value = 0,
              min = 0,
              step = 0.01
            ),

            numericInput(
              "drugfindr_similarity_threshold",
              "Similarity threshold",
              value = 0.20,
              min = 0,
              max = 1,
              step = 0.01
            ),

            checkboxInput(
              "drugfindr_run_consensus",
              "Run consensusConcordants",
              value = FALSE
            ),

            numericInput(
              "drugfindr_consensus_cutoff",
              "Consensus cutoff",
              value = 0.321,
              min = 0,
              max = 1,
              step = 0.01
            ),

            textInput(
              "drugfindr_cell_line",
              "Optional cell line",
              value = ""
            ),

            checkboxInput(
              "drugfindr_paired",
              "Paired analysis",
              value = FALSE
            ),

            numericInput(
              "connectivity_plot_n",
              "Number of positive targets to plot",
              value = 25,
              min = 5,
              step = 5
            ),

            helpText(
              "Only connections with similarity > 0 are retained. ",
              "The plot uses similarity on the x-axis and target ",
              "on the y-axis."
            ),

            actionButton(
              "run_connectivity",
              "Run connectivity mapping",
              class = "btn-primary"
            ),

            hr(),

            downloadButton(
              "download_ranked_for_connectivity",
              "Download ranked signature"
            ),

            br(),
            br(),

            downloadButton(
              "download_up_genes",
              "Download up genes"
            ),

            br(),
            br(),

            downloadButton(
              "download_down_genes",
              "Download down genes"
            ),

            hr(),

            fileInput(
              "connectivity_upload",
              "Optional external connectivity CSV",
              accept = ".csv"
            )
          ),

          box(
            width = 8,
            title = "Positive connectivity status and plot",
            status = "info",
            solidHeader = TRUE,

            verbatimTextOutput(
              "connectivity_status"
            ),

            plotlyOutput(
              "connectivity_plot"
            )
          )
        ),

        fluidRow(
          box(
            width = 12,
            title = "Positive connectivity results",
            status = "info",
            solidHeader = TRUE,
            DTOutput("connectivity_table")
          )
        )
      ),

      tabItem(
        tabName = "pathways",

        fluidRow(
          box(
            width = 4,
            title = "clusterProfiler enrichment",
            status = "primary",
            solidHeader = TRUE,

            selectInput(
              "pathway_database",
              "Database",
              choices = c(
                "GO",
                "KEGG",
                "Reactome",
                "MSigDB"
              ),
              selected = "GO"
            ),

            conditionalPanel(
              condition = "input.pathway_database == 'GO'",

              selectInput(
                "go_ontology",
                "GO ontology",
                choices = c(
                  "Biological Process" = "BP",
                  "Molecular Function" = "MF",
                  "Cellular Component" = "CC",
                  "All" = "ALL"
                ),
                selected = "BP"
              )
            ),

            conditionalPanel(
              condition = "input.pathway_database == 'MSigDB'",

              selectInput(
                "msig_category",
                "MSigDB collection",
                choices = c(
                  "Hallmark" = "H",
                  "Curated / C2" = "C2",
                  "GO / C5" = "C5",
                  "Oncogenic / C6" = "C6",
                  "Immunologic / C7" = "C7",
                  "Cell type / C8" = "C8"
                ),
                selected = "H"
              ),

              textInput(
                "msig_subcategory",
                "Optional subcollection",
                value = ""
              )
            ),

            selectInput(
              "pathway_direction",
              "Genes to analyze",
              choices = c(
                "All signature genes" = "all",
                "Upregulated only" = "up",
                "Downregulated only" = "down"
              ),
              selected = "all"
            ),

            selectInput(
              "pathway_significance",
              "Significance measure",
              choices = c(
                "Adjusted p-value — recommended" = "adjusted",

                "q-value" = "qvalue",

                "Raw p-value — exploratory" = "raw"
              ),
              selected = "adjusted"
            ),

            numericInput(
              "pathway_significance_cutoff",
              "Significance cutoff",
              value = 0.05,
              min = 0,
              max = 1,
              step = 0.01
            ),

            numericInput(
              "dotplot_n",
              "Dotplot categories",
              value = 20,
              min = 5,
              step = 5
            ),

            actionButton(
              "run_pathway",
              "Run pathway enrichment",
              class = "btn-success"
            )
          ),

          box(
            width = 8,
            title = "Pathway dotplot",
            status = "info",
            solidHeader = TRUE,

            verbatimTextOutput(
              "pathway_status"
            ),

            plotOutput(
              "pathway_dotplot",
              height = "600px"
            )
          )
        ),

        fluidRow(
          box(
            width = 12,
            title = "Pathway enrichment results",
            status = "info",
            solidHeader = TRUE,
            DTOutput("pathway_table")
          )
        )
      ),

      tabItem(
        tabName = "targets",

        fluidRow(
          box(
            width = 4,
            title = "Target extraction",
            status = "primary",
            solidHeader = TRUE,

            actionButton(
              "extract_targets",
              "Extract targets",
              class = "btn-primary"
            ),

            helpText(
              "Connectivity targets are positive connectivity compounds ",
              "mapped to CTD chemical-gene interactions. Generic signature ",
              "genes are not treated as pharmacological targets."
            )
          ),

          box(
            width = 8,
            title = "Target evidence counts",
            status = "info",
            solidHeader = TRUE,
            verbatimTextOutput("target_summary")
          )
        ),

        fluidRow(
          box(
            width = 4,
            title = "Connectivity compounds mapped to CTD targets",
            status = "info",
            solidHeader = TRUE,
            DTOutput("conn_targets_table")
          ),

          box(
            width = 4,
            title = "Pathway targets",
            status = "info",
            solidHeader = TRUE,
            DTOutput("pathway_targets_table")
          ),

          box(
            width = 4,
            title = "Matched CTD chemical-gene evidence",
            status = "info",
            solidHeader = TRUE,
            DTOutput("ctd_targets_table")
          )
        )
      ),

      tabItem(
        tabName = "scoring",

        fluidRow(
          box(
            width = 4,
            title = "Weight-of-evidence scoring",
            status = "primary",
            solidHeader = TRUE,

            sliderInput(
              "w_connectivity",
              "Connectivity weight",
              min = 0,
              max = 1,
              value = 0.35,
              step = 0.05
            ),

            sliderInput(
              "w_pathway",
              "Pathway weight",
              min = 0,
              max = 1,
              value = 0.25,
              step = 0.05
            ),

            sliderInput(
              "w_ctd",
              "CTD weight",
              min = 0,
              max = 1,
              value = 0.25,
              step = 0.05
            ),

            sliderInput(
              "w_transcriptomic",
              "Transcriptomic weight",
              min = 0,
              max = 1,
              value = 0.15,
              step = 0.05
            ),

            actionButton(
              "score_targets",
              "Score targets",
              class = "btn-primary"
            )
          ),

          box(
            width = 8,
            title = "Top scored targets",
            status = "info",
            solidHeader = TRUE,
            plotlyOutput("target_score_plot")
          )
        ),

        fluidRow(
          box(
            width = 12,
            title = "Ranked target results",
            status = "info",
            solidHeader = TRUE,
            DTOutput("scored_targets_table")
          )
        )
      ),

      tabItem(
        tabName = "downloads",

        fluidRow(
          box(
            width = 12,
            title = "Download outputs",
            status = "primary",
            solidHeader = TRUE,

            downloadButton(
              "download_signature",
              "Ranked signature"
            ),

            downloadButton(
              "download_connectivity",
              "Positive connectivity results"
            ),

            downloadButton(
              "download_pathway",
              "Pathway results"
            ),

            downloadButton(
              "download_conn_targets",
              "Connectivity-supported targets"
            ),

            downloadButton(
              "download_pathway_targets",
              "Pathway targets"
            ),

            downloadButton(
              "download_ctd_targets",
              "CTD evidence"
            ),

            downloadButton(
              "download_scored_targets",
              "Scored targets"
            )
          )
        )
      ),

      tabItem(
        tabName = "help",

        fluidRow(
          box(
            width = 12,
            title = "Help and interpretation guide",
            status = "primary",
            solidHeader = TRUE,
            p(
              "Use this app to combine BMDExpress3 dose-response evidence, ",
              "DESeq2 differential expression evidence, connectivity mapping, ",
              "pathway enrichment, and CTD chemical-gene evidence into ranked ",
              "candidate target priorities."
            )
          )
        ),

        fluidRow(
          box(
            width = 4,
            title = "Sample input: DESeq2 results",
            status = "info",
            solidHeader = TRUE,
            p(
              "Upload a CSV with one row per gene from a DESeq2 results table. ",
              "The app expects a gene identifier plus DESeq2 effect and ",
              "significance columns."
            ),
            tags$ul(
              tags$li("Required gene column examples: gene, symbol, gene_symbol, ensembl, id"),
              tags$li("Required effect column examples: log2FoldChange, log2FC, logFC"),
              tags$li("Required p-value column examples: pvalue, p_value, pval, p"),
              tags$li("Optional adjusted p-value column examples: padj, FDR, qvalue")
            ),
            tags$pre(
              class = "help-example",
              "gene,log2FoldChange,pvalue,padj\nTP53,1.25,0.0008,0.015\nNFKB1,-0.82,0.004,0.041\nEGFR,0.54,0.03,0.12"
            )
          ),

          box(
            width = 4,
            title = "Sample input: BMDExpress3 results",
            status = "info",
            solidHeader = TRUE,
            p(
              "Upload a BMDExpress3 gene-level CSV. These results are used ",
              "to keep genes with dose-response evidence before connectivity ",
              "mapping and target prioritization."
            ),
            tags$ul(
              tags$li("Required gene column examples: gene, gene_symbol, symbol"),
              tags$li("Required BMD column examples: BMD, benchmark_dose"),
              tags$li("Optional interval columns: BMDL, BMDU"),
              tags$li("Optional significance columns: pvalue, FDR, adjusted_pvalue")
            ),
            tags$pre(
              class = "help-example",
              "gene,BMD,BMDL,BMDU,pvalue,FDR\nTP53,12.4,8.1,18.9,0.002,0.03\nNFKB1,22.7,14.5,35.2,0.006,0.04\nEGFR,48.0,30.1,76.5,0.04,0.18"
            )
          ),

          box(
            width = 4,
            title = "Sample input: CTD evidence",
            status = "info",
            solidHeader = TRUE,
            p(
              "Upload a CTD chemical-gene interaction file as CSV, TSV, or ",
              "plain text. The app extracts chemical-gene evidence and matches ",
              "it to connectivity compounds and candidate targets."
            ),
            tags$ul(
              tags$li("Chemical column examples: chemical, chemical_name, compound"),
              tags$li("Gene column examples: gene, gene_symbol, target"),
              tags$li("Evidence columns may include interaction, organism, PMID, or source fields")
            ),
            tags$pre(
              class = "help-example",
              "chemical,gene,interaction,organism\nAspirin,PTGS1,increases expression,Homo sapiens\nAspirin,PTGS2,decreases activity,Homo sapiens\nDexamethasone,NFKB1,decreases expression,Homo sapiens"
            )
          )
        ),

        fluidRow(
          box(
            width = 6,
            title = "How to read results and plots",
            status = "success",
            solidHeader = TRUE,
            tags$ul(
              tags$li("Upload status shows whether each file loaded and lists detected columns."),
              tags$li("The Signature tab summarizes BMD-filtered DESeq2 genes. The volcano-style plot places log2 fold change on the x-axis and DESeq2 significance on the y-axis."),
              tags$li("The Connectivity tab reports positive similarity hits only. Higher positive similarity suggests a stronger concordant relationship to the submitted signature."),
              tags$li("The Pathways tab lists enriched pathways. Smaller adjusted p-values or q-values indicate stronger enrichment evidence, subject to the selected database and gene universe."),
              tags$li("The Targets tab shows target evidence assembled from connectivity compounds, enriched pathways, and CTD chemical-gene records."),
              tags$li("The Scoring tab ranks targets using the selected evidence weights. The final score is relative within the current run, not an external probability of target validity.")
            )
          ),

          box(
            width = 6,
            title = "Recommended workflow",
            status = "success",
            solidHeader = TRUE,
            tags$ol(
              tags$li("Upload DESeq2, BMDExpress3, and CTD files on the Upload tab."),
              tags$li("Review detected columns and row counts in Upload status."),
              tags$li("Build the BMD-filtered ranked signature on the Signature tab."),
              tags$li("Run connectivity mapping or upload external connectivity results."),
              tags$li("Run pathway enrichment and target extraction."),
              tags$li("Adjust evidence weights, score targets, and download outputs for review.")
            ),
            p(
              "If connectivity mapping fails with too few genes, relax the ",
              "BMD/DESeq2 filters or increase the maximum ranked genes before ",
              "retrying."
            )
          )
        )
      )
    )
  )
)

# ============================================================
# Server
# ============================================================

server <- function(input, output, session) {
  rv <- reactiveValues(
    deg = NULL,
    bmd = NULL,
    ctd = NULL,
    ctd_records = NULL,
    signature = NULL,
    connectivity = NULL,
    connectivity_compounds = NULL,
    pathway_obj = NULL,
    pathway = NULL,
    conn_targets = NULL,
    pathway_targets = NULL,
    ctd_targets = NULL,
    scored_targets = NULL,
    connectivity_log = "",
    pathway_log = "",
    target_log = ""
  )

  # ----------------------------------------------------------
  # Uploads
  # ----------------------------------------------------------

  observeEvent(input$deg_file, {
    tryCatch(
      {
        rv$deg <- safe_read_csv(
          input$deg_file$datapath
        )

        showNotification(
          "DESeq2 results uploaded.",
          type = "message"
        )
      },
      error = function(e) {
        showNotification(
          paste("DESeq2 upload error:", e$message),
          type = "error",
          duration = 10
        )
      }
    )
  })

  observeEvent(input$bmd_file, {
    tryCatch(
      {
        rv$bmd <- safe_read_csv(
          input$bmd_file$datapath
        )

        showNotification(
          "BMDExpress3 results uploaded.",
          type = "message"
        )
      },
      error = function(e) {
        showNotification(
          paste("BMDExpress upload error:", e$message),
          type = "error",
          duration = 10
        )
      }
    )
  })

  observeEvent(input$ctd_file, {
    tryCatch(
      {
        rv$ctd <- safe_read_ctd(
          input$ctd_file$datapath
        )

        rv$ctd_records <- extract_ctd_targets(
          rv$ctd
        )

        showNotification(
          paste(
            "CTD file uploaded:",
            nrow(rv$ctd_records),
            "chemical-gene records parsed."
          ),
          type = "message"
        )
      },
      error = function(e) {
        rv$ctd <- NULL
        rv$ctd_records <- NULL

        showNotification(
          paste("CTD upload error:", e$message),
          type = "error",
          duration = 12
        )
      }
    )
  })

  output$upload_status <- renderPrint({
    cat("App version:", APP_VERSION, "\n\n")

    cat(
      "DESeq2 rows:",
      ifelse(
        is.null(rv$deg),
        "not uploaded",
        nrow(rv$deg)
      ),
      "\n"
    )

    cat(
      "BMDExpress3 rows:",
      ifelse(
        is.null(rv$bmd),
        "not uploaded",
        nrow(rv$bmd)
      ),
      "\n"
    )

    cat(
      "CTD rows:",
      ifelse(
        is.null(rv$ctd),
        "not uploaded",
        nrow(rv$ctd)
      ),
      "\n\n"
    )

    cat(
      "drugfindR installed:",
      requireNamespace(
        "drugfindR",
        quietly = TRUE
      ),
      "\n"
    )

    cat(
      "clusterProfiler installed:",
      requireNamespace(
        "clusterProfiler",
        quietly = TRUE
      ),
      "\n"
    )

    cat(
      "enrichplot installed:",
      requireNamespace(
        "enrichplot",
        quietly = TRUE
      ),
      "\n\n"
    )

    if (!is.null(rv$deg)) {
      cat("DESeq2 columns:\n")
      print(names(rv$deg))
      cat("\n")
    }

    if (!is.null(rv$bmd)) {
      cat("BMDExpress3 columns:\n")
      print(names(rv$bmd))
      cat("\n")
    }

    if (!is.null(rv$ctd)) {
      cat("CTD columns:\n")
      print(names(rv$ctd))
      cat("\n")
    }

    if (!is.null(rv$ctd_records)) {
      cat(
        "Parsed CTD records:",
        nrow(rv$ctd_records),
        "\n"
      )

      cat(
        "Unique CTD chemicals:",
        dplyr::n_distinct(
          rv$ctd_records$chemical
        ),
        "\n"
      )

      cat(
        "Unique CTD genes:",
        dplyr::n_distinct(
          rv$ctd_records$target
        ),
        "\n"
      )
    }
  })

  # ----------------------------------------------------------
  # Signature
  # ----------------------------------------------------------

  observeEvent(input$build_signature, {
    req(rv$bmd)
    req(rv$deg)

    tryCatch(
      {
        rv$signature <- build_ranked_signature(
          bmd_df = rv$bmd,
          deg_df = rv$deg,
          fdr_cutoff = input$fdr_cutoff,
          p_cutoff = input$p_cutoff,
          min_abs_logfc = input$min_abs_logfc,
          max_genes = input$max_genes
        )

        if (nrow(rv$signature) == 0) {
          stop(
            "No genes passed the BMD and DESeq2 intersection filters."
          )
        }

        showNotification(
          paste(
            "Signature built:",
            nrow(rv$signature),
            "genes."
          ),
          type = "message"
        )
      },
      error = function(e) {
        showNotification(
          paste("Signature error:", e$message),
          type = "error",
          duration = 12
        )
      }
    )
  })

  output$signature_summary <- renderPrint({
    req(rv$signature)

    cat(
      "Signature genes:",
      nrow(rv$signature),
      "\n"
    )

    cat(
      "Upregulated:",
      sum(rv$signature$direction == "up"),
      "\n"
    )

    cat(
      "Downregulated:",
      sum(rv$signature$direction == "down"),
      "\n\n"
    )

    cat("Selected columns:\n")
    print(
      attr(
        rv$signature,
        "selected_columns"
      )
    )

    cat("\nDiagnostic counts:\n")
    print(
      attr(
        rv$signature,
        "diagnostic_counts"
      )
    )
  })

  output$signature_plot <- renderPlotly({
    req(rv$signature)

    p <- ggplot2::ggplot(
      rv$signature,
      ggplot2::aes(
        x = logFC,
        y = -log10(pvalue),
        color = direction,
        text = paste0(
          "Gene: ",
          gene,
          "<br>BMD: ",
          signif(BMD, 4),
          "<br>log2FC: ",
          signif(logFC, 4),
          "<br>p-value: ",
          signif(pvalue, 4),
          "<br>FDR: ",
          signif(FDR, 4)
        )
      )
    ) +
      ggplot2::geom_point(alpha = 0.8) +
      ggplot2::theme_bw() +
      ggplot2::labs(
        x = "DESeq2 log2FoldChange",
        y = "-log10(DESeq2 p-value)",
        title = "BMD-filtered DESeq2 signature"
      )

    plotly::ggplotly(
      p,
      tooltip = "text"
    )
  })

  output$signature_table <- renderDT({
    req(rv$signature)

    DT::datatable(
      rv$signature,
      options = list(
        pageLength = 15,
        scrollX = TRUE
      ),
      rownames = FALSE
    )
  })

  # ----------------------------------------------------------
  # Connectivity
  # ----------------------------------------------------------

  observeEvent(input$run_connectivity, {
    req(rv$signature)

    tryCatch(
      {
        filter_threshold <-
          input$drugfindr_filter_threshold

        if (
          is.null(filter_threshold) ||
            is.na(filter_threshold) ||
            filter_threshold <= 0
        ) {
          filter_threshold <- NULL
        }

        cell_line <- input$drugfindr_cell_line

        if (
          is.null(cell_line) ||
            cell_line == ""
        ) {
          cell_line <- NULL
        }

        rv$connectivity <- run_drugfindr_connectivity(
          signature_df = rv$signature,
          top_n_up = input$top_n_up,
          top_n_down = input$top_n_down,
          ilincs_library = input$drugfindr_library,
          filter_prop = input$drugfindr_filter_prop,
          filter_threshold = filter_threshold,
          similarity_threshold = input$drugfindr_similarity_threshold,
          run_consensus = input$drugfindr_run_consensus,
          consensus_cutoff = input$drugfindr_consensus_cutoff,
          consensus_cell_line = cell_line,
          paired = input$drugfindr_paired
        )

        backend_fn <- attr(
          rv$connectivity,
          "backend_function"
        )

        input_n <- attr(
          rv$connectivity,
          "drugfindr_input_n"
        )

        input_up <- attr(
          rv$connectivity,
          "drugfindr_input_up"
        )

        input_down <- attr(
          rv$connectivity,
          "drugfindr_input_down"
        )

        rv$connectivity_log <- paste(
          rv$connectivity_log,
          "\nConnectivity mapping completed.",
          "\nFunction:",
          ifelse(
            is.null(backend_fn),
            "unknown",
            backend_fn
          ),
          "\nInput genes:",
          input_n,
          "\nUp genes:",
          input_up,
          "\nDown genes:",
          input_down,
          "\nPositive connections retained:",
          nrow(rv$connectivity),
          "\nSimilarity range:",
          paste0(
            signif(
              min(
                rv$connectivity$similarity,
                na.rm = TRUE
              ),
              4
            ),
            " to ",
            signif(
              max(
                rv$connectivity$similarity,
                na.rm = TRUE
              ),
              4
            )
          ),
          "\n"
        )

        showNotification(
          paste(
            "Connectivity completed:",
            nrow(rv$connectivity),
            "positive hits retained."
          ),
          type = "message"
        )
      },
      error = function(e) {
        rv$connectivity_log <- paste(
          rv$connectivity_log,
          "\nConnectivity error:",
          e$message,
          "\n"
        )

        showNotification(
          paste("Connectivity error:", e$message),
          type = "error",
          duration = 12
        )
      }
    )
  })

  observeEvent(input$connectivity_upload, {
    tryCatch(
      {
        uploaded <- safe_read_csv(
          input$connectivity_upload$datapath
        )

        n_before <- nrow(uploaded)

        rv$connectivity <-
          filter_positive_connectivity(
            uploaded
          )

        if (nrow(rv$connectivity) == 0) {
          stop(
            "No positive similarity results were present."
          )
        }

        rv$connectivity_log <- paste(
          rv$connectivity_log,
          "\nExternal connectivity uploaded.",
          "\nRows before filtering:",
          n_before,
          "\nPositive rows retained:",
          nrow(rv$connectivity),
          "\n"
        )

        showNotification(
          "External connectivity results uploaded.",
          type = "message"
        )
      },
      error = function(e) {
        showNotification(
          paste(
            "Connectivity upload error:",
            e$message
          ),
          type = "error",
          duration = 12
        )
      }
    )
  })

  output$connectivity_status <- renderPrint({
    cat(rv$connectivity_log)
  })

  output$connectivity_table <- renderDT({
    req(rv$connectivity)

    positive <- filter_positive_connectivity(
      rv$connectivity
    )

    validate(
      need(
        nrow(positive) > 0,
        "No positive connectivity results."
      )
    )

    display_table <- positive |>
      dplyr::select(
        target,
        similarity,
        dplyr::everything()
      )

    DT::datatable(
      display_table,
      options = list(
        pageLength = 15,
        scrollX = TRUE,
        order = list(
          list(1, "desc")
        )
      ),
      rownames = FALSE
    ) |>
      DT::formatRound(
        "similarity",
        digits = 4
      )
  })

  output$connectivity_plot <- renderPlotly({
    req(rv$connectivity)

    p <- make_connectivity_plot(
      conn_df = rv$connectivity,
      top_n = input$connectivity_plot_n
    )

    plotly::ggplotly(
      p,
      tooltip = "text"
    )
  })

  # ----------------------------------------------------------
  # Pathways
  # ----------------------------------------------------------

  observeEvent(input$run_pathway, {
    req(rv$signature)
    req(rv$deg)

    tryCatch(
      {
        go_ontology <- if (is.null(input$go_ontology)) {
          "BP"
        } else {
          input$go_ontology
        }

        msig_category <- if (is.null(input$msig_category)) {
          "H"
        } else {
          input$msig_category
        }

        msig_subcategory <- if (is.null(input$msig_subcategory)) {
          ""
        } else {
          input$msig_subcategory
        }

        rv$pathway_obj <-
          run_clusterprofiler_enrichment(
            signature_df = rv$signature,
            deg_df = rv$deg,
            pathway_database = input$pathway_database,
            go_ontology = go_ontology,
            msig_category = msig_category,
            msig_subcategory = msig_subcategory,
            significance_measure = input$pathway_significance,
            significance_cutoff = input$pathway_significance_cutoff,
            use_direction = input$pathway_direction
          )

        rv$pathway <- enrich_result_to_table(
          rv$pathway_obj
        )

        diagnostics <- attr(
          rv$pathway_obj,
          "pathway_diagnostics"
        )

        rv$pathway_log <- paste(
          rv$pathway_log,
          "\nPathway enrichment completed.",
          "\nDatabase:",
          input$pathway_database,
          "\nDirection:",
          input$pathway_direction,
          "\nSignificance measure:",
          input$pathway_significance,
          "\nSignificance cutoff:",
          input$pathway_significance_cutoff,
          "\nInput genes:",
          diagnostics$input_genes,
          "\nDESeq2 universe genes:",
          diagnostics$universe_genes,
          "\nMapped query genes:",
          diagnostics$mapped_query_entrez,
          "\nMapping rate:",
          diagnostics$mapping_rate,
          "\nTerms before filtering:",
          diagnostics$unfiltered_terms,
          "\nTerms retained:",
          diagnostics$filtered_terms,
          "\n"
        )

        showNotification(
          paste(
            "Pathway enrichment completed:",
            nrow(rv$pathway),
            "terms retained."
          ),
          type = "message"
        )
      },
      error = function(e) {
        rv$pathway_log <- paste(
          rv$pathway_log,
          "\nPathway error:",
          e$message,
          "\n"
        )

        showNotification(
          paste("Pathway error:", e$message),
          type = "error",
          duration = 12
        )
      }
    )
  })

  output$pathway_status <- renderPrint({
    cat(rv$pathway_log)
  })

  output$pathway_dotplot <- renderPlot({
    req(rv$pathway_obj)

    validate(
      need(
        requireNamespace(
          "enrichplot",
          quietly = TRUE
        ),
        "Package 'enrichplot' is required."
      ),

      need(
        nrow(rv$pathway) > 0,
        "No retained pathways are available to plot."
      )
    )

    enrichplot::dotplot(
      rv$pathway_obj,
      showCategory = input$dotplot_n
    ) +
      ggplot2::ggtitle(
        "Pathway enrichment"
      )
  })

  output$pathway_table <- renderDT({
    req(rv$pathway)

    DT::datatable(
      rv$pathway,
      options = list(
        pageLength = 15,
        scrollX = TRUE
      ),
      rownames = FALSE
    )
  })

  # ----------------------------------------------------------
  # Target extraction
  # ----------------------------------------------------------

  observeEvent(input$extract_targets, {
    tryCatch(
      {
        req(rv$connectivity)
        req(rv$ctd_records)

        rv$connectivity_compounds <-
          extract_connectivity_compounds(
            rv$connectivity
          )

        rv$pathway_targets <-
          extract_pathway_targets(
            rv$pathway
          )

        rv$conn_targets <-
          map_connectivity_compounds_to_ctd(
            connectivity_compounds = rv$connectivity_compounds,

            ctd_records = rv$ctd_records
          )

        if (nrow(rv$conn_targets) > 0) {
          matched_compounds <- unique(
            rv$conn_targets$perturbagen
          )

          matched_keys <-
            rv$connectivity_compounds |>
            dplyr::filter(
              perturbagen %in%
                matched_compounds
            ) |>
            dplyr::pull(
              perturbagen_key
            ) |>
            unique()

          rv$ctd_targets <- rv$ctd_records |>
            dplyr::filter(
              chemical_key %in%
                matched_keys
            )
        } else {
          rv$ctd_targets <-
            tibble::tibble()
        }

        rv$target_log <- paste0(
          "Positive connectivity records: ",
          nrow(rv$connectivity_compounds),
          "\nUnique positive connectivity targets: ",
          dplyr::n_distinct(
            rv$connectivity_compounds$perturbagen
          ),
          "\nConnectivity targets matched to CTD: ",
          ifelse(
            nrow(rv$conn_targets) > 0,
            dplyr::n_distinct(
              rv$conn_targets$perturbagen
            ),
            0
          ),
          "\nConnectivity-derived CTD target records: ",
          nrow(rv$conn_targets),
          "\nUnique connectivity-supported genes: ",
          ifelse(
            nrow(rv$conn_targets) > 0,
            dplyr::n_distinct(
              rv$conn_targets$target
            ),
            0
          ),
          "\nPathway target records: ",
          nrow(rv$pathway_targets),
          "\nUnique pathway genes: ",
          ifelse(
            nrow(rv$pathway_targets) > 0,
            dplyr::n_distinct(
              rv$pathway_targets$target
            ),
            0
          ),
          "\nMatched CTD records: ",
          nrow(rv$ctd_targets),
          "\nTotal uploaded CTD records: ",
          nrow(rv$ctd_records)
        )

        showNotification(
          "Targets extracted.",
          type = "message"
        )
      },
      error = function(e) {
        rv$target_log <- paste(
          "Target extraction error:",
          e$message
        )

        showNotification(
          paste(
            "Target extraction error:",
            e$message
          ),
          type = "error",
          duration = 12
        )
      }
    )
  })

  output$target_summary <- renderPrint({
    cat(rv$target_log)

    if (
      !is.null(rv$conn_targets) &&
        nrow(rv$conn_targets) == 0
    ) {
      cat(
        "\n\nNo normalized connectivity target names matched ",
        "CTD chemical names. A chemical synonym or identifier ",
        "mapping table may be required."
      )
    }
  })

  output$conn_targets_table <- renderDT({
    req(rv$conn_targets)

    DT::datatable(
      rv$conn_targets,
      options = list(
        pageLength = 10,
        scrollX = TRUE
      ),
      rownames = FALSE
    )
  })

  output$pathway_targets_table <- renderDT({
    req(rv$pathway_targets)

    DT::datatable(
      rv$pathway_targets,
      options = list(
        pageLength = 10,
        scrollX = TRUE
      ),
      rownames = FALSE
    )
  })

  output$ctd_targets_table <- renderDT({
    req(rv$ctd_targets)

    DT::datatable(
      rv$ctd_targets,
      options = list(
        pageLength = 10,
        scrollX = TRUE
      ),
      rownames = FALSE
    )
  })

  # ----------------------------------------------------------
  # Scoring
  # ----------------------------------------------------------

  observeEvent(input$score_targets, {
    req(rv$signature)

    weight_sum <-
      input$w_connectivity +
      input$w_pathway +
      input$w_ctd +
      input$w_transcriptomic

    if (weight_sum <= 0) {
      showNotification(
        "At least one weight must be greater than zero.",
        type = "error"
      )

      return()
    }

    rv$scored_targets <- score_targets(
      signature_df = rv$signature,

      connectivity_targets = if (is.null(rv$conn_targets)) {
        tibble::tibble()
      } else {
        rv$conn_targets
      },

      pathway_targets = if (is.null(rv$pathway_targets)) {
        tibble::tibble()
      } else {
        rv$pathway_targets
      },

      ctd_targets = if (is.null(rv$ctd_targets)) {
        tibble::tibble()
      } else {
        rv$ctd_targets
      },

      w_connectivity = input$w_connectivity /
        weight_sum,

      w_pathway = input$w_pathway /
        weight_sum,

      w_ctd = input$w_ctd /
        weight_sum,

      w_transcriptomic = input$w_transcriptomic /
        weight_sum
    )

    showNotification(
      "Targets scored.",
      type = "message"
    )
  })
# ============================================================
# Ranked-target result formatting
# ============================================================

format_ranked_target_results <- function(scored_targets) {
  if (
    is.null(scored_targets) ||
      nrow(scored_targets) == 0
  ) {
    return(tibble::tibble())
  }

  # Desired leading column order. any_of() safely skips a
  # column if it is unavailable in a particular analysis.
  preferred_columns <- c(
    "target",
    "final_score",
    "BMD",
    "logFC",
    "FDR",
    "direction",
    "n_connectivity_hits",
    "best_abs_connectivity"
  )

  result <- scored_targets |>
    dplyr::select(
      dplyr::any_of(preferred_columns),
      dplyr::everything()
    )

  # Rename selected output columns for display and download.
  rename_map <- c(
    target = "Target",
    final_score = "Final_Score",
    n_connectivity_hits = "N_connectivity_hits"
  )

  for (old_name in names(rename_map)) {
    new_name <- unname(rename_map[[old_name]])

    if (old_name %in% names(result)) {
      names(result)[names(result) == old_name] <- new_name
    }
  }

  result
}
  output$target_score_plot <- renderPlotly({
    req(rv$scored_targets)

    top_targets <- rv$scored_targets |>
      dplyr::slice_head(n = 25) |>
      dplyr::mutate(
        target = reorder(
          target,
          final_score
        )
      )

    p <- ggplot2::ggplot(
      top_targets,
      ggplot2::aes(
        x = target,
        y = final_score,
        text = paste0(
          "Target: ",
          target,
          "<br>Final score: ",
          signif(final_score, 4),
          "<br>Connectivity: ",
          signif(connectivity_component, 4),
          "<br>Pathway: ",
          signif(pathway_component, 4),
          "<br>CTD: ",
          signif(ctd_component, 4),
          "<br>Transcriptomic: ",
          signif(
            transcriptomic_component,
            4
          )
        )
      )
    ) +
      ggplot2::geom_col(
        fill = "#2C7FB8"
      ) +
      ggplot2::coord_flip() +
      ggplot2::theme_bw() +
      ggplot2::labs(
        x = "Target",
        y = "Weight-of-evidence score",
        title = "Top scored targets"
      )

    plotly::ggplotly(
      p,
      tooltip = "text"
    )
  })

output$scored_targets_table <- renderDT({
  req(rv$scored_targets)

  display_table <- format_ranked_target_results(
    rv$scored_targets
  )

  validate(
    need(
      nrow(display_table) > 0,
      "No ranked target results are available."
    )
  )

  numeric_columns <- intersect(
    c(
      "Final_Score",
      "BMD",
      "logFC",
      "FDR",
      "best_abs_connectivity",
      "connectivity_component",
      "pathway_component",
      "ctd_component",
      "transcriptomic_component",
      "raw_connectivity_component",
      "raw_pathway_component",
      "raw_ctd_component",
      "raw_transcriptomic_component"
    ),
    names(display_table)
  )

  result_table <- DT::datatable(
    display_table,
    rownames = FALSE,
    filter = "top",
    options = list(
      pageLength = 20,
      scrollX = TRUE,

      # JavaScript column positions are zero-based.
      # Final_Score is the second column, so its index is 1.
      order = list(
        list(1, "desc")
      ),

      columnDefs = list(
        list(
          className = "dt-nowrap",
          targets = "_all"
        )
      )
    )
  )

  if (length(numeric_columns) > 0) {
    result_table <- DT::formatRound(
      result_table,
      columns = numeric_columns,
      digits = 4
    )
  }

  if ("N_connectivity_hits" %in% names(display_table)) {
    result_table <- DT::formatRound(
      result_table,
      columns = "N_connectivity_hits",
      digits = 0
    )
  }

  result_table
})

  # ----------------------------------------------------------
  # Downloads
  # ----------------------------------------------------------

  output$download_ranked_for_connectivity <-
    downloadHandler(
      filename = function() {
        "ranked_signature_for_connectivity.csv"
      },

      content = function(file) {
        req(rv$signature)

        connectivity_input <-
          prepare_connectivity_input(
            rv$signature,
            top_n_up = input$top_n_up,
            top_n_down = input$top_n_down
          )

        readr::write_csv(
          connectivity_input$ranked_signature,
          file
        )
      }
    )

  output$download_up_genes <-
    downloadHandler(
      filename = function() {
        "up_genes.txt"
      },

      content = function(file) {
        req(rv$signature)

        connectivity_input <-
          prepare_connectivity_input(
            rv$signature,
            top_n_up = input$top_n_up,
            top_n_down = input$top_n_down
          )

        writeLines(
          connectivity_input$up_genes,
          file
        )
      }
    )

  output$download_down_genes <-
    downloadHandler(
      filename = function() {
        "down_genes.txt"
      },

      content = function(file) {
        req(rv$signature)

        connectivity_input <-
          prepare_connectivity_input(
            rv$signature,
            top_n_up = input$top_n_up,
            top_n_down = input$top_n_down
          )

        writeLines(
          connectivity_input$down_genes,
          file
        )
      }
    )

  output$download_signature <-
    downloadHandler(
      filename = function() {
        "bmd_filtered_deseq2_signature.csv"
      },

      content = function(file) {
        req(rv$signature)

        readr::write_csv(
          rv$signature,
          file
        )
      }
    )

  output$download_connectivity <-
    downloadHandler(
      filename = function() {
        "positive_connectivity_results.csv"
      },

      content = function(file) {
        req(rv$connectivity)

        readr::write_csv(
          filter_positive_connectivity(
            rv$connectivity
          ),
          file
        )
      }
    )

  output$download_pathway <-
    downloadHandler(
      filename = function() {
        "clusterprofiler_pathway_results.csv"
      },

      content = function(file) {
        req(rv$pathway)

        readr::write_csv(
          rv$pathway,
          file
        )
      }
    )

  output$download_conn_targets <-
    downloadHandler(
      filename = function() {
        "connectivity_ctd_targets.csv"
      },

      content = function(file) {
        req(rv$conn_targets)

        readr::write_csv(
          rv$conn_targets,
          file
        )
      }
    )

  output$download_pathway_targets <-
    downloadHandler(
      filename = function() {
        "pathway_targets.csv"
      },

      content = function(file) {
        req(rv$pathway_targets)

        readr::write_csv(
          rv$pathway_targets,
          file
        )
      }
    )

  output$download_ctd_targets <-
    downloadHandler(
      filename = function() {
        "matched_ctd_evidence.csv"
      },

      content = function(file) {
        req(rv$ctd_targets)

        readr::write_csv(
          rv$ctd_targets,
          file
        )
      }
    )

  output$download_scored_targets <-
    downloadHandler(
      filename = function() {
        "scored_targets.csv"
      },

      content = function(file) {
        req(rv$scored_targets)

        ranked_target_results <-
          format_ranked_target_results(
            rv$scored_targets
          )

        readr::write_csv(
          ranked_target_results,
          file
        )
      }
    )
}

# ============================================================
# Run app
# ============================================================

shinyApp(ui, server)
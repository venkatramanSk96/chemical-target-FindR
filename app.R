# BMDExpress3 + DESeq2 -> drugfindR -> clusterProfiler -> CTD Shiny App
# Version: 0.7.0
# Date: 2026-10-20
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
  library(readxl)
  library(dplyr)
  library(tidyr)
  library(stringr)
  library(ggplot2)
  library(plotly)
  library(purrr)
  library(tibble)
})
source("R/progress_helpers.R", local = TRUE)
source("R/batch_runner.R", local = TRUE)
source("R/input_workbooks.R", local = TRUE)
source("R/comparative_analysis.R", local = TRUE)
source("R/comparative_plots.R", local = TRUE)
source("R/scoring_helpers.R", local = TRUE)
source("R/pathway_groups.R", local = TRUE)
source("R/chemical_identity.R", local = TRUE)
source("R/project_persistence.R", local = TRUE)

prepare_comparative_connectivity_matrix <- local({
  matrix_builder <- connectivity_matrix
  function(connectivity_long, top_n_common, similarity_cutoff, missing_as) {
    result <- matrix_builder(
      connectivity_long = connectivity_long,
      min_shared_chemicals = 2,
      similarity_cutoff = similarity_cutoff,
      missing_as = missing_as
    )
    if (ncol(result) == 0) {
      return(matrix_builder(
        connectivity_long = connectivity_long,
        top_n_global = 20,
        similarity_cutoff = similarity_cutoff,
        missing_as = missing_as
      ))
    }
    strengths <- apply(result, 2, max, na.rm = TRUE)
    columns <- order(-strengths, colnames(result))
    result[, utils::head(columns, top_n_common), drop = FALSE]
  }
})

# source("R/final_scoring.R")
# source("R/reproducibility.R")
# source("R/reporting.R")

APP_VERSION <- "0.7.0"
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
source("R/gene_harmonization.R", local = TRUE)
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
build_deseq2_only_signature <- function(
  deg_df,
  deg_fdr_cutoff = 0.05,
  min_abs_logfc = 0,
  max_genes = 500
) {
  deg <- normalize_deseq2_deg(deg_df)

  sig <- deg |>
    dplyr::transmute(
      gene = as.character(gene),
      BMD = NA_real_,
      BMDL = NA_real_,
      BMDU = NA_real_,
      logFC = as.numeric(deg_logFC),
      pvalue = as.numeric(deg_pvalue),
      FDR = as.numeric(deg_FDR),
      bmd_pvalue = NA_real_,
      bmd_FDR = NA_real_,
      best_model = NA_character_,
      model_fit_pvalue = NA_real_
    ) |>
    dplyr::filter(
      !is.na(gene),
      gene != "",
      !is.na(logFC),
      !is.na(pvalue),
      !is.na(FDR),
      FDR <= deg_fdr_cutoff,
      abs(logFC) >= min_abs_logfc
    ) |>
    dplyr::mutate(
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
      "deseq2_total_rows",
      "deseq2_pass_fdr_filter",
      "deseq2_pass_logfc_filter",
      "final_signature_genes",
      "final_up_genes",
      "final_down_genes"
    ),
    n = c(
      nrow(deg),
      sum(deg$deg_FDR <= deg_fdr_cutoff, na.rm = TRUE),
      sum(
        deg$deg_FDR <= deg_fdr_cutoff &
          abs(deg$deg_logFC) >= min_abs_logfc,
        na.rm = TRUE
      ),
      nrow(sig),
      sum(sig$direction == "up"),
      sum(sig$direction == "down")
    )
  )

  attr(sig, "diagnostic_counts") <- diagnostic_counts

  attr(sig, "selected_columns") <- list(
    signature_mode = "DESeq2-only",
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

  try_step <- function(expr, label, retries = 2L) {
    env <- parent.frame()

    for (attempt in seq_len(retries + 1L)) {
      failure <- NULL

      value <- tryCatch(
        eval(expr, envir = env),
        error = function(e) {
          failure <<- e$message
          NULL
        }
      )

      if (is.null(failure)) {
        return(value)
      }

      # Transient iLINCS server errors (HTTP 5xx) are retried with backoff.
      transient <- grepl("Status 5[0-9]{2}", failure)

      if (transient && attempt <= retries) {
        attempted <<- c(
          attempted,
          paste0(
            label, " attempt ", attempt,
            " failed (transient server error); retrying."
          )
        )
        Sys.sleep(3 * attempt)
        next
      }

      attempted <<- c(attempted, paste0(label, " failed: ", failure))
      return(NULL)
    }

    NULL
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

        # Installed drugfindR accepts only a data frame; the list-based
        # duplicate workaround is valid only for list-accepting versions.
        if (
          is.null(result) &&
            isTRUE(try_single_query_workaround) &&
            !inherits(filtered_signature, c("data.frame", "DFrame"))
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

  out$connectivity_backend <- rep("drugfindR", nrow(out))
  out$ilincs_library <- rep(ilincs_library, nrow(out))

  # Only positive similarity results are retained.
  out <- filter_positive_connectivity(out)

  if (nrow(out) == 0) {
    warning(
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
    error = function(e) stop("Unable to read pathway enrichment results: ", conditionMessage(e))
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
  pathway_id_col <- find_first_col(df, c("id", "pathway_id", "term_id"))
  pathway_namespace_col <- find_first_col(df, c("pathway_namespace", "database", "source"))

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

      pathway_id = if (!is.na(pathway_id_col)) {
        as.character(.data[[pathway_id_col]])
      } else {
        pathway_name
      },
      pathway_namespace = if (!is.na(pathway_namespace_col)) {
        as.character(.data[[pathway_namespace_col]])
      } else {
        NA_character_
      },
      pathway_group_id = if ("pathway_group_id" %in% names(df)) as.character(.data$pathway_group_id) else NA_character_,
      pathway_group_status = if ("pathway_group_status" %in% names(df)) as.character(.data$pathway_group_status) else NA_character_,
      pathway_group_reference = if ("pathway_group_reference" %in% names(df)) as.character(.data$pathway_group_reference) else NA_character_,

      pathway_fdr = if (!is.na(fdr_col)) {
        parse_pathway_probability(.data[[fdr_col]])
      } else {
        NA_real_
      },

      pathway_pvalue = if (!is.na(p_col)) {
        parse_pathway_probability(.data[[p_col]])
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
      pathway_id,
      pathway_namespace,
      pathway_group_id,
      pathway_group_status,
      pathway_group_reference,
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
  cas_col <- find_first_col(df, c("cas", "casrn", "cas_rn", "cas_number"))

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
    cas = if (!is.na(cas_col)) as.character(df[[cas_col]]) else NA_character_,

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
  w_connectivity = 0.25,
  w_pathway = 0.25,
  w_ctd = 0.25,
  w_transcriptomic = 0.25,
  available = c(connectivity = TRUE, pathway = TRUE, ctd = TRUE, transcriptomic = TRUE)
) {
  weights <- effective_scoring_weights(
    c(connectivity = w_connectivity, pathway = w_pathway,
      ctd = w_ctd, transcriptomic = w_transcriptomic), available
  )
  if (!available[["connectivity"]]) connectivity_targets <- tibble::tibble()
  if (!available[["pathway"]]) pathway_targets <- tibble::tibble()
  if (!available[["ctd"]]) ctd_targets <- tibble::tibble()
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

  conn_score <- summarize_connectivity_evidence(connectivity_targets)
  pathway_score <- summarize_pathway_evidence(pathway_targets)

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
    if (!"match_provenance" %in% names(tmp)) tmp$match_provenance <- NA_character_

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
        ctd_match_provenance = paste(unique(stats::na.omit(match_provenance)), collapse = "; "),

        .groups = "drop"
      )
  } else {
    ctd_score <- tibble::tibble(
      target = character(),
      n_ctd_records = integer(),
      n_ctd_chemicals = integer(),
      ctd_reference_count = numeric(),
      raw_ctd_component = numeric(),
      ctd_chemicals = character(),
      ctd_match_provenance = character()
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
      BMD = if (all(is.na(BMD))) {
        NA_real_
      } else {
        min(BMD, na.rm = TRUE)
      },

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

      n_connectivity_hits = tidyr::replace_na(n_connectivity_hits, 0L),
      n_enriched_pathways = tidyr::replace_na(n_enriched_pathways, 0L),
      n_unscored_pathways = tidyr::replace_na(n_unscored_pathways, 0L),
      n_pathway_groups = tidyr::replace_na(n_pathway_groups, 0L),
      legacy_raw_pathway_component = tidyr::replace_na(legacy_raw_pathway_component, 0),
      n_ctd_records = tidyr::replace_na(n_ctd_records, 0L),
      n_ctd_chemicals = tidyr::replace_na(n_ctd_chemicals, 0L),
      ctd_reference_count = tidyr::replace_na(ctd_reference_count, 0),
      connectivity_component = log_scale_component(raw_connectivity_component),

      pathway_component = log_scale_component(raw_pathway_component),

      ctd_component = log_scale_component(raw_ctd_component),

      transcriptomic_component = norm01(
        raw_transcriptomic_component
      ),

      effective_weight_connectivity = unname(weights["connectivity"]),
      effective_weight_pathway = unname(weights["pathway"]),
      effective_weight_ctd = unname(weights["ctd"]),
      effective_weight_transcriptomic = unname(weights["transcriptomic"]),
      available_connectivity = unname(available["connectivity"]),
      available_pathway = unname(available["pathway"]),
      available_ctd = unname(available["ctd"]),
      available_transcriptomic = unname(available["transcriptomic"]),
      final_score = effective_weight_connectivity *
        connectivity_component +
        effective_weight_pathway *
          pathway_component +
        effective_weight_ctd *
          ctd_component +
        effective_weight_transcriptomic *
          transcriptomic_component
    ) |>
    dplyr::arrange(
      dplyr::desc(final_score)
    )
}

CTD_REFERENCE_PATH <- file.path(
  "data",
  "ctd",
  "ctd_chemical_gene_reference.rds"
)

ctd_perturbagen_reference <- if (file.exists(CTD_REFERENCE_PATH)) {
  readRDS(CTD_REFERENCE_PATH) |>
    dplyr::transmute(
      target = normalize_gene_symbol(target),
      source = "CTD local perturbagen chemical-gene reference",
      chemical = as.character(chemical),
      chemical_key = as.character(chemical_key),
      chemical_id = as.character(chemical_id),
      interaction = as.character(interaction),
      interaction_actions = as.character(interaction_actions),
      organism = as.character(organism),
      pubmed_ids = as.character(pubmed_ids),
      reference_count = as.numeric(reference_count),
      curated_flag = TRUE
    )
} else {
  tibble::tibble(
    target = character(),
    source = character(),
    chemical = character(),
    chemical_key = character(),
    chemical_id = character(),
    interaction = character(),
    interaction_actions = character(),
    organism = character(),
    pubmed_ids = character(),
    reference_count = numeric(),
    curated_flag = logical()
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
        "Home",
        tabName = "home",
        icon = icon("house")
      ),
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
        "Comparative Analysis",
        tabName = "comparative",
        icon = icon("chart-column")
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
    ),

    hr(),

    selectInput(
      "display_chemical_key",
      "Display stored result",
      choices = character()
    ),

    helpText(
      "Choose a stored chemical result to display in the analysis tabs. ",
      "Results may be partial until all stages have been completed."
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
        tabName = "home",
        fluidRow(
          box(
            width = 12,
            title = "Chemical-Target FindR",
            status = "primary",
            solidHeader = TRUE,

            h3(
              "Integrated Multi-Chemical Toxicogenomics Target Prioritization"
            ),

            p(
              "Chemical-Target FindR integrates BMDExpress3 dose-response evidence, ",
              "DESeq2 differential expression, connectivity mapping, pathway enrichment, ",
              "and optional CTD chemical-gene evidence to prioritize candidate targets."
            ),

            tags$ul(
              tags$li(
                "Upload and align multi-chemical DESeq2, BMDExpress3, and optional CTD workbooks."
              ),
              tags$li(
                "Build BMD-filtered transcriptomic signatures."
              ),
              tags$li(
                "Run connectivity mapping, pathway enrichment, target extraction, and scoring."
              ),
              tags$li(
                "Compare scored target profiles across multiple chemicals."
              )
            ),

            hr(),

            tags$h4("Workflow overview"),

            tags$div(
              style = paste(
                "width: 100%;",
                "overflow-x: auto;",
                "padding: 15px;",
                "border: 1px solid #d2d6de;",
                "background-color: #ffffff;",
                "display: flex;",
                "justify-content: center;"
              ),

              tags$img(
                src = "Chemical TargetFindR info.png",
                alt = "Chemical-Target FindR workflow infographic",
                style = paste(
                  "display: block;",
                  "width: auto;",
                  "max-width: 100%;",
                  "height: auto;",
                  "max-height: 1000px;"
                )
              )
            ),

            br(),

            tags$div(
              style = "text-align: center;",

              tags$a(
                href = "Chemical TargetFindR info.png",
                target = "_blank",
                class = "btn btn-primary",
                icon("image"),
                "Open workflow infographic in a new tab"
              ),

              tags$span(" "),

              tags$a(
                href = "Chemical TargetFindR info.png",
                download = "Chemical TargetFindR info.png",
                class = "btn btn-default",
                icon("download"),
                "Download workflow infographic"
              )
            )
          )
        ),

        fluidRow(
          box(
            width = 12,
            title = "Recommended workflow",
            status = "info",
            solidHeader = TRUE,

            tags$ol(
              tags$li(
                "Upload DESeq2, BMDExpress3, and optional CTD evidence."
              ),
              tags$li(
                "Review chemical-sheet alignment and select chemicals."
              ),
              tags$li(
                "Build BMD-filtered signatures."
              ),
              tags$li(
                "Run connectivity mapping and pathway enrichment."
              ),
              tags$li(
                "Extract targets and score target evidence."
              ),
              tags$li(
                "Use Comparative Analysis for multi-chemical interpretation."
              )
            ),

            p(
              tags$strong("Research-use disclaimer: "),
              "Results prioritize hypotheses and do not establish causal target validity."
            )
          )
        )
      ),
      tabItem(
        tabName = "upload",

        fluidRow(box(
          width = 12, title = "Analysis project", status = "primary", solidHeader = TRUE,
          downloadButton("save_project", "Save project"),
          fileInput("project_file", "Project file", accept = c(".gz", ".json")),
          actionButton("load_project", "Load project..."),
          div(id = "project_operation_status", role = "status", `aria-live` = "polite",
              "No project operation running."),
          div(id = "project_operation_progress", class = "progress", style = "display:none;",
              div(class = "progress-bar progress-bar-striped active", role = "progressbar",
                  `aria-label` = "Project operation in progress", style = "width:100%;")),
          tags$script(HTML("
            $(function() {
              let projectBusy = false;
              function projectStatus(message, busy) {
                projectBusy = busy;
                $('#project_operation_status').text(message);
                $('#project_operation_progress').toggle(busy);
                $('#save_project, #load_project').attr('aria-disabled', busy ? 'true' : 'false');
                $('#project_file').prop('disabled', busy);
              }
              Shiny.addCustomMessageHandler('projectOperation', function(x) {
                projectStatus(x.message, x.busy);
              });
              document.addEventListener('click', function(e) {
                const button = e.target.closest('#save_project, #load_project, #confirm_project_load');
                if (!button) return;
                if (projectBusy) { e.preventDefault(); e.stopImmediatePropagation(); return; }
                if (button.id === 'save_project')
                  projectStatus('Save: waiting for the server to prepare the file...', true);
                if (button.id === 'confirm_project_load')
                  projectStatus('Load: waiting for the server...', true);
              }, true);
              $(document).on('shiny:disconnected', function() {
                if (projectBusy) projectStatus('Project operation interrupted: connection lost. Check your analysis before retrying.', false);
              });
            });
          ")),
          helpText("Local data-only gzip-compressed JSON (.json.gz) includes parsed inputs, settings and results, not temporary upload files.",
                   "The status shows preparation stages; the browser controls the download after the file is prepared.",
                   "Large projects can take time; other actions wait while the server is busy.",
                   "Save your current project before replacing it. Active jobs must finish first.")
        )),

        fluidRow(
          box(
            width = 12,
            status = "info",
            solidHeader = FALSE,
            p(
              class = "upload-subtitle",
              "Ranked Target Prioritization using BMD Analysis, Connectivity Mapping, ",
              "Pathway Enrichment, Experimental reference evidence weight."
            )
          )
        ),

        fluidRow(
          box(
            width = 6,
            title = "Input files",
            status = "primary",
            solidHeader = TRUE,

            p(paste("Maximum upload size:", MAX_UPLOAD_SIZE_MB, "MB")),

            helpText(
              "CSV, TSV/TXT, XLS, and XLSX are supported. For Excel workbooks, ",
              "each worksheet is treated as one experimental chemical. Worksheet ",
              "names are matched across DESeq2 and BMDExpress3 using normalized keys."
            ),
            textInput(
              "single_chemical_name",
              "Chemical name for single CSV/TSV/TXT inputs",
              value = "",
              placeholder = "For example: Acetaminophen"
            ),

            helpText(
              "Enter this once when uploading single DESeq2, BMDExpress3, and/or CTD ",
              "delimited files for the same chemical. This field is ignored for XLS/XLSX ",
              "workbooks because worksheet names define chemical identities."
            ),
            fileInput(
              "deg_file",
              "DESeq2 results",
              accept = c(
                ".csv",
                ".tsv",
                ".txt",
                ".xls",
                ".xlsx",
                "text/csv",
                "text/tab-separated-values",
                "text/plain",
                "application/vnd.ms-excel",
                "application/vnd.openxmlformats-officedocument.spreadsheetml.sheet"
              )
            ),

            fileInput(
              "bmd_file",
              "Optional BMDExpress3 gene-level results",
              accept = c(
                ".csv",
                ".tsv",
                ".txt",
                ".xls",
                ".xlsx",
                "text/csv",
                "text/tab-separated-values",
                "text/plain",
                "application/vnd.ms-excel",
                "application/vnd.openxmlformats-officedocument.spreadsheetml.sheet"
              )
            ),
            helpText(
              "BMDExpress3 data are optional. If unavailable, use the ",
              "DESeq2-only signature mode on the Signature tab."
            ),
            fileInput(
              "ctd_file",
              "Optional CTD chemical-gene interactions",
              accept = c(
                ".csv",
                ".tsv",
                ".txt",
                ".xls",
                ".xlsx",
                "text/csv",
                "text/tab-separated-values",
                "text/plain",
                "application/vnd.ms-excel",
                "application/vnd.openxmlformats-officedocument.spreadsheetml.sheet"
              )
            )
          ),

          box(
            width = 6,
            title = "Chemical selection",
            status = "primary",
            solidHeader = TRUE,

            radioButtons(
              "chemical_selection_mode",
              "Selection mode",
              choices = c(
                "Selected chemical" = "single",
                "Selected chemicals" = "multiple",
                "All matched chemicals" = "all"
              ),
              selected = "single"
            ),

            conditionalPanel(
              condition = "input.chemical_selection_mode == 'single'",
              selectInput(
                "chemical_single",
                "Matched chemical",
                choices = character()
              )
            ),

            conditionalPanel(
              condition = "input.chemical_selection_mode == 'multiple'",
              selectizeInput(
                "chemicals_multi",
                "Matched chemicals",
                choices = character(),
                multiple = TRUE
              )
            ),

            helpText(
              "Select exactly one matched chemical before building a signature. ",
              "Multi-selection and all-matched selection are stored for later batch-analysis phases."
            ),

            verbatimTextOutput("selected_chemical_status")
          )
        ),

        fluidRow(
          box(
            width = 12,
            title = "Chemical alignment manifest",
            status = "info",
            solidHeader = TRUE,

            helpText(
              "A chemical is ready when either DESeq2 or BMDExpress3 results are present. ",
              "CTD is optional and does not determine signature readiness."
            ),

            DTOutput("alignment_manifest")
          )
        ),
        fluidRow(
          box(
            width = 12,
            title = "Gene ID harmonization",
            status = "warning",
            solidHeader = TRUE,

            helpText(
              "Human data only. Convert your gene IDs to HGNC symbols ",
              "before building signatures. Original IDs are retained."
            ),

            fluidRow(
              column(
                6,
                selectInput(
                  "deg_id_type",
                  "DESeq2 gene identifier",
                  choices = c(
                    "Ensembl gene ID (ENSG)" = "ensembl",
                    "Entrez Gene ID" = "entrez",
                    "HGNC gene symbol" = "symbol",
                    "Gene alias / previous symbol" = "alias"
                  ),
                  selected = "ensembl"
                )
              ),
              column(
                6,
                selectInput(
                  "bmd_id_type",
                  "BMDExpress3 gene identifier",
                  choices = c(
                    "Ensembl gene ID (ENSG)" = "ensembl",
                    "Entrez Gene ID" = "entrez",
                    "HGNC gene symbol" = "symbol",
                    "Gene alias / previous symbol" = "alias"
                  ),
                  selected = "ensembl"
                )
              )
            ),

            actionButton(
              "harmonize_gene_ids",
              "Harmonize gene IDs",
              class = "btn-warning"
            ),
            br(),
            br(),
            verbatimTextOutput("mapping_status"),
            DTOutput("mapping_report"),
            downloadButton("download_mapping_report", "Download mapping report")
          )
        ),
        fluidRow(
          box(
            width = 12,
            title = "Workflow status",
            status = "primary",
            solidHeader = TRUE,

            helpText(
              "This tab is used only to upload, validate, align, and select chemicals. ",
              "Run each analysis stage from its dedicated tab: Signature, Connectivity, ",
              "Pathways, Targets, Scoring, or Comparative Analysis."
            ),

            uiOutput("batch_progress_bar"),

            fluidRow(
              column(
                width = 4,
                verbatimTextOutput("batch_progress_summary")
              ),
              column(
                width = 8,
                verbatimTextOutput("batch_current_status")
              )
            ),

            DTOutput("batch_stage_status_table"),

            br(),

            actionButton(
              "clear_batch_results",
              "Clear stored analysis results"
            ),

            downloadButton(
              "download_run_log",
              "Download run log"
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
            radioButtons(
              "signature_mode",
              "Signature construction mode",
              choices = c(
                "BMD-filtered DESeq2 signature" = "bmd_filtered",
                "DESeq2-only signature" = "deg_only"
              ),
              selected = "bmd_filtered"
            ),

            helpText(
              "BMD-filtered mode requires matched BMDExpress3 data. ",
              "DESeq2-only mode filters genes using DESeq2 FDR and absolute log2FC."
            ),

            conditionalPanel(
              condition = "input.signature_mode == 'bmd_filtered'",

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
              )
            ),

            conditionalPanel(
              condition = "input.signature_mode == 'deg_only'",

              numericInput(
                "deg_fdr_cutoff",
                "DESeq2 adjusted p-value / FDR cutoff",
                value = 0.05,
                min = 0,
                max = 1,
                step = 0.01
              )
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

            helpText(
              "Builds BMD-filtered DESeq2 signatures only. ",
              "Choose chemicals on the Upload tab."
            ),

            actionButton(
              "build_signature",
              "Build signature for selected chemical(s)",
              class = "btn-primary"
            ),

            br(),
            br(),

            actionButton(
              "build_signature_all",
              "Build signatures for all matched chemicals",
              class = "btn-success"
            )
          ),

          box(
            width = 8,
            title = "Signature summary",
            status = "info",
            solidHeader = TRUE,

            verbatimTextOutput("signature_summary"),
            plotlyOutput(
              "signature_plot",
              height = "550px"
            )
          )
        ),

        fluidRow(
          box(
            width = 12,
            title = "DESeq2 signature",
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

            helpText(
              "Runs connectivity mapping only for chemicals with stored signatures. ",
              "External connectivity services are called sequentially."
            ),

            actionButton(
              "run_connectivity",
              "Run connectivity for selected chemical(s)",
              class = "btn-primary"
            ),

            br(),
            br(),

            actionButton(
              "run_connectivity_all",
              "Run connectivity for all chemicals with signatures",
              class = "btn-success"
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
              "connectivity_plot",
              height = "600px"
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

            helpText(
              "Runs pathway enrichment only for chemicals with stored signatures."
            ),

            actionButton(
              "run_pathway",
              "Run pathways for selected chemical(s)",
              class = "btn-primary"
            ),

            br(),
            br(),

            actionButton(
              "run_pathway_all",
              "Run pathways for all chemicals with signatures",
              class = "btn-success"
            ),
          ),

          box(
            width = 8,
            title = "Pathway dotplot",
            status = "info",
            solidHeader = TRUE,

            verbatimTextOutput(
              "pathway_status"
            ),

            div(
              style = "max-height: 900px; overflow-y: auto;",
              uiOutput("pathway_dotplot_container")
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
              "Extract targets for selected chemical(s)",
              class = "btn-primary"
            ),

            br(),
            br(),

            actionButton(
              "extract_targets_all",
              "Extract targets for all chemicals with signatures",
              class = "btn-success"
            ),

            helpText(
              "Target extraction uses available connectivity, pathway, and CTD/reference ",
              "evidence. CTD is optional. When CTD is absent, target extraction and ",
              "scoring remain available but results are labelled exploratory."
            ),
            helpText(
              "Optional: resolve selected experimental chemical names and matching CTD aliases with PubChem. ",
              "This sends chemical names and candidate identifiers to the external PubChem service."
            ),
            actionButton("lookup_pubchem", "Look up selected chemicals in PubChem")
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
            title = "User chemical CTD chemical-gene evidence",
            status = "info",
            solidHeader = TRUE,
            helpText(
              "This table shows CTD evidence for the selected experimental chemical only. ",
              "It is separate from the global CTD perturbagen reference used to map ",
              "connectivity hit compounds to candidate genes."
            ),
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
              value = 0.25,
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
              "CTD evidence weight",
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
              value = 0.25,
              step = 0.05
            ),

            helpText(
              "CTD evidence is optional. If no CTD evidence is available, target ",
              "scoring remains available using transcriptomic, pathway, and/or ",
              "connectivity evidence. Weights are redistributed only across available ",
              "sources, and scores are relative within each chemical, not probabilities."
            ),

            actionButton(
              "score_targets",
              "Score selected chemical(s)",
              class = "btn-primary"
            ),

            br(),
            br(),

            actionButton(
              "score_targets_all",
              "Score all chemicals with signatures",
              class = "btn-success"
            ),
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
        tabName = "comparative",

        fluidRow(
          box(
            width = 12,
            title = "Multi-chemical comparative analysis",
            status = "primary",
            solidHeader = TRUE,

            helpText(
              "Comparative analysis uses stored completed scoring results and does ",
              "not rerun upstream analysis. At least two chemicals with scored ",
              "targets are required."
            ),

            helpText(
              "Target-profile / MOA cosine similarity is descriptive and is not ",
              "proof that chemicals have identical biological mechanisms. Missing ",
              "target scores are represented as zero only for cosine calculations."
            ),

            selectizeInput(
              "compare_chemical_keys",
              "Chemicals to compare",
              choices = character(),
              multiple = TRUE
            ),

            fluidRow(
              column(
                width = 3,
                numericInput(
                  "compare_min_final_score",
                  "Minimum final target score",
                  value = 0,
                  min = 0,
                  max = 1,
                  step = 0.05
                )
              ),

              column(
                width = 3,
                numericInput(
                  "compare_top_n_targets",
                  "Top N targets per chemical",
                  value = 25,
                  min = 1,
                  step = 1
                )
              ),

              column(
                width = 3,
                numericInput(
                  "compare_min_chemicals",
                  "Minimum chemicals supporting target",
                  value = 2,
                  min = 1,
                  step = 1
                )
              ),

              column(
                width = 3,
                selectInput(
                  "compare_set_mode",
                  "Target set mode",
                  choices = c(
                    "Union" = "union",
                    "Intersection" = "intersection"
                  ),
                  selected = "union"
                )
              )
            ),

            fluidRow(
              column(
                width = 3,
                checkboxInput(
                  "compare_common_only",
                  "Common targets only",
                  value = FALSE
                )
              ),

              column(
                width = 3,
                checkboxInput(
                  "compare_specific_only",
                  "Chemical-specific targets only",
                  value = FALSE
                )
              ),

              column(
                width = 3,
                checkboxInput(
                  "compare_direction_consistent",
                  "Direction-consistent targets only",
                  value = FALSE
                )
              ),

              column(
                width = 3,
                checkboxInput(
                  "compare_include_exploratory",
                  "Include exploratory targets",
                  value = TRUE
                )
              )
            ),

            actionButton(
              "run_comparative_analysis",
              "Build comparative analysis",
              class = "btn-primary"
            ),

            br(),
            br(),

            verbatimTextOutput("comparative_status")
          )
        ),

        fluidRow(
          box(
            width = 12,
            title = "Combined chemical-target table",
            status = "info",
            solidHeader = TRUE,

            DTOutput("comparative_targets_table"),

            br(),

            downloadButton(
              "download_combined_targets",
              "Download combined target table"
            )
          )
        ),

        fluidRow(
          box(
            width = 6,
            title = "Common targets",
            status = "info",
            solidHeader = TRUE,
            DTOutput("common_targets_table"),
            br(),
            downloadButton(
              "download_common_targets",
              "Download common targets"
            )
          ),
          box(
            width = 6,
            title = "Chemical-specific targets",
            status = "info",
            solidHeader = TRUE,
            DTOutput("specific_targets_table"),
            br(),
            downloadButton(
              "download_specific_targets",
              "Download chemical-specific targets"
            )
          )
        ),
        fluidRow(
          box(
            width = 12,
            title = "Target-profile / MOA cosine similarity",
            status = "primary",
            solidHeader = TRUE,

            fluidRow(
              column(
                width = 3,
                selectInput(
                  "moa_similarity_basis",
                  "Similarity basis",
                  choices = c(
                    "Final target score" = "final_score",
                    "Transcriptomic component" = "transcriptomic_component",
                    "Pathway component" = "pathway_component",
                    "Connectivity component" = "connectivity_component",
                    "CTD / reference evidence component" = "reference_component"
                  ),
                  selected = "final_score"
                )
              ),

              column(
                width = 3,
                radioButtons(
                  "moa_signed_mode",
                  "Profile mode",
                  choices = c(
                    "Unsigned" = "unsigned",
                    "Signed by direction" = "signed"
                  ),
                  selected = "unsigned",
                  inline = TRUE
                )
              ),

              column(
                width = 3,
                selectInput(
                  "moa_unspecified_direction",
                  "Unspecified/conflicting direction",
                  choices = c(
                    "Use unsigned value" = "unsigned",
                    "Set to zero" = "zero",
                    "Exclude target" = "exclude"
                  ),
                  selected = "unsigned"
                )
              ),

              column(
                width = 3,
                checkboxInput(
                  "moa_cluster",
                  "Hierarchical clustering",
                  value = TRUE
                )
              )
            ),

            checkboxInput(
              "moa_print_values",
              "Print similarity values in cells",
              value = TRUE
            ),
            actionButton(
              "replot_moa_similarity",
              "Replot cosine similarity",
              class = "btn-primary"
            ),
            br(),
            br(),
            plotlyOutput(
              "moa_similarity_plot",
              height = "550px"
            ),

            DTOutput("moa_similarity_table"),

            br(),

            downloadButton(
              "download_moa_similarity",
              "Download similarity matrix"
            )
          )
        ),

        fluidRow(
          box(
            width = 12,
            title = "Chemical connectivity heatmap",
            status = "primary",
            solidHeader = TRUE,

            fluidRow(
              column(
                width = 4,
                numericInput(
                  "connectivity_top_n_common",
                  "Number of common perturbagens to plot",
                  value = 20,
                  min = 1,
                  step = 1
                )
              ),

              column(
                width = 2,
                numericInput(
                  "connectivity_similarity_cutoff",
                  "Similarity cutoff",
                  value = 0,
                  min = 0,
                  max = 1,
                  step = 0.01
                )
              ),

              column(
                width = 2,
                selectInput(
                  "connectivity_missing_as",
                  "Missing values",
                  choices = c(
                    "NA (not observed)" = "NA",
                    "Zero" = "zero"
                  ),
                  selected = "NA"
                )
              ),

              column(
                width = 2,
                checkboxInput(
                  "connectivity_cluster_rows",
                  "Cluster rows",
                  value = TRUE
                )
              )
            ),

            checkboxInput(
              "connectivity_cluster_columns",
              "Cluster columns",
              value = TRUE
            ),

            actionButton(
              "replot_connectivity_heatmap",
              "Replot connectivity heatmap",
              class = "btn-primary"
            ),

            helpText(
              "After changing heatmap settings, click Replot connectivity heatmap. ",
              "When missing values are displayed as NA, temporary imputation is used ",
              "only to determine clustering order; displayed missing values remain NA."
            ),

            br(),

            div(
              style = "overflow-x: auto;",
              uiOutput("comparative_connectivity_heatmap_container")
            ),

            br(),

            downloadButton(
              "download_combined_connectivity",
              "Download combined connectivity data"
            ),

            downloadButton(
              "download_connectivity_matrix",
              "Download connectivity matrix"
            )
          )
        ),

        fluidRow(
          box(
            width = 12,
            title = "Faceted pathway enrichment",
            status = "primary",
            solidHeader = TRUE,

            fluidRow(
              column(
                width = 3,
                numericInput(
                  "comparative_pathway_top_n",
                  "Top N pathways (rows, across chemicals)",
                  value = 15,
                  min = 1
                )
              ),

              column(
                width = 3,
                selectInput(
                  "comparative_pathway_mode",
                  "Pathway selection",
                  choices = c(
                    "All retained pathways" = "all",
                    "Common pathways only" = "common",
                    "Chemical-specific pathways only" = "specific"
                  ),
                  selected = "all"
                )
              ),

              column(
                width = 3,
                selectInput(
                  "comparative_pathway_significance",
                  "Color significance measure",
                  choices = c(
                    "Adjusted p-value" = "p.adjust",
                    "q-value" = "qvalue",
                    "Raw p-value" = "pvalue"
                  ),
                  selected = "p.adjust"
                )
              ),

              column(width = 3, helpText("GeneRatio uses a common scale across chemicals."))
            ),

            actionButton(
              "replot_comparative_pathways",
              "Replot faceted pathways",
              class = "btn-primary"
            ),

            helpText(
              "Top-N and selection settings update the plot and downloads immediately. ",
              "At most N distinct pathway rows are shown in total, ranked by each term's best ",
              "significance in any chemical (ties: more chemicals, then term ID). Every ",
              "chemical's qualifying value for a selected term is shown; blank cells mean ",
              "the term was not retained for that chemical. ",
              "Columns are chemicals and rows are groups recomputed from all retained ",
              "terms across the comparison before top-N filtering. Missing reference ",
              "memberships remain distinct and are labeled explicitly."
            ),

            br(),

            div(
              style = "max-height: 900px; overflow: auto;",
              uiOutput("comparative_pathway_plot_container")
            ),

            br(),

            downloadButton(
              "download_combined_pathways",
              "Download combined pathway table"
            ),

            downloadButton(
              "download_pathway_matrix",
              "Download pathway matrix"
            ),

            downloadButton(
              "download_pathway_png",
              "Download PNG"
            ),

            downloadButton(
              "download_pathway_pdf",
              "Download PDF"
            )
          )
        ),

        fluidRow(
          box(
            width = 12,
            title = "Target overlap",
            status = "info",
            solidHeader = TRUE,

            helpText(
              "The UpSet plot displays target-set intersections across chemicals ",
              "and scales better than a Venn diagram. If ComplexUpset is unavailable, ",
              "the app falls back to an intersection bar plot."
            ),

            plotOutput(
              "target_overlap_plot",
              height = "500px"
            ),

            DTOutput("target_overlap_table")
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
              tags$li(
                "Required gene column examples: gene, symbol, gene_symbol, ensembl, id"
              ),
              tags$li(
                "Required effect column examples: log2FoldChange, log2FC, logFC"
              ),
              tags$li(
                "Required p-value column examples: pvalue, p_value, pval, p"
              ),
              tags$li(
                "Optional adjusted p-value column examples: padj, FDR, qvalue"
              )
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
            p(
              tags$strong("DESeq2-only mode: "),
              "When BMDExpress3 input is unavailable, the app can build a signature ",
              "using DESeq2 adjusted p-value/FDR and absolute log2 fold change. ",
              "Results from this mode are not BMD-supported and should be interpreted ",
              "as transcriptomic evidence without dose-response filtering."
            ),
            tags$ul(
              tags$li(
                "Required gene column examples: gene, gene_symbol, symbol"
              ),
              tags$li("Required BMD column examples: BMD, benchmark_dose"),
              tags$li("Optional interval columns: BMDL, BMDU"),
              tags$li(
                "Optional significance columns: pvalue, FDR, adjusted_pvalue"
              )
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
              tags$li(
                "Chemical column examples: chemical, chemical_name, compound"
              ),
              tags$li("Gene column examples: gene, gene_symbol, target"),
              tags$li(
                "Evidence columns may include interaction, organism, PMID, or source fields"
              )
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
              tags$li(
                "Upload status shows whether each file loaded and lists detected columns."
              ),
              tags$li(
                "Save project on Upload downloads local data-only gzip-compressed JSON (.json.gz; older .json projects still load) containing parsed inputs, harmonization, settings and results. The project section shows preparation, verification and loading stages; the browser controls the download once the file is prepared. Large projects can take time while other actions wait. Confirm replacement before loading; save your current project first. Active jobs must finish, and interrupted stages must be rerun. Original workbooks and temporary upload paths are not needed after loading. Dependency-version differences are reported."
              ),
              tags$li(
                "Comparative Top N applies immediately as a global limit on distinct pathway rows across all chemicals and groups. Terms are ranked by their best significance in any chemical, and every chemical's qualifying value for each selected term is shown."
              ),
              tags$li(
                "The Signature tab summarizes BMD-filtered DESeq2 genes. The volcano-style plot places log2 fold change on the x-axis and DESeq2 significance on the y-axis."
              ),
              tags$li(
                "The Connectivity tab reports positive similarity hits only. Higher positive similarity suggests a stronger concordant relationship to the submitted signature."
              ),
              tags$li(
                "The Pathways tab lists enriched pathways. Smaller adjusted p-values or q-values indicate stronger enrichment evidence, subject to the selected database and gene universe."
              ),
              tags$li(
                "Related GO terms are grouped using Jaccard overlap of full human GOALL reference gene sets (threshold 0.25, complete linkage), not just observed genes. Individual plots use groups formed per chemical. Comparative plot rows are regrouped from the union of retained terms across chemicals before top-N filtering, with chemicals as columns; this display grouping does not change scoring. Singleton terms remain singletons. Other databases and terms without reference membership remain explicitly ungrouped."
              ),
              tags$li(
                "For each gene, the pathway raw score is the sum across supported groups of the mean -log10(FDR) of that gene's supported pathways in each group (raw p-value if FDR is absent). For example, pathway scores 2, 4 and 6 in one group contribute 4; a separate group scoring 3 brings the total to 7. Missing significance is excluded. More related terms do not automatically add more score, but adding a weaker term can lower a group mean."
              ),
              tags$li(
                "Groups reflect annotation overlap, not biological equivalence or activation direction. Nested GO terms and annotation coverage affect grouping; disjoint but related pathways may remain separate. Scores are relative to the selected pathways and chemical, not probabilities."
              ),
              tags$li(
                "The Targets tab shows target evidence assembled from connectivity compounds, enriched pathways, and CTD chemical-gene records."
              ),
              tags$li(
                "The Scoring tab ranks targets using the selected evidence weights. The final score is relative within the current run, not an external probability of target validity."
              )
            )
          ),

          box(
            width = 6,
            title = "Recommended workflow",
            status = "success",
            solidHeader = TRUE,
            tags$ol(
              tags$li(
                "Upload DESeq2, BMDExpress3, and CTD files on the Upload tab."
              ),
              tags$li(
                "Review detected columns and row counts in Upload status."
              ),
              tags$li(
                "Build the BMD-filtered ranked signature on the Signature tab."
              ),
              tags$li(
                "Run connectivity mapping or upload external connectivity results."
              ),
              tags$li("Run pathway enrichment and target extraction."),
              tags$li(
                "Adjust evidence weights, score targets, and download outputs for review."
              )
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
    # Phase 1 multi-input storage.
    deg_input = NULL,
    bmd_input = NULL,
    harmonized_inputs = NULL,
    gene_mapping_report = tibble::tibble(),
    ctd_input = NULL,
    identity_matches = list(),
    chemical_manifest = tibble::tibble(
      chemical_key = character(),
      deseq2_sheet_name = character(),
      bmdexpress_sheet_name = character(),
      ctd_sheet_name = character(),
      has_deseq2 = logical(),
      has_bmdexpress = logical(),
      has_ctd = logical(),
      ready_for_signature = logical(),
      ready_for_bmd_signature = logical(),
      validation_status = character(),
      warning = character()
    ),
    selected_chemical_keys = character(),
    # Phase 2 batch storage.
    chemical_results = list(),
    run_status = empty_run_status(),
    run_log = empty_run_log(),
    run_id = NULL,
    batch_active = FALSE,
    cancel_after_current_stage = FALSE,
    batch_started_at = as.POSIXct(NA),
    # Phase 3 comparative-analysis storage.
    comparative_results = list(),
    comparative_active = FALSE,
    comparative_log = "",
    # Compatibility objects retained for the existing single-chemical workflow.
    deg = NULL,
    bmd = NULL,
    ctd = NULL,
    ctd_records = NULL,

    signature = NULL,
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
  rv$project_revision <- 0L
  rv$project_settings <- NULL
  project_busy <- FALSE
  project_status <- function(message, busy) {
    session$sendCustomMessage("projectOperation", list(message = message, busy = busy))
  }
  output$save_project <- downloadHandler(
    filename = function() "chemical-target-FindR-project.json.gz",
    content = function(file) {
      tryCatch({
        if (project_busy) stop("Another project operation is already running.")
        if (isTRUE(rv$batch_active) || isTRUE(rv$comparative_active)) stop("Finish active analysis before saving.")
        project_busy <<- TRUE
        on.exit({ project_busy <<- FALSE }, add = TRUE)
        project_status("Save: collecting analysis data", TRUE)
        state <- lapply(PROJECT_STATE_FIELDS, function(name) rv[[name]])
        names(state) <- PROJECT_STATE_FIELDS
        write_analysis_project(state, project_settings(reactiveValuesToList(input)), file, APP_VERSION,
                               progress = function(stage) project_status(paste("Save:", stage), TRUE))
        project_status("Save: file prepared and verified; your browser controls the download.", FALSE)
      }, error = function(e) {
        project_status(paste("Save failed:", conditionMessage(e)), FALSE)
        showNotification(paste("Project save failed:", conditionMessage(e)), type = "error", duration = 15)
        stop(e)
      })
    }
  )
  project_to_load <- reactiveVal(NULL)
  observeEvent(input$load_project, {
    if (project_busy) {
      showNotification("Another project operation is already running.", type = "error", duration = 15)
    } else if (isTRUE(rv$batch_active) || isTRUE(rv$comparative_active)) {
      showNotification("Finish active analysis before loading.", type = "error", duration = 15)
    } else if (is.null(input$project_file) || nrow(input$project_file) != 1L) {
      showNotification("Choose a project file before loading.", type = "error", duration = 15)
    } else {
      project_to_load(input$project_file)
      showModal(modalDialog(
        title = "Replace current analysis?",
        "Loading this project replaces your current analysis. Save it first if you need to keep it.",
        footer = tagList(modalButton("Cancel"),
                         actionButton("confirm_project_load", "Replace and load")),
        easyClose = TRUE
      ))
    }
  })
  observeEvent(input$confirm_project_load, {
    selected <- project_to_load()
    project_to_load(NULL)
    removeModal()
    tryCatch({
      if (project_busy) stop("Another project operation is already running.")
      if (isTRUE(rv$batch_active) || isTRUE(rv$comparative_active)) stop("Finish active analysis before loading.")
      if (is.null(selected) || is.null(input$project_file) ||
          !identical(selected$datapath, input$project_file$datapath)) {
        stop("The selected file changed. Choose it again and confirm replacement.")
      }
      project_busy <<- TRUE
      on.exit({ project_busy <<- FALSE }, add = TRUE)
      project <- read_analysis_project(selected$datapath,
                                       progress = function(stage) project_status(paste("Load:", stage), TRUE))
      validate_workbook_alignment(project$state$deg_input, project$state$bmd_input,
                                  project$state$ctd_input)
      project_status("Load: restoring analysis and settings", TRUE)
      for (name in names(project$state)) rv[[name]] <- project$state[[name]]
      rv$project_settings <- project$settings
      rv$batch_active <- FALSE
      rv$comparative_active <- FALSE
      rv$cancel_after_current_stage <- FALSE
      clear_downstream_results()
      refresh_chemical_alignment()
      for (name in setdiff(names(project$settings), "single_chemical_name")) {
        session$sendInputMessage(name, list(value = project$settings[[name]]))
      }
      rv$project_revision <- rv$project_revision + 1L
      mismatch <- names(project$packages)[vapply(names(project$packages), function(p) {
        !requireNamespace(p, quietly = TRUE) ||
          as.character(utils::packageVersion(p)) != project$packages[[p]]
      }, logical(1))]
      if (!identical(project$app_version, APP_VERSION)) mismatch <- c(mismatch, "app version")
      project_status("Load: project restored. Interrupted stages must be rerun.", FALSE)
      showNotification(paste("Project loaded. Interrupted stages must be rerun.",
                             if (length(mismatch)) paste("Dependency versions differ:", paste(mismatch, collapse = ", ")) else ""),
                       type = if (length(mismatch)) "warning" else "message", duration = 15)
    }, error = function(e) {
      project_status(paste("Load failed:", conditionMessage(e)), FALSE)
      showNotification(paste("Project load failed:", conditionMessage(e)), type = "error", duration = 15)
    })
  })
  
  # ----------------------------------------------------------
  # Uploads and Phase 1 chemical/workbook alignment
  # ----------------------------------------------------------

  clear_downstream_results <- function() {
    rv$signature <- NULL
    rv$connectivity <- NULL
    rv$connectivity_compounds <- NULL
    rv$pathway_obj <- NULL
    rv$pathway <- NULL
    rv$conn_targets <- NULL
    rv$pathway_targets <- NULL
    rv$ctd_targets <- NULL
    rv$scored_targets <- NULL
    rv$connectivity_log <- ""
    rv$pathway_log <- ""
    rv$target_log <- ""
  }

  refresh_chemical_alignment <- function() {
    rv$chemical_manifest <- validate_workbook_alignment(
      deg_input = rv$deg_input,
      bmd_input = rv$bmd_input,
      ctd_input = rv$ctd_input
    )

    ready_keys <- rv$chemical_manifest |>
      dplyr::filter(ready_for_signature) |>
      dplyr::pull(chemical_key)

    selected_single <- input$chemical_single

    if (
      length(ready_keys) > 0 &&
        (is.null(selected_single) || !selected_single %in% ready_keys)
    ) {
      selected_single <- ready_keys[[1]]
    }

    updateSelectInput(
      session,
      "chemical_single",
      choices = ready_keys,
      selected = selected_single
    )

    updateSelectizeInput(
      session,
      "chemicals_multi",
      choices = ready_keys,
      selected = intersect(input$chemicals_multi, ready_keys),
      server = TRUE
    )
  }

  load_deg_input <- function() {
    req(input$deg_file)

    rv$deg_input <- read_tabular_upload(
      path = input$deg_file$datapath,
      filename = input$deg_file$name,
      source_type = "DESeq2",
      chemical_name = input$single_chemical_name
    )
    rv$harmonized_inputs <- NULL
    rv$gene_mapping_report <- tibble::tibble()

    refresh_chemical_alignment()
  }

  load_bmd_input <- function() {
    req(input$bmd_file)

    rv$bmd_input <- read_tabular_upload(
      path = input$bmd_file$datapath,
      filename = input$bmd_file$name,
      source_type = "BMDExpress3",
      chemical_name = input$single_chemical_name
    )
rv$harmonized_inputs <- NULL
rv$gene_mapping_report <- tibble::tibble()
    refresh_chemical_alignment()
  }

  invalidate_ctd_results <- function() {
    rv$identity_matches <- list()
    for (key in names(rv$chemical_results)) {
      result <- rv$chemical_results[[key]]
      result$extraction_ready <- FALSE
      result$scored_targets <- tibble::tibble()
      rv$chemical_results[[key]] <- result
    }
    rv$scored_targets <- NULL
  }

  load_ctd_input <- function() {
    req(input$ctd_file)
    invalidate_ctd_results()
    rv$ctd_input <- read_tabular_upload(
      path = input$ctd_file$datapath,
      filename = input$ctd_file$name,
      source_type = "CTD",
      chemical_name = input$single_chemical_name
    )

    refresh_chemical_alignment()
  }
  # ----------------------------------------------------------
  # Load uploaded DESeq2, BMDExpress3, and optional CTD inputs
  # ----------------------------------------------------------

  observeEvent(input$deg_file, {
    tryCatch(
      {
        load_deg_input()

        showNotification(
          "DESeq2 input uploaded and validated.",
          type = "message"
        )
      },
      error = function(e) {
        rv$deg_input <- NULL
        rv$deg <- NULL

        refresh_chemical_alignment()

        showNotification(
          paste("DESeq2 upload error:", e$message),
          type = "error",
          duration = 12
        )
      }
    )
  })

  observeEvent(input$bmd_file, {
    tryCatch(
      {
        load_bmd_input()

        showNotification(
          "BMDExpress3 input uploaded and validated.",
          type = "message"
        )
      },
      error = function(e) {
        rv$bmd_input <- NULL
        rv$bmd <- NULL

        refresh_chemical_alignment()

        showNotification(
          paste("BMDExpress3 upload error:", e$message),
          type = "error",
          duration = 12
        )
      }
    )
  })
observeEvent(input$harmonize_gene_ids, {
  tryCatch(
    {
      if (is.null(rv$deg_input)) {
        stop("Upload DESeq2 results first.")
      }

      shiny::withProgress(
        message = "Harmonizing gene IDs",
        detail = "Preparing uploaded identifiers...",
        value = 0,
        {
          collect_input_ids <- function(upload, source, id_type) {
            if (is.null(upload)) {
              return(character())
            }

            unlist(
              lapply(upload$tables, function(table) {
                table <- standardize_names(table)
                col <- gene_id_column(table, source, id_type)
                clean_gene_id(table[[col]], id_type)
              }),
              use.names = FALSE
            )
          }

          deg_ids <- collect_input_ids(
            rv$deg_input,
            "DESeq2",
            input$deg_id_type
          )

          bmd_ids <- collect_input_ids(
            rv$bmd_input,
            "BMDExpress3",
            input$bmd_id_type
          )

          shiny::setProgress(
            value = 0.15,
            detail = "Looking up gene mappings..."
          )

          ids_by_type <- list()
          ids_by_type[[input$deg_id_type]] <- deg_ids
          ids_by_type[[input$bmd_id_type]] <- unique(c(
            ids_by_type[[input$bmd_id_type]],
            bmd_ids
          ))

          mappings <- list()
          mapping_types <- names(ids_by_type)

          for (i in seq_along(mapping_types)) {
            id_type <- mapping_types[[i]]

            shiny::setProgress(
              value = 0.15 + 0.40 * (i - 1) / length(mapping_types),
              detail = paste("Mapping", id_type, "identifiers...")
            )

            mappings[[id_type]] <- tryCatch(
              make_gene_mapping(ids_by_type[[id_type]], id_type),
              error = function(e) {
                stop(
                  "Failed while mapping ID type '",
                  id_type,
                  "': ",
                  conditionMessage(e),
                  call. = FALSE
                )
              }
            )
          }

          shiny::setProgress(
            value = 0.55,
            detail = "Harmonizing DESeq2 tables..."
          )

          deg_result <- harmonize_source_tables(
            rv$deg_input,
            "DESeq2",
            input$deg_id_type,
            mappings[[input$deg_id_type]]
          )

          shiny::setProgress(
            value = 0.75,
            detail = "Harmonizing BMDExpress3 tables..."
          )

          bmd_result <- harmonize_source_tables(
            rv$bmd_input,
            "BMDExpress3",
            input$bmd_id_type,
            mappings[[input$bmd_id_type]]
          )

          shiny::setProgress(
            value = 0.90,
            detail = "Saving harmonized tables and mapping report..."
          )

          # Assign only after both sources have succeeded.
          rv$harmonized_inputs <- list(
            deg = deg_result$tables,
            bmd = bmd_result$tables
          )

          rv$gene_mapping_report <- dplyr::bind_rows(
            deg_result$report,
            bmd_result$report
          )

          # Existing results were built from the previous identifiers.
          rv$chemical_results <- list()
          rv$comparative_results <- list()
          clear_downstream_results()

          shiny::setProgress(
            value = 1,
            detail = "Gene ID harmonization complete."
          )
        }
      )

      showNotification(
        "Gene IDs harmonized. Review the mapping report before building signatures.",
        type = "message"
      )
    },
    error = function(e) {
      rv$harmonized_inputs <- NULL

      cat("\n========== GENE HARMONIZATION ERROR ==========\n")
      print(e)
      cat("==============================================\n")

      showNotification(
        paste("Gene harmonization failed:", conditionMessage(e)),
        type = "error",
        duration = 20
      )
    }
  )
})

output$mapping_status <- renderPrint({
  report <- rv$gene_mapping_report

  if (nrow(report) == 0) {
    cat("Upload files, then click Harmonize gene IDs.")
    return()
  }

  print(
    report |>
      dplyr::count(
        source,
        chemical_key,
        mapping_status,
        name = "rows"
      )
  )
})

output$mapping_report <- renderDT({
  req(nrow(rv$gene_mapping_report) > 0)

  DT::datatable(
    rv$gene_mapping_report,
    rownames = FALSE,
    filter = "top",
    options = list(pageLength = 15, scrollX = TRUE)
  )
})

output$download_mapping_report <- downloadHandler(
  filename = function() "gene_mapping_report.csv",
  content = function(file) {
    readr::write_csv(rv$gene_mapping_report, file)
  }
)
  observeEvent(input$ctd_file, {
    tryCatch(
      {
        load_ctd_input()

        showNotification(
          "Optional CTD input uploaded and validated.",
          type = "message"
        )
      },
      error = function(e) {
        rv$ctd_input <- NULL
        rv$identity_matches <- list()
        rv$ctd <- NULL
        rv$ctd_records <- NULL

        refresh_chemical_alignment()

        showNotification(
          paste("CTD upload error:", e$message),
          type = "error",
          duration = 12
        )
      }
    )
  })
  # Re-read any uploaded single delimited files when the shared chemical
  # name changes. XLS/XLSX workbook sheet identities are unaffected.
  observeEvent(
    input$single_chemical_name,
    {
      is_delimited_upload <- function(file_input) {
        !is.null(file_input) &&
          tools::file_ext(file_input$name) |>
            tolower() %in%
            c("csv", "tsv", "txt")
      }

      if (is_delimited_upload(input$deg_file)) {
        tryCatch(
          load_deg_input(),
          error = function(e) NULL
        )
      }

      if (is_delimited_upload(input$bmd_file)) {
        tryCatch(
          load_bmd_input(),
          error = function(e) NULL
        )
      }

      if (is_delimited_upload(input$ctd_file)) {
        tryCatch(
          load_ctd_input(),
          error = function(e) {
            rv$ctd_input <- NULL
            showNotification(paste("CTD upload error:", conditionMessage(e)),
                             type = "error", duration = 12)
          }
        )
      }

      refresh_chemical_alignment()
    },
    ignoreInit = TRUE
  )

  # Re-read a single delimited upload if its explicitly entered chemical name changes.

  selected_chemical_keys <- reactive({
    manifest <- rv$chemical_manifest

    if (
      is.null(manifest) ||
        nrow(manifest) == 0 ||
        !"ready_for_signature" %in% names(manifest) ||
        !"chemical_key" %in% names(manifest)
    ) {
      return(character())
    }

    ready_keys <- manifest |>
      dplyr::filter(ready_for_signature) |>
      dplyr::pull(chemical_key)

    mode <- input$chemical_selection_mode %||% "single"

    if (identical(mode, "all")) {
      return(ready_keys)
    }

    if (identical(mode, "multiple")) {
      return(intersect(
        input$chemicals_multi %||% character(),
        ready_keys
      ))
    }

    intersect(
      input$chemical_single %||% character(),
      ready_keys
    )
  })

  observe({
    selected_keys <- selected_chemical_keys()
    rv$selected_chemical_keys <- selected_keys

    # The retained downstream workflow is intentionally single-chemical in Phase 1.
    if (length(selected_keys) != 1) {
      rv$deg <- NULL
      rv$bmd <- NULL
      rv$ctd <- NULL
      rv$ctd_records <- NULL
      clear_downstream_results()
      return()
    }

    chemical_key <- selected_keys[[1]]

    rv$deg <- rv$deg_input$tables[[chemical_key]]
    rv$bmd <- rv$bmd_input$tables[[chemical_key]]

    rv$ctd <- NULL
    rv$ctd_records <- NULL

    if (
      !is.null(rv$ctd_input) &&
        chemical_key %in% names(rv$ctd_input$tables)
    ) {
      rv$ctd <- rv$ctd_input$tables[[chemical_key]]

      rv$ctd_records <- tryCatch(
        extract_ctd_targets(rv$ctd),
        error = function(e) {
          showNotification(
            paste("CTD parsing error for", chemical_key, ":", e$message),
            type = "warning",
            duration = 12
          )

          NULL
        }
      )
    }

    clear_downstream_results()
  })

  output$alignment_manifest <- renderDT({
    manifest <- rv$chemical_manifest

    validate(
      need(
        nrow(manifest) > 0,
        "Upload DESeq2 and BMDExpress3 files to view chemical alignment."
      )
    )

    DT::datatable(
      manifest,
      rownames = FALSE,
      filter = "top",
      options = list(
        pageLength = 15,
        scrollX = TRUE,
        order = list(list(0, "asc"))
      )
    )
  })

  output$selected_chemical_status <- renderPrint({
    selected_keys <- rv$selected_chemical_keys

    cat(
      "Matched DESeq2/BMDExpress chemicals available:",
      sum(rv$chemical_manifest$ready_for_signature),
      "\n"
    )

    cat(
      "Selected chemical key(s):",
      if (length(selected_keys) == 0) {
        "none"
      } else {
        paste(selected_keys, collapse = ", ")
      },
      "\n\n"
    )

    if (length(selected_keys) == 1) {
      cat(
        "Single-chemical compatibility mode is active. ",
        "The selected DESeq2/BMDExpress tables are available to the existing analysis workflow.\n"
      )

      if (is.null(rv$ctd)) {
        cat(
          "No CTD table is matched to this chemical. ",
          "CTD-dependent target annotation remains unavailable, but signature, ",
          "connectivity, and pathway analysis remain available.\n"
        )
      }
    } else {
      cat(
        "Select exactly one matched chemical to use the existing Phase 1 ",
        "signature/connectivity/pathway workflow.\n"
      )
    }
  })

  output$upload_status <- renderPrint({
    cat("App version:", APP_VERSION, "\n\n")

    print_source_summary <- function(label, x) {
      if (is.null(x)) {
        cat(label, ": not uploaded\n", sep = "")
        return(invisible(NULL))
      }

      cat(
        label,
        ": ",
        x$input_type,
        " input; ",
        nrow(x$manifest),
        " chemical table(s)\n",
        sep = ""
      )

      print(
        x$manifest |>
          dplyr::select(
            original_sheet_name,
            chemical_key,
            n_rows,
            n_columns,
            read_status,
            warning,
            error_message
          )
      )

      cat("\n")
    }

    print_source_summary("DESeq2", rv$deg_input)
    print_source_summary("BMDExpress3", rv$bmd_input)
    print_source_summary("CTD", rv$ctd_input)

    if (nrow(rv$chemical_manifest) > 0) {
      cat("Matched DESeq2/BMDExpress chemicals:\n")
      print(
        rv$chemical_manifest |>
          dplyr::filter(ready_for_signature) |>
          dplyr::select(
            chemical_key,
            deseq2_sheet_name,
            bmdexpress_sheet_name,
            ctd_sheet_name,
            has_ctd
          )
      )
      cat("\n")
    }

    cat(
      "Selected chemical key(s): ",
      if (length(rv$selected_chemical_keys) == 0) {
        "none"
      } else {
        paste(rv$selected_chemical_keys, collapse = ", ")
      },
      "\n\n",
      sep = ""
    )

    cat(
      "drugfindR installed:",
      requireNamespace("drugfindR", quietly = TRUE),
      "\n"
    )

    cat(
      "clusterProfiler installed:",
      requireNamespace("clusterProfiler", quietly = TRUE),
      "\n"
    )

    cat(
      "enrichplot installed:",
      requireNamespace("enrichplot", quietly = TRUE),
      "\n"
    )

    if (!is.null(rv$ctd_records)) {
      cat("\nParsed CTD records:", nrow(rv$ctd_records), "\n")
      cat(
        "Unique CTD chemicals:",
        dplyr::n_distinct(rv$ctd_records$chemical),
        "\n"
      )
      cat(
        "Unique CTD genes:",
        dplyr::n_distinct(rv$ctd_records$target),
        "\n"
      )
    }
  })
  # ----------------------------------------------------------
  # Stage-specific workflow execution
  #
  # Upload tab:
  #   - input loading
  #   - workbook alignment
  #   - chemical selection
  #
  # Signature tab:
  #   - signature construction
  #
  # Connectivity tab:
  #   - drugfindR/external connectivity
  #
  # Pathways tab:
  #   - clusterProfiler enrichment
  #
  # Targets tab:
  #   - CTD parsing/matching and target extraction
  #
  # Scoring tab:
  #   - target scoring
  # ----------------------------------------------------------

  chemical_name_lookup <- reactive({
    manifest <- rv$chemical_manifest

    if (is.null(manifest) || nrow(manifest) == 0) {
      return(character())
    }

    chemical_names <- manifest |>
      dplyr::filter(ready_for_signature) |>
      dplyr::transmute(
        chemical_key,
        chemical_name = dplyr::coalesce(
          deseq2_sheet_name,
          bmdexpress_sheet_name,
          chemical_key
        )
      )

    stats::setNames(
      chemical_names$chemical_name,
      chemical_names$chemical_key
    )
  })

  # Includes partially completed results. A chemical may have only a signature,
  # a signature plus pathways, or the complete scored result.
  available_result_keys <- reactive({
    keys <- names(rv$chemical_results)

    if (length(keys) == 0) {
      return(character())
    }

    keys[vapply(
      rv$chemical_results,
      function(result) {
        !is.null(result) &&
          !is.null(result$chemical_key)
      },
      logical(1)
    )]
  })

  ensure_chemical_result <- function(chemical_key) {
    chemical_names <- chemical_name_lookup()
    result <- rv$chemical_results[[chemical_key]]

    if (is.null(result)) {
      result <- empty_chemical_result(
        chemical_key = chemical_key,
        chemical_name = chemical_names[[chemical_key]]
      )
    }

    result$chemical_key <- chemical_key
    result$chemical_name <- chemical_names[[chemical_key]]

    if (is.null(result$warnings)) {
      result$warnings <- character()
    }

    if (is.null(result$errors)) {
      result$errors <- list()
    }

    if (is.null(result$pathway_table)) {
      result$pathway_table <- tibble::tibble()
    }

    if (is.null(result$connectivity_compounds)) {
      result$connectivity_compounds <- tibble::tibble()
    }

    if (is.null(result$connectivity_targets)) {
      result$connectivity_targets <- tibble::tibble()
    }

    if (is.null(result$pathway_targets)) {
      result$pathway_targets <- tibble::tibble()
    }

    if (is.null(result$reference_evidence)) {
      result$reference_evidence <- tibble::tibble()
    }
if (is.null(result$user_ctd_evidence)) {
  result$user_ctd_evidence <- tibble::tibble()
}
    if (is.null(result$scored_targets)) {
      result$scored_targets <- tibble::tibble()
    }

    result
  }
  sync_displayed_batch_result <- function(chemical_key) {
    result <- rv$chemical_results[[chemical_key]]

    if (is.null(result)) {
      return(invisible(NULL))
    }

    rv$signature <- result$signature
    rv$connectivity <- result$connectivity
    rv$pathway_obj <- result$pathway_object
    rv$pathway <- result$pathway_table
    rv$connectivity_compounds <- result$connectivity_compounds
    rv$conn_targets <- result$connectivity_targets
    rv$pathway_targets <- result$pathway_targets
    rv$ctd_records <- result$reference_evidence
    rv$ctd_targets <- result$user_ctd_evidence %||% tibble::tibble()
    rv$scored_targets <- result$scored_targets

    rv$connectivity_log <- paste(
      "Displayed stored result:",
      result$chemical_name,
      "[",
      result$chemical_key,
      "]",
      "\nOverall status:",
      result$overall_status,
      "\nExploratory:",
      ifelse(isTRUE(result$exploratory), "yes", "no"),
      "\nWarnings:",
      if (length(result$warnings) == 0) {
        "none"
      } else {
        paste(unique(result$warnings), collapse = " | ")
      },
      "\nErrors:",
      if (length(result$errors) == 0) {
        "none"
      } else {
        paste(unlist(result$errors), collapse = " | ")
      }
    )

    rv$pathway_log <- paste(
      "Displayed stored result:",
      result$chemical_name,
      "\nPathway terms:",
      nrow(result$pathway_table)
    )

    rv$target_log <- paste(
      "Displayed stored result:",
      result$chemical_name,
      "\nExploratory result:",
      ifelse(isTRUE(result$exploratory), "yes", "no"),
      "\nConnectivity targets:",
      nrow(result$connectivity_targets),
      "\nPathway targets:",
      nrow(result$pathway_targets),
      "\nUser chemical CTD evidence rows:",
      nrow(
        result$user_ctd_evidence %||%
          tibble::tibble()
      ),
      "\nGlobal perturbagen-reference evidence rows:",
      nrow(
        result$reference_evidence %||%
          tibble::tibble()
      ),
      "\nWarnings:",
      if (length(result$warnings)) paste(unique(result$warnings), collapse = " | ") else "none"
    )

    invisible(NULL)
  }

  get_chemical_inputs <- function(chemical_key) {
    if (is.null(rv$harmonized_inputs)) {
      stop(
        "Harmonize gene IDs on the Upload tab before running analysis."
      )
    }

    chemical_names <- chemical_name_lookup()

    list(
      chemical_key = chemical_key,
      chemical_name = chemical_names[[chemical_key]],
      deg = rv$harmonized_inputs$deg[[chemical_key]],
      bmd = rv$harmonized_inputs$bmd[[chemical_key]],
      ctd = if (
        !is.null(rv$ctd_input) &&
          chemical_key %in% names(rv$ctd_input$tables)
      ) {
        rv$ctd_input$tables[[chemical_key]]
      } else {
        NULL
      }
    )
  }

  ensure_status_rows <- function(chemical_keys) {
    if (length(chemical_keys) == 0) {
      return(invisible(NULL))
    }

    existing_keys <- unique(rv$run_status$chemical_key)

    missing_keys <- setdiff(
      chemical_keys,
      existing_keys
    )

    if (length(missing_keys) == 0) {
      return(invisible(NULL))
    }

    chemical_names <- chemical_name_lookup()

    new_rows <- initialize_run_status(
      chemical_keys = missing_keys,
      stages = BATCH_STAGES,
      chemical_names = chemical_names[missing_keys]
    )

    rv$run_status <- dplyr::bind_rows(
      rv$run_status,
      new_rows
    )

    invisible(NULL)
  }
 run_stage_for_chemicals <- function(
  chemical_keys,
  stage,
  stage_label,
  stage_function
) {
  chemical_keys <- unique(chemical_keys)

  validate(
    need(
      !isTRUE(rv$batch_active),
      "Another workflow stage is currently running."
    ),
    need(
      length(chemical_keys) > 0,
      paste("No chemicals are available for", stage_label, ".")
    )
  )

  valid_keys <- intersect(
    chemical_keys,
    names(chemical_name_lookup())
  )

  validate(
    need(
      length(valid_keys) > 0,
      paste(
        "No matched DESeq2/BMDExpress chemicals are available for",
        stage_label,
        "."
      )
    )
  )

  rv$batch_active <- TRUE
  rv$batch_started_at <- Sys.time()
  rv$run_id <- paste0(
    "run_",
    format(rv$batch_started_at, "%Y%m%d_%H%M%S")
  )

  ensure_status_rows(valid_keys)

  failed_count <- 0L
  completed_count <- 0L

  shiny::withProgress(
    message = stage_label,
    detail = "Preparing selected chemicals.",
    value = 0,
    {
      for (chemical_key in valid_keys) {
        chemical_name <- chemical_name_lookup()[[chemical_key]]

        set_stage_status(
          chemical_key = chemical_key,
          stage = stage,
          status = "running",
          message = paste(stage_label, "running for", chemical_name)
        )

        result <- ensure_chemical_result(chemical_key)
        stage_warnings <- character()

        stage_result <- tryCatch(
          withCallingHandlers(
            stage_function(
              chemical_key = chemical_key,
              result = result
            ),
            warning = function(w) {
              stage_warnings <<- c(
                stage_warnings,
                conditionMessage(w)
              )

              invokeRestart("muffleWarning")
            }
          ),
          error = function(e) e
        )

        if (inherits(stage_result, "error")) {
          failed_count <- failed_count + 1L

          result$errors[[stage]] <- stage_result$message
          if (stage %in% c("signature_construction", "connectivity_mapping", "pathway_enrichment", "target_extraction")) {
            result$extraction_ready <- FALSE
            result$scored_targets <- tibble::tibble()
          }
          if (identical(stage, "target_scoring")) result$scored_targets <- tibble::tibble()
          if (identical(stage, "connectivity_mapping")) result$connectivity_available <- FALSE
          if (identical(stage, "pathway_enrichment")) result$pathway_available <- FALSE
          result$overall_status <- "completed_with_warning"

          rv$chemical_results[[chemical_key]] <- result

          set_stage_status(
            chemical_key = chemical_key,
            stage = stage,
            status = "failed",
            error_message = stage_result$message
          )

          store_partial_result(
            chemical_key,
            result
          )

          showNotification(
            paste(
              stage_label,
              "failed for",
              chemical_name,
              ":",
              stage_result$message
            ),
            type = "warning",
            duration = 10
          )
        } else {
          result <- stage_result

          if (length(stage_warnings) > 0) {
            result$warnings <- unique(
              c(
                result$warnings,
                stage_warnings
              )
            )
          }

          result$errors[[stage]] <- NULL

          if (identical(stage, "target_scoring")) {
            result$overall_status <- if (length(result$errors) > 0) {
              "completed_with_warning"
            } else {
              "completed"
            }
          } else {
            result$overall_status <- "in_progress"
          }

          rv$chemical_results[[chemical_key]] <- result

          set_stage_status(
            chemical_key = chemical_key,
            stage = stage,
            status = if (length(stage_warnings) > 0) {
              "completed_with_warning"
            } else {
              "completed"
            },
            warning = if (length(stage_warnings) > 0) {
              paste(unique(stage_warnings), collapse = " | ")
            } else {
              NULL
            }
          )

          store_partial_result(
            chemical_key,
            result
          )

          completed_count <- completed_count + 1L
        }

        shiny::incProgress(
          amount = 1 / length(valid_keys),
          detail = paste(
            chemical_name,
            "—",
            stage_label
          )
        )
      }
    }
  )

  rv$batch_active <- FALSE

  rv$run_log <- append_run_log(
    run_log = rv$run_log,
    run_id = rv$run_id,
    event = "stage_batch_finished",
    status = if (failed_count > 0) {
      "completed_with_warning"
    } else {
      "completed"
    },
    message = paste(
      stage_label,
      "finished:",
      completed_count,
      "completed;",
      failed_count,
      "failed."
    ),
    app_version = APP_VERSION
  )

  display_keys <- available_result_keys()

  if (length(display_keys) > 0) {
    updateSelectInput(
      session,
      "display_chemical_key",
      selected = display_keys[[1]]
    )

    sync_displayed_batch_result(
      display_keys[[1]]
    )
  }

  if (failed_count > 0) {
    showNotification(
      paste(
        stage_label,
        "finished with",
        failed_count,
        "failed chemical(s)."
      ),
      type = "warning",
      duration = 10
    )
  } else {
    showNotification(
      paste(
        stage_label,
        "completed for",
        completed_count,
        "chemical(s)."
      ),
      type = "message"
    )
  }
}
  append_stage_log <- function(
    chemical_key,
    stage,
    event,
    status,
    message = NA_character_,
    warning = NA_character_,
    error = NA_character_,
    elapsed_seconds = NA_real_
  ) {
    chemical_names <- chemical_name_lookup()

    if (is.null(rv$run_id) || !nzchar(rv$run_id)) {
      rv$run_id <- paste0(
        "run_",
        format(Sys.time(), "%Y%m%d_%H%M%S")
      )
    }

    rv$run_log <- append_run_log(
      run_log = rv$run_log,
      run_id = rv$run_id,
      chemical_key = chemical_key,
      chemical_name = chemical_names[[chemical_key]],
      stage = stage,
      event = event,
      status = status,
      message = message,
      warning = warning,
      error = error,
      elapsed_seconds = elapsed_seconds,
      app_version = APP_VERSION
    )
  }

  set_stage_status <- function(
    chemical_key,
    stage,
    status,
    message = NULL,
    warning = NULL,
    error_message = NULL
  ) {
    ensure_status_rows(chemical_key)

    rv$run_status <- update_run_status(
      status_table = rv$run_status,
      chemical_key = chemical_key,
      stage = stage,
      status = status,
      message = message,
      warning = warning,
      error_message = error_message
    )

    status_row <- rv$run_status |>
      dplyr::filter(
        chemical_key == !!chemical_key,
        stage == !!stage
      )

    append_stage_log(
      chemical_key = chemical_key,
      stage = stage,
      event = "stage_update",
      status = status,
      message = message %||% NA_character_,
      warning = warning %||% NA_character_,
      error = error_message %||% NA_character_,
      elapsed_seconds = status_row$elapsed_seconds[[1]]
    )
  }

  store_partial_result <- function(chemical_key, result) {
    result$completed_at <- Sys.time()

    if (
      is.null(result$overall_status) ||
        result$overall_status %in%
          c(
            "queued",
            "running",
            "in_progress"
          )
    ) {
      result$overall_status <- "in_progress"
    }

    rv$chemical_results[[chemical_key]] <- result

    set_stage_status(
      chemical_key = chemical_key,
      stage = "result_storage",
      status = "completed",
      message = "Stored current result."
    )
  }

  selected_stage_keys <- function() {
    rv$selected_chemical_keys
  }

  all_matched_stage_keys <- function() {
    rv$chemical_manifest |>
      dplyr::filter(ready_for_signature) |>
      dplyr::pull(chemical_key)
  }

  keys_with_signature <- function() {
    keys <- names(rv$chemical_results)

    keys[vapply(
      rv$chemical_results,
      function(result) {
        !is.null(result$signature) &&
          nrow(result$signature) > 0
      },
      logical(1)
    )]
  }

 

  observeEvent(input$clear_batch_results, {
    validate(
      need(
        !isTRUE(rv$batch_active),
        "Cannot clear stored results while a workflow stage is running."
      )
    )

    rv$chemical_results <- list()
    rv$run_status <- empty_run_status()
    rv$run_log <- empty_run_log()
    rv$run_id <- NULL
    rv$comparative_results <- list()
    rv$comparative_log <- ""

    clear_downstream_results()

    updateSelectInput(
      session,
      "display_chemical_key",
      choices = character(),
      selected = character()
    )

    showNotification(
      "Stored analysis results, comparative results, workflow status, and run log were cleared.",
      type = "message"
    )
  })

  output$batch_progress_bar <- renderUI({
    progress <- calculate_overall_progress(rv$run_status)

    tags$div(
      class = "progress",
      style = "height: 26px; margin-top: 10px;",
      tags$div(
        class = "progress-bar progress-bar-striped active",
        role = "progressbar",
        style = paste0(
          "width: ",
          progress$percent_complete,
          "%;"
        ),
        `aria-valuenow` = progress$percent_complete,
        `aria-valuemin` = 0,
        `aria-valuemax` = 100,
        paste0(
          progress$percent_complete,
          "% workflow stages resolved"
        )
      )
    )
  })

  output$batch_progress_summary <- renderPrint({
    progress <- calculate_overall_progress(rv$run_status)

    cat(
      "Workflow-stage progress:",
      progress$percent_complete,
      "%\n"
    )

    cat(
      "Resolved stages:",
      progress$resolved_stages,
      "of",
      progress$total_stages,
      "\n"
    )

    cat(
      "Chemicals with stored results:",
      length(available_result_keys()),
      "\n"
    )

    cat(
      "Chemicals with failed stages:",
      progress$failed_chemicals,
      "\n"
    )
  })

  output$batch_current_status <- renderPrint({
    progress <- calculate_overall_progress(rv$run_status)

    cat(
      "Current chemical:",
      ifelse(
        is.na(progress$current_chemical),
        "none",
        progress$current_chemical
      ),
      "\n"
    )

    cat(
      "Current stage:",
      ifelse(
        is.na(progress$current_stage),
        "none",
        format_batch_stage(progress$current_stage)
      ),
      "\n"
    )

    cat(
      "Elapsed time:",
      round(progress$elapsed_seconds, 1),
      "seconds\n"
    )

    cat(
      "\nWorkflow state:",
      ifelse(
        isTRUE(rv$batch_active),
        "running",
        "idle"
      ),
      "\n"
    )
  })

  output$batch_stage_status_table <- renderDT({
    validate(
      need(
        nrow(rv$run_status) > 0,
        "No analysis stages have been run."
      )
    )

    DT::datatable(
      rv$run_status |>
        dplyr::mutate(
          stage = vapply(
            stage,
            format_batch_stage,
            character(1)
          )
        ),
      rownames = FALSE,
      filter = "top",
      options = list(
        pageLength = 20,
        scrollX = TRUE,
        order = list(
          list(0, "asc")
        )
      )
    )
  })

  output$download_run_log <- downloadHandler(
    filename = function() {
      paste0(
        "chemical_target_findr_run_log_",
        format(Sys.time(), "%Y%m%d_%H%M%S"),
        ".csv"
      )
    },
    content = function(file) {
      readr::write_csv(
        rv$run_log,
        file
      )
    }
  )
  # ----------------------------------------------------------
  # Stored-result selector and combined display helpers
  # ----------------------------------------------------------

  observeEvent(
    available_result_keys(),
    {
      keys <- available_result_keys()

      result_labels <- vapply(
        keys,
        function(key) {
          result <- rv$chemical_results[[key]]

          paste0(
            result$chemical_name,
            " [",
            key,
            "] — ",
            result$overall_status
          )
        },
        character(1)
      )

      selector_choices <- c(
        "__all__" = "All stored chemicals",
        stats::setNames(keys, result_labels)
      )

      current_selection <- isolate(
        input$display_chemical_key
      )

      if (length(keys) == 0) {
        updateSelectInput(
          session,
          "display_chemical_key",
          choices = character(),
          selected = character()
        )

        return()
      }

      selected_value <- current_selection

      if (
        is.null(selected_value) ||
          !selected_value %in% names(selector_choices)
      ) {
        selected_value <- keys[[1]]
      }

      freezeReactiveValue(
        input,
        "display_chemical_key"
      )

      updateSelectInput(
        session,
        "display_chemical_key",
        choices = selector_choices,
        selected = selected_value
      )
    },
    ignoreInit = FALSE
  )

  observeEvent(
    input$display_chemical_key,
    {
      req(input$display_chemical_key)

      if (!identical(input$display_chemical_key, "__all__")) {
        sync_displayed_batch_result(
          input$display_chemical_key
        )
      }
    },
    ignoreInit = TRUE
  )

  display_all_chemicals <- reactive({
    identical(
      input$display_chemical_key,
      "__all__"
    )
  })

  selected_stored_result <- reactive({
    selected_key <- input$display_chemical_key

    if (
      is.null(selected_key) ||
        identical(selected_key, "__all__") ||
        !selected_key %in% names(rv$chemical_results)
    ) {
      return(NULL)
    }

    rv$chemical_results[[selected_key]]
  })

  combined_connectivity_results <- reactive({
    keys <- available_result_keys()

    if (length(keys) == 0) {
      return(tibble::tibble())
    }

    purrr::imap_dfr(
      rv$chemical_results[keys],
      function(result, chemical_key) {
        connectivity <- result$connectivity

        if (is.null(connectivity) || nrow(connectivity) == 0) {
          return(tibble::tibble())
        }

        tryCatch(
          {
            filter_positive_connectivity(connectivity) |>
              dplyr::mutate(
                chemical_key = chemical_key,
                chemical_name = result$chemical_name,
                .before = 1
              )
          },
          error = function(e) {
            tibble::tibble()
          }
        )
      }
    )
  })

  combined_pathway_results <- reactive({
    keys <- available_result_keys()

    if (length(keys) == 0) {
      return(tibble::tibble())
    }

    purrr::imap_dfr(
      rv$chemical_results[keys],
      function(result, chemical_key) {
        pathway_table <- result$pathway_table

        if (is.null(pathway_table) || nrow(pathway_table) == 0) {
          return(tibble::tibble())
        }

        tibble::as_tibble(pathway_table) |>
          dplyr::mutate(
            chemical_key = chemical_key,
            chemical_name = result$chemical_name,
            .before = 1
          )
      }
    )
  })

  pathway_plot_data <- reactive({
    pathway_tbl <- combined_pathway_results()

    if (nrow(pathway_tbl) == 0) {
      return(tibble::tibble())
    }

    pathway_tbl <- standardize_names(pathway_tbl)

    description_col <- find_first_col(
      pathway_tbl,
      c(
        "description",
        "pathway_name",
        "pathway",
        "term",
        "id"
      )
    )

    p_adjust_col <- find_first_col(
      pathway_tbl,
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

    pvalue_col <- find_first_col(
      pathway_tbl,
      c(
        "pvalue",
        "p_value",
        "pval"
      )
    )

    count_col <- find_first_col(
      pathway_tbl,
      c(
        "count",
        "gene_count"
      )
    )

    if (is.na(description_col)) {
      return(tibble::tibble())
    }

    pathway_tbl |>
      dplyr::transmute(
        chemical_key,
        chemical_name,
        pathway = as.character(.data[[description_col]]),
        significance = dplyr::case_when(
          !is.na(p_adjust_col) ~
            parse_num_safe(.data[[p_adjust_col]]),
          !is.na(pvalue_col) ~
            parse_num_safe(.data[[pvalue_col]]),
          TRUE ~ NA_real_
        ),
        gene_count = if (!is.na(count_col)) {
          parse_num_safe(.data[[count_col]])
        } else {
          NA_real_
        }
      ) |>
      dplyr::filter(
        !is.na(pathway),
        pathway != "",
        !is.na(significance),
        is.finite(significance),
        significance > 0
      ) |>
      dplyr::mutate(
        significance = pmin(
          pmax(significance, .Machine$double.xmin),
          1
        ),
        neg_log10_significance = -log10(significance),
        gene_count = dplyr::coalesce(gene_count, 1)
      ) |>
      dplyr::group_by(
        chemical_key,
        chemical_name
      ) |>
      dplyr::arrange(
        significance,
        .by_group = TRUE
      ) |>
      dplyr::slice_head(n = input$dotplot_n) |>
      dplyr::ungroup()
  })
  # ----------------------------------------------------------
  # Phase 3 comparative analysis
  # ----------------------------------------------------------

  comparative_available_keys <- reactive({
    keys <- available_result_keys()

    keys[vapply(
      rv$chemical_results[keys],
      function(x) {
        !is.null(x$scored_targets) &&
          nrow(x$scored_targets) > 0
      },
      logical(1)
    )]
  })

  observeEvent(
    comparative_available_keys(),
    {
      keys <- comparative_available_keys()

      labels <- vapply(
        keys,
        function(key) {
          result <- rv$chemical_results[[key]]

          paste0(
            result$chemical_name,
            " [",
            key,
            "]"
          )
        },
        character(1)
      )

      current_selection <- isolate(
        input$compare_chemical_keys
      )

      if (length(keys) == 0) {
        updateSelectizeInput(
          session,
          "compare_chemical_keys",
          choices = character(),
          selected = character(),
          server = TRUE
        )

        return()
      }

      selected_values <- intersect(
        current_selection %||% character(),
        keys
      )

      # Default to all eligible scored chemicals only when no valid
      # existing comparison selection remains.
      if (
        length(keys) >= 2 &&
          length(selected_values) == 0
      ) {
        selected_values <- keys
      }

      freezeReactiveValue(
        input,
        "compare_chemical_keys"
      )

      updateSelectizeInput(
        session,
        "compare_chemical_keys",
        choices = stats::setNames(keys, labels),
        selected = selected_values,
        server = TRUE
      )
    },
    ignoreInit = FALSE
  )

  update_comparative_status <- function(
    chemical_keys,
    status,
    message = NULL,
    error_message = NULL
  ) {
    ensure_status_rows(chemical_keys)

    for (key in chemical_keys) {
      rv$run_status <- update_run_status(
        status_table = rv$run_status,
        chemical_key = key,
        stage = "comparative_analysis",
        status = status,
        message = message,
        error_message = error_message
      )
    }

    invisible(NULL)
  }

  comparative_selected_keys <- reactive({
    keys <- input$compare_chemical_keys %||% character()

    intersect(keys, comparative_available_keys())
  })

  build_comparative_results <- function() {
    keys <- comparative_selected_keys()

    validate(
      need(
        length(keys) >= 2,
        "Select at least two completed chemicals with scored targets."
      )
    )

    rv$comparative_active <- TRUE

    update_comparative_status(
      keys,
      status = "running",
      message = "Constructing comparative target, connectivity, pathway, and similarity data."
    )

    tryCatch(
      {
        shiny::withProgress(
          message = "Building comparative analysis",
          value = 0,
          {
            shiny::incProgress(
              0.15,
              detail = "Combining target tables."
            )

            combined_targets <- combine_chemical_targets(
              chemical_results = rv$chemical_results,
              chemical_keys = keys,
              min_final_score = input$compare_min_final_score,
              include_exploratory = input$compare_include_exploratory,
              top_n_per_chemical = input$compare_top_n_targets
            )

            filtered_targets <- filter_comparative_targets(
              combined_targets,
              min_chemicals = input$compare_min_chemicals,
              common_only = input$compare_common_only,
              chemical_specific_only = input$compare_specific_only,
              direction_consistent = input$compare_direction_consistent
            )

            shiny::incProgress(
              0.20,
              detail = "Constructing common and chemical-specific target tables."
            )

            common_targets <- common_target_table(
              combined_targets,
              min_chemicals = input$compare_min_chemicals,
              direction_consistent = input$compare_direction_consistent
            )

            specific_targets <- chemical_specific_target_table(
              combined_targets
            )
           score_matrix <- target_score_matrix(
            filtered_targets,
            score_column = "final_score",
            missing_value = 0
          )
            shiny::incProgress(
              0.20,
              detail = "Constructing target-profile cosine similarity."
            )

            profile_matrix <- target_profile_matrix(
              combined_targets = filtered_targets,
              similarity_basis = input$moa_similarity_basis,
              signed = identical(input$moa_signed_mode, "signed"),
              unspecified_direction = input$moa_unspecified_direction
            )

            moa_similarity <- cosine_similarity_matrix(
              profile_matrix
            )

            shiny::incProgress(
              0.20,
              detail = "Combining connectivity data."
            )

            connectivity_long <- combine_connectivity_results(
              chemical_results = rv$chemical_results,
              chemical_keys = keys
            )

            connectivity_mat <- prepare_comparative_connectivity_matrix(
              connectivity_long = connectivity_long,
              top_n_common = input$connectivity_top_n_common,
              similarity_cutoff = input$connectivity_similarity_cutoff,
              missing_as = input$connectivity_missing_as
            )

            shiny::incProgress(
              0.15,
              detail = "Combining pathway enrichment data."
            )

            pathway_long <- combine_pathway_results(
              chemical_results = rv$chemical_results,
              chemical_keys = keys
            )
            pathway_long <- group_comparative_pathways(pathway_long)

            pathway_facet <- prepare_pathway_facet_data(
              pathway_long = pathway_long,
              top_n = input$comparative_pathway_top_n,
              mode = input$comparative_pathway_mode,
              significance = input$comparative_pathway_significance
            )

            pathway_mat <- pathway_score_matrix(
              pathway_facet,
              score_column = "neg_log10_significance",
              missing_value = 0
            )

            shiny::incProgress(
              0.10,
              detail = "Storing comparative results."
            )

            rv$comparative_results <- list(
              chemical_keys = keys,
              combined_targets = combined_targets,
              filtered_targets = filtered_targets,
              common_targets = common_targets,
              specific_targets = specific_targets,
              target_score_matrix = score_matrix,
              target_profile_matrix = profile_matrix,
              moa_similarity = moa_similarity,
              moa_signed = identical(input$moa_signed_mode, "signed"),
              moa_cluster = isTRUE(input$moa_cluster),
              moa_print_values = isTRUE(input$moa_print_values),
              connectivity_long = connectivity_long,
              connectivity_matrix = connectivity_mat,
              pathway_long = pathway_long,
              pathway_facet = pathway_facet,
              pathway_matrix = pathway_mat,
              completed_at = Sys.time()
            )
          }
        )

        update_comparative_status(
          keys,
          status = "completed",
          message = "Comparative analysis completed."
        )

        rv$comparative_log <- paste(
          "Comparative analysis completed.",
          "\nChemicals:",
          length(keys),
          "\nCombined target rows:",
          nrow(rv$comparative_results$combined_targets),
          "\nCommon targets:",
          nrow(rv$comparative_results$common_targets),
          "\nConnectivity rows:",
          nrow(rv$comparative_results$connectivity_long),
          "\nPathway rows:",
          nrow(rv$comparative_results$pathway_long)
        )

        showNotification(
          "Comparative analysis completed.",
          type = "message"
        )
      },
      error = function(e) {
        update_comparative_status(
          keys,
          status = "failed",
          error_message = e$message
        )

        rv$comparative_log <- paste(
          "Comparative analysis error:",
          e$message
        )

        showNotification(
          paste("Comparative analysis error:", e$message),
          type = "error",
          duration = 12
        )
      },
      finally = {
        rv$comparative_active <- FALSE
      }
    )
  }

  observeEvent(input$run_comparative_analysis, {
    build_comparative_results()
  })
observeEvent(input$replot_moa_similarity, {
  tryCatch(
    {
      if (isTRUE(rv$comparative_active)) {
        stop("Wait for comparative analysis to finish.")
      }

      results <- rv$comparative_results
      targets <- results$filtered_targets

      if (is.null(targets) || nrow(targets) == 0) {
        stop(
          "Build comparative analysis before replotting cosine similarity."
        )
      }

      signed_mode <- identical(input$moa_signed_mode, "signed")

      new_profile <- target_profile_matrix(
        combined_targets = targets,
        similarity_basis = input$moa_similarity_basis,
        signed = signed_mode,
        unspecified_direction = input$moa_unspecified_direction
      )

      if (nrow(new_profile) < 2 || ncol(new_profile) == 0) {
        stop(
          "The selected profile settings leave fewer than two ",
          "chemicals with usable target profiles."
        )
      }

      new_similarity <- cosine_similarity_matrix(new_profile)

      # Update all related results together so plot, table, and CSV agree.
      results$target_profile_matrix <- new_profile
      results$moa_similarity <- new_similarity
      results$moa_signed <- signed_mode
      results$moa_cluster <- isTRUE(input$moa_cluster)
      results$moa_print_values <- isTRUE(input$moa_print_values)

      rv$comparative_results <- results

      showNotification(
        "Cosine similarity plot, table, and download updated.",
        type = "message"
      )
    },
    error = function(e) {
      showNotification(
        paste("Could not replot cosine similarity:", conditionMessage(e)),
        type = "error",
        duration = 12
      )
    }
  )
})
  output$comparative_status <- renderPrint({
    cat(rv$comparative_log)

    if (length(comparative_selected_keys()) < 2) {
      cat(
        "\n\nAt least two completed chemicals with scored targets are required."
      )
    }
  })

  output$comparative_targets_table <- renderDT({
    data <- rv$comparative_results$filtered_targets

    validate(
      need(
        !is.null(data) && nrow(data) > 0,
        "Build comparative analysis to display filtered combined targets."
      )
    )

    DT::datatable(
      data,
      filter = "top",
      options = list(
        pageLength = 20,
        scrollX = TRUE
      ),
      rownames = FALSE
    )
  })

  output$common_targets_table <- renderDT({
    data <- rv$comparative_results$common_targets

    validate(
      need(
        !is.null(data) && nrow(data) > 0,
        "No common targets meet the current criteria."
      )
    )

    DT::datatable(
      data,
      options = list(
        pageLength = 15,
        scrollX = TRUE
      ),
      rownames = FALSE
    )
  })

  output$specific_targets_table <- renderDT({
    data <- rv$comparative_results$specific_targets

    validate(
      need(
        !is.null(data) && nrow(data) > 0,
        "No chemical-specific targets are available."
      )
    )

    DT::datatable(
      data,
      options = list(
        pageLength = 15,
        scrollX = TRUE
      ),
      rownames = FALSE
    )
  })

  output$moa_similarity_plot <- renderPlotly({
    similarity_matrix <- rv$comparative_results$moa_similarity

    validate(
      need(
        !is.null(similarity_matrix) &&
          is.matrix(similarity_matrix) &&
          nrow(similarity_matrix) >= 2 &&
          ncol(similarity_matrix) >= 2,
        "Build comparative analysis using at least two chemicals with target profiles."
      )
    )

    finite_values <- similarity_matrix[
      is.finite(similarity_matrix)
    ]

    validate(
      need(
        length(finite_values) > 0,
        "MOA similarity is unavailable because the selected chemical target profiles contain no non-zero comparable values."
      )
    )
cat("\nSimilarity range:", range(similarity_matrix, na.rm = TRUE), "\n")
cat(
  "Signed mode used to build matrix:",
  rv$comparative_results$moa_signed,
  "\n"
)
print(round(similarity_matrix, 3))
    make_similarity_plotly(
      similarity_matrix = similarity_matrix,
      print_values = isTRUE(rv$comparative_results$moa_print_values),
      cluster = isTRUE(rv$comparative_results$moa_cluster),
      signed = isTRUE(rv$comparative_results$moa_signed)
    )
  })

  output$moa_similarity_table <- renderDT({
    matrix <- rv$comparative_results$moa_similarity

    validate(
      need(
        !is.null(matrix) && nrow(matrix) > 0,
        "No MOA similarity matrix is available."
      )
    )

    table <- tibble::as_tibble(
      as.data.frame(matrix),
      rownames = "chemical_key"
    )

    DT::datatable(
      table,
      options = list(
        pageLength = 15,
        scrollX = TRUE
      ),
      rownames = FALSE
    )
  })

  connectivity_heatmap_matrix <- eventReactive(
    list(input$replot_connectivity_heatmap, rv$project_revision,
         rv$comparative_results$completed_at),
    {
      connectivity_long <- rv$comparative_results$connectivity_long

      validate(
        need(
          !is.null(connectivity_long) &&
            nrow(connectivity_long) > 0,
          "Build comparative analysis before plotting the connectivity heatmap."
        )
      )

      matrix <- prepare_comparative_connectivity_matrix(
        connectivity_long = connectivity_long,
        top_n_common = input$connectivity_top_n_common %||% rv$project_settings$connectivity_top_n_common %||% 20,
        similarity_cutoff = input$connectivity_similarity_cutoff %||% rv$project_settings$connectivity_similarity_cutoff %||% 0,
        missing_as = input$connectivity_missing_as %||% rv$project_settings$connectivity_missing_as %||% "NA"
      )

      validate(
        need(
          nrow(matrix) > 0 && ncol(matrix) > 0,
          "No connectivity results meet the current heatmap criteria."
        )
      )

      matrix
    },
    # Evaluate on first use so the heatmap and its CSV work without a manual replot.
    ignoreInit = FALSE
  )

  output$comparative_connectivity_heatmap_container <- renderUI({
    matrix <- connectivity_heatmap_matrix()
    req(nrow(matrix) > 0, ncol(matrix) > 0)
    plotOutput("comparative_connectivity_heatmap",
               width = paste0(connectivity_heatmap_width(matrix), "px"),
               height = "650px")
  })

  output$comparative_connectivity_heatmap <- renderPlot({
    matrix <- connectivity_heatmap_matrix()

    validate(
      need(
        !is.null(matrix) &&
          nrow(matrix) > 0 &&
          ncol(matrix) > 0,
        "Build comparative analysis, then click Replot connectivity heatmap."
      )
    )

    make_connectivity_heatmap(
      connectivity_matrix = matrix,
      cluster_rows = input$connectivity_cluster_rows,
      cluster_columns = input$connectivity_cluster_columns
    )
  })
comparative_pathway_plot_data <- eventReactive(
  list(input$replot_comparative_pathways, input$comparative_pathway_top_n,
       input$comparative_pathway_mode, input$comparative_pathway_significance, rv$project_revision),
  {
    pathway_long <- rv$comparative_results$pathway_long

    validate(
      need(
        !is.null(pathway_long) &&
          nrow(pathway_long) > 0,
        "Build comparative analysis before plotting comparative pathways."
      )
    )

    saved <- rv$project_settings
    pathway_data <- prepare_pathway_facet_data(
      pathway_long = pathway_long,
      top_n = if (!is.null(saved)) saved$comparative_pathway_top_n %||% 15 else input$comparative_pathway_top_n,
      mode = if (!is.null(saved)) saved$comparative_pathway_mode %||% "all" else input$comparative_pathway_mode,
      significance = if (!is.null(saved)) saved$comparative_pathway_significance %||% "p.adjust" else input$comparative_pathway_significance
    )
    observeEvent(list(input$replot_comparative_pathways, input$comparative_pathway_top_n,
                      input$comparative_pathway_mode, input$comparative_pathway_significance),
                 { rv$project_settings <- NULL }, priority = 100, ignoreInit = TRUE)

    validate(
      need(
        nrow(pathway_data) > 0,
        "No pathways meet the selected comparative pathway criteria."
      )
    )

    pathway_data
  },
  ignoreInit = TRUE
)

output$comparative_pathway_plot_container <- renderUI({
  data <- comparative_pathway_plot_data()
  req(nrow(data) > 0)
  plotOutput("comparative_pathway_plot",
             width = paste0(comparative_pathway_plot_width(data), "px"),
             height = paste0(pathway_plot_height(data), "px"))
})

comparative_pathway_plot <- reactive({
  pathway_data <- comparative_pathway_plot_data()

  validate(
    need(
      !is.null(pathway_data) &&
        nrow(pathway_data) > 0,
        "Build comparative analysis, then click Replot faceted pathways."
    )
  )

  make_pathway_facet_plot(
    pathway_data
  )
})
output$comparative_pathway_plot <- renderPlot({ comparative_pathway_plot() })
  output$target_overlap_plot <- renderPlot({
    data <- rv$comparative_results$filtered_targets

    validate(
      need(
        !is.null(data) && nrow(data) > 0,
        "No target overlap data are available."
      )
    )

    make_target_upset_plot(data)
  })

  make_target_upset_plot <- function(combined_targets) {
    if (is.null(combined_targets) || nrow(combined_targets) == 0) {
      return(
        ggplot2::ggplot() +
          ggplot2::theme_void() +
          ggplot2::ggtitle("No target overlap data are available")
      )
    }

    target_membership <- combined_targets |>
      dplyr::filter(
        !is.na(target),
        target != "",
        !is.na(chemical_key),
        chemical_key != ""
      ) |>
      dplyr::distinct(
        target,
        chemical_key
      ) |>
      dplyr::mutate(
        present = TRUE
      ) |>
      tidyr::pivot_wider(
        names_from = chemical_key,
        values_from = present,
        values_fill = list(present = FALSE)
      )

    chemical_columns <- setdiff(
      names(target_membership),
      "target"
    )

    if (length(chemical_columns) < 2) {
      return(
        make_target_overlap_barplot(
          combined_targets
        ) +
          ggplot2::ggtitle(
            "Target overlap: at least two chemicals are required for an UpSet plot"
          )
      )
    }

    if (!requireNamespace("ComplexUpset", quietly = TRUE)) {
      return(
        make_target_overlap_barplot(
          combined_targets
        ) +
          ggplot2::ggtitle(
            "Target overlap (install ComplexUpset for an UpSet plot)"
          )
      )
    }

    ComplexUpset::upset(
      target_membership,
      intersect = chemical_columns,
      name = "Targets",
      min_size = 1,
      width_ratio = 0.25,
      themes = ComplexUpset::upset_modify_themes(list(
        'intersections_matrix' = theme(axis.text.y = element_text(size = 15)),
      'overall_sizes' = theme(axis.text.x  = element_text(size = 15)))),
      base_annotations = list(
        "Intersection size" = ComplexUpset::intersection_size(
          counts = TRUE, 
          text = list(size = 5)  
        )
      )
    ) +
      ggplot2::labs(
        title = "Target-set overlap across chemicals",
        subtitle = paste(
          "Each intersection represents targets shared by the indicated",
          "experimental chemical set."
        )
      ) 
  }
  output$target_overlap_table <- renderDT({
    data <- rv$comparative_results$filtered_targets

    validate(
      need(
        !is.null(data) && nrow(data) > 0,
        "No target overlap data are available."
      )
    )

    overlap <- data |>
      dplyr::group_by(target) |>
      dplyr::summarise(
        n_chemicals = dplyr::n_distinct(chemical_key),
        chemicals = paste(
          sort(unique(chemical)),
          collapse = "; "
        ),
        median_score = stats::median(final_score),
        .groups = "drop"
      ) |>
      dplyr::arrange(
        dplyr::desc(n_chemicals),
        dplyr::desc(median_score)
      )

    DT::datatable(
      overlap,
      options = list(
        pageLength = 20,
        scrollX = TRUE
      ),
      rownames = FALSE
    )
  })

  output$download_combined_targets <- downloadHandler(
    filename = function() {
      "combined_chemical_target_table.csv"
    },
    content = function(file) {
      readr::write_csv(
        rv$comparative_results$combined_targets,
        file
      )
    }
  )
output$download_common_targets <- downloadHandler(
  filename = function() {
    "common_targets.csv"
  },
  content = function(file) {
    data <- rv$comparative_results$common_targets

    req(!is.null(data), nrow(data) > 0)
    readr::write_csv(data, file)
  }
)

output$download_specific_targets <- downloadHandler(
  filename = function() {
    "chemical_specific_targets.csv"
  },
  content = function(file) {
    data <- rv$comparative_results$specific_targets

    req(!is.null(data), nrow(data) > 0)
    readr::write_csv(data, file)
  }
)
  output$download_moa_similarity <- downloadHandler(
    filename = function() {
      "target_profile_moa_cosine_similarity.csv"
    },
    content = function(file) {
      matrix <- rv$comparative_results$moa_similarity

      readr::write_csv(
        tibble::as_tibble(
          as.data.frame(matrix),
          rownames = "chemical_key"
        ),
        file
      )
    }
  )

  output$download_combined_connectivity <- downloadHandler(
    filename = function() {
      "combined_connectivity_results.csv"
    },
    content = function(file) {
      readr::write_csv(
        rv$comparative_results$connectivity_long,
        file
      )
    }
  )

  output$download_connectivity_matrix <- downloadHandler(
    filename = function() {
      "chemical_connectivity_matrix.csv"
    },
    content = function(file) {
      matrix <- connectivity_heatmap_matrix()

      readr::write_csv(
        tibble::as_tibble(
          as.data.frame(matrix),
          rownames = "chemical_key"
        ),
        file
      )
    }
  )

  output$download_combined_pathways <- downloadHandler(
    filename = function() {
      "combined_pathway_results.csv"
    },
    content = function(file) {
      readr::write_csv(
        rv$comparative_results$pathway_long,
        file
      )
    }
  )

  output$download_pathway_matrix <- downloadHandler(
    filename = function() {
      "pathway_by_chemical_matrix.csv"
    },
    content = function(file) {
      matrix <- rv$comparative_results$pathway_matrix

      readr::write_csv(
        tibble::as_tibble(
          as.data.frame(matrix),
          rownames = "chemical_key"
        ),
        file
      )
    }
  )

  output$download_pathway_png <- downloadHandler(
  filename = function() {
    "comparative_pathways.png"
  },

  content = function(file) {
    pathway_data <- comparative_pathway_plot_data()

    validate(
      need(
        !is.null(pathway_data) &&
          nrow(pathway_data) > 0,
        "Click Replot faceted pathways before downloading the pathway plot."
      )
    )

    plot <- comparative_pathway_plot()

    ggplot2::ggsave(
      filename = file,
      plot = plot,
      width = max(12, comparative_pathway_plot_width(pathway_data) / 100),
      height = max(4, pathway_plot_height(pathway_data) / 100),
      dpi = 150,
      limitsize = FALSE
    )
  }
)
  output$download_pathway_pdf <- downloadHandler(
  filename = function() {
    "comparative_pathways.pdf"
  },

  content = function(file) {
    pathway_data <- comparative_pathway_plot_data()

    validate(
      need(
        !is.null(pathway_data) &&
          nrow(pathway_data) > 0,
        "Click Replot faceted pathways before downloading the pathway plot."
      )
    )

    plot <- comparative_pathway_plot()

    ggplot2::ggsave(
      filename = file,
      plot = plot,
      width = max(12, comparative_pathway_plot_width(pathway_data) / 100),
      height = max(4, pathway_plot_height(pathway_data) / 100),
      limitsize = FALSE
    )
  }
)
  # ----------------------------------------------------------
  # Signature
  # ----------------------------------------------------------

  run_signature_stage <- function(chemical_keys) {
    run_stage_for_chemicals(
      chemical_keys = chemical_keys,
      stage = "signature_construction",
      stage_label = "Signature construction",

      stage_function = function(chemical_key, result) {
        inputs <- get_chemical_inputs(chemical_key)

        if (
          is.null(inputs$deg) ||
            nrow(inputs$deg) == 0
        ) {
          stop(
            "DESeq2 input is unavailable or contains zero rows."
          )
        }

        signature_mode <- input$signature_mode %||%
          "bmd_filtered"

        set_stage_status(
          chemical_key,
          "input_validation",
          "running",
          "Validating input for selected signature mode."
        )

        if (identical(signature_mode, "bmd_filtered")) {
          if (
            is.null(inputs$bmd) ||
              nrow(inputs$bmd) == 0
          ) {
            stop(
              "BMD-filtered signature mode requires matched BMDExpress3 data. ",
              "Upload BMDExpress3 data or select DESeq2-only signature mode."
            )
          }

          set_stage_status(
            chemical_key,
            "input_validation",
            "completed",
            "DESeq2 and BMDExpress3 input validated."
          )

          signature <- build_ranked_signature(
            bmd_df = inputs$bmd,
            deg_df = inputs$deg,
            fdr_cutoff = input$fdr_cutoff,
            p_cutoff = input$p_cutoff,
            min_abs_logfc = input$min_abs_logfc,
            max_genes = input$max_genes
          )

          signature_mode_label <- "BMD-filtered DESeq2"
        } else {
          set_stage_status(
            chemical_key,
            "input_validation",
            "completed_with_warning",
            message = paste(
              "DESeq2-only signature mode selected. ",
              "No BMDExpress filtering was applied."
            ),
            warning = "Results are not BMD-supported."
          )

          signature <- build_deseq2_only_signature(
            deg_df = inputs$deg,
            deg_fdr_cutoff = input$deg_fdr_cutoff,
            min_abs_logfc = input$min_abs_logfc,
            max_genes = input$max_genes
          )

          signature_mode_label <- "DESeq2-only"
        }

        if (nrow(signature) == 0) {
          stop(
            "No genes passed the selected signature filters."
          )
        }

        attr(signature, "signature_mode") <- signature_mode_label

        # New signature invalidates downstream derived results.
        result$signature <- signature
        result$signature_mode <- signature_mode_label
        result$connectivity <- NULL
        result$pathway_object <- NULL
        result$pathway_table <- tibble::tibble()
        result$connectivity_available <- FALSE
        result$pathway_available <- FALSE
        result$extraction_ready <- FALSE
        result$connectivity_compounds <- tibble::tibble()
        result$connectivity_targets <- tibble::tibble()
        result$pathway_targets <- tibble::tibble()
        result$reference_evidence <- tibble::tibble()
        result$user_ctd_evidence <- tibble::tibble()
        result$scored_targets <- tibble::tibble()
        result$exploratory <- identical(
          signature_mode,
          "deg_only"
        )

        result
      }
    )
  }

  observeEvent(input$build_signature, {
    run_signature_stage(
      selected_stage_keys()
    )
  })

  observeEvent(input$build_signature_all, {
    run_signature_stage(
      all_matched_stage_keys()
    )
  })
  output$signature_summary <- renderPrint({
    req(rv$signature)
signature_mode <- attr(
  rv$signature,
  "signature_mode"
) %||%
  "Unknown"
cat(
  "Signature mode:",
  signature_mode,
  "\n"
)

if (identical(signature_mode, "DESeq2-only")) {
  cat(
    "Note: This signature was built without BMDExpress3 filtering.\n"
  )
}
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
        title = paste(
          attr(rv$signature, "signature_mode") %||% "DESeq2",
          "signature"
        )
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

  run_connectivity_stage <- function(chemical_keys) {
    run_stage_for_chemicals(
      chemical_keys = chemical_keys,
      stage = "connectivity_mapping",
      stage_label = "Connectivity mapping",
      stage_function = function(chemical_key, result) {
        if (
          is.null(result$signature) ||
            nrow(result$signature) == 0
        ) {
          stop(
            "Build a signature for this chemical before running connectivity mapping."
          )
        }

        filter_threshold <- input$drugfindr_filter_threshold

        if (
          is.null(filter_threshold) ||
            is.na(filter_threshold) ||
            filter_threshold <= 0
        ) {
          filter_threshold <- NULL
        }

        cell_line <- input$drugfindr_cell_line

        if (is.null(cell_line) || !nzchar(cell_line)) {
          cell_line <- NULL
        }

        result$connectivity <- run_drugfindr_connectivity(
          signature_df = result$signature,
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
        result$connectivity_available <- TRUE
        result$extraction_ready <- FALSE

        # Must rerun target extraction/scoring after changing connectivity.
        result$connectivity_compounds <- tibble::tibble()
        result$connectivity_targets <- tibble::tibble()
        result$scored_targets <- tibble::tibble()

        result
      }
    )
  }

  observeEvent(input$run_connectivity, {
    run_connectivity_stage(
      selected_stage_keys()
    )
  })

  observeEvent(input$run_connectivity_all, {
    run_connectivity_stage(
      keys_with_signature()
    )
  })
  observeEvent(input$connectivity_upload, {
    selected_key <- input$display_chemical_key

    validate(
      need(
        !is.null(selected_key) &&
          !identical(selected_key, "__all__"),
        "Choose one stored chemical in the sidebar before uploading external connectivity results."
      )
    )

    tryCatch(
      {
        uploaded <- safe_read_csv(
          input$connectivity_upload$datapath
        )

        positive_connectivity <- filter_positive_connectivity(
          uploaded
        )

        result <- ensure_chemical_result(selected_key)

        result$connectivity <- positive_connectivity
        result$connectivity_available <- TRUE
        result$extraction_ready <- FALSE
        result$connectivity_compounds <- tibble::tibble()
        result$connectivity_targets <- tibble::tibble()
        result$scored_targets <- tibble::tibble()
        result$overall_status <- "in_progress"

        rv$chemical_results[[selected_key]] <- result

        set_stage_status(
          selected_key,
          "connectivity_mapping",
          "completed_with_warning",
          message = "External connectivity results uploaded.",
          warning = paste(
            "Connectivity results were supplied externally rather than",
            "generated with drugfindR."
          )
        )

        store_partial_result(
          selected_key,
          result
        )

        sync_displayed_batch_result(selected_key)

        showNotification(
          "External connectivity results were stored for the selected chemical.",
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
    if (display_all_chemicals()) {
      positive <- combined_connectivity_results()
    } else {
      req(rv$connectivity)

      positive <- filter_positive_connectivity(
        rv$connectivity
      )
    }

    validate(
      need(
        nrow(positive) > 0,
        "No positive connectivity results are available for the selected display."
      )
    )

    leading_columns <- c(
      "chemical_name",
      "chemical_key",
      "target",
      "similarity"
    )

    display_table <- positive |>
      dplyr::select(
        dplyr::any_of(leading_columns),
        dplyr::everything()
      )

    table <- DT::datatable(
      display_table,
      options = list(
        pageLength = 15,
        scrollX = TRUE,
        order = list(
          list(
            match("similarity", names(display_table)) - 1,
            "desc"
          )
        )
      ),
      rownames = FALSE
    )

    if ("similarity" %in% names(display_table)) {
      table <- DT::formatRound(
        table,
        "similarity",
        digits = 4
      )
    }

    table
  })

output$connectivity_plot <- renderPlotly({
  if (!display_all_chemicals()) {
    req(rv$connectivity)

    plot <- make_connectivity_plot(
      conn_df = rv$connectivity,
      top_n = input$connectivity_plot_n
    )

    return(
      plotly::ggplotly(
        plot,
        tooltip = "text",
        width = NULL,
        height = 600
      )
    )
  }

  all_connectivity <- combined_connectivity_results()

  validate(
    need(
      nrow(all_connectivity) > 0,
      "No positive connectivity results are available across stored chemicals."
    )
  )

  facet_plot_data <- all_connectivity |>
    dplyr::group_by(
      chemical_key,
      chemical_name,
      target
    ) |>
    dplyr::summarise(
      similarity = max(similarity, na.rm = TRUE),
      .groups = "drop"
    ) |>
    dplyr::group_by(
      chemical_key,
      chemical_name
    ) |>
    dplyr::arrange(
      dplyr::desc(similarity),
      .by_group = TRUE
    ) |>
    dplyr::slice_head(
      n = input$connectivity_plot_n
    ) |>
    dplyr::ungroup() |>
    dplyr::mutate(
      target_plot = paste(
        target,
        chemical_key,
        sep = "___"
      ),
      tooltip_text = paste0(
        "Chemical: ", chemical_name,
        "<br>Target: ", target,
        "<br>Similarity: ", signif(similarity, 4)
      )
    )

  validate(
    need(
      nrow(facet_plot_data) > 0,
      "No connectivity targets remain after filtering."
    )
  )

  plot <- ggplot2::ggplot(
    facet_plot_data,
    ggplot2::aes(
      x = similarity,
      y = stats::reorder(target_plot, similarity),
      text = tooltip_text
    )
  ) +
    ggplot2::geom_col(
      fill = "#2C7FB8",
      width = 0.75
    ) +
    ggplot2::facet_grid(
      chemical_name ~ .,
      scales = "free_x",
      space = "free_x"
    ) +
    ggplot2::scale_y_discrete(
      labels = function(x) {
        sub("___.*$", "", x)
      }
    ) +
    ggplot2::theme_bw() +
    ggplot2::labs(
      x = "Positive connectivity similarity",
      y = "Connectivity target",
      title = "Top positive connectivity hits by chemical"
    ) +
    ggplot2::theme(
      strip.text.y = ggplot2::element_text(
        angle = 0,
        face = "bold"
      ),
      axis.text.y = ggplot2::element_text(
        size = 8
      ),
      panel.grid.major.y = ggplot2::element_blank()
    )

  plotly::ggplotly(
    plot,
    tooltip = "text",
    width = NULL,
    height = 650
  )
})

  # ----------------------------------------------------------
  # Pathways
  # ----------------------------------------------------------

  run_pathway_stage <- function(chemical_keys) {
    run_stage_for_chemicals(
      chemical_keys = chemical_keys,
      stage = "pathway_enrichment",
      stage_label = "Pathway enrichment",
      stage_function = function(chemical_key, result) {
        inputs <- get_chemical_inputs(chemical_key)

        if (
          is.null(result$signature) ||
            nrow(result$signature) == 0
        ) {
          stop(
            "Build a signature for this chemical before running pathway enrichment."
          )
        }

        pathway_object <- run_clusterprofiler_enrichment(
          signature_df = result$signature,
          deg_df = inputs$deg,
          pathway_database = input$pathway_database,
          go_ontology = input$go_ontology %||% "BP",
          msig_category = input$msig_category %||% "H",
          msig_subcategory = input$msig_subcategory %||% "",
          significance_measure = input$pathway_significance,
          significance_cutoff = input$pathway_significance_cutoff,
          use_direction = input$pathway_direction
        )

        result$pathway_object <- pathway_object
        result$pathway_table <- enrich_result_to_table(
          pathway_object
        )
        if (nrow(result$pathway_table) > 0) {
          result$pathway_table$pathway_namespace <- input$pathway_database
          result$pathway_table$pathway_ontology <- if (identical(input$pathway_database, "GO")) input$go_ontology %||% "BP" else ""
          result$pathway_table$pathway_direction <- input$pathway_direction %||% "all"
          result$pathway_table <- annotate_pathway_groups(
            result$pathway_table, input$pathway_database,
            if (identical(input$pathway_database, "GO")) input$go_ontology %||% "BP" else "",
            input$pathway_direction %||% "all"
          )
        }
        result$pathway_available <- TRUE
        result$extraction_ready <- FALSE

        # Must rerun pathway target extraction/scoring after changing pathways.
        result$pathway_targets <- tibble::tibble()
        result$scored_targets <- tibble::tibble()

        result
      }
    )
  }

  observeEvent(input$run_pathway, {
    run_pathway_stage(
      selected_stage_keys()
    )
  })

  observeEvent(input$run_pathway_all, {
    run_pathway_stage(
      keys_with_signature()
    )
  })

  output$pathway_status <- renderPrint({
    cat(rv$pathway_log)
  })

  grouped_pathway_plot_data <- reactive({
    keys <- if (display_all_chemicals()) available_result_keys() else input$display_chemical_key
    data <- combine_pathway_results(rv$chemical_results, keys)
    validate(need(nrow(data) > 0, "No retained pathways are available to plot."))
    significance <- switch(input$pathway_significance %||% "adjusted",
                           adjusted = "p.adjust", qvalue = "qvalue", raw = "pvalue")
    data <- prepare_pathway_facet_data(data, top_n = input$dotplot_n,
                                       significance = significance)
    validate(need(nrow(data) > 0, "No pathways have usable significance and gene ratios."))
    data
  })
  output$pathway_dotplot_container <- renderUI({
    height <- if (display_all_chemicals()) {
      pathway_plot_height(grouped_pathway_plot_data())
    } else {
      result <- selected_stored_result()
      req(!is.null(result), !is.null(result$pathway_object), nrow(result$pathway_table) > 0)
      terms <- result$pathway_table
      names(terms)[names(terms) == "id"] <- "pathway_id"
      pathway_plot_height(utils::head(terms, input$dotplot_n))
    }
    plotOutput("pathway_dotplot", height = paste0(height, "px"))
  })
  output$pathway_dotplot <- renderPlot({
    if (!display_all_chemicals()) {
      result <- selected_stored_result()
      req(!is.null(result), !is.null(result$pathway_object), nrow(result$pathway_table) > 0)
      return(make_individual_pathway_plot(result$pathway_object, result$pathway_table, input$dotplot_n))
    }
    make_pathway_facet_plot(grouped_pathway_plot_data(), free_x = FALSE)
  })
  output$pathway_table <- renderDT({
    if (display_all_chemicals()) {
      pathway_tbl <- combined_pathway_results()
    } else {
      req(rv$pathway)
      pathway_tbl <- rv$pathway
    }

    validate(
      need(
        !is.null(pathway_tbl) && nrow(pathway_tbl) > 0,
        "No pathway enrichment results are available for the selected display."
      )
    )

    leading_columns <- c(
      "chemical_name",
      "chemical_key",
      "description",
      "id",
      "pvalue",
      "p_adjust",
      "qvalue",
      "count"
    )

    display_table <- pathway_tbl |>
      dplyr::select(
        dplyr::any_of(leading_columns),
        dplyr::everything()
      )

    DT::datatable(
      display_table,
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

  collect_uploaded_ctd <- function() {
    if (is.null(rv$ctd_input)) return(list(records = tibble::tibble(), errors = character()))
    tables <- list()
    errors <- character()
    for (sheet in names(rv$ctd_input$tables)) {
      parsed <- tryCatch(extract_ctd_targets(rv$ctd_input$tables[[sheet]]), error = function(e) e)
      if (inherits(parsed, "error")) {
        errors <- c(errors, paste("CTD worksheet", sheet, ":", conditionMessage(parsed)))
      } else {
        parsed$ctd_worksheet <- sheet
        tables[[sheet]] <- parsed
      }
    }
    records <- dplyr::bind_rows(tables)
    if (nrow(records)) {
      records <- records |>
        dplyr::group_by(dplyr::across(-ctd_worksheet)) |>
        dplyr::summarise(ctd_worksheet = paste(sort(unique(ctd_worksheet)), collapse = "; "),
                         .groups = "drop")
    }
    list(records = records, errors = errors)
  }

  observeEvent(input$lookup_pubchem, {
    keys <- selected_stage_keys()
    validate(need(length(keys) > 0, "Select at least one experimental chemical."))
    pool <- collect_uploaded_ctd()
    for (key in keys) {
      name <- chemical_name_lookup()[[key]]
      lookup <- tryCatch({
        identity <- pubchem_identity(name)
        resolve_ctd_identity(pool$records, name, identity)
      }, error = function(e) e)
      if (inherits(lookup, "error")) {
        ambiguous <- inherits(lookup, "pubchem_ambiguous")
        lookup_error <- conditionMessage(lookup)
        lookup <- resolve_ctd_identity(pool$records, name)
        if (ambiguous) lookup$records <- lookup$records[0, , drop = FALSE]
        lookup$unresolved <- TRUE
        lookup$warnings <- c(lookup$warnings, paste("PubChem lookup failed:", lookup_error))
      }
      lookup$warnings <- unique(c(lookup$warnings, pool$errors))
      lookup$unresolved <- lookup$unresolved || length(pool$errors) > 0
      rv$identity_matches[[key]] <- lookup
      result <- ensure_chemical_result(key)
      result$extraction_ready <- FALSE
      result$scored_targets <- tibble::tibble()
      rv$chemical_results[[key]] <- result
      rv$scored_targets <- NULL
      if (length(lookup$warnings)) {
        showNotification(paste(name, paste(lookup$warnings, collapse = " | ")),
                         type = "warning", duration = 15)
      } else {
        showNotification(paste("PubChem identity resolved for", name), type = "message")
      }
    }
  })

  run_target_extraction_stage <- function(chemical_keys) {
    run_stage_for_chemicals(
      chemical_keys = chemical_keys,
      stage = "target_extraction",
      stage_label = "Target extraction",
      stage_function = function(chemical_key, result) {
        if (
          is.null(result$signature) ||
            nrow(result$signature) == 0
        ) {
          stop("Build a signature before extracting targets.")
        }

        pool <- collect_uploaded_ctd()
        identity <- rv$identity_matches[[chemical_key]]
        if (is.null(identity)) {
          identity <- resolve_ctd_identity(pool$records, result$chemical_name)
          identity$warnings <- unique(c(identity$warnings, pool$errors))
          identity$unresolved <- identity$unresolved || length(pool$errors) > 0
        }
        user_ctd_evidence <- identity$records
        result$ctd_available <- nrow(user_ctd_evidence) > 0
        result$exploratory <- identical(result$signature_mode, "DESeq2-only") ||
          identity$unresolved || !result$ctd_available
        result$warnings <- setdiff(result$warnings, result$ctd_warnings %||% character())
        result$ctd_warnings <- identity$warnings
        result$warnings <- unique(c(result$warnings, identity$warnings))
        set_stage_status(
          chemical_key, "reference_evidence",
          if (result$ctd_available && !identity$unresolved) "completed" else "completed_with_warning",
          message = paste(nrow(user_ctd_evidence), "uploaded CTD records matched the experimental chemical."),
          warning = if (length(identity$warnings)) paste(identity$warnings, collapse = " | ") else NULL
        )

        connectivity_compounds <- if (
          !isTRUE(result$connectivity_available) ||
            is.null(result$connectivity) ||
            nrow(result$connectivity) == 0
        ) {
          tibble::tibble()
        } else {
          extract_connectivity_compounds(
            result$connectivity
          )
        }

        pathway_targets <- extract_pathway_targets(
          if (isTRUE(result$pathway_available)) result$pathway_table else NULL
        )

        connectivity_targets <- map_connectivity_compounds_to_ctd(
          connectivity_compounds = connectivity_compounds,
          ctd_records = ctd_perturbagen_reference
        )

       matched_reference_evidence <- if (
        nrow(connectivity_targets) > 0 &&
          nrow(ctd_perturbagen_reference) > 0
      ) {
        matched_perturbagen_keys <- connectivity_compounds |>
          dplyr::semi_join(
            connectivity_targets |>
              dplyr::distinct(perturbagen),
            by = c("perturbagen" = "perturbagen")
          ) |>
          dplyr::pull(perturbagen_key) |>
          unique()

        ctd_perturbagen_reference |>
          dplyr::filter(
            chemical_key %in% matched_perturbagen_keys
          )
      } else {
        tibble::tibble()
      }

        result$connectivity_compounds <- connectivity_compounds
        result$connectivity_targets <- connectivity_targets
        result$pathway_targets <- pathway_targets

        # This reference is used only for mapping connectivity compounds.
        result$reference_evidence <- matched_reference_evidence

        # User-uploaded CTD evidence for the experimental chemical itself is
        # retained separately for display in the Target tab.
        result$user_ctd_evidence <- user_ctd_evidence
        result$extraction_ready <- TRUE

        result$scored_targets <- tibble::tibble()

        result
      }
    )
  }

  observeEvent(input$extract_targets, {
    run_target_extraction_stage(
      selected_stage_keys()
    )
  })

  observeEvent(input$extract_targets_all, {
    run_target_extraction_stage(
      keys_with_signature()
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

run_scoring_stage <- function(chemical_keys) {
  run_stage_for_chemicals(
    chemical_keys = chemical_keys,
    stage = "target_scoring",
    stage_label = "Target scoring",

    stage_function = function(chemical_key, result) {
      if (
        is.null(result$signature) ||
          nrow(result$signature) == 0
      ) {
        stop(
          "Build a signature before scoring targets."
        )
      }

      if (!isTRUE(result$extraction_ready)) {
        stop("Run target extraction after changing inputs, identity, connectivity, or pathways.")
      }

      weight_sum <- input$w_connectivity +
        input$w_pathway +
        input$w_ctd +
        input$w_transcriptomic

      if (weight_sum <= 0) {
        stop(
          "At least one target-scoring weight must be greater than zero."
        )
      }

      ctd_evidence <- result$user_ctd_evidence %||%
        tibble::tibble()

      result$scored_targets <- score_targets(
        signature_df = result$signature,

        connectivity_targets = result$connectivity_targets %||%
          tibble::tibble(),

        pathway_targets = result$pathway_targets %||%
          tibble::tibble(),

        ctd_targets = ctd_evidence,

        w_connectivity = input$w_connectivity / weight_sum,
        w_pathway = input$w_pathway / weight_sum,
        w_ctd = input$w_ctd / weight_sum,
        w_transcriptomic = input$w_transcriptomic / weight_sum,
        available = c(
          connectivity = isTRUE(result$connectivity_available) && nrow(ctd_perturbagen_reference) > 0,
          pathway = isTRUE(result$pathway_available),
          ctd = isTRUE(result$ctd_available),
          transcriptomic = TRUE
        )
      )

      if (any(result$scored_targets$n_unscored_pathways > 0)) {
        result$exploratory <- TRUE
        result$warnings <- unique(c(result$warnings,
          "Some pathways lacked usable significance and were excluded from scoring; results are exploratory."))
        warning("Some pathways lacked usable significance and were excluded from scoring; results are exploratory.")
      }
      result$scored_targets$exploratory <- isTRUE(result$exploratory)

      if (nrow(result$scored_targets) == 0) {
        warning(
          "Target scoring completed but returned no scored targets."
        )
      }

      result
    }
  )
}

  observeEvent(input$score_targets, {
    run_scoring_stage(
      selected_stage_keys()
    )
  })

  observeEvent(input$score_targets_all, {
    run_scoring_stage(
      keys_with_signature()
    )
  })
  # ============================================================
# Ranked-target result formatting
# ============================================================

format_ranked_target_results <- function(
  scored_targets,
  chemical_name = NA_character_
) {
  if (
    is.null(scored_targets) ||
      nrow(scored_targets) == 0
  ) {
    return(tibble::tibble())
  }

  scored_targets |>
    dplyr::mutate(
      Chemical = chemical_name,
      Target = target,
      Final_Score = final_score
    ) |>
    dplyr::select(
      Chemical,
      Target,
      Final_Score,
      dplyr::any_of(
        c(
          "BMD",
          "logFC",
          "FDR",
          "direction",
          "n_connectivity_hits",
          "best_abs_connectivity"
        )
      ),
      dplyr::everything()
    )
}

  output$target_score_plot <- renderPlotly({
    scored <- rv$scored_targets

    validate(
      need(
        !is.null(scored) &&
          is.data.frame(scored) &&
          nrow(scored) > 0 &&
          "target" %in% names(scored) &&
          "final_score" %in% names(scored),
        "No ranked target results are available for the selected chemical."
      )
    )

    top_targets <- scored |>
      dplyr::filter(
        !is.na(target),
        target != "",
        !is.na(final_score)
      ) |>
      dplyr::arrange(
        dplyr::desc(final_score)
      ) |>
      dplyr::slice_head(n = 25) |>
      dplyr::mutate(
        target = stats::reorder(
          target,
          final_score
        )
      )

    validate(
      need(
        nrow(top_targets) > 0,
        "No valid target rows are available for plotting."
      )
    )

    plot <- ggplot2::ggplot(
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
          signif(
            dplyr::coalesce(connectivity_component, 0),
            4
          ),
          "<br>Pathway: ",
          signif(
            dplyr::coalesce(pathway_component, 0),
            4
          ),
          "<br>CTD: ",
          signif(
            dplyr::coalesce(ctd_component, 0),
            4
          ),
          "<br>Transcriptomic: ",
          signif(
            dplyr::coalesce(transcriptomic_component, 0),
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
      plot,
      tooltip = "text",
      width = NULL,
      height = 550
    )
  })
  output$scored_targets_table <- renderDT({
    req(rv$scored_targets)

    display_table <- format_ranked_target_results(
      rv$scored_targets,
      chemical_name = selected_stored_result()$chemical_name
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
            rv$scored_targets,
            chemical_name = selected_stored_result()$chemical_name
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
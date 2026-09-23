# R/comparative_plots.R
# Comparative plotting helpers.

cluster_order <- function(
  mat,
  cluster = TRUE,
  missing_for_clustering = c(
    "column_median",
    "zero"
  )
) {
  missing_for_clustering <- match.arg(
    missing_for_clustering
  )

  if (
    is.null(mat) ||
      length(mat) == 0 ||
      nrow(mat) < 2
  ) {
    return(seq_len(nrow(mat)))
  }

  mat <- as.matrix(mat)
  storage.mode(mat) <- "numeric"

  # Preserve the original matrix for visualization. This replacement is
  # used only to obtain a stable clustering order.
  mat[!is.finite(mat)] <- NA_real_

  if (all(is.na(mat))) {
    return(seq_len(nrow(mat)))
  }

  if (missing_for_clustering == "column_median") {
    for (j in seq_len(ncol(mat))) {
      column_values <- mat[, j]

      replacement <- stats::median(
        column_values,
        na.rm = TRUE
      )

      if (!is.finite(replacement)) {
        replacement <- 0
      }

      column_values[is.na(column_values)] <- replacement
      mat[, j] <- column_values
    }
  } else {
    mat[is.na(mat)] <- 0
  }

  # hclust cannot work with nonfinite values.
  if (any(!is.finite(mat))) {
    return(seq_len(nrow(mat)))
  }

  distance <- tryCatch(
    stats::dist(mat),
    error = function(e) NULL
  )

  if (
    is.null(distance) ||
      any(!is.finite(distance))
  ) {
    return(seq_len(nrow(mat)))
  }

  tryCatch(
    stats::hclust(distance)$order,
    error = function(e) seq_len(nrow(mat))
  )
}

make_similarity_heatmap <- function(
  similarity_matrix,
  print_values = TRUE,
  cluster = TRUE,
  signed = FALSE
) {
  if (length(similarity_matrix) == 0) {
    return(
      ggplot2::ggplot() +
        ggplot2::theme_void() +
        ggplot2::ggtitle("No similarity matrix is available")
    )
  }

  order <- cluster_order(similarity_matrix, cluster)

  mat <- similarity_matrix[
    order,
    order,
    drop = FALSE
  ]

  data <- as.data.frame(
    as.table(mat),
    stringsAsFactors = FALSE
  )

  names(data) <- c(
    "chemical_1",
    "chemical_2",
    "similarity"
  )

  limits <- if (signed) c(-1, 1) else c(0, 1)

  p <- ggplot2::ggplot(
    data,
    ggplot2::aes(
      x = chemical_2,
      y = chemical_1,
      fill = similarity,
      text = paste0(
        "Chemical 1: ",
        chemical_1,
        "<br>Chemical 2: ",
        chemical_2,
        "<br>Cosine similarity: ",
        signif(similarity, 4)
      )
    )
  ) +
    ggplot2::geom_tile(color = "white") +
    ggplot2::coord_equal() +
    ggplot2::theme_minimal() +
    ggplot2::labs(
      title = "Target-profile / MOA cosine similarity",
      x = NULL,
      y = NULL,
      fill = "Cosine"
    ) +
    ggplot2::theme(
      axis.text.x = ggplot2::element_text(
        angle = 45,
        hjust = 1
      )
    )

  if (signed) {
    p <- p +
      ggplot2::scale_fill_gradient2(
        low = "#B2182B",
        mid = "white",
        high = "#2166AC",
        midpoint = 0,
        limits = limits,
        na.value = "grey85"
      )
  } else {
    p <- p +
      ggplot2::scale_fill_gradient(
        low = "white",
        high = "#2166AC",
        limits = limits,
        na.value = "grey85"
      )
  }

  if (isTRUE(print_values)) {
    p <- p +
      ggplot2::geom_text(
        ggplot2::aes(
          label = ifelse(
            is.na(similarity),
            "NA",
            sprintf("%.2f", similarity)
          )
        ),
        size = 3
      )
  }

  p
}

make_connectivity_heatmap <- function(
  connectivity_matrix,
  cluster_rows = TRUE,
  cluster_columns = TRUE
) {
  if (
    is.null(connectivity_matrix) ||
      length(connectivity_matrix) == 0 ||
      nrow(connectivity_matrix) == 0 ||
      ncol(connectivity_matrix) == 0
  ) {
    return(
      ggplot2::ggplot() +
        ggplot2::theme_void() +
        ggplot2::ggtitle("No connectivity matrix is available")
    )
  }

  connectivity_matrix <- as.matrix(connectivity_matrix)
  storage.mode(connectivity_matrix) <- "numeric"

  # Preserve NA in the visualization. Nonfinite values are shown as missing.
  connectivity_matrix[
    !is.finite(connectivity_matrix)
  ] <- NA_real_

  row_order <- cluster_order(
    connectivity_matrix,
    cluster = cluster_rows,
    missing_for_clustering = "column_median"
  )

  col_order <- if (
    isTRUE(cluster_columns) &&
      ncol(connectivity_matrix) > 1
  ) {
    cluster_order(
      t(connectivity_matrix),
      cluster = TRUE,
      missing_for_clustering = "column_median"
    )
  } else {
    seq_len(ncol(connectivity_matrix))
  }

  mat <- connectivity_matrix[
    row_order,
    col_order,
    drop = FALSE
  ]

  data <- as.data.frame(
    as.table(mat),
    stringsAsFactors = FALSE
  )

  names(data) <- c(
    "chemical_key",
    "connectivity_target",
    "similarity"
  )

  ggplot2::ggplot(
    data,
    ggplot2::aes(
      x = connectivity_target,
      y = chemical_key,
      fill = similarity,
      text = paste0(
        "Chemical: ",
        chemical_key,
        "<br>Connectivity target: ",
        connectivity_target,
        "<br>Positive similarity: ",
        ifelse(
          is.na(similarity),
          "not observed",
          signif(similarity, 4)
        )
      )
    )
  ) +
    ggplot2::geom_tile(
      color = "white"
    ) +
    ggplot2::scale_fill_gradient(
      low = "white",
      high = "#2C7FB8",
      na.value = "grey85",
      limits = c(0, 1),
      name = "Positive similarity"
    ) +
    ggplot2::theme_minimal() +
    ggplot2::labs(
      title = "Chemical connectivity heatmap",
      subtitle = paste(
        "Missing values remain missing in the plot.",
        "Temporary median imputation is used only for clustering order."
      ),
      x = "Connectivity target / perturbagen",
      y = "Experimental chemical"
    ) +
    ggplot2::theme(
      axis.text.x = ggplot2::element_text(
        angle = 45,
        hjust = 1,
        size = 8
      )
    )
}

# Uses stable pathway IDs and one shared y-axis pathway order.
# The facets are vertically stacked, but pathway labels are shared rather
# than independently reordered per chemical. Empty spaces indicate that a
# pathway was not retained for that chemical.
make_pathway_facet_plot <- function(
  pathway_data,
  free_x = TRUE,
  free_y = NULL
) {
  # Backward compatibility for any remaining older calls.
  if (!is.null(free_y)) {
    free_x <- isTRUE(free_y)
  }

  if (is.null(pathway_data) || nrow(pathway_data) == 0) {
    return(
      ggplot2::ggplot() +
        ggplot2::theme_void() +
        ggplot2::ggtitle("No pathway data are available")
    )
  }

  required_columns <- c(
    "chemical",
    "pathway_id",
    "description",
    "gene_ratio_numeric",
    "Count",
    "neg_log10_significance"
  )

  missing_columns <- setdiff(
    required_columns,
    names(pathway_data)
  )

  if (length(missing_columns) > 0) {
    stop(
      "Pathway facet data are missing required column(s): ",
      paste(missing_columns, collapse = ", ")
    )
  }

  pathway_order <- pathway_data |>
    dplyr::group_by(
      pathway_id,
      description
    ) |>
    dplyr::summarise(
      maximum_significance = max(
        neg_log10_significance,
        na.rm = TRUE
      ),
      .groups = "drop"
    ) |>
    dplyr::arrange(
      maximum_significance,
      description,
      pathway_id
    ) |>
    dplyr::mutate(
      pathway_label = paste(
        description,
        pathway_id,
        sep = "___"
      )
    )

  plot_data <- pathway_data |>
    dplyr::mutate(
      pathway_label = paste(
        description,
        pathway_id,
        sep = "___"
      ),
      pathway_label = factor(
        pathway_label,
        levels = pathway_order$pathway_label
      )
    )

  ggplot2::ggplot(
    plot_data,
    ggplot2::aes(
      x = gene_ratio_numeric,
      y = pathway_label,
      size = Count,
      color = neg_log10_significance
    )
  ) +
    ggplot2::geom_point(
      alpha = 0.85
    ) +
    ggplot2::facet_grid(
      chemical ~ .,
      scales = if (isTRUE(free_x)) "free_x" else "fixed",
      space = "fixed"
    ) +
    ggplot2::scale_y_discrete(
      labels = function(x) {
        sub("___.*$", "", x)
      },
      drop = FALSE
    ) +
    ggplot2::scale_color_gradient(
      low = "#74A9CF",
      high = "#045A8D"
    ) +
    ggplot2::theme_bw() +
    ggplot2::labs(
      title = "Faceted pathway enrichment",
      subtitle = paste(
        "Pathways are matched by stable pathway IDs.",
        "A shared pathway order is used across chemicals."
      ),
      x = "GeneRatio",
      y = "Pathway",
      color = "-log10(significance)",
      size = "Count"
    ) +
    ggplot2::theme(
      strip.text.y = ggplot2::element_text(
        angle = 0,
        face = "bold"
      ),
      axis.text.y = ggplot2::element_text(
        size = 8
      ),
      panel.grid.major.y = ggplot2::element_line(
        color = "grey92",
        linewidth = 0.25
      )
    )
}

make_target_overlap_barplot <- function(combined_targets) {
  if (is.null(combined_targets) || nrow(combined_targets) == 0) {
    return(
      ggplot2::ggplot() +
        ggplot2::theme_void() +
        ggplot2::ggtitle("No target overlap data are available")
    )
  }

  overlap <- combined_targets |>
    dplyr::group_by(target) |>
    dplyr::summarise(
      chemicals = paste(
        sort(unique(chemical)),
        collapse = " + "
      ),
      n_chemicals = dplyr::n_distinct(chemical_key),
      .groups = "drop"
    ) |>
    dplyr::count(
      chemicals,
      n_chemicals,
      name = "n_targets"
    ) |>
    dplyr::arrange(
      dplyr::desc(n_targets),
      dplyr::desc(n_chemicals)
    )

  ggplot2::ggplot(
    overlap,
    ggplot2::aes(
      x = stats::reorder(chemicals, n_targets),
      y = n_targets,
      fill = n_chemicals
    )
  ) +
    ggplot2::geom_col() +
    ggplot2::coord_flip() +
    ggplot2::theme_bw() +
    ggplot2::labs(
      title = "Target-set overlap",
      x = "Chemical intersection",
      y = "Number of targets",
      fill = "Chemicals"
    )
}

make_target_upset_plot <- function(combined_targets) {
  if (is.null(combined_targets) || nrow(combined_targets) == 0) {
    return(
      ggplot2::ggplot() +
        ggplot2::theme_void() +
        ggplot2::ggtitle("No target overlap data are available")
    )
  }

  if (!requireNamespace("ComplexUpset", quietly = TRUE)) {
    return(
      make_target_overlap_barplot(combined_targets) +
        ggplot2::ggtitle(
          "Target overlap: install ComplexUpset for an UpSet plot"
        )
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
      make_target_overlap_barplot(combined_targets) +
        ggplot2::ggtitle(
          "Target overlap: at least two chemicals are required for an UpSet plot"
        )
    )
  }

  ComplexUpset::upset(
    target_membership,
    intersect = chemical_columns,
    name = "Targets",
    min_size = 1,
    width_ratio = 0.25,
    base_annotations = list(
      "Intersection size" = ComplexUpset::intersection_size(
        counts = TRUE
      )
    )
  ) +
    ggplot2::labs(
      title = "Target-set overlap across chemicals",
      subtitle = paste(
        "Each intersection represents targets shared by the indicated",
        "experimental chemical set."
      )
    ) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(
        face = "bold"
      )
    )
}
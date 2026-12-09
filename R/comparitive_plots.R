# R/comparative_plots.R
# Phase 3 plotting helpers.
# ----------------------------------------------------------
# Comparative plot display settings
# ----------------------------------------------------------

COMPARATIVE_AXIS_TEXT_SIZE <- 13
COMPARATIVE_AXIS_TITLE_SIZE <- 15
COMPARATIVE_FACET_TEXT_SIZE <- 14
COMPARATIVE_PLOT_TITLE_SIZE <- 18
COMPARATIVE_PLOT_SUBTITLE_SIZE <- 12


cluster_order <- function(mat, cluster = TRUE) {
  if (!isTRUE(cluster) || nrow(mat) < 2) {
    return(seq_len(nrow(mat)))
  }

  distance <- tryCatch(
    stats::dist(mat),
    error = function(e) NULL
  )

  if (is.null(distance)) {
    return(seq_len(nrow(mat)))
  }

  stats::hclust(distance)$order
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
  mat <- similarity_matrix[order, order, drop = FALSE]

  data <- as.data.frame(as.table(mat), stringsAsFactors = FALSE)
  names(data) <- c("chemical_1", "chemical_2", "similarity")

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
        hjust = 1,
        size = COMPARATIVE_AXIS_TEXT_SIZE
      ),
      axis.text.y = ggplot2::element_text(
        size = COMPARATIVE_AXIS_TEXT_SIZE
      ),
      axis.title.x = ggplot2::element_text(
        size = COMPARATIVE_AXIS_TITLE_SIZE,
        face = "bold"
      ),
      axis.title.y = ggplot2::element_text(
        size = COMPARATIVE_AXIS_TITLE_SIZE,
        face = "bold"
      ),
      plot.title = ggplot2::element_text(
        size = COMPARATIVE_PLOT_TITLE_SIZE,
        face = "bold"
      ),
      plot.subtitle = ggplot2::element_text(
        size = COMPARATIVE_PLOT_SUBTITLE_SIZE
      ),
      legend.title = ggplot2::element_text(
        size = COMPARATIVE_AXIS_TITLE_SIZE
      ),
      legend.text = ggplot2::element_text(
        size = COMPARATIVE_AXIS_TEXT_SIZE
      )
    )

  if (isTRUE(signed)) {
    p <- p +
      ggplot2::scale_fill_gradient2(
        name = "Cosine similarity",
        low = "#B2182B", # -1 = red
        mid = "#FFFFFF", #  0 = white
        high = "#2166AC", # +1 = blue
        midpoint = 0,
        limits = c(-1, 1),
        breaks = c(-1, -0.5, 0, 0.5, 1),
        na.value = "grey85"
      )
  } else {
    p <- p +
      ggplot2::scale_fill_gradient(
        name = "Cosine similarity",
        low = "#FFFFFF", # 0 = white
        high = "#2166AC", # 1 = blue
        limits = c(0, 1),
        breaks = c(0, 0.25, 0.5, 0.75, 1),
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
make_similarity_plotly <- function(
  similarity_matrix,
  print_values = TRUE,
  cluster = TRUE,
  signed = FALSE
) {
  order <- cluster_order(similarity_matrix, cluster)

  mat <- similarity_matrix[
    order,
    order,
    drop = FALSE
  ]

  color_scale <- if (isTRUE(signed)) {
    list(
      c(0, "#B2182B"), # -1: red
      c(0.5, "#FFFFFF"), #  0: white
      c(1, "#2166AC") # +1: blue
    )
  } else {
    list(
      c(0, "#FFFFFF"), # 0: white
      c(1, "#2166AC") # 1: blue
    )
  }

  p <- plotly::plot_ly(
    x = colnames(mat),
    y = rownames(mat),
    z = unname(mat),
    type = "heatmap",
    colorscale = color_scale,
    zmin = if (isTRUE(signed)) -1 else 0,
    zmax = 1,
    zsmooth = FALSE,
    colorbar = list(title = "Cosine"),
    hovertemplate = paste0(
      "Chemical 1: %{y}",
      "<br>Chemical 2: %{x}",
      "<br>Cosine similarity: %{z:.4f}",
      "<extra></extra>"
    )
  )

  if (isTRUE(print_values)) {
    cells <- expand.grid(
      x = colnames(mat),
      y = rownames(mat),
      stringsAsFactors = FALSE
    )

    cells$value <- mat[cbind(
      match(cells$y, rownames(mat)),
      match(cells$x, colnames(mat))
    )]

    annotations <- lapply(seq_len(nrow(cells)), function(i) {
      value <- cells$value[[i]]

      list(
        x = cells$x[[i]],
        y = cells$y[[i]],
        xref = "x",
        yref = "y",
        text = if (is.na(value)) "NA" else sprintf("%.3f", value),
        showarrow = FALSE,
        font = list(
          size = 11,
          color = if (!is.na(value) && abs(value) > 0.7) {
            "white"
          } else {
            "black"
          }
        )
      )
    })
  } else {
    annotations <- list()
  }

  plotly::layout(
    p,
    title = "Target-profile / MOA cosine similarity",
    xaxis = list(title = "", tickangle = -45),
    yaxis = list(title = "", autorange = "reversed"),
    annotations = annotations
  )
}
make_connectivity_heatmap <- function(
  connectivity_matrix,
  cluster_rows = TRUE,
  cluster_columns = TRUE
) {
  if (length(connectivity_matrix) == 0) {
    return(
      ggplot2::ggplot() +
        ggplot2::theme_void() +
        ggplot2::ggtitle("No connectivity matrix is available")
    )
  }

  row_order <- cluster_order(
    connectivity_matrix,
    cluster_rows
  )

  col_order <- if (cluster_columns && ncol(connectivity_matrix) > 1) {
    cluster_order(t(connectivity_matrix), TRUE)
  } else {
    seq_len(ncol(connectivity_matrix))
  }

  mat <- connectivity_matrix[
    row_order,
    col_order,
    drop = FALSE
  ]

  data <- as.data.frame(as.table(mat), stringsAsFactors = FALSE)
  names(data) <- c("chemical_key", "connectivity_target", "similarity")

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
        "<br>Similarity: ",
        signif(similarity, 4)
      )
    )
  ) +
    ggplot2::geom_tile(color = "white") +
    ggplot2::scale_fill_gradient(
      low = "white",
      high = "#2C7FB8",
      na.value = "grey85"
    ) +
    ggplot2::theme_minimal() +
    ggplot2::labs(
      title = "Chemical connectivity heatmap",
      x = "Connectivity target / perturbagen",
      y = "Experimental chemical",
      fill = "Positive similarity"
    ) +
    ggplot2::theme(
      axis.text.x = ggplot2::element_text(
        angle = 45,
        hjust = 1,
        vjust = 1,
        size = COMPARATIVE_AXIS_TEXT_SIZE
      ),
      axis.text.y = ggplot2::element_text(
        size = COMPARATIVE_AXIS_TEXT_SIZE
      ),
      axis.title.x = ggplot2::element_text(
        size = COMPARATIVE_AXIS_TITLE_SIZE,
        face = "bold"
      ),
      axis.title.y = ggplot2::element_text(
        size = COMPARATIVE_AXIS_TITLE_SIZE,
        face = "bold"
      ),
      plot.title = ggplot2::element_text(
        size = COMPARATIVE_PLOT_TITLE_SIZE,
        face = "bold"
      ),
      plot.subtitle = ggplot2::element_text(
        size = COMPARATIVE_PLOT_SUBTITLE_SIZE
      ),
      legend.title = ggplot2::element_text(
        size = COMPARATIVE_AXIS_TITLE_SIZE
      ),
      legend.text = ggplot2::element_text(
        size = COMPARATIVE_AXIS_TEXT_SIZE
      ),
      panel.grid = ggplot2::element_blank()
    )
}

make_pathway_facet_plot <- function(
  pathway_data,
  free_x = TRUE,
  free_y = NULL
) {
  # Backward compatibility with older calls that used free_y.
  if (!is.null(free_y)) {
    free_x <- isTRUE(free_y)
  }

  if (is.null(pathway_data) || nrow(pathway_data) == 0) {
    return(
      ggplot2::ggplot() +
        ggplot2::theme_void() +
        ggplot2::ggtitle(
          "No pathway data are available"
        )
    )
  }

  required_columns <- c(
    "chemical",
    "chemical_key",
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

  # A pathway can occasionally occur more than once for a chemical,
  # depending on the source/pathway result representation. Retain the
  # strongest retained result for each chemical + stable pathway ID.
  plot_data <- pathway_data |>
    dplyr::filter(
      !is.na(pathway_id),
      pathway_id != "",
      !is.na(description),
      description != "",
      !is.na(gene_ratio_numeric),
      is.finite(gene_ratio_numeric),
      !is.na(neg_log10_significance),
      is.finite(neg_log10_significance)
    ) |>
    dplyr::group_by(
      chemical_key,
      chemical,
      pathway_id
    ) |>
    dplyr::slice_max(
      order_by = neg_log10_significance,
      n = 1,
      with_ties = FALSE
    ) |>
    dplyr::ungroup()

  if (nrow(plot_data) == 0) {
    return(
      ggplot2::ggplot() +
        ggplot2::theme_void() +
        ggplot2::ggtitle(
          "No valid pathway records are available"
        )
    )
  }

  # Stable IDs, not descriptions, define cross-chemical pathway identity.
  # If descriptions repeat across distinct IDs, append the ID so they are
  # not visually or scientifically merged.
  pathway_order <- plot_data |>
    dplyr::group_by(
      pathway_id,
      description
    ) |>
    dplyr::summarise(
      max_significance = max(
        neg_log10_significance,
        na.rm = TRUE
      ),
      mean_gene_ratio = mean(
        gene_ratio_numeric,
        na.rm = TRUE
      ),
      .groups = "drop"
    ) |>
    dplyr::arrange(
      max_significance,
      mean_gene_ratio,
      description,
      pathway_id
    ) |>
    dplyr::mutate(
      pathway_label = paste0(
        description,
        " [",
        pathway_id,
        "]"
      )
    )

  plot_data <- plot_data |>
    dplyr::mutate(
      pathway_label = paste0(
        description,
        " [",
        pathway_id,
        "]"
      ),
      pathway_label = factor(
        pathway_label,
        levels = pathway_order$pathway_label
      ),
      chemical = factor(
        chemical,
        levels = sort(unique(chemical))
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

    # Chemicals are now arranged side-by-side as columns.
    # The y-axis pathway levels are shared across all chemical panels.
    ggplot2::facet_grid(
      . ~ chemical,
      scales = if (isTRUE(free_x)) "free_x" else "fixed",
      space = if (isTRUE(free_x)) "free_x" else "fixed"
    ) +

    ggplot2::scale_y_discrete(
      drop = FALSE
    ) +

    ggplot2::scale_color_gradient(
      low = "#74A9CF",
      high = "#045A8D"
    ) +

    ggplot2::theme_bw() +
    ggplot2::labs(
      title = "Comparative pathway enrichment",
      subtitle = paste(
        "Pathways are aligned across chemicals using stable pathway IDs.",
        "Blank locations indicate that a retained pathway was absent for that chemical."
      ),
      x = "GeneRatio",
      y = "Pathway",
      size = "Count",
      color = "-log10(significance)"
    ) +
    ggplot2::theme(
      strip.text.x = ggplot2::element_text(
        size = COMPARATIVE_FACET_TEXT_SIZE,
        face = "bold"
      ),
      axis.text.x = ggplot2::element_text(
        size = COMPARATIVE_AXIS_TEXT_SIZE
      ),
      axis.text.y = ggplot2::element_text(
        size = COMPARATIVE_AXIS_TEXT_SIZE
      ),
      axis.title.x = ggplot2::element_text(
        size = COMPARATIVE_AXIS_TITLE_SIZE,
        face = "bold"
      ),
      axis.title.y = ggplot2::element_text(
        size = COMPARATIVE_AXIS_TITLE_SIZE,
        face = "bold"
      ),
      plot.title = ggplot2::element_text(
        size = COMPARATIVE_PLOT_TITLE_SIZE,
        face = "bold"
      ),
      plot.subtitle = ggplot2::element_text(
        size = COMPARATIVE_PLOT_SUBTITLE_SIZE
      ),
      legend.title = ggplot2::element_text(
        size = COMPARATIVE_AXIS_TITLE_SIZE
      ),
      legend.text = ggplot2::element_text(
        size = COMPARATIVE_AXIS_TEXT_SIZE
      ),
      panel.grid.major.y = ggplot2::element_line(
        color = "grey92",
        linewidth = 0.25
      ),
      panel.grid.minor = ggplot2::element_blank(),
      plot.margin = ggplot2::margin(
        t = 10,
        r = 12,
        b = 12,
        l = 12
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
    +ggplot2::theme(
      axis.text.x = ggplot2::element_text(
        size = COMPARATIVE_AXIS_TEXT_SIZE
      ),
      axis.text.y = ggplot2::element_text(
        size = COMPARATIVE_AXIS_TEXT_SIZE
      ),
      axis.title.x = ggplot2::element_text(
        size = COMPARATIVE_AXIS_TITLE_SIZE,
        face = "bold"
      ),
      axis.title.y = ggplot2::element_text(
        size = COMPARATIVE_AXIS_TITLE_SIZE,
        face = "bold"
      ),
      plot.title = ggplot2::element_text(
        size = COMPARATIVE_PLOT_TITLE_SIZE,
        face = "bold"
      ),
      legend.title = ggplot2::element_text(
        size = COMPARATIVE_AXIS_TITLE_SIZE
      ),
      legend.text = ggplot2::element_text(
        size = COMPARATIVE_AXIS_TEXT_SIZE
      )
    )
}
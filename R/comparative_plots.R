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
        ggplot2::scale_x_discrete(labels = scales::label_wrap(35)) +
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

connectivity_heatmap_width <- function(connectivity_matrix) {
  max(1000L, 500L + 50L * ncol(connectivity_matrix))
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
    ggplot2::scale_x_discrete(labels = scales::label_wrap(35)) +
    ggplot2::theme(
      axis.text.x = ggplot2::element_text(
        angle = 45,
        hjust = 1,
        size = 11
      ),
      axis.text.y = ggplot2::element_text(size = 11),
      axis.title = ggplot2::element_text(size = 12)
    )
}

wrap_comparative_group_labels <- function(labels) {
  vapply(labels, function(label) {
    label <- gsub("unspecified ontology|unspecified direction", "?", label)
    label <- sub("Unknown source", "Unknown", label, fixed = TRUE)
    label <- sub(" - reference unavailable", "\nNo reference", label, fixed = TRUE)
    label <- sub(" \\(([0-9]+) terms\\)", "\n(\\1 terms)", label)
    lines <- strsplit(label, "\n", fixed = TRUE)[[1]]
    lines <- gsub("([^[:space:]]{16})(?=[^[:space:]])", "\\1\n",
                  lines, perl = TRUE)
    paste(vapply(lines, stringr::str_wrap, character(1), width = 16),
          collapse = "\n")
  }, character(1), USE.NAMES = FALSE)
}

pathway_plot_height <- function(data) {
  if (is.null(data) || !nrow(data)) return(600L)
  if ("comparison_group_id" %in% names(data)) {
    terms <- unique(data[, c("comparison_group_id", "comparison_group_label",
                              "pathway_key"), drop = FALSE])
    groups <- split(terms, terms$comparison_group_id)
    weights <- vapply(groups, function(group) nrow(group) + 0.6, numeric(1))
    lines <- vapply(groups, function(group) {
      length(strsplit(wrap_comparative_group_labels(group$comparison_group_label[[1]]),
                      "\n", fixed = TRUE)[[1]])
    }, integer(1))
    unit_height <- max(32, (18 * lines + 12) / weights)
    return(max(400L, ceiling(180 + sum(weights) * unit_height)))
  }
  panels <- pathway_group_panels(data)
  max(600L, min(8000L, 180L + 32L * nrow(data) +
                 28L * length(unique(panels))))
}

comparative_pathway_plot_width <- function(data) {
  max(1100L, 700L + 240L * dplyr::n_distinct(data$chemical_key))
}

pathway_group_panels <- function(data) {
  id <- as.character(data$pathway_id)
  label <- if ("pathway_group_label" %in% names(data)) as.character(data$pathway_group_label) else rep(NA_character_, nrow(data))
  status <- if ("pathway_group_status" %in% names(data)) as.character(data$pathway_group_status) else rep(NA_character_, nrow(data))
  missing <- is.na(label) | !nzchar(label)
  label[missing] <- paste("Distinct term", id[missing])
  unavailable <- is.na(status) | status != "full reference"
  label[unavailable] <- paste(label[unavailable], "- reference unavailable")
  label
}

make_individual_pathway_plot <- function(pathway_object, pathway_table, top_n) {
  plot <- enrichplot::dotplot(pathway_object, showCategory = top_n)
  groups <- tibble::tibble(
    chemical_key = "single",
    pathway_id = as.character(pathway_table$id),
    pathway_group_id = if ("pathway_group_id" %in% names(pathway_table)) pathway_table$pathway_group_id else NA_character_,
    pathway_group_label = if ("pathway_group_label" %in% names(pathway_table)) pathway_table$pathway_group_label else NA_character_,
    pathway_group_status = if ("pathway_group_status" %in% names(pathway_table)) pathway_table$pathway_group_status else NA_character_
  )
  idx <- match(as.character(plot$data$ID), groups$pathway_id)
  plot$data$pathway_group_panel <- pathway_group_panels(groups)[idx]
  plot$data$group_key <- groups$pathway_group_id[idx]
  missing <- is.na(plot$data$group_key) | !nzchar(plot$data$group_key)
  plot$data$group_key[missing] <- paste0("ungrouped:", plot$data$ID[missing])
  order <- order(plot$data$group_key, plot$data$p.adjust, plot$data$ID,
                 na.last = TRUE)
  keys <- paste0(as.character(plot$data$Description), " [", plot$data$ID, "]")
  plot$data$Description <- factor(keys, levels = rev(keys[order]))
  label_map <- stats::setNames(keys, keys)
  plot +
    ggplot2::scale_y_discrete(labels = function(x) stringr::str_wrap(label_map[x], 48)) +
    ggplot2::facet_grid(pathway_group_panel ~ ., scales = "free_y", space = "free_y",
                        labeller = ggplot2::label_wrap_gen(32)) +
    ggplot2::theme(strip.text.y = ggplot2::element_text(angle = 0)) +
    ggplot2::ggtitle("Pathway enrichment") +
    ggplot2::labs(caption = "Panels use full retained pathway groups before top-N selection; counts include hidden terms.")
}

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

  plot_data <- pathway_data
  if (!"chemical_key" %in% names(plot_data)) plot_data$chemical_key <- plot_data$chemical
  if (!"pathway_key" %in% names(plot_data)) plot_data$pathway_key <- plot_data$pathway_id
  chemical_names <- unique(plot_data[, c("chemical_key", "chemical")])
  ambiguous_names <- chemical_names$chemical[duplicated(chemical_names$chemical) |
                                               duplicated(chemical_names$chemical, fromLast = TRUE)]
  plot_data$chemical_panel <- ifelse(plot_data$chemical %in% ambiguous_names,
                                     paste0(plot_data$chemical, " [", plot_data$chemical_key, "]"),
                                     plot_data$chemical)
  if (!"comparison_group_id" %in% names(plot_data)) {
    stop("Comparative pathway group assignments are missing.")
  }
  plot_data$group_panel <- plot_data$comparison_group_label
  labels <- plot_data |>
    dplyr::arrange(pathway_key, description) |>
    dplyr::distinct(pathway_key, .keep_all = TRUE) |>
    dplyr::mutate(label = paste0(description, " [", pathway_id, "]"))
  order <- labels$pathway_key
  plot_data$pathway_label <- factor(plot_data$pathway_key, levels = rev(order))
  label_map <- stats::setNames(labels$label, labels$pathway_key)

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
      group_panel ~ chemical_panel,
      scales = "free_y",
      space = "free_y",
      labeller = ggplot2::labeller(group_panel = wrap_comparative_group_labels)
    ) +
    ggplot2::scale_y_discrete(labels = function(x) stringr::str_wrap(label_map[x], 48)) +
    ggplot2::scale_x_continuous(n.breaks = 3) +
    ggplot2::scale_color_gradient(
      low = "#74A9CF",
      high = "#045A8D"
    ) +
    ggplot2::theme_bw() +
    ggplot2::labs(
      title = "Comparative pathway enrichment",
      subtitle = paste(
        "Top N distinct pathways ranked by best significance in any chemical; all chemicals' values shown.",
        "Groups use all retained terms before top-N; counts include hidden terms.",
        sep = "\n"
      ),
      x = "GeneRatio",
      y = "Pathway",
      color = "-log10(significance)",
      size = "Count"
    ) +
    ggplot2::theme(
      strip.text.y = ggplot2::element_text(
        face = "bold", angle = 0
      ),
      axis.text.y = ggplot2::element_text(
        size = 11
      ),
      axis.text.x = ggplot2::element_text(size = 11),
      axis.title = ggplot2::element_text(size = 12),
      strip.text.x = ggplot2::element_text(size = 11, face = "bold"),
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
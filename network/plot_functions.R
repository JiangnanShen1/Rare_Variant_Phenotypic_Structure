check_plotting_package <- function() {
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop("Install ggplot2 to use the plotting functions")
  }
}

validate_weight_matrix <- function(weight_matrix) {
  if (!is.matrix(weight_matrix)) {
    stop("weight_matrix must be a matrix")
  }
  if (nrow(weight_matrix) != ncol(weight_matrix)) {
    stop("weight_matrix must be square")
  }
  if (is.null(rownames(weight_matrix)) || is.null(colnames(weight_matrix))) {
    stop("weight_matrix must have row and column names")
  }
  if (!identical(rownames(weight_matrix), colnames(weight_matrix))) {
    stop("weight_matrix row and column names must match")
  }
}

matrix_to_heatmap_data <- function(weight_matrix) {
  data.frame(
    phenotype_1 = rep(
      rownames(weight_matrix),
      times = ncol(weight_matrix)
    ),
    phenotype_2 = rep(
      colnames(weight_matrix),
      each = nrow(weight_matrix)
    ),
    value = as.vector(weight_matrix),
    stringsAsFactors = FALSE
  )
}

determine_phenotype_order <- function(weight_matrix, phenotype_order) {
  if (!is.null(phenotype_order)) {
    if (!setequal(phenotype_order, rownames(weight_matrix))) {
      stop("phenotype_order must contain every phenotype exactly once")
    }
    if (anyDuplicated(phenotype_order)) {
      stop("phenotype_order must not contain duplicates")
    }
    return(phenotype_order)
  }

  if (nrow(weight_matrix) < 3L) {
    return(rownames(weight_matrix))
  }

  matrix_distance <- stats::dist(weight_matrix)
  clustering <- stats::hclust(matrix_distance)
  rownames(weight_matrix)[clustering$order]
}

add_edge_significance <- function(
  plot_data,
  edge_p_values,
  significance_threshold,
  text_color_threshold
) {
  required_columns <- c("pheno1", "pheno2", "p_edge")
  available_columns <- names(edge_p_values)
  missing_columns <- setdiff(
    required_columns,
    available_columns
  )
  if (length(missing_columns)) {
    stop(
      "edge_p_values is missing: ",
      paste(missing_columns, collapse = ", ")
    )
  }

  forward <- edge_p_values[, required_columns]
  reverse <- data.frame(
    pheno1 = forward$pheno2,
    pheno2 = forward$pheno1,
    p_edge = forward$p_edge,
    stringsAsFactors = FALSE
  )
  edge_values <- rbind(forward, reverse)
  edge_keys <- paste(
    edge_values$pheno1,
    edge_values$pheno2,
    sep = "\r"
  )
  plot_keys <- paste(
    plot_data$phenotype_1,
    plot_data$phenotype_2,
    sep = "\r"
  )
  matched_p_values <- edge_values$p_edge[match(plot_keys, edge_keys)]

  plot_data$label <- ""
  plot_data$label[
    !is.na(matched_p_values) &
      matched_p_values < significance_threshold
  ] <- "*"
  plot_data$label_color <- "black"
  plot_data$label_color[
    plot_data$value > text_color_threshold
  ] <- "white"
  plot_data
}

phenotype_heatmap <- function(
  plot_data,
  color = "#93003a",
  fill_breaks = NULL,
  fill_limits = NULL,
  legend_title = "Weight",
  legend_justification = "left"
) {
  check_plotting_package()

  palette_colors <- c("#fefefe", color)
  palette_function <- grDevices::colorRampPalette(palette_colors)
  palette <- palette_function(32)
  plot <- ggplot2::ggplot(
    plot_data,
    ggplot2::aes(x = phenotype_1, y = phenotype_2)
  ) +
    ggplot2::geom_tile(
      ggplot2::aes(fill = value),
      color = "white",
      linewidth = 0.1
    ) +
    ggplot2::scale_fill_gradientn(
      colours = palette,
      breaks = fill_breaks,
      limits = fill_limits,
      name = legend_title
    ) +
    ggplot2::coord_equal() +
    ggplot2::labs(x = NULL, y = NULL) +
    ggplot2::theme_minimal(base_family = "Helvetica") +
    ggplot2::theme(
      axis.ticks = ggplot2::element_blank(),
      axis.text = ggplot2::element_text(size = 12),
      axis.text.x = ggplot2::element_text(
        angle = 90,
        hjust = 1,
        vjust = 0.5
      ),
      panel.grid = ggplot2::element_blank(),
      legend.position = "top",
      legend.justification = legend_justification,
      legend.key.size = grid::unit(0.8, "cm"),
      legend.key.width = grid::unit(1.2, "cm")
    )

  if ("label" %in% names(plot_data)) {
    plot <- plot + ggplot2::geom_text(
      ggplot2::aes(label = label, color = label_color),
      size = 6,
      vjust = 0.8
    ) +
      ggplot2::scale_color_identity()
  }

  plot
}

plot_network_heatmap <- function(
  weight_matrix,
  edge_p_values = NULL,
  phenotype_order = NULL,
  significance_threshold = 0.05,
  text_color_threshold = 0.5
) {
  validate_weight_matrix(weight_matrix)
  phenotype_order <- determine_phenotype_order(
    weight_matrix,
    phenotype_order
  )
  plot_data <- matrix_to_heatmap_data(weight_matrix)

  if (!is.null(edge_p_values)) {
    plot_data <- add_edge_significance(
      plot_data,
      edge_p_values,
      significance_threshold,
      text_color_threshold
    )
  }

  plot_data$phenotype_1 <- factor(
    plot_data$phenotype_1,
    levels = phenotype_order
  )
  plot_data$phenotype_2 <- factor(
    plot_data$phenotype_2,
    levels = phenotype_order
  )

  plot <- phenotype_heatmap(
    plot_data,
    color = "#93003a",
    fill_breaks = c(0, 0.5, 1),
    fill_limits = c(0, 1),
    legend_title = "Weight"
  )

  list(
    plot = plot,
    phenotype_order = phenotype_order
  )
}

plot_network_with_node_pvalues <- function(
  weight_matrix,
  node_p_values,
  edge_p_values = NULL,
  phenotype_order = NULL,
  significance_threshold = 0.05,
  text_color_threshold = 0.5
) {
  if (is.null(names(node_p_values))) {
    stop("node_p_values must be a named numeric vector")
  }
  validate_weight_matrix(weight_matrix)
  p_value_names <- names(node_p_values)
  missing_p_values <- setdiff(
    rownames(weight_matrix),
    p_value_names
  )
  if (length(missing_p_values)) {
    stop(
      "node_p_values is missing: ",
      paste(missing_p_values, collapse = ", ")
    )
  }

  network_result <- plot_network_heatmap(
    weight_matrix,
    edge_p_values,
    phenotype_order,
    significance_threshold,
    text_color_threshold
  )
  phenotype_order <- network_result$phenotype_order
  ordered_p_values <- node_p_values[phenotype_order]
  bounded_p_values <- pmax(
    ordered_p_values,
    .Machine$double.xmin
  )
  negative_log_p <- -log10(bounded_p_values)
  node_plot_data <- data.frame(
    phenotype_1 = factor(
      phenotype_order,
      levels = phenotype_order
    ),
    phenotype_2 = factor(
      phenotype_order,
      levels = phenotype_order
    ),
    value = negative_log_p
  )
  maximum_value <- max(node_plot_data$value, na.rm = TRUE)
  node_plot <- phenotype_heatmap(
    node_plot_data,
    color = "#00429d",
    fill_breaks = c(0, maximum_value),
    fill_limits = c(0, maximum_value),
    legend_title = "-log10(p)",
    legend_justification = "right"
  )

  list(
    network_plot = network_result$plot,
    node_plot = node_plot,
    phenotype_order = phenotype_order
  )
}

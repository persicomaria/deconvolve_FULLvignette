pca_cluster_biplot <- function(
    pca_out,
    arrow_scale_param = 10,
    ldgsForeground = NULL,
    ldgsAnnotations = NULL,
    row_clusters,
    pcRange = 1:2,
    exp_flag = "dataset",
    dataset_id = NULL,
    save_pdf = TRUE
) {
  library(ggplot2)
  library(ggrepel)
  library(tidyverse)
  library(gridExtra)   # for tableGrob
  library(cowplot)     # for plot_grid

  # Extract PCA object
  pr <- pca_out$prcomp
  scores <- as.data.frame(pr$x)
  loadings <- as.data.frame(pr$rotation)

  # PC names
  PCX_name <- colnames(pr$x)[pcRange[1]]
  PCY_name <- colnames(pr$x)[pcRange[2]]

  # Prepare scores with cluster info
  scores <- scores %>%
    tibble::rownames_to_column("indi") %>%
    mutate(
      PCX_val = .data[[PCX_name]],
      PCY_val = .data[[PCY_name]],
      cluster = factor(row_clusters)
    )

  # Initialize loadings
  loadings <- loadings %>%
    tibble::rownames_to_column("var")

  # Determine which loadings are selected
  if (!is.null(ldgsForeground)) {
    loadings <- loadings %>%
      mutate(selected = var %in% ldgsForeground)
  }
  if (is.null(ldgsForeground)) {
    # if criterion is magnitude...

    # if criterion is contribs

    #if criterion is quality of representation
    if (is.null(ldgsForeground)) {

      # --- automatically select foreground loadings based on a criterion ---
      # you can set the criterion manually here:
      criterion <- "magnitude"    # options: "magnitude", "contrib", "quality"
      top_n <- 3                  # number of top loadings to highlight

      rot <- pr$rotation
      eig <- pr$sdev^2

      # compute base matrices
      abs_loadings <- abs(rot)
      squared_loadings <- rot^2
      contrib <- sweep(squared_loadings, 2, colSums(squared_loadings), FUN = "/")
      cos2 <- sweep(squared_loadings, 2, eig, FUN = "*")  # quality of representation

      # choose criterion matrix
      criterion_matrix <- switch(criterion,
                                 magnitude = abs_loadings,
                                 contrib   = contrib,
                                 quality   = cos2,
                                 stop("Invalid criterion: must be 'magnitude', 'contrib', or 'quality'"))

      # compute combined score for PC axes used (e.g., PC1 + PC2)
      pc_names <- colnames(pr$x)[pcRange]
      crit_values <- rowSums(criterion_matrix[, pc_names, drop = FALSE])

      # select top variables
      top_vars <- names(sort(crit_values, decreasing = TRUE))[1:min(top_n, nrow(rot))]

      loadings <- loadings %>%
        mutate(selected = var %in% top_vars)
    }

  }

  # Scale loadings for arrows
  loadings_scaled <- loadings
  loadings_scaled[, PCX_name] <- loadings_scaled[, PCX_name] * arrow_scale_param
  loadings_scaled[, PCY_name] <- loadings_scaled[, PCY_name] * arrow_scale_param
  loadings_scaled <- loadings_scaled %>%
    mutate(PCX_val = .data[[PCX_name]],
           PCY_val = .data[[PCY_name]],
           feature = var)

  # Separate annotated features
  annotated_features <- if(!is.null(ldgsAnnotations)) names(ldgsAnnotations) else character(0)

  # Build PCA plot with proper layering
  pca_plot <- ggplot() +
    # Background arrows: non-selected loadings
    geom_segment(
      data = subset(loadings_scaled, !selected),
      aes(x = 0, y = 0, xend = PCX_val, yend = PCY_val),
      color = alpha("grey90", 0.3),
      linewidth = 0.3,
      arrow = arrow(length = unit(0.15, "cm"))
    ) +
    # Foreground arrows: selected loadings (excluding annotated)
    geom_segment(
      data = subset(loadings_scaled, selected & !(var %in% annotated_features)),
      aes(x = 0, y = 0, xend = PCX_val, yend = PCY_val),
      color = "brown",
      linewidth = 0.5,
      arrow = arrow(length = unit(0.3, "cm"))
    ) +
    # Annotated arrows: highlighted in dark red
    geom_segment(
      data = subset(loadings_scaled, var %in% annotated_features),
      aes(x = 0, y = 0, xend = PCX_val, yend = PCY_val),
      color = "darkred",
      linewidth = 0.6,
      arrow = arrow(length = unit(0.35, "cm"))
    ) +
    # Sample points
    geom_point(data = scores, aes(x = PCX_val, y = PCY_val, color = cluster), size = 2.2) +
    # Sample labels
    geom_text_repel(data = scores, aes(x = PCX_val, y = PCY_val, label = indi), , size = 2.2,max.overlaps = Inf) +
    # Foreground loadings labels
    geom_text_repel(
      data = subset(loadings_scaled, selected & !(var %in% annotated_features)),
      aes(x = PCX_val, y = PCY_val, label = feature),
      inherit.aes = FALSE,
      size = 2.2,
      fontface = "bold",
      segment.color = NA,
      max.overlaps = Inf
    ) +
    # Annotated labels
    geom_text_repel(
      data = subset(loadings_scaled, var %in% annotated_features),
      aes(x = PCX_val, y = PCY_val, label = feature),
      inherit.aes = FALSE,
      size = 2.2,
      fontface = "bold.italic",
      color = "darkred",
      segment.color = NA,
      max.overlaps = Inf
    ) +
    coord_fixed(ratio = 1) +
    theme_minimal() +
    labs(
      title = paste0(exp_flag, " PCA Biplot with Clustering"),
      x = PCX_name,
      y = PCY_name,
      color = "Cluster"
    )

  # === Create chemical annotation table (bottom) ===
  table_grob <- NULL
  if(!is.null(ldgsAnnotations)){
    ann_table <- data.frame(
      Feature = names(ldgsAnnotations),
      Chemical = ldgsAnnotations,
      stringsAsFactors = FALSE
    )
    table_grob <- tableGrob(ann_table, rows = NULL, theme = ttheme_default(base_size = 10))
  }

  # === Combine PCA plot + table ===
  if(!is.null(table_grob)){
    combined <- plot_grid(
      pca_plot,
      table_grob,
      ncol = 1,
      rel_heights = c(3, 1) # PCA plot taller
    )
  } else {
    combined <- pca_plot
  }

  # Save to PDF if requested
  if(save_pdf) {
    fn.full <- paste0("pca_cluster_biplot_", exp_flag,
                      if(!is.null(dataset_id)) paste0("_dataset", dataset_id), "_",
                      format(Sys.Date(), "%d_%B_%Y"), "_",
                      format(Sys.time(), "%H_%M_%OS3"), ".pdf")
    pdf(fn.full, width = 10, height = 16)
    print(combined)
    dev.off()
    cat("Saved PCA biplot to:", fn.full, "\n")
  }

  return(combined)
}

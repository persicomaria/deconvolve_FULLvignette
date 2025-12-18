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

  # Always initialize loadings
  loadings <- loadings %>%
    tibble::rownames_to_column("var")

  # Determine which loadings are selected
  if (!is.null(ldgsForeground)) {
    loadings <- loadings %>%
      mutate(selected = var %in% ldgsForeground)
  } else {
    #mat <- t(loadings[, -1])  # transpose numeric part only
    #variances <- apply(mat, 2, var, na.rm = TRUE)
    #varorder <- order(variances, decreasing = TRUE)
    #keep <- head(varorder, 10)
    #top10 <- colnames(mat[, keep, drop = FALSE])

    #loadings <- loadings %>%
      #mutate(selected = var %in% top10)
    # Compute variance of each feature across PCs
    loadings$variance <- apply(loadings[, -1, drop = FALSE], 1, var, na.rm = TRUE)

    # Select top 10 by variance
    top10 <- loadings %>%
      arrange(desc(variance)) %>%
      slice_head(n = 10) %>%
      pull(var)

    loadings <- loadings %>%
      mutate(selected = var %in% top10)



  }

  # Scale loadings for arrows
  loadings_scaled <- loadings
  loadings_scaled[, PCX_name] <- loadings_scaled[, PCX_name] * arrow_scale_param
  loadings_scaled[, PCY_name] <- loadings_scaled[, PCY_name] * arrow_scale_param
  loadings_scaled <- loadings_scaled %>%
    mutate(PCX_val = .data[[PCX_name]], PCY_val = .data[[PCY_name]], feature = var)

  p <- ggplot(scores, aes(x = PCX_val, y = PCY_val, color = cluster)) +
    geom_point(size = 3) +
    geom_text_repel(aes(label = indi), max.overlaps = Inf) +
    coord_fixed(ratio = 1) +
    theme_minimal() +
    labs(
      title = paste0(exp_flag, " PCA Biplot with Clustering"),
      x = PCX_name,
      y = PCY_name,
      color = "Cluster"
    )

  # --- Add loadings arrows conditionally ---
  if (!is.null(ldgsForeground)) {


    # show both background and highlighted loadings
    p <- p +
      geom_segment(
        data = subset(loadings_scaled, !selected),
        aes(x = 0, y = 0, xend = PCX_val, yend = PCY_val),
        color = alpha("grey70", 0.5),
        linewidth = 0.3,
        arrow = arrow(length = unit(0.15, "cm"))
      ) +
      geom_segment(
        data = subset(loadings_scaled, selected),
        aes(x = 0, y = 0, xend = PCX_val, yend = PCY_val),
        color = "brown",
        linewidth = 0.5,
        arrow = arrow(length = unit(0.3, "cm"))
      ) +
      geom_text_repel(
        data = subset(loadings_scaled, selected),
        aes(x = PCX_val, y = PCY_val, label = feature),
        inherit.aes = FALSE,
        size = 2.5,
        fontface = "bold",
        segment.color = NA,
        max.overlaps = Inf
      )
   } else {
    # show only top 10 loadings
    p <- p +
      geom_segment(
        data = subset(loadings_scaled, selected),
        aes(x = 0, y = 0, xend = PCX_val, yend = PCY_val),
        color = "brown",
        linewidth = 0.6,
        arrow = arrow(length = unit(0.3, "cm"))
      ) +
      geom_text_repel(
        data = subset(loadings_scaled, selected),
        aes(x = PCX_val, y = PCY_val, label = feature),
        inherit.aes = FALSE,
        size = 2.8,
        fontface = "bold",
        segment.color = NA,
        max.overlaps = Inf
      )
  }
  # === Create chemical annotation table (bottom-left) ===
  table_grob <- NULL
  if(!is.null(ldgsAnnotations)){
    ann_table <- data.frame(
      Feature = names(ldgsAnnotations),
      Chemical = ldgsAnnotations,
      stringsAsFactors = FALSE
    )
    table_grob <- tableGrob(ann_table, rows = NULL, theme = ttheme_default(base_size = 10))
  }

  # === Combine PCA plot + table using cowplot ===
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
  if (save_pdf) {
    fn.full <- paste0("pca_cluster_biplot_", exp_flag,
                      if(!is.null(dataset_id)) paste0("_dataset", dataset_id), "_",
                      format(Sys.Date(), "%d_%B_%Y"), "_",
                      format(Sys.time(), "%H_%M_%OS3"), ".pdf")
    pdf(fn.full, width = 10, height = 7)
    print(p)
    dev.off()
    cat("Saved PCA biplot to:", fn.full, "\n")
  }

  return(p)
}

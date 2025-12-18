pca_cluster_biplot <- function(
    pca_out,
    arrow_scale_param = 10,
    ldgsForeground = NULL,
    ldgsAnnotations = NULL,
    row_clusters,
    pcRange = 1:2,
    exp_flag = "dataset",
    dataset_id = NULL,
    save_pdf = TRUE,
    criterion = "magnitude",   # "magnitude", "contrib", or "quality"
    top_n = 3,                 # number of loadings to highlight
    show_chemNams = NULL       # named vector: names = KEGG IDs, values = chemical names
) {
  library(ggplot2)
  library(ggrepel)
  library(tidyverse)
  library(gridExtra)
  library(cowplot)

  # --- extract PCA results ---
  pr <- pca_out$prcomp
  scores <- as.data.frame(pr$x)
  loadings <- as.data.frame(pr$rotation)

  PCX_name <- colnames(pr$x)[pcRange[1]]
  PCY_name <- colnames(pr$x)[pcRange[2]]

  # --- scores with cluster info ---
  scores <- scores %>%
    tibble::rownames_to_column("indi") %>%
    mutate(
      PCX_val = .data[[PCX_name]],
      PCY_val = .data[[PCY_name]],
      cluster = factor(row_clusters)
    )

  # --- loadings ---
  loadings <- loadings %>%
    tibble::rownames_to_column("var")

  # create label column using chemical names if available
  if (!is.null(show_chemNams)) {
    loadings <- loadings %>%
      mutate(var_label = ifelse(var %in% names(show_chemNams),
                                show_chemNams[var], var))
  } else {
    loadings <- loadings %>%
      mutate(var_label = var)
  }

  # === determine which loadings are selected ===
  if (!is.null(ldgsForeground)) {
    loadings <- loadings %>%
      mutate(selected = var %in% ldgsForeground)
  }

  if (is.null(ldgsForeground)) {
    rot <- pr$rotation
    eig <- pr$sdev^2

    abs_loadings <- abs(rot)
    squared_loadings <- rot^2
    contrib <- sweep(squared_loadings, 2, colSums(squared_loadings), FUN = "/")
    cos2 <- sweep(squared_loadings, 2, eig, FUN = "*")

    # --- compute proximity matrix if requested ---
    if (criterion == "proximity") {
      indiv_coords <- as.matrix(pr$x[, pcRange])
      mod_coords <- as.matrix(rot[, pcRange])
      prox <- matrix(NA, nrow = nrow(indiv_coords), ncol = nrow(mod_coords),
                     dimnames = list(rownames(indiv_coords), rownames(mod_coords)))
      for (i in seq_len(nrow(indiv_coords))) {
        for (j in seq_len(nrow(mod_coords))) {
          prox[i, j] <- sum(indiv_coords[i, ] * mod_coords[j, ]) /
            (sqrt(sum(indiv_coords[i, ]^2)) * sqrt(sum(mod_coords[j, ]^2)))
        }
      }
      # average absolute proximity across individuals for each variable
      crit_values <- colMeans(abs(prox), na.rm = TRUE)
    } else {
      criterion_matrix <- switch(criterion,
                                 magnitude = abs_loadings,
                                 contrib   = contrib,
                                 quality   = cos2,
                                 stop("Invalid criterion: must be 'magnitude', 'contrib', 'quality', or 'proximity'")
      )

      pc_names <- colnames(pr$x)[pcRange]
      crit_values <- rowSums(criterion_matrix[, pc_names, drop = FALSE])
    }

    # --- select top variables ---
    top_vars <- names(sort(crit_values, decreasing = TRUE))[1:min(top_n, nrow(rot))]

    # --- chemical name substitution for plotting ---
    if (!is.null(show_chemNams)) {
      loadings <- loadings %>%
        mutate(var_label = ifelse(var %in% names(show_chemNams),
                                  show_chemNams[var], var))
    } else {
      loadings <- loadings %>%
        mutate(var_label = var)
    }

    loadings <- loadings %>%
      mutate(selected = var %in% top_vars)

    # --- console message with chemical name mapping ---
    if (!is.null(show_chemNams)) {
      mapped_names <- ifelse(top_vars %in% names(show_chemNams),
                             paste0(top_vars, " (", show_chemNams[top_vars], ")"),
                             top_vars)
    } else {
      mapped_names <- top_vars
    }

    message(paste0(
      "Top ", top_n, " loadings selected by '", criterion, "': ",
      paste(mapped_names, collapse = ", ")
    ))
}


#@
  # === scale loadings ===
  loadings_scaled <- loadings
  loadings_scaled[, PCX_name] <- loadings_scaled[, PCX_name] * arrow_scale_param
  loadings_scaled[, PCY_name] <- loadings_scaled[, PCY_name] * arrow_scale_param
  loadings_scaled <- loadings_scaled %>%
    mutate(
      PCX_val = .data[[PCX_name]],
      PCY_val = .data[[PCY_name]],
      feature = var_label   # <--- use chemical names or IDs in plot
    )

  annotated_features <- if(!is.null(ldgsAnnotations)) names(ldgsAnnotations) else character(0)

  # === main PCA plot ===
  pca_plot <- ggplot() +
    geom_segment(
      data = subset(loadings_scaled, !selected),
      aes(x = 0, y = 0, xend = PCX_val, yend = PCY_val),
      color = alpha("grey95", 0.3), linewidth = 0.3,
      arrow = arrow(length = unit(0.15, "cm"))
    ) +
    geom_segment(
      data = subset(loadings_scaled, selected & !(var %in% annotated_features)),
      aes(x = 0, y = 0, xend = PCX_val, yend = PCY_val),
      color = "brown", linewidth = 0.5,
      arrow = arrow(length = unit(0.3, "cm"))
    ) +
    geom_segment(
      data = subset(loadings_scaled, var %in% annotated_features),
      aes(x = 0, y = 0, xend = PCX_val, yend = PCY_val),
      color = "darkred", linewidth = 0.6,
      arrow = arrow(length = unit(0.35, "cm"))
    ) +
    geom_point(data = scores, aes(x = PCX_val, y = PCY_val, color = cluster), size = 2.2) +
    geom_text_repel(data = scores, aes(x = PCX_val, y = PCY_val, label = indi),
                    size = 2.2, max.overlaps = Inf) +
    geom_text_repel(
      data = subset(loadings_scaled, selected & !(var %in% annotated_features)),
      aes(x = PCX_val, y = PCY_val, label = feature),
      size = 2.2, fontface = "bold", segment.color = NA, max.overlaps = Inf
    ) +
    geom_text_repel(
      data = subset(loadings_scaled, var %in% annotated_features),
      aes(x = PCX_val, y = PCY_val, label = feature),
      size = 2.2, fontface = "bold.italic", color = "darkred",
      segment.color = NA, max.overlaps = Inf
    ) +
    annotate("text",
             x = Inf, y = -Inf,
             label = paste0("Criterion: ", criterion, " (top ", top_n, ")"),
             hjust = 1.1, vjust = -1.2,
             size = 3, color = "black", fontface = "italic") +
    coord_fixed(ratio = 1, clip = "off") +
    theme_minimal() +
    labs(
      title = paste0(exp_flag, " PCA Biplot with Clustering"),
      x = PCX_name,
      y = PCY_name,
      color = "Cluster"
    ) +
    theme(plot.margin = margin(10, 30, 30, 10))

  # === annotation table (optional) ===
  table_grob <- NULL
  if(!is.null(ldgsAnnotations)){
    ann_table <- data.frame(
      Feature = if(!is.null(show_chemNams) && all(names(ldgsAnnotations) %in% names(show_chemNams)))
        show_chemNams[names(ldgsAnnotations)]
      else names(ldgsAnnotations),
      Chemical = ldgsAnnotations,
      stringsAsFactors = FALSE
    )
    table_grob <- tableGrob(ann_table, rows = NULL, theme = ttheme_default(base_size = 10))
  }

  combined <- if(!is.null(table_grob)) {
    plot_grid(pca_plot, table_grob, ncol = 1, rel_heights = c(3, 1))
  } else {
    pca_plot
  }

  # === save PDF if requested ===
  if(save_pdf) {
    fn.full <- paste0(
      "pca_cluster_biplot_", exp_flag,
      if(!is.null(dataset_id)) paste0("_dataset", dataset_id),
      "_", format(Sys.Date(), "%d_%B_%Y"), "_",
      format(Sys.time(), "%H_%M_%OS3"), ".pdf"
    )
    pdf(fn.full, width = 10, height = 16)
    print(combined)
    dev.off()
    cat("Saved PCA biplot to:", fn.full, "\n")
  }

  return(combined)
}

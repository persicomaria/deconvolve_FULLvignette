pca_biplot_with_table <- function(mat,
                                  pcRange = 1:2,
                                  arrow_scale_param = 5,
                                  ldgsForeground = NULL,
                                  ldgsAnnotations = NULL,
                                  exp_flag = "dataset",
                                  save_pdf = TRUE,
                                  dataset_id = NULL,
                                  criterion = "magnitude",   # "magnitude", "contrib", or "quality"
                                  top_n = 3,                 # number of loadings to highlight
                                  show_chemNams = NULL ){      # named vector: names = KEGG IDs, values = chemical names) {

  # === PCA ===
  pr <- prcomp(mat, center = TRUE, scale. = TRUE)
  PCX_name <- colnames(pr$x)[pcRange[1]]
  PCY_name <- colnames(pr$x)[pcRange[2]]

  # Scores
  scores <- as.data.frame(pr$x) %>%
    tibble::rownames_to_column("indi") %>%
    mutate(
      PCX_val = .data[[PCX_name]],
      PCY_val = .data[[PCY_name]]
    )
  HorCRC <-  ifelse(grepl("^hea",scores$indi),"H","CRC")
  # Loadings
  loadings <- as.data.frame(pr$rotation) %>%
    tibble::rownames_to_column("feature")

  if(!is.null(ldgsForeground)){
    loadings <- loadings %>%
      mutate(selected = feature %in% ldgsForeground)
  } else {
    loadings$selected <- FALSE
  }

  
  if (is.null(ldgsForeground)) {# auto-selection based on criterion
    # 
    rot <- pr$rotation
    eig <- pr$sdev^2
    
    abs_loadings <- abs(rot)
    squared_loadings <- rot^2
    contrib <- sweep(squared_loadings, 2, colSums(squared_loadings), FUN = "/")
    cos2 <- sweep(squared_loadings, 2, eig, FUN = "*")
    
    criterion_matrix <- switch(criterion,
                               magnitude = abs_loadings,
                               contrib   = contrib,
                               quality   = cos2,
                               stop("Invalid criterion: must be 'magnitude', 'contrib', or 'quality'")
    )
    
    pc_names <- colnames(pr$x)[pcRange]
    crit_values <- rowSums(criterion_matrix[, pc_names, drop = FALSE])
    top_vars <- names(sort(crit_values, decreasing = TRUE))[1:min(top_n, nrow(rot))]
    
    loadings <- loadings %>%
      mutate(selected = var %in% top_vars)
    
    message(paste0("Top ", top_n, " loadings selected by '", criterion, "': ",
                   paste(top_vars, collapse = ", ")))
  }
  
  
  # Scale loadings
  loadings_scaled <- loadings %>%
    mutate(
      PCX_val = .data[[PCX_name]] * arrow_scale_param,
      PCY_val = .data[[PCY_name]] * arrow_scale_param
    )

  # Variance explained
  var_explained <- (pr$sdev^2 / sum(pr$sdev^2)) * 100
  PCX_label <- paste0(PCX_name, " (", round(var_explained[pcRange[1]], 1), "%)")
  PCY_label <- paste0(PCY_name, " (", round(var_explained[pcRange[2]], 1), "%)")

  # === PCA plot with selected loading labels ===
  pca_plot <- ggplot() +
    # Background arrows
    geom_segment(data = subset(loadings_scaled, !selected),
                 aes(x = 0, y = 0, xend = PCX_val, yend = PCY_val),
                 color = alpha("grey95", 0.5),
                 linewidth = 0.3,
                 arrow = arrow(length = unit(0.15, "cm"))) +
    # Highlighted arrows
    geom_segment(data = subset(loadings_scaled, selected),
                 aes(x = 0, y = 0, xend = PCX_val, yend = PCY_val),
                 color = "brown",
                 linewidth = 0.5,
                 arrow = arrow(length = unit(0.3, "cm"))) +
    # Labels for selected loadings (IDs only)
    geom_text_repel(data = subset(loadings_scaled, selected),
                    aes(x = PCX_val, y = PCY_val, label = feature),
                    size = 2.5, fontface = "bold", segment.color = NA, max.overlaps = Inf) +
    # Sample points
    #geom_point(data = scores, aes(x = PCX_val, y = PCY_val), color = "steelblue", size = 0.89) +
    #geom_text_repel(data = scores, aes(x = PCX_val, y = PCY_val, label = indi),
                    #size = 1.99, max.overlaps = 88) +
    geom_point(data = scores, aes(x = PCX_val, y = PCY_val, color = HorCRC), size = 2.2) +
    geom_text_repel(data = scores, aes(x = PCX_val, y = PCY_val, label = indi),
                    size = 2.2, max.overlaps = Inf) +
    
    coord_fixed(ratio = 1) +
    theme_minimal(base_size = 12) +
    labs(title ="" ,#paste0("PCA biplot - ", exp_flag)
         x = PCX_label, y = PCY_label)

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

  # === Save PDF if requested ===
  if(save_pdf){
    fn.full <- if(is.null(dataset_id)) {
      paste0("pca_biplot_", exp_flag, "_",
             format(Sys.Date(), "%d_%B_%Y"), "_",
             format(Sys.time(), "%H_%M_%OS3"), ".pdf")
    } else {
      paste0("pca_biplot_", exp_flag, "_dataset", dataset_id, "_",
             format(Sys.Date(), "%d_%B_%Y"), "_",
             format(Sys.time(), "%H_%M_%OS3"), ".pdf")
    }
    pdf(fn.full, width = 12, height = 9)
    print(combined)
    dev.off()
    message("PCA biplot saved to: ", fn.full)
  }

  return(list(prcomp = pr, scores = scores, loadings = loadings, plot = combined))
}

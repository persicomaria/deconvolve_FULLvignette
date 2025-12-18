visualize_pca <- function(pca_res, pcRange = 1:2, exp_flag = "toyDF", dataset_id = 1, save_pdf = TRUE) {
  scores   <- pca_res$scores
  loadings <- pca_res$loadings
  pr       <- pca_res$prcomp
  
  # variance explained
  var_explained <- (pr$sdev^2 / sum(pr$sdev^2)) * 100
  PCX_label <- paste0("PC", pcRange[1], " (", round(var_explained[pcRange[1]], 1), "%)")
  PCY_label <- paste0("PC", pcRange[2], " (", round(var_explained[pcRange[2]], 1), "%)")
  
  # scale loadings for arrows
  scaling <- 5
  loadings_scaled <- loadings
  loadings_scaled[, pcRange+1] <- loadings_scaled[, pcRange+1] * scaling
  #head(loadings_scaled[, pcRange+1])
  PCX <- paste0("PC", pcRange[1])
  PCY <- paste0("PC", pcRange[2])
  
  p <- ggplot(scores, aes(x = !!sym(PCX), y = !!sym(PCY))) +
    geom_point(color = "steelblue", size = 3) +
    geom_text_repel(aes(label = pair), max.overlaps = Inf) +
    geom_segment(
      data = loadings_scaled,
      aes(x = 0, y = 0, xend = !!sym(PCX), yend = !!sym(PCY)),
      arrow = arrow(length = unit(0.2, "cm")),
      color = "grey60"
    ) +
    geom_text_repel(
      data = loadings_scaled,
      aes(x = !!sym(PCX), y = !!sym(PCY), label = metabs_or_kmodules),
      color = "grey40"
    ) +
    coord_fixed(ratio = 1) +
    theme_minimal() +
    labs(
      title = paste0("PCA biplot - ", exp_flag),
      x = PCX_label,
      y = PCY_label
    )
  
  # --- Save to PDF if requested ---
  if (save_pdf) {
    
    #
    if (missing(dataset_id)) {
      fn.full <- paste0(
        "pca_biplot_", exp_flag, "_",
        format(Sys.Date(), "%d_%B_%Y"), "_",
        format(Sys.time(), "%H_%M_%OS3"), ".pdf"
      )
    } else {
      fn.full <- paste0(
        "pca_biplot_", exp_flag, "_dataset", dataset_id, "_",
        format(Sys.Date(), "%d_%B_%Y"), "_",
        format(Sys.time(), "%H_%M_%OS3"), ".pdf"
      )
    }
    
    #
    
    
    fn.full <- paste0(
      "pca_biplot_", exp_flag, "_dataset", dataset_id, "_",
      format(Sys.Date(), "%d_%B_%Y"), "_",
      format(Sys.time(), "%H_%M_%OS3"), ".pdf"
    )
    
    pdf(fn.full, width = 26, height = 18)
    print(p)
    dev.off()
    cat("PCA biplot saved to:", fn.full, "\n")
  }
  
  return(p)
}

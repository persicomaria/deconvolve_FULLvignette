pca_cluster_biplot <- function(pca_out, row_clusters, pcRange = 1:2, exp_flag = "dataset", dataset_id = NULL, save_pdf = TRUE) {
  scores <- pca_out$scores
  scores$cluster <- factor(row_clusters)
  scores$indi <- rownames(pca_out$prcomp$x)
  
  loadings <- as.data.frame(pca_out$prcomp$rotation)
  loadings$var <- rownames(loadings)
  loadings_scaled <- loadings
  scaling <- 50
  loadings_scaled[, pcRange] <- loadings_scaled[, pcRange] * scaling
  
  PCX <- paste0("PC", pcRange[1])
  PCY <- paste0("PC", pcRange[2])
  
  p <- ggplot(scores, aes(x = !!rlang::sym(PCX), y = !!rlang::sym(PCY), color = cluster)) +
    geom_point(size = 3) +
    geom_text_repel(aes(label = indi), max.overlaps = Inf) +
    geom_segment(data = loadings_scaled,
                 aes(x = 0, y = 0, xend = !!rlang::sym(PCX), yend = !!rlang::sym(PCY)),
                 arrow = arrow(length = unit(0.2, "cm")), color = "grey90") +
    geom_text_repel(data = loadings_scaled,
                    aes(x = !!rlang::sym(PCX), y = !!rlang::sym(PCY), label = var),
                    color = "grey50") +
    coord_fixed(ratio = 1) +
    theme_minimal() +
    labs(title = paste0(exp_flag, " PCA Biplot with Clustering"),
         x = PCX,
         y = PCY,
         color = "Cluster")
  
  if(save_pdf) {
    fn.full <- paste0("pca_cluster_biplot_", exp_flag,
                      if(!is.null(dataset_id)) paste0("_dataset", dataset_id), "_",
                      format(Sys.Date(), "%d_%B_%Y"), "_",
                      format(Sys.time(), "%H_%M_%OS3"), ".pdf")
    pdf(fn.full, width=26, height=16)
    print(p)
    dev.off()
    cat("Saved PCA biplot to:", fn.full, "\n")
  }
  
  return(p)
}

pca_biplot <- function(mat, pcRange = 1:2, exp_flag = "dataset", save_pdf = TRUE, dataset_id = NULL) {
  pr <- stats::prcomp(mat, center = TRUE, scale. = TRUE)
  
  scores <- as.data.frame(pr$x) %>%
    tibble::rownames_to_column("indi")
  loadings <- as.data.frame(pr$rotation) %>%
    tibble::rownames_to_column("feature")
  
  # variance explained
  var_explained <- (pr$sdev^2 / sum(pr$sdev^2)) * 100
  PCX_label <- paste0("PC", pcRange[1], " (", round(var_explained[pcRange[1]], 1), "%)")
  PCY_label <- paste0("PC", pcRange[2], " (", round(var_explained[pcRange[2]], 1), "%)")
  
  # scale loadings
  scaling <- 21
  loadings_scaled <- loadings
  loadings_scaled[, pcRange + 1] <- loadings_scaled[, pcRange + 1] * scaling
  
  PCX <- paste0("PC", pcRange[1])
  PCY <- paste0("PC", pcRange[2])
  
  p <- ggplot(scores, aes_string(x = PCX, y = PCY)) +
    geom_point(color = "steelblue", size = 3) +
    geom_text_repel(aes(label = indi), max.overlaps = Inf) +
    geom_segment(
      data = loadings_scaled,
      aes_string(x = 0, y = 0, xend = PCX, yend = PCY),
      arrow = arrow(length = unit(0.2, "cm")),
      color = "grey70"
    ) +
    geom_text_repel(
      data = loadings_scaled,
      aes_string(x = PCX, y = PCY, label = "feature"),
      color = "grey40"
    ) +
    coord_fixed(ratio = 1) +
    theme_minimal() +
    labs(
      title = paste0("PCA biplot - ", exp_flag),
      x = PCX_label,
      y = PCY_label
    )
  
  if (save_pdf) {
    fn.full <- if (is.null(dataset_id)) {
      paste0("pca_biplot_", exp_flag, "_",
             format(Sys.Date(), "%d_%B_%Y"), "_",
             format(Sys.time(), "%H_%M_%OS3"), ".pdf")
    } else {
      paste0("pca_biplot_", exp_flag, "_dataset", dataset_id, "_",
             format(Sys.Date(), "%d_%B_%Y"), "_",
             format(Sys.time(), "%H_%M_%OS3"), ".pdf")
    }
    pdf(fn.full, width = 26, height = 18)
    print(p)
    dev.off()
    cat("PCA biplot saved to:", fn.full, "\n")
  }
  
  return(list(prcomp = pr, scores = scores, loadings = loadings, plot = p))
}

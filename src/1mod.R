pca_biplot <- function(mat, pcRange = 1:2, arrow_scale_param=5,ldgsForeground=NULL,exp_flag = "dataset", save_pdf = TRUE, dataset_id = NULL) {
#mat<-dvec_mat
#pcRange
 pr <- stats::prcomp(mat, center = TRUE, scale. = TRUE)

  scores <- as.data.frame(pr$x) %>%
    tibble::rownames_to_column("indi")
  loadings <- as.data.frame(pr$rotation) %>%
    tibble::rownames_to_column("feature")

  # === Choose variables to highlight manually ===
  if(!is.null(ldgsForeground)){
    selected_vars <- ldgsForeground

    loadings <- loadings %>%
      mutate(selected = "feature" %in% selected_vars) # this will add the column "selected" with val T/F

  }



  # variance explained
  var_explained <- (pr$sdev^2 / sum(pr$sdev^2)) * 100
  PCX_label <- paste0("PC", pcRange[1], " (", round(var_explained[pcRange[1]], 1), "%)")
  PCY_label <- paste0("PC", pcRange[2], " (", round(var_explained[pcRange[2]], 1), "%)")

  # scale loadings
  scaling <- arrow_scale_param
  #loadings_scaled <- loadings
  #loadings_scaled[,colnames(loadings)[pcRange + 1]] <- loadings_scaled[, colnames(loadings)[pcRange + 1]] * arrow_scale_param
  #loadings_scaled[, c(pcRange[1],pcRange[2]) ] <- loadings_scaled[, c(pcRange[1],pcRange[2]) ] * scaling
  loadings_scaled <- loadings %>%
    mutate(PC1 = PC1 * scaling,
           PC2 = PC2 * scaling)

  PCX <- paste0("PC", pcRange[1])
  PCY <- paste0("PC", pcRange[2])

  #p <- ggplot(scores, aes_string(x = PCX, y = PCY)) +
    #geom_point(color = "steelblue", size = 3) +
    #geom_text_repel(aes(label = indi), max.overlaps = Inf) +
    #geom_segment(
      #data = loadings_scaled,
      #aes_string(x = 0, y = 0, xend = PCX, yend = PCY),
      #arrow = arrow(length = unit(0.2, "cm")),
      #color = "grey70"
    #) +
  # === Plot ===
  p<-ggplot() +
    # 1. Background: all loadings (light grey arrows)
    geom_segment(data = loadings_scaled,
                 aes(x = 0, y = 0, xend = PC1, yend = PC2),
                 color = alpha("grey70", 0.4),
                 linewidth = 0.3,
                 arrow = arrow(length = unit(0.15, "cm"))) +
    # 2. Foreground: selected loadings (black bold arrows)
    geom_segment(data = subset(loadings_scaled, selected),
                 aes(x = 0, y = 0, xend = PC1, yend = PC2),
                 color = "black",
                 linewidth = 0.8,
                 arrow = arrow(length = unit(0.2, "cm"))) +
    # 3. Labels ONLY for selected loadings
    geom_text_repel(data = subset(loadings_scaled, selected),
                    aes(x = PC1, y = PC2, label = "feature"),
                    size = 3,
                    fontface = "bold",
                    color = "black",
                    segment.color = NA,
                    show.legend = FALSE
    ) +
    #ggplot(scores, aes_string(x = PCX, y = PCY)) +
    # 4. Sample points (on top)
    geom_point(data = scores, aes_string(x = PCX, y = PCY),color = "steelblue", size = 3) +

    geom_text_repel(data = scores,
                    aes_string(x = PCX, y = PCY),
                    label = "indi",
                    size = 2.5,
                    max.overlaps = 10) +
    #labs(x = "PC1", y = "PC2",
         #title = "PCA Biplot with Selectively Labeled Loadings") +
    #theme_minimal(base_size = 12) +
    #theme(legend.position = "bottom")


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

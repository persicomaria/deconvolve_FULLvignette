pca_biplot <- function(mat,
                       pcRange = 1:2,
                       arrow_scale_param = 5,
                       ldgsForeground = NULL,
                       exp_flag = "dataset",
                       save_pdf = TRUE,
                       dataset_id = NULL) {

  require(ggplot2)
  require(ggrepel)
  require(dplyr)
  require(tibble)
  require(scales)

  # === PCA ===
  pr <- stats::prcomp(mat, center = TRUE, scale. = TRUE)

  scores <- as.data.frame(pr$x) %>%
    tibble::rownames_to_column("indi")

  loadings <- as.data.frame(pr$rotation) %>%
    tibble::rownames_to_column("feature")

  # === Mark selected loadings ===
  if (!is.null(ldgsForeground)) {
    loadings <- loadings %>%
      mutate(selected = feature %in% ldgsForeground)
  } else {
    loadings$selected <- FALSE
  }

  # === Variance explained labels ===
  var_explained <- (pr$sdev^2 / sum(pr$sdev^2)) * 100
  PCX_label <- paste0("PC", pcRange[1], " (", round(var_explained[pcRange[1]], 1), "%)")
  PCY_label <- paste0("PC", pcRange[2], " (", round(var_explained[pcRange[2]], 1), "%)")

  PCX <- paste0("PC", pcRange[1])
  PCY <- paste0("PC", pcRange[2])

  # === Scale loadings dynamically ===
  loadings_scaled <- loadings %>%
    mutate(PCX_val = .data[[PCX]] * arrow_scale_param,
           PCY_val = .data[[PCY]] * arrow_scale_param)

  # === Plot ===
  p <- ggplot() +
    # All loadings (grey background)
    geom_segment(data = loadings_scaled,
                 aes(x = 0, y = 0, xend = PCX_val, yend = PCY_val,
                     color = selected),
                 linewidth = 0.4,
                 alpha = 0.5,
                 arrow = arrow(length = unit(0.15, "cm"))) +
    # Labels only for selected
    geom_text_repel(data = subset(loadings_scaled, selected),
                    aes(x = PCX_val, y = PCY_val, label = feature),
                    size = 3.2, fontface = "bold",
                    color = "black", segment.color = NA,
                    show.legend = FALSE) +
    # Sample points (on top)
    geom_point(data = scores,
               aes(x = .data[[PCX]], y = .data[[PCY]]),
               color = "steelblue", size = 2) +
    geom_text_repel(data = scores,
                    aes(x = .data[[PCX]], y = .data[[PCY]], label = indi),
                    size = 2.5, max.overlaps = 10) +
    scale_color_manual(
      name = "Loadings Highlight",
      values = c(`TRUE` = "black", `FALSE` = "grey80"),
      labels = c("Highlighted", "Other loadings")
    ) +
    coord_fixed(ratio = 1) +
    theme_minimal(base_size = 12) +
    labs(
      title = paste0("PCA biplot - ", exp_flag),
      x = PCX_label,
      y = PCY_label
    ) +
    theme(legend.position = "bottom")

  # === Save PDF if requested ===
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

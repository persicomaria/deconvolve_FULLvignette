pca_biplot_table_clean <- function(mat,
                                   pcRange = 1:2,
                                   arrow_scale_param = 5,
                                   ldgsForeground = NULL,
                                   ldgsAnnotations = NULL,
                                   exp_flag = "dataset",
                                   save_pdf = TRUE,
                                   dataset_id = NULL) {

  # Required packages
  library(ggplot2)
  library(ggrepel)
  library(dplyr)
  library(tibble)
  library(scales)

  # === PCA ===
  pr <- stats::prcomp(mat, center = TRUE, scale. = TRUE)
  PCX_name <- colnames(pr$x)[pcRange[1]]
  PCY_name <- colnames(pr$x)[pcRange[2]]

  # Scores
  scores <- as.data.frame(pr$x) %>%
    tibble::rownames_to_column("indi") %>%
    mutate(
      PCX_val = .data[[PCX_name]],
      PCY_val = .data[[PCY_name]]
    )

  # Loadings
  loadings <- as.data.frame(pr$rotation) %>%
    tibble::rownames_to_column("feature")

  # Selected flag
  if(!is.null(ldgsForeground)) {
    loadings <- loadings %>% mutate(selected = feature %in% ldgsForeground)
  } else { loadings$selected <- FALSE }

  # Variance explained
  var_explained <- (pr$sdev^2 / sum(pr$sdev^2)) * 100
  PCX_label <- paste0(PCX_name, " (", round(var_explained[pcRange[1]], 1), "%)")
  PCY_label <- paste0(PCY_name, " (", round(var_explained[pcRange[2]], 1), "%)")

  # Scale loadings
  loadings_scaled <- loadings %>%
    mutate(
      PCX_val = .data[[PCX_name]] * arrow_scale_param,
      PCY_val = .data[[PCY_name]] * arrow_scale_param
    )

  # === Prepare annotation table (2 columns, automatic vertical spacing) ===
  table_df <- NULL
  if(!is.null(ldgsAnnotations)) {
    ann_ids <- names(ldgsAnnotations)
    ann_labels <- ldgsAnnotations
    n <- length(ann_ids)
    half <- ceiling(n / 2)

    # First column
    x1 <- 0  # relative to table area
    y1 <- seq(1, 0.05, length.out = half)  # top to bottom
    # Second column
    x2 <- 0.5
    y2 <- seq(1, 0.05, length.out = n - half)

    table_df <- data.frame(
      x = c(x1 * rep(1, half), x2 * rep(1, n-half)),
      y = c(y1, y2),
      label = c(paste0(ann_ids[1:half], " = ", ann_labels[1:half]),
                paste0(ann_ids[(half+1):n], " = ", ann_labels[(half+1):n]))
    )
  }

  # === Build plot ===
  p <- ggplot() +
    # Background arrows
    geom_segment(data = subset(loadings_scaled, !selected),
                 aes(x = 0, y = 0, xend = PCX_val, yend = PCY_val),
                 color = alpha("grey70", 0.5),
                 linewidth = 0.3,
                 arrow = arrow(length = unit(0.15, "cm"))) +
    # Highlighted arrows
    geom_segment(data = subset(loadings_scaled, selected),
                 aes(x = 0, y = 0, xend = PCX_val, yend = PCY_val),
                 color = "black",
                 linewidth = 1.3,
                 arrow = arrow(length = unit(0.3, "cm"))) +
    # Sample points
    geom_point(data = scores, aes(x = PCX_val, y = PCY_val), color = "steelblue", size = 2) +
    geom_text_repel(data = scores, aes(x = PCX_val, y = PCY_val, label = indi),
                    size = 2.6, max.overlaps = 30) +
    # Legend
    scale_color_manual(
      name = "Loadings type",
      values = c(`TRUE` = "black", `FALSE` = "grey80"),
      labels = c("Highlighted", "Other loadings")
    ) +
    coord_fixed(ratio = 1) +
    theme_minimal(base_size = 12) +
    labs(title = paste0("PCA biplot - ", exp_flag),
         x = PCX_label, y = PCY_label) +
    theme(legend.position = "bottom")

  # === Add annotation table outside main plot area ===
  if(!is.null(table_df)) {
    # Use annotation_custom to place it in the left-bottom corner
    p <- p + geom_text(data = table_df,
                       aes(x = x, y = y, label = label),
                       inherit.aes = FALSE,
                       hjust = 0, vjust = 1, size = 3.2)
  }

  # === Save PDF if requested ===
  if(save_pdf) {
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
    print(p)
    dev.off()
    message("PCA biplot saved to: ", fn.full)
  }

  return(list(prcomp = pr, scores = scores, loadings = loadings, plot = p))
}

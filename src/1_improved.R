pca_biplot <- function(mat,
                       pcRange = 1:2,
                       arrow_scale_param = 5,
                       ldgsForeground = NULL,
                       ldgsAnnotations = NULL,
                       exp_flag = "dataset",
                       save_pdf = TRUE,
                       dataset_id = NULL) {

  # Required packages
  if(!requireNamespace("ggplot2", quietly = TRUE)) stop("Please install ggplot2")
  if(!requireNamespace("ggrepel", quietly = TRUE)) stop("Please install ggrepel")
  if(!requireNamespace("dplyr", quietly = TRUE)) stop("Please install dplyr")
  if(!requireNamespace("tibble", quietly = TRUE)) stop("Please install tibble")
  if(!requireNamespace("scales", quietly = TRUE)) stop("Please install scales")

  library(ggplot2)
  library(ggrepel)
  library(dplyr)
  library(tibble)
  library(scales)

  # === PCA ===
  pr <- stats::prcomp(mat, center = TRUE, scale. = TRUE)

  # Column names of chosen PCs
  PCX_name <- colnames(pr$x)[pcRange[1]]
  PCY_name <- colnames(pr$x)[pcRange[2]]

  # Scores: add explicit numeric columns for chosen PCs
  scores <- as.data.frame(pr$x) %>%
    tibble::rownames_to_column("indi") %>%
    mutate(
      PCX_val = .data[[PCX_name]],
      PCY_val = .data[[PCY_name]]
    )

  # Loadings frame
  loadings <- as.data.frame(pr$rotation) %>%
    tibble::rownames_to_column("feature")

  # Selected flag (safe if NULL)
  if (!is.null(ldgsForeground)) {
    loadings <- loadings %>% mutate(selected = feature %in% ldgsForeground)
  } else {
    loadings$selected <- FALSE
  }

  # Add feature_label with chemical annotations if provided
  if (!is.null(ldgsAnnotations)) {
    if (is.null(names(ldgsAnnotations))) stop("ldgsAnnotations must be a named vector: names = IDs, values = labels.")
    loadings <- loadings %>%
      mutate(feature_label = ifelse(feature %in% names(ldgsAnnotations),
                                    paste0(feature, " (", ldgsAnnotations[feature], ")"),
                                    feature))
  } else {
    loadings$feature_label <- loadings$feature
  }

  # Variance explained
  var_explained <- (pr$sdev^2 / sum(pr$sdev^2)) * 100
  PCX_label <- paste0(PCX_name, " (", round(var_explained[pcRange[1]], 1), "%)")
  PCY_label <- paste0(PCY_name, " (", round(var_explained[pcRange[2]], 1), "%)")

  # Scale loadings for plotting
  loadings_scaled <- loadings %>%
    mutate(
      PCX_val = .data[[PCX_name]] * arrow_scale_param,
      PCY_val = .data[[PCY_name]] * arrow_scale_param
    )
  # === Prepare two-column table for annotations ===
  table_df <- NULL
  if(!is.null(ldgsAnnotations)) {
    ann_ids <- names(ldgsAnnotations)
    ann_labels <- ldgsAnnotations
    n <- length(ann_ids)
    # split into two columns
    half <- ceiling(n/2)
    table_df <- data.frame(
      x = c(rep(-Inf, half), rep(-Inf, n-half)),
      y = c(seq(0.05, 0.05+0.04*(half-1), length.out=half),
            seq(0.05, 0.05+0.04*(n-half-1), length.out=n-half)),
      label = c(paste0(ann_ids[1:half], " = ", ann_labels[1:half]),
                paste0(ann_ids[(half+1):n], " = ", ann_labels[(half+1):n]))
    )
  }
  # === Build plot ===
  p <- ggplot() +
    # Background arrows (non-selected)
    geom_segment(data = subset(loadings_scaled, !selected),
                 aes(x = 0, y = 0, xend = PCX_val, yend = PCY_val),
                 color = alpha("grey70", 0.5),
                 linewidth = 0.3,
                 arrow = arrow(length = unit(0.15, "cm"))) +
    # Highlighted arrows (bold)
    geom_segment(data = subset(loadings_scaled, selected),
                 aes(x = 0, y = 0, xend = PCX_val, yend = PCY_val),
                 color = "black",
                 linewidth = 1.3,
                 alpha = 0.95,
                 arrow = arrow(length = unit(0.3, "cm"))) +
    # Labels only for highlighted loadings
    geom_text_repel(data = subset(loadings_scaled, selected),
                    aes(x = PCX_val, y = PCY_val, label = feature_label),
                    size = 3.8, fontface = "bold",
                    color = "black", segment.color = NA,
                    box.padding = 0.3,
                    point.padding = 0.3,
                    show.legend = FALSE) +
    # Sample points
    geom_point(data = scores, aes(x = PCX_val, y = PCY_val),
               color = "steelblue", size = 2) +
    geom_text_repel(data = scores, aes(x = PCX_val, y = PCY_val, label = indi),
                    size = 2.6, max.overlaps = 30) +
    # Legend for highlighted vs other loadings
    scale_color_manual(
      name = "Loadings type",
      values = c(`TRUE` = "black", `FALSE` = "grey80"),
      labels = c("Highlighted", "Other loadings")
    ) +
    coord_fixed(ratio = 1) +
    theme_minimal(base_size = 12) +
    labs(
      title = paste0("PCA biplot - ", exp_flag),
      x = PCX_label,
      y = PCY_label,
      caption = if(!is.null(ldgsAnnotations)) paste(paste(names(ldgsAnnotations), ldgsAnnotations, sep = " = "), collapse = "; ") else NULL
    ) +
    theme(legend.position = "bottom")
  # === Add annotation table ===
  if(!is.null(table_df)) {
    p <- p + geom_text(data = table_df,
                       aes(x = x, y = y, label = label),
                       hjust = 0, vjust = 0, size = 3.2,
                       inherit.aes = FALSE)
  }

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
    pdf(fn.full, width = 12, height = 9)
    print(p)
    dev.off()
    message("PCA biplot saved to: ", fn.full)
  }

  return(list(prcomp = pr, scores = scores, loadings = loadings, plot = p))
}

## ----setting,required object and libraries: -----codechunkLabel: -----------
#this was used as before deconvolution function
#source("~/deconvolve_github_persicomaria/FULL/codechuncks/src/1_ldgsFgv3.R")
#library(ggplot2)
#library(ggrepel)
#library(dplyr)
#library(tibble)
#library(gridExtra)
#library(grid)
#View(prox)

load("./DataRR/CHEMnamsKEGGCMPDwithGlycansWithInv.rda")
load("./DataRR/pca_out_prmtScores_dVec_dStart_dRef_dHat_filtVarianceThr10.rda")# this loads pca_out_all
load("./DataRR/clu_out_FeatPRMTscores_dVec_dStart_dRef_dHat_filtVarianceThr10.rda")

## --case use: ---codechunkLabel: pca_ou_all with color prox based clu with ldgs at fg (groundTruth_plus_annot or top10)----

source("~/deconvolve_github_persicomaria/FULL/codechuncks/src/new5.R")


p_cluster <- pca_cluster_biplot(pca_out = pca_out_all,
                                arrow_scale_param = 3350,
                                ldgsForeground = NULL,
                                ldgsAnnotations = NULL,
                                row_clusters = clu_out$row_clusters,
                                pcRange = 1:2, exp_flag = "FeatPRMTscores", dataset_id = 1)

annotations <- c("C05357" = "Oxidized azurin",
                 "C05358" = "Reduced azurin",
                 "C03680" = "4-Imidazolone-5-propanoate",
                 "C00681" = "1-Acyl-sn-glycerol 3-phosphate",
                 "C05981"= "Phosphatidylinositol-3,4,5-trisphosphate",
                 "C11554"= "1-Phosphatidyl-1D-myo-inositol 3,4-bisphosphate",
                 "C01194"= "1-Phosphatidyl-D-myo-inositol"
)

p_cluster <- pca_cluster_biplot(pca_out = pca_out_all,
                                arrow_scale_param = 1300,
                                ldgsForeground =c("C05357","C05358",
                                                                  "C03680","C00681",
                                                                  "C05981","C11554",
                                                                  "C01194"),
                                ldgsAnnotations = annotations,
                                row_clusters = clu_out$row_clusters,
                                pcRange = 1:2, exp_flag = "FeatPRMTscores", dataset_id = 1)

## ----saving: ------codechunkLabel:  zero.x-----------

save(pca_out,file="./DataRR/pca_out_prmtScores_dVec_dStart_dRef.rda")


# initial comments:-------------------------------------------------------------
#
# we observe

## ----to be sourced new5.R-------- codechunkLabel:  -------------------------------------------------------------------------------------------------------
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

  # Initialize loadings
  loadings <- loadings %>%
    tibble::rownames_to_column("var")

  # Determine which loadings are selected
  if (!is.null(ldgsForeground)) {
    loadings <- loadings %>%
      mutate(selected = var %in% ldgsForeground)
  } else {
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
    mutate(PCX_val = .data[[PCX_name]],
           PCY_val = .data[[PCY_name]],
           feature = var)

  # Separate annotated features
  annotated_features <- if(!is.null(ldgsAnnotations)) names(ldgsAnnotations) else character(0)

  # Build PCA plot with proper layering
  pca_plot <- ggplot() +
    # Background arrows: non-selected loadings
    geom_segment(
      data = subset(loadings_scaled, !selected),
      aes(x = 0, y = 0, xend = PCX_val, yend = PCY_val),
      color = alpha("grey70", 0.3),
      linewidth = 0.3,
      arrow = arrow(length = unit(0.15, "cm"))
    ) +
    # Foreground arrows: selected loadings (excluding annotated)
    geom_segment(
      data = subset(loadings_scaled, selected & !(var %in% annotated_features)),
      aes(x = 0, y = 0, xend = PCX_val, yend = PCY_val),
      color = "brown",
      linewidth = 0.5,
      arrow = arrow(length = unit(0.3, "cm"))
    ) +
    # Annotated arrows: highlighted in dark red
    geom_segment(
      data = subset(loadings_scaled, var %in% annotated_features),
      aes(x = 0, y = 0, xend = PCX_val, yend = PCY_val),
      color = "darkred",
      linewidth = 0.6,
      arrow = arrow(length = unit(0.35, "cm"))
    ) +
    # Sample points
    geom_point(data = scores, aes(x = PCX_val, y = PCY_val, color = cluster), size = 2.2) +
    # Sample labels
    geom_text_repel(data = scores, aes(x = PCX_val, y = PCY_val, label = indi), , size = 2.2,max.overlaps = Inf) +
    # Foreground loadings labels
    geom_text_repel(
      data = subset(loadings_scaled, selected & !(var %in% annotated_features)),
      aes(x = PCX_val, y = PCY_val, label = feature),
      inherit.aes = FALSE,
      size = 2.8,
      fontface = "bold",
      segment.color = NA,
      max.overlaps = Inf
    ) +
    # Annotated labels
    geom_text_repel(
      data = subset(loadings_scaled, var %in% annotated_features),
      aes(x = PCX_val, y = PCY_val, label = feature),
      inherit.aes = FALSE,
      size = 2.6,
      fontface = "bold.italic",
      color = "darkred",
      segment.color = NA,
      max.overlaps = Inf
    ) +
    coord_fixed(ratio = 1) +
    theme_minimal() +
    labs(
      title = paste0(exp_flag, " PCA Biplot with Clustering"),
      x = PCX_name,
      y = PCY_name,
      color = "Cluster"
    )

  # === Create chemical annotation table (bottom) ===
  table_grob <- NULL
  if(!is.null(ldgsAnnotations)){
    ann_table <- data.frame(
      Feature = names(ldgsAnnotations),
      Chemical = ldgsAnnotations,
      stringsAsFactors = FALSE
    )
    table_grob <- tableGrob(ann_table, rows = NULL, theme = ttheme_default(base_size = 10))
  }

  # === Combine PCA plot + table ===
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
  if(save_pdf) {
    fn.full <- paste0("pca_cluster_biplot_", exp_flag,
                      if(!is.null(dataset_id)) paste0("_dataset", dataset_id), "_",
                      format(Sys.Date(), "%d_%B_%Y"), "_",
                      format(Sys.time(), "%H_%M_%OS3"), ".pdf")
    pdf(fn.full, width = 10, height = 19)
    print(combined)
    dev.off()
    cat("Saved PCA biplot to:", fn.full, "\n")
  }

  return(combined)
}

## ----toy examples---------------codechunkLabel:  ----------------------------------------------
## ----old chunk of code -----------codechunkLabel:  --------------------------------------------

# ----final omments-------------------------------------------------------------
#we introduce the concept of


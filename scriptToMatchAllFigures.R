# 
# =============================================================================
# PREAMBLE BUILD_METADATA_WIRBELcohort

# ── 0. Environment setup ─────────────────────────────────────────────────────

setwd("/home/maria/deconvolve_github_persicomaria/FULL/codechuncks/")
library(here)
library(reticulate)
use_condaenv("mofa_env", required = TRUE)   # must come BEFORE library(MOFA2)

library(rlang)
library(MOFA2)
library(ggplot2)
library(ggrepel)
library(dplyr)
library(tidyr)
library(tibble)
library(pheatmap)
library(cluster)
library(umap)
library(RColorBrewer)
library(cowplot)
library(readr)
library(data.table)
library(ggpubr)
library(ComplexHeatmap)
library(circlize)
library(grid)

# ── Pair definitions (edit here if the cohort changes) ──────────────────────
indiStringPairs <- c(
  "hea1_pat17",  "hea2_pat1",   "hea3_pat9",   "hea4_pat8",
  "hea5_pat9",   "hea6_pat1",   "hea7_pat6",   "hea8_pat10",
  "hea9_pat1",   "hea10_pat13", "hea11_pat18", "hea12_pat10",
  "hea13_pat1",  "hea14_pat1",  "hea15_pat9",  "hea16_pat10",
  "hea17_pat1",  "hea18_pat9",  "hea19_pat1",  "hea20_pat9",
  "hea21_pat11", "hea22_pat10", "hea23_pat11", "hea24_pat6",
  "hea25_pat1",  "hea26_pat8",  "hea27_pat6",  "hea28_pat8",
  "hea29_pat8",  "hea30_pat10", "hea31_pat8",  "hea32_pat8"
)

BASE_DIR <- "/home/maria/deconvolve_github_persicomaria/FULL/codechuncks/ReverseB_Smat_18Sept2025"

# =============================================================================
# STEP 0 — Build metadata
# =============================================================================
cat("\n=== STEP 0: Building metadata ===\n")

load("./DataRR/pred_err_matrix.rda")
load("./DataRR/indiStringPairs.rda")

source("./src/mofa_dGRNLR_build_metadata_optimal.R")

metadata <- build_mofa_metadata_optimal_trajectories(
  indiStringPairs = indiStringPairs,
  wirbel_csv_path = "./DataRR/wirbel_meta.csv",
  pred_err_matrix = pred_err_matrix,
  extra_cols      = NULL
)

save(metadata, file = "metadata_optimal_trajectories.rda")
cat("  Saved: metadata_optimal_trajectories.rda\n")

load("~/deconvolve_github_persicomaria/FULL/codechuncks/DataRR/newNAMSnewNAMSinv.rda")
load("~/deconvolve_github_persicomaria/FULL/codechuncks/DataRR/CHEMnamsKEGGCMPDwithGlycansWithInv.rda")
load("/media/maria/INTENSO/homemariaUbuntuMiniPC4August2024/deconvolve_github_persicomaria/FULL/codechuncks/mofa_dGRNLR_automatic_viewComb_allHeaPairedClosest.rda")
load("/media/maria/INTENSO/homemariaUbuntuMiniPC4August2024/deconvolve_github_persicomaria/FULL/codechuncks/metadata_optimal_trajectories.rda")

mofa_B <- result$mofa_B


VIEW_TRAJ    <- "hat_minus_start"
VIEW_CNVRGNZ <- "hat_minus_ref"
HC_K <- 7
# =============================================================================
# ── 1. CLUSTERING ────────────────────────────────────────────────────────────

factors_matrix      <- get_factors(mofa_B)[[1]]
score_matrix_scaled <- as.matrix(scale(factors_matrix))

d_cosine <- as.dist(1 - cor(t(factors_matrix), method = "pearson"))
hc_final <- hclust(d_cosine, method = "ward.D2")

visual_order_samples <- hc_final$labels[hc_final$order]

# Cluster assignment
raw_clusters <- cutree(hc_final, k = HC_K)

cluster_df <- data.frame(
  sample = names(raw_clusters),
  cluster = raw_clusters
)

unique_clusters_in_order <- unique(raw_clusters[visual_order_samples])
route_map <- setNames(paste0("Route_", 1:HC_K), unique_clusters_in_order)

cluster_df$Route <- route_map[as.character(cluster_df$cluster)]

metadata <- metadata %>%
  left_join(cluster_df[, c("sample", "Route")], by = "sample")

# =============================================================================
### ── 2. UMAP

library(ggplot2)
library(ggrepel)
library(dplyr)
library(tidyr)
library(tibble)
library(pheatmap)
library(umap)
library(patchwork)


plot_df <- as.data.frame(factors_matrix) %>%
  rownames_to_column("sample") %>%
  left_join(metadata, by = "sample")


if (length(factors_to_use) == 2) {
  
  p_main <- ggplot(plot_df,
                   aes(x = .data[[factors_to_use[1]]],
                       y = .data[[factors_to_use[2]]])) +
    geom_point(aes(color = route, shape = CRC_stage), size = 4, alpha = 0.85) +
    ggrepel::geom_text_repel(aes(label = sample), size = 2.2, max.overlaps = 20) +
    stat_ellipse(aes(color = route), type = "norm",
                 linetype = "dashed", linewidth = 0.8) +
    scale_color_manual(values = ROUTE_COLOURS) +
    scale_shape_manual(values = STAGE_SHAPES) +
    labs(
      title    = "MOFA2 factor space — healthy-to-CRC trajectories",
      subtitle = paste0(
        factors_to_use[1], " = ", factor_classes[factors_to_use[1]], " axis  |  ",
        factors_to_use[2], " = ", factor_classes[factors_to_use[2]], " axis\n",
        "Shape = CRC stage  |  Colour = Route  |  Method = Ward D2 hclust k=", HC_K
      ),
      x = paste0(factors_to_use[1], " score"),
      y = paste0(factors_to_use[2], " score"),
      color = "Route", shape = "CRC Stage"
    ) +
    theme_classic(base_size = 14) +
    theme(legend.position = "right")
  print(p_main)
  
} else {
  # UMAP projection for > 2 factors
  # hclust clusters feed into plot_df via metadata$route (already joined above)
  # UMAP is purely for 2D layout — clustering was done in full factor space
  umap_config              <- umap.defaults
  umap_config$n_neighbors  <- min(10, nrow(cluster_input) - 1)
  umap_config$random_state <- 42
  umap_res                 <- umap(cluster_input, config = umap_config)
  
  plot_df$UMAP1 <- umap_res$layout[match(plot_df$sample,
                                         rownames(cluster_input)), 1]
  plot_df$UMAP2 <- umap_res$layout[match(plot_df$sample,
                                         rownames(cluster_input)), 2]
  
  p_main <- ggplot(plot_df, aes(UMAP1, UMAP2)) +
    geom_point(aes(color = route, shape = CRC_stage), size = 4, alpha = 0.85) +
    ggrepel::geom_text_repel(aes(label = sample), size = 2.2, max.overlaps = 20) +
    scale_color_manual(values = ROUTE_COLOURS) +
    scale_shape_manual(values = STAGE_SHAPES) +
    labs(title    = "MOFA2 factor space (UMAP projection) — Ward D2 hclust",
         subtitle = paste0("Clustering done in full factor space, UMAP is 2D layout only\n",
                           "Shape = CRC stage  |  Colour = Route"),
         color = "Route", shape = "CRC Stage") +
    theme_classic(base_size = 14)
  print(p_main)
}

# =============================================================================
### ── 3. loadings barplot

plot_factor_loadings <- function(factor_name, n_show = 15) {
  
  
  df <- all_factor_drivers[[factor_name]] %>%
    group_by(signal_type) %>%
    slice_max(abs(loading), n = n_show) %>%
    ungroup() %>%
    mutate(
      signal_label = case_when(
        signal_type == "trajectory"  ~ "Patient-driven shift (hat-start)",
        signal_type == "convergence" ~ "Convergence gap (hat-ref)", # Fixed from 'attractor'
        signal_type == "attractor"   ~ "Attractor distance (ref-start)",
        TRUE ~ signal_type # Fallback to avoid NA
      ),
      # Make labels unique within each signal_type panel before factoring:
      # if two features share the same "Species | Compound" string (e.g. two
      # taxon IDs resolving to the same species name carrying the same compound),
      # append the raw feature_clean ID in parentheses to disambiguate.
      readable_label = make.unique(readable_label, sep = " @@"),
      readable_label = ifelse(
        grepl(" @@", readable_label),
        paste0(sub(" @@.*", "", readable_label), " (", feature_clean, ")"),
        readable_label
      ),
      # Now safe to factor for ordered axis
      readable_label = factor(readable_label,
                              levels = unique(readable_label[order(loading)]))
    )
  
  ggplot(df, aes(x = readable_label,
                 y = loading,
                 fill = direction)) +
    geom_col(width = 0.7, alpha = 0.85) +
    # Overlay the raw feature ID as small grey text inside each bar for
    # traceability — suppressed when bars are very short
    geom_text(aes(label = feature_clean,
                  hjust = ifelse(loading >= 0, 1.05, -0.05)),
              size = 3, color = "grey30", fontface = "italic") +
    coord_flip() +
    facet_wrap(~ signal_label, scales = "free_y") +
    scale_fill_manual(values = c("positive" = "#D73027",
                                 "negative" = "#4575B4")) +
    labs(
      title    = paste("Feature loadings \u2014", factor_name),
      subtitle = paste0(
        "Class: ", factor_classes[factor_name], "\n",
        "Patient-driven view (hat-start) \u2014 red: feature INCREASED in hea27 shift towards this patient, blue: DECREASED\n",
        "Attractor view   (ref-start) \u2014 red: hea27 closer to this patient, blue: hea27 farther (strong pull)\n",
        "Axis label: Species | Compound   |   grey text: raw dGRNLR feature ID"
      ),
      x    = "Species | Compound",
      y    = "Loading",
      fill = "Direction"
    ) +
    theme_classic(base_size = 14) +
    theme(
      strip.text   = element_text(face = "bold"),
      axis.text.y  = element_text(size = 11),   # readable_label can be long
      plot.subtitle = element_text(size = 10)
    )
}
mofa_obj<-mofa_B
var_exp <- get_variance_explained(mofa_obj)$r2_per_factor[[1]]
total_r2 <- get_variance_explained(mofa_obj)$r2_total[[1]]

cat("\nVariance explained per factor per view:\n")
print(round(var_exp, 4))
cat("\nTotal R² per view:\n")
print(round(total_r2, 4))

# Total variance explained per factor
total_var <- rowSums(var_exp)

# Threshold (you can tune this)
var_threshold <- 0.05

# Keep meaningful factors
selected_factors <- names(total_var[total_var > var_threshold])

# =============================================================================
### ── 4. extract top loadings for all Wirbel cohort top n =20 and only one view 
# for hea27 top n= 40 , 20 from 1 view the other 20 from the second view

collectorOfBact<-c()
for(i in 1:10){
  A<-all_factor_drivers[[i]][which(all_factor_drivers[[i]]$view=="hat_minus_start"),]
  
  bact.item<-unique(A[order(abs(A$loading), decreasing = T),][1:20,]$species_name)
  collectorOfBact<-c(collectorOfBact,bact.item) 
  
}
finalBactSel<-unique(collectorOfBact)


# ── 5. LOAD wRef + wStart ─────────────────────────────────────────────────────

fileNameList_result <- setNames(
  file.path(BASE_DIR,
            paste0("dcvltn_WvecRescaled_Smat18Sept2025_",
                   indiStringPairs, ".rda")),
  indiStringPairs
)

load_vector <- function(var_name) {
  lst <- lapply(indiStringPairs, function(ele) {
    fpath <- fileNameList_result[ele]
    if (!file.exists(fpath)) return(NULL)
    
    tmp_env <- new.env(parent = emptyenv())
    load(fpath, envir = tmp_env)
    
    if (!exists("result", envir = tmp_env)) return(NULL)
    tmp_env$result[[var_name]]
  })
  
  names(lst) <- indiStringPairs
  Filter(Negate(is.null), lst)
}

wref_list   <- load_vector("wRef")
wstart_list <- load_vector("wStart")

# unified taxa space
all_taxa <- sort(unique(unlist(lapply(c(wref_list, wstart_list), names))))

build_matrix <- function(lst) {
  mat <- matrix(0,
                nrow = length(all_taxa),
                ncol = length(lst),
                dimnames = list(all_taxa, names(lst)))
  
  for (smp in names(lst)) {
    v <- lst[[smp]]
    mat[match(names(v), all_taxa), smp] <- v
  }
  mat
}

wref_mat   <- build_matrix(wref_list)
wstart_mat <- build_matrix(wstart_list)

cat(sprintf("Matrices: %d taxa × %d samples\n", nrow(wref_mat), ncol(wref_mat)))

# ── . LOG10 of mat diff in union space of bact  ───────────────────────────────────────────────

#epsilon <- 1e-6

lfc_mat <- wref_mat  - wstart_mat 
l10<-log10(lfc_mat)

MOFA factor heatmaps {#sec-heatmap}
  
  #The dual heatmap below displays (left panel) the scaled MOFA factor
  #scores for all 32 healthy–patient pairs, clustered by ward linkage on
  #Pearson distance of the factor matrix, and (right panel) the log₁₀
  #reference microbiome abundances (wRef) for the top taxa driving each
  #factor.
  
  #```{r heatmap-palette-setup, include=FALSE}
  route_cols <- c(
    "Route_1" = "#E41A1C", "Route_2" = "#377EB8", "Route_3" = "#FFD700",
    "Route_4" = "#4DAF4A", "Route_5" = "#6666CC", "Route_6" = "#FFCC88",
    "Route_7" = "#EE7788"
  )
  stage_cols <- c(
    "0" = "#B3B3B3", "i" = "#66C2A5", "ii" = "#FC8D62",
    "iii" = "#8DA0CB", "iv" = "#E78AC3"
  )
  class_levels  <- unique(factor_classes)
  class_palette <- setNames(
    brewer.pal(max(3, length(class_levels)), "Set2")[seq_along(class_levels)],
    class_levels
  )
  n_factors_shown   <- length(unique(factor_block))
  factor_block_cols <- setNames(
    colorRampPalette(brewer.pal(min(9, n_factors_shown), "Set1"))(n_factors_shown),
    unique(factor_block)
  )


# ── Left heatmap: MOFA factor scores ────────────────────────────────────────
row_ha_left <- rowAnnotation(
  Route     = annotation_row_ord$Route,
  CRC_stage = annotation_row_ord$CRC_stage,
  Pred_err  = annotation_row_ord$Pred_err,
  spacer    = anno_empty(width = unit(3, "mm"), border = FALSE),
  col = list(
    Route     = route_cols,
    CRC_stage = stage_cols,
    Pred_err  = circlize::colorRamp2(
      range(annotation_row_ord$Pred_err, na.rm = TRUE),
      c("white", "black")
    )
  ),
  annotation_name_side = "bottom"
)

top_ha_left <- HeatmapAnnotation(
  Factor_class = annotation_col$Factor_class,
  R2_traj      = annotation_col$R2_traj,
  R2_cnvrgnz   = annotation_col$R2_cnvrgnz,
  spacer = anno_empty(width = unit(1, "mm"), border = FALSE),
  col = list(
    Factor_class = class_palette,
    R2_traj = circlize::colorRamp2(
      range(annotation_col$R2_traj, na.rm = TRUE),
      c("white", "#1b9e77")
    ),
    R2_cnvrgnz = circlize::colorRamp2(
      range(annotation_col$R2_cnvrgnz, na.rm = TRUE),
      c("white", "#E6AB02")
    )
  ),
  annotation_name_side = "left"
)

col_fun_left <- circlize::colorRamp2(
  seq(-3, 3, length.out = 100),
  colorRampPalette(rev(brewer.pal(11, "RdBu")))(100)
)

custom_col_labels <- HeatmapAnnotation(
  labels = anno_text(
    display_colnames,
    rot      = 0,
    just     = "center",
    gp       = gpar(fontsize = 9),
    location = 0.8
  ),
  annotation_height = unit(2.8, "cm"),
  which = "column"
)
ht_left <- Heatmap(
  score_matrix_scaled,
  name             = "z-score",
  col              = col_fun_left,
  left_annotation  = row_ha_left,
  top_annotation   = top_ha_left,
  bottom_annotation = custom_col_labels,
  cluster_rows     = as.dendrogram(hc_final),
  cluster_columns  = TRUE,
  show_row_names   = TRUE,
  show_column_names = FALSE,
  column_names_rot = 0,
  column_names_max_height = unit(1, "npc"),
  column_names_centered   = TRUE,
  border = FALSE
)
#```

#```{r heatmap-build-right, include=FALSE}
# ── Right heatmap: wRef abundances ──────────────────────────────────────────
top_ha_right <- HeatmapAnnotation(
  Source_factor = annotation_row_right$Source_factor,
  spacer = anno_empty(width = unit(1, "mm"), border = FALSE),
  col = list(Source_factor = factor_block_cols),
  annotation_name_side = "right"
)

col_fun_right <- circlize::colorRamp2(
  quantile(abund_mat_right, probs = c(0, 0.5, 0.95), na.rm = TRUE),
  c("white", "#FEE08B", "#D73027")
)

ht_right <- Heatmap(
  abund_mat_right,
  name        = "log10(abund)",
  col         = col_fun_right,
  na_col      = "grey95",
  top_annotation = top_ha_right,
  cluster_rows    = FALSE,
  cluster_columns = FALSE,
  show_row_names  = TRUE,
  show_column_names = TRUE,
  row_names_side = "right",
  row_names_gp   = gpar(fontsize = 10),
  column_names_gp  = gpar(fontsize = 10, fontface = "italic"),
  column_names_rot = 45,
  border = FALSE
)
#```

#```{r heatmap-draw, fig.width=20, fig.height=16, fig.cap="Dual heatmap: MOFA factor scores (left) and log10 wRef abundances for top taxa per factor (right). Rows are healthy–patient pairs clustered by ward linkage on Pearson distance of the factor matrix. Left-side annotations show route assignment, CRC stage, and prediction error."}
ht_combined <- ht_left + ht_right

draw(
  ht_combined,
  heatmap_legend_side    = "right",
  annotation_legend_side = "right",
  merge_legends          = FALSE,
  gap                    = unit(10, "mm")
)


pdf("Double_heatmap_mofa.pdf", width = 18.66, height = 16.18)
draw(
  ht_combined,
  heatmap_legend_side    = "right",
  annotation_legend_side = "right",
  merge_legends          = FALSE,
  gap                    = unit(10, "mm")
)
dev.off()




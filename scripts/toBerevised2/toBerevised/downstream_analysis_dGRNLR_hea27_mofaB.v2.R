setwd("~/deconvolve_github_persicomaria/FULL/codechuncks/")
library(reticulate)
use_condaenv("mofa_env", required = TRUE)  # must come BEFORE library(MOFA2)

library(MOFA2)

####################################################################################################
######################## Feature–factor association analysis
####################################################################################################
##### Rationale #####
#While factor loadings indicate which features contribute most to each factor, a complementary question is: across all features in
#a given view, what fraction show a statistically significant association with each factor score across the 22 CRC patients? 
#This per-view, per-factor association analysis provides a global picture of how much of each view’s feature space is captured by 
#each latent factor, beyond just the top-loading features shown in the weight plots.
#For each combination of feature, view, and factor, a Pearson correlation is computed between the feature’s values across samples
#and the factor scores. P-values are adjusted for multiple testing within each view using the Benjamini-Hochberg FDR procedure, 
#with significance threshold taken from the MOFA training options (fdr_threshold, default 0.05). 
#The resulting fraction of significant associations per view × factor combination is visualised as a grouped bar chart.
##### Interpretation guide #####
#A high fraction of significant associations for a given factor × view combination means that factor captures broad, pervasive
#variation in that view — most features co-vary with the factor scores across patients. A low fraction means the factor is driven by
#a small subset of extreme features. Comparing the two views (hat_minus_start vs hat_minus_ref) for the same factor reveals whether
#the factor is primarily a trajectory signal, a convergence signal, or both.

fdr_threshold <- 0.05

#load("mofa_dGRNLR_automatic_viewComb_selection.rda")
mofa_B<-result$mofa_B


library(data.table)
library(ggpubr)

# Extract data and factor scores as data.tables
data.dt <- get_data(mofa_B, as.data.frame = TRUE) %>%
  as.data.table() %>%
  .[, group := NULL]

factor.dt <- get_factors(mofa_B, as.data.frame = TRUE) %>%
  as.data.table() %>%
  .[, group := NULL]

# Merge: one row per feature × sample × factor combination
# allow.cartesian=TRUE needed because data has many features per sample
dt <- merge(data.dt, factor.dt, by = "sample", allow.cartesian = TRUE)

head(dt)
#Key: <sample>
#  sample            view                              feature   value.x  factor   value.y
#<char>          <fctr>                               <fctr>     <num>  <fctr>     <num>
#  1: hea27_pat1 hat_minus_start dGRNLR_C00021_411470_hat_minus_start -32.72923 Factor1 -2.171480
#2: hea27_pat1 hat_minus_start dGRNLR_C00021_411470_hat_minus_start -32.72923 Factor2 -2.850623
#3: hea27_pat1 hat_minus_start dGRNLR_C00021_411470_hat_minus_start -32.72923 Factor3  9.138205
#4: hea27_pat1 hat_minus_start dGRNLR_C00021_411470_hat_minus_start -32.72923 Factor4  4.751534
#5: hea27_pat1 hat_minus_start dGRNLR_C00021_411470_hat_minus_start -32.72923 Factor5 -4.126561
#6: hea27_pat1 hat_minus_start dGRNLR_C00021_411470_hat_minus_start -32.72923 Factor6 -2.865337

# For each feature × view × factor: Pearson correlation p-value ....it takes a while !!!!!!!!!!!!!!!!!!!!
foo <- dt[,
          .(p = cor.test(value.x, value.y, method = "pearson")[["p.value"]]),
          by = c("feature", "view", "factor")
] %>%
  # FDR correction within each view
  .[, padj_fdr := p.adjust(p, method = "fdr"), by = "view"] %>%
  # Flag significant associations using MOFA's trained FDR threshold
  .[, sig := padj_fdr < fdr_threshold] %>%
  # Summarise: fraction of significant features per view × factor
  .[, .(frac_sig = round(mean(sig), 2)), by = c("view", "factor")]


# Grouped bar chart: fraction of significant feature–factor associations
# coloured by view, one bar group per factor
p_assoc <- ggbarplot(
  foo,
  x       = "factor",
  y       = "frac_sig",
  fill    = "view",
  color   = "black",
  palette = "Set1",
  label   = TRUE,
  lab.col = "white",
  lab.pos = "in"
) +
  labs(
    x        = "",
    y        = "Fraction of significant associations",
    title    = "Feature–factor associations per view",
    subtitle = paste0("Pearson correlation, FDR < ", fdr_threshold,
                      " (Benjamini-Hochberg, corrected within view)")
  ) +
  theme(
    legend.title = element_blank(),
    axis.text.x  = element_text(size = rel(1.0), color = "black")
  )

# Save to PDF
pdf("Associations_ViewVsFactor_dGRNLR_mofaOptB_hea27.pdf", width = 14, height = 5)
print(p_assoc)
dev.off()

# Also display inline
p_assoc


###########################################################################################################
################################ using complexHeatmap ##################
###########################################################################################################


#############################################################################
##################### clustering of factor matrix ###########################
#############################################################################

library(ggplot2)
library(ggrepel)
library(dplyr)
library(tidyr)
library(tibble)
library(pheatmap)
library(umap)
library(patchwork)

library(cluster)    # silhouette()

# factors_matrix can be derived from mofa_obj that is contained in the loaded RData

factors_matrix <- get_factors(mofa_B)[[1]]   # samples × factors
n_factors      <- ncol(factors_matrix)
cat("Factors retained after training:", n_factors, "\n")
head(factors_matrix)
d_cosine <- as.dist(1 - cor(t(factors_matrix), method = "pearson"))
hc_final <- hclust(d_cosine, method = "ward.D2")
HC_K     <- 7
hc_clusters    <- cutree(hc_final, k = HC_K)

#load("metadata_wit_predErr.rda")
metadata$route <- factor(paste0("Route_", hc_clusters[metadata$sample]))

var_exp   <- get_variance_explained(mofa_B)$r2_per_factor[[1]]

# ── View name constants (change here if views are renamed upstream) ───────────
VIEW_TRAJ  <- "hat_minus_start"   # individual trajectory view
VIEW_ATTR  <- "ref_minus_start"   # attractor distance view
VIEW_CNVRGNZ  <- "hat_minus_ref"   # algo convergence view
# Route colour palette (supports up to 4 routes; extend if needed)
ROUTE_COLOURS <- c(
  "Route_1" = "#E41A1C",
  "Route_2" = "#377EB8",
  "Route_3" = "#FFD700",
  "Route_4" = "#4DAF4A",
  "Route_5" = "#66C",
  "Route_6" = "#FC8",
  "Route_7" = "#E78"
)

STAGE_COLOURS <- c("i" = "#66C2A5", "ii" = "#FC8D62",
                   "iii" = "#8DA0CB", "iv" = "#E78AC3")
STAGE_SHAPES  <- c("i" = 16, "ii" = 17, "iii" = 15, "iv" = 18)

#@

library(pheatmap)
library(cowplot)
library(RColorBrewer)
library(dplyr)
library(grid)

# ── Tunable parameters ────────────────────────────────────────────────────────
TOP_N_PER_FACTOR <- 5    # top N bacteria per factor for right heatmap
# total columns = n_factors × TOP_N_PER_FACTOR
# (deduplicated if same taxon appears in >1 factor)

meta_aligned <- metadata[match(rownames(factors_matrix), metadata$sample), ]
colnames(meta_aligned)

factor_meta_df <- as.data.frame(factors_matrix) %>%
  bind_cols(meta_aligned %>% select(stage_num, pred_err))

factor_meta_cor <- sapply(colnames(factors_matrix), function(f) {
  c(
    stage_num = cor(factor_meta_df[[f]], factor_meta_df$stage_num,
                    method = "spearman", use = "complete.obs"),
    pred_err  = cor(factor_meta_df[[f]], factor_meta_df$pred_err,
                    method = "spearman", use = "complete.obs")
  )
})

cat("\nFactor ~ metadata Spearman correlations:\n")
print(round(factor_meta_cor, 3))

noisy   <- names(which(abs(factor_meta_cor["pred_err", ]) > 0.8)) # before it was 0.4 and this was the reason why factor 2 was excluded
weak    <- names(which(factor_classes == "weak"))
exclude <- union(noisy, weak)

factors_to_use <- setdiff(colnames(factors_matrix), exclude)
cat("\nFactors used for clustering :", paste(factors_to_use, collapse = ", "), "\n")
cat("Factors excluded             :", paste(exclude,         collapse = ", "), "\n")
#Factors excluded             : Factor2 
cluster_input <- factors_matrix[, factors_to_use, drop = FALSE]

# Optional: inspect the dendrogram to validate your k choice
pdf("dGRNLRindiOfInterest_hea27_Dendrogram_7factorsSpace_mofaB_.pdf", width = 12, height  = 10)
plot(hc_final, labels = rownames(cluster_input),
     main = paste0("Ward D2 dendrogram — factor space (", 
                   ncol(cluster_input), " factors)"),
     xlab = "", sub = "", cex = 0.8)
rect.hclust(hc_final, k = HC_K, border = unname(ROUTE_COLOURS[1:HC_K]))
dev.off()

# =============================================================================
# =============================================================================
# Dual heatmap using ComplexHeatmap - FIXED VERSION
# =============================================================================

library(ComplexHeatmap)
library(circlize)
library(RColorBrewer)
library(grid)

# --- NEW GLOBAL SETTINGS ---
# Reducing cell height from 8mm to 5mm makes the labels much easier to see
CELL_H = unit(5, "mm") 
CELL_W = unit(7.5, "mm")

# =============================================================================
# BLOCK 1 -- LEFT HEATMAP: factor scores
# =============================================================================

score_matrix <- as.matrix(factors_matrix)
original_colnames   <- colnames(score_matrix)
total_r2_per_factor <- rowSums(var_exp, na.rm = TRUE)

display_colnames <- paste0(
  original_colnames, "\n",
  "(", factor_classes[original_colnames], ")\n",
  "R²=", round(total_r2_per_factor[original_colnames] * 100, 1), "%"
)

meta_aligned <- metadata[match(rownames(score_matrix), metadata$sample), ]

# ... [Colour scale definitions remain the same] ...
route_cols <- c("Route_1" = "#E41A1C", "Route_2" = "#377EB8", "Route_3" = "#FFD700", "Route_4" = "#4DAF4A", "Route_5" = "#6666CC", "Route_6" = "#FFCC88", "Route_7" = "#EE7788")
stage_cols <- c("0" = "#B3B3B3", "i" = "#66C2A5", "ii" = "#FC8D62", "iii" = "#8DA0CB", "iv" = "#E78AC3")
class_levels  <- unique(factor_classes)
class_palette <- setNames(brewer.pal(max(3, length(class_levels)), "Set2")[seq_along(class_levels)], class_levels)
score_col_fun <- colorRamp2(seq(-3, 3, length.out = 11), rev(brewer.pal(11, "RdBu")))

row_anno_left <- rowAnnotation(
  Route = anno_simple(as.character(meta_aligned$route), col = route_cols, simple_anno_size = unit(4, "mm")),
  CRC_stage = anno_simple(as.character(meta_aligned$CRC_stage), col = stage_cols, simple_anno_size = unit(4, "mm")),
  Pred_err = anno_barplot(meta_aligned$pred_err, bar_width = 0.8, gp = gpar(fill = "#888888", col = NA), width = unit(20, "mm")),
  annotation_name_side = "top"
)

col_anno_left <- HeatmapAnnotation(
  Factor_class = anno_simple(as.character(factor_classes[original_colnames]), col = class_palette, simple_anno_size = unit(4, "mm")),
  R2_traj = anno_barplot(var_exp[original_colnames, VIEW_TRAJ], gp = gpar(fill = "#4393C3", col = NA), height = unit(15, "mm")),
  R2_cnvrgnz = anno_barplot(var_exp[original_colnames, VIEW_CNVRGNZ], gp = gpar(fill = "#D6604D", col = NA), height = unit(15, "mm")),
  annotation_name_side = "left"
)

# --- FIX 1 & 2 applied here: Fixed height per row + Row name width allocation ---
ht_left <- Heatmap(
  scale(score_matrix),
  name = "Factor\nscore\n(z)",
  col = score_col_fun,
  cluster_rows = hc_final,
  cluster_columns = TRUE,
  clustering_method_columns = "ward.D2",
  column_labels = display_colnames,
  column_names_gp = gpar(fontsize = 8),
  column_names_rot = 45,
  top_annotation = col_anno_left,
  left_annotation = row_anno_left,
  show_row_names = TRUE,
  row_names_side = "right",
  row_names_gp = gpar(fontsize = 7), # Slightly smaller font to ensure fit
  row_names_max_width = unit(6, "cm"), # FORCE space for the names
  height = nrow(score_matrix) * CELL_H, # Control height via row count
  width = ncol(score_matrix) * CELL_W,
  show_heatmap_legend = TRUE,
  heatmap_legend_param = list(title = "Factor score\n(z-score)"),
  row_title = "CRC patients",
  column_title = "Factor scores"
)

# =============================================================================
# BLOCK 4 -- RIGHT HEATMAP: wRef abundances
# =============================================================================

sample_order <- rownames(score_matrix)[hc_final$order]
abund_mat    <- wref_mat[taxa_to_show, sample_order, drop = FALSE]
col_labels_right <- ifelse(is.na(newNAMS[rownames(abund_mat)]), rownames(abund_mat), newNAMS[rownames(abund_mat)])

# ... [Factor block annotations remain same] ...
factor_block <- top_taxa_df$source_factor[match(taxa_to_show, top_taxa_df$taxon_id)]
n_factors_shown   <- length(unique(factor_block))
factor_block_cols <- setNames(colorRampPalette(brewer.pal(min(9, n_factors_shown), "Set1"))(n_factors_shown), unique(factor_block))

col_anno_right <- HeatmapAnnotation(
  Source_factor = anno_simple(as.character(factor_block), col = factor_block_cols, simple_anno_size = unit(4, "mm")),
  annotation_name_side = "left"
)

meta_reordered <- metadata[match(sample_order, metadata$sample), ]
row_anno_right <- rowAnnotation(
  Route = anno_simple(as.character(meta_reordered$route), col = route_cols, simple_anno_size = unit(4, "mm")),
  CRC_stage = anno_simple(as.character(meta_reordered$CRC_stage), col = stage_cols, simple_anno_size = unit(4, "mm")),
  show_legend = FALSE
)

abund_mat_log <- log1p(t(abund_mat))
rownames(abund_mat_log) <- NULL
max_abund <- max(abund_mat_log, na.rm = TRUE)
abund_col_fun <- colorRamp2(c(0, max_abund / 2, max_abund), c("white", "#FEE08B", "#D73027"))

# ── 4f. Right heatmap object ──────────────────────────────────────────────────
# We define a much smaller width for the taxa columns
TAXA_CELL_W = unit(6, "mm") # Half the size of the factor columns

ht_right <- Heatmap(
  abund_mat_log,
  name                  = "Abundance\n(log1p)",
  col                   = abund_col_fun,
  cluster_rows          = hc_final,
  cluster_columns       = FALSE,
  
  # KEEP height synced with left heatmap
  height                = nrow(abund_mat_log) * CELL_H, 
  
  # REDUCE width of the right heatmap
  width                 = ncol(abund_mat_log) * TAXA_CELL_W,
  
  column_labels         = col_labels_right,
  column_names_gp       = gpar(fontsize = 6), # Shrink font to fit narrow columns
  column_names_rot      = 90,                 # Vertical labels save horizontal space
  
  show_row_names        = FALSE,
  top_annotation        = col_anno_right,
  right_annotation      = row_anno_right,
  heatmap_legend_param  = list(title = "wRef abundance\n(log1p)"),
  border                = FALSE,
  column_title          = "Taxa Abundances",
  column_title_gp       = gpar(fontsize = 10, fontface = "bold")
)

# =============================================================================
# BLOCK 5 -- COMBINE AND SAVE
# =============================================================================

# Since we shrunk the heatmap, we can reduce the PDF width to make it look tighter
pdf("DualHeatmap_Balanced_hea27.pdf", width = 18, height = 12)

draw(
  ht_left + ht_right,
  ht_gap = unit(40, "mm"), # Space for your row labels
  main_heatmap = "Factor\nscore\n(z)",
  auto_adjust = FALSE,
  merge_legend = TRUE
)

dev.off()


# =============================================================================
# LEGENDS FOR ANNOTATION COLOURS (printed separately if needed)
# =============================================================================
# ComplexHeatmap collects all legends automatically when merge_legend=TRUE.
# If you need a standalone legend panel:
#
# lgd_route <- Legend(labels = names(route_cols), title = "Route",
#                     legend_gp = gpar(fill = route_cols))
# lgd_stage <- Legend(labels = names(stage_cols), title = "CRC Stage",
#                     legend_gp = gpar(fill = stage_cols))
# lgd_class <- Legend(labels = names(class_palette), title = "Factor class",
#                     legend_gp = gpar(fill = class_palette))
# draw(packLegend(lgd_route, lgd_stage, lgd_class, direction = "vertical"))


##############################
############# UMAP ###############
###############################

# ── 4.4  Factor score plot (2D scatter or UMAP if > 2 factors) ───────────────
plot_df <- as.data.frame(factors_matrix) %>%
  rownames_to_column("sample") %>%
  left_join(metadata, by = "sample")


pdf("umapFactorSpace_2vs_mofaB_dGRNLRindiOfInterest_hc_7clu.pdf", width = 9, height = 7)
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
    theme_classic(base_size = 12) +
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
    theme_classic(base_size = 12)
  print(p_main)
}
dev.off()


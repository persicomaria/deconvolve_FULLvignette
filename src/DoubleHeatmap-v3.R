library(ComplexHeatmap)
library(circlize)
library(grid)


score_matrix_scaled <- scale(score_matrix)
score_matrix_scaled <- as.matrix(score_matrix_scaled)

# ordering matrix so that it fits hc_final
score_matrix_scaled <- score_matrix_scaled[hc_final$labels, , drop = FALSE]



# creating right panel matrix, ordering so that it fits hc_final
abund_mat_log <- log10(abund_mat)
abund_mat_right <- t(abund_mat_log)[rownames(score_matrix_scaled),]
abund_mat_right[is.infinite(abund_mat_right)] <- NA

colnames(abund_mat_right) <- row_labels_right

factor_names <- colnames(score_matrix_scaled)

# ordering annotation so that it fits hc_final
annotation_row_ord <- annotation_row[hc_final$labels,]

# annotation needs clean colnames
rownames(annotation_col) <- factor_names


row_ha_left <- rowAnnotation(
  Route = annotation_row_ord$Route,
  CRC_stage = annotation_row_ord$CRC_stage,
  Pred_err = annotation_row_ord$Pred_err,
  spacer = anno_empty(width = unit(3, "mm"),  border = FALSE),  # 👈 space between heatmap and annotation
  col = list(
    Route = route_cols,
    CRC_stage = stage_cols,
    Pred_err = circlize::colorRamp2(
      range(annotation_row_ord$Pred_err, na.rm = TRUE),
      c("white", "black")
    )
  ),

  annotation_name_side = "bottom"
)

top_ha_left <- HeatmapAnnotation(
  Factor_class = annotation_col$Factor_class,
  R2_traj = annotation_col$R2_traj,
  R2_cnvrgnz = annotation_col$R2_cnvrgnz,
  spacer = anno_empty(width = unit(1, "mm"),  border = FALSE),  # 👈 space between heatmap and annotation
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
    rot = 0,
    just = "center",
    gp = gpar(fontsize = 9),
    location = 0.8 # moving the column labels along Y axis (closer of further from the bottom of the heatmap. The smaller the parameter, the further they are.)
  ),
  annotation_height = unit(2.8, "cm"),
  which = "column"
)

ht_left <- Heatmap(
  score_matrix_scaled,
  name = "z-score",
  col = col_fun_left,
  
  left_annotation = row_ha_left,
  top_annotation = top_ha_left,
  bottom_annotation = custom_col_labels,
  
  cluster_rows = as.dendrogram(hc_final),
  #cluster_rows = FALSE,
  cluster_columns = TRUE,
 
  show_row_names = TRUE,
  show_column_names = FALSE,
  
  column_names_rot = 0,
  column_names_max_height = unit(1, "npc"),
  column_names_centered = TRUE,

  border = FALSE
)

ht_left


top_ha_right <- HeatmapAnnotation(
  Source_factor = annotation_row_right$Source_factor,
  spacer = anno_empty(width = unit(1, "mm"),  border = FALSE),  # 👈 space between heatmap and annotation
  col = list(Source_factor = factor_block_cols),
  annotation_name_side = "right"
)

col_fun_right <- circlize::colorRamp2(
  quantile(abund_mat_right, probs = c(0, 0.5, 0.95), na.rm = TRUE),
  c("white", "#FEE08B", "#D73027")
)

ht_right <- Heatmap(
  abund_mat_right,
  name = "log10(abund)",
  col = col_fun_right,
  na_col = "grey95",
  
  top_annotation = top_ha_right,
  
  cluster_rows = FALSE,
  cluster_columns = FALSE,
  
  show_row_names = TRUE,
  show_column_names = TRUE,

  row_names_side = "right",
  row_names_gp = gpar(fontsize = 10),
  
  column_names_gp = gpar(fontsize = 10, fontface = "italic"),
  column_names_rot = 45,

  border = FALSE
)

ht_combined <- ht_left + ht_right # ht_right is ordered according to ht_left only here, if plotted alone, is not ordered


pdf("Double_heatmap_mofa.pdf", width=18.66, height=16.18)
draw(
  ht_combined,
  heatmap_legend_side = "right",
  annotation_legend_side = "right",
  merge_legends = FALSE,
  gap = unit(10, "mm"),  #gap between heatmaps
)
dev.off()


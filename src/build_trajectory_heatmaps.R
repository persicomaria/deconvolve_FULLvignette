## ============================================================================
##  build_abundance_heatmap() / build_delta_heatmap()
##
##  Build the ComplexHeatmap objects for Heatmap A (raw wHat abundance) and
##  Heatmap B (delta = wHat - wStart). Both take an already row-filtered
##  (no all-zero rows) wide matrix and a matching rowAnnotation object
##  (see build_subgroup_annotation.R / make_row_annotation()).
## ============================================================================
library(ComplexHeatmap)
library(circlize)
library(grid)

build_abundance_heatmap <- function(wHat_wide, row_anno) {
  col_fun_abundance <- colorRamp2(
    c(0, max(wHat_wide) * 0.33, max(wHat_wide)),
    c("white", "#74C2E1", "#003F5C")
  )

  Heatmap(
    wHat_wide,
    name             = "wHat abundance",
    col              = col_fun_abundance,
    cluster_rows     = TRUE, 
    #cluster_columns = FALSE,
    show_row_dend    = TRUE, row_dend_width = unit(15, "mm"),
    
    cluster_columns = TRUE,     # <--- Change from FALSE to TRUE
    show_column_dend = TRUE,    # <--- Enable column dendrogram display
    column_dend_height = unit(10, "mm"),
    
    
    row_names_gp     = gpar(fontsize = 7),
    column_names_gp  = gpar(fontsize = 8, fontface = "bold"),
    column_names_rot = 45,
    column_title     = "A - Target abundance (wHat) per trajectory",
    column_title_gp  = gpar(fontsize = 11, fontface = "bold"),
    left_annotation  = row_anno,
    heatmap_legend_param = list(title_gp = gpar(fontsize = 9, fontface = "bold"),
                                labels_gp = gpar(fontsize = 8))
  )
}




build_delta_heatmap <- function(delta_wide, row_anno) {
  abs_max_delta <- max(abs(delta_wide), na.rm = TRUE)
  if (abs_max_delta < 1e-9) abs_max_delta <- 1

  Heatmap(
    delta_wide,
    name             = "delta wHat-wStart",
    col              = colorRamp2(c(-abs_max_delta, 0, abs_max_delta),
                                   c("#D73027", "white", "#1A9850")),
    cluster_rows     = TRUE, 
    #cluster_columns = FALSE,
    
    cluster_columns = TRUE,     # <--- Change from FALSE to TRUE
    show_column_dend = TRUE,    # <--- Enable column dendrogram display
    column_dend_height = unit(10, "mm"),
    
    row_names_gp     = gpar(fontsize = 7),
    column_names_gp  = gpar(fontsize = 8, fontface = "bold"),
    column_names_rot = 45,
    column_title     = "B - delta wHat-wStart per trajectory",
    column_title_gp  = gpar(fontsize = 11, fontface = "bold"),
    left_annotation  = row_anno,
    heatmap_legend_param = list(title_gp = gpar(fontsize = 9, fontface = "bold"),
                                labels_gp = gpar(fontsize = 8))
  )
}

## ---- Heatmap C: touched-taxa status counts across trajectories -------------
##
##  sm_C: taxon x status integer matrix from build_status_count_matrix()
##  (already row-filtered to drop all-zero rows). Cell value = number of
##  trajectories in which that taxon fell into that status. Requires
##  make_status_annotation() (../src/make_status_annotation.R) for the
##  top column colour bar, and pindex()/grid.text() (ComplexHeatmap/grid)
##  for the in-cell count labels via layer_fun.
build_status_count_heatmap <- function(sm_C, row_anno, n_traj,
                                        status_colours = STATUS_COLOURS) {

  col_fun_counts <- colorRamp2(
    c(0, ceiling(n_traj / 2), n_traj),
    c("white", "#FDB863", "#E66101")
  )

  status_col_anno <- make_status_annotation(colnames(sm_C), status_colours)

  Heatmap(
    sm_C,
    name                 = "n trajectories",
    col                  = col_fun_counts,
    cluster_rows         = TRUE,
    cluster_columns      = TRUE,
    row_names_gp         = gpar(fontsize = 6.7),
    column_names_gp      = gpar(fontsize = 7.9, fontface = "bold"),
    column_title         = paste0("C - Touched taxa count by category across trajectories (n=", n_traj, ")"),
    column_title_gp      = gpar(fontsize = 11, fontface = "bold"),
    top_annotation       = status_col_anno,
    left_annotation      = row_anno,
    heatmap_legend_param = list(title_gp = gpar(fontsize = 9, fontface = "bold"), labels_gp = gpar(fontsize = 8)),
    layer_fun = function(j, i, x, y, width, height, fill) {
      v    <- pindex(sm_C, i, j)
      show <- v > 0
      if (any(show)) {
        grid.text(
          label = as.character(v[show]),
          x = x[show], y = y[show],
          gp = gpar(fontsize = 7, fontface = "bold",
                    col = ifelse(v[show] >= n_traj * 0.5, "white", "grey20"))
        )
      }
    }
  )
  
#write.csv(sm_C,row.names = T,col.names = T,file="trajHM_C.csv")  
#write.csv(wHat_wide,row.names = T,col.names = T,file="trajHM_A.csv") 
#write.csv(delta_wide,row.names = T,col.names = T,file="trajHM_B.csv")
}

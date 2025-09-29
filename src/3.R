cluster_proximity_heatmap <- function(proximity, n_row_clu = 6, n_col_clu = 8,
                                      exp_flag = "dataset", save_pdf = TRUE, dataset_id = NULL) {
  library(ComplexHeatmap)
  
  # clustering
  d_rows <- dist(proximity, method = "euclidean")
  hc_rows <- hclust(d_rows, method = "ward.D2")
  row_clusters <- cutree(hc_rows, k = n_row_clu)
  
  d_cols <- dist(t(proximity), method = "euclidean")
  hc_cols <- hclust(d_cols, method = "ward.D2")
  col_clusters <- cutree(hc_cols, k = n_col_clu)
  
  row_anno <- rowAnnotation(Cluster = factor(row_clusters))
  col_anno <- HeatmapAnnotation(Cluster = factor(col_clusters))
  
  ht <- Heatmap(proximity,
                cluster_rows = hc_rows,
                cluster_columns = hc_cols,
                top_annotation = col_anno,
                left_annotation = row_anno,
                show_row_names = TRUE,
                show_column_names = TRUE,
                row_names_gp = gpar(fontsize = 7.9),
                column_names_gp = gpar(fontsize = 8.1, col = 'black'),
                row_names_side = "left",
                column_names_rot = 45,
                name = "proximity")
  
  if (save_pdf) {
    fn.full <- if (is.null(dataset_id)) {
      paste0("ProximityHM_", exp_flag, "_",
             format(Sys.Date(), "%d_%B_%Y"), "_",
             format(Sys.time(), "%H_%M_%OS3"), ".pdf")
    } else {
      paste0("ProximityHM_", exp_flag, "_dataset", dataset_id, "_",
             format(Sys.Date(), "%d_%B_%Y"), "_",
             format(Sys.time(), "%H_%M_%OS3"), ".pdf")
    }
    pdf(fn.full, width = 26, height = 18)
    draw(ht)
    dev.off()
    cat("Heatmap saved to:", fn.full, "\n")
  }
  
  return(list(row_clusters = row_clusters,
              col_clusters = col_clusters,
              hc_rows = hc_rows,
              hc_cols = hc_cols,
              heatmap = ht))
}

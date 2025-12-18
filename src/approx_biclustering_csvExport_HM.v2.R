approx_biclustering <- function(mat, 
                                n_row_clusters = 8, 
                                n_col_clusters = 8, 
                                file_prefix = "approx_biclust_Smat5Sept2025",
                                plot_heatmap = TRUE) {
  suppressPackageStartupMessages({
    library(ComplexHeatmap)
    library(circlize)
  })
  
  mat <- as.matrix(mat)
  
  # --- Impute NAs with column medians
  for (j in seq_len(ncol(mat))) {
    col <- mat[, j]
    if (anyNA(col)) {
      med <- median(col, na.rm = TRUE)
      col[is.na(col)] <- med
      mat[, j] <- col
    }
  }
  
  # --- Row clustering
  d_rows <- dist(mat, method = "euclidean")
  hc_rows <- hclust(d_rows, method = "ward.D2")
  row_clusters <- cutree(hc_rows, k = n_row_clusters)
  
  # --- Column clustering
  d_cols <- dist(t(mat), method = "euclidean")
  hc_cols <- hclust(d_cols, method = "ward.D2")
  col_clusters <- cutree(hc_cols, k = n_col_clusters)
  
  # --- Export submatrices
  for (i in seq_len(n_row_clusters)) {
    for (j in seq_len(n_col_clusters)) {
      rows <- rownames(mat)[row_clusters == i]
      cols <- colnames(mat)[col_clusters == j]
      submat <- mat[rows, cols, drop = FALSE]
      if (length(rows) > 1 && length(cols) > 1) {
        fn <- sprintf("%s_r%d_c%d.csv", file_prefix, i, j)
        write.csv(submat, fn, row.names = TRUE)
        message("Exported bicluster row-group ", i, " × col-group ", j,
                " to ", fn, " (", length(rows), " rows × ", length(cols), " cols)")
      }
    }
  }
  
  # --- Heatmap visualization
  ht <- NULL
  if (plot_heatmap) {
    row_anno <- rowAnnotation(Cluster = factor(row_clusters))
    col_anno <- HeatmapAnnotation(Cluster = factor(col_clusters))
    
    ht <- Heatmap(mat,
                  cluster_rows = hc_rows,
                  cluster_columns = hc_cols,
                  top_annotation = col_anno,
                  left_annotation = row_anno,
                  show_row_names = TRUE,
                  show_column_names = TRUE,
                  row_names_gp = gpar( fontfamily="sans",#
                                       fontsize = 7.5  #
                  ),
                  
                  column_names_gp = gpar(fontfamily="sans",##
                    fontsize = 6.1,
                    col = 'black'
                  ),
                  
                  
                  row_names_side="left",
                  column_names_rot = 45,
                  name = "dvec2KEGGmod")
    draw(ht)
  }
  
  return(list(
    row_clusters = row_clusters,
    col_clusters = col_clusters,
    hc_rows = hc_rows,
    hc_cols = hc_cols,
    heatmap = ht
  ))
}

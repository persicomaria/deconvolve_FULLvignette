approx_biclustering <- function(mat, n_row_clusters = 5, n_col_clusters = 5, file_prefix = "approx_biclust") {
  # Ensure matrix
  mat <- as.matrix(mat)
  
  # Impute NAs with column medians
  for (j in seq_len(ncol(mat))) {
    col <- mat[, j]
    if (anyNA(col)) {
      med <- median(col, na.rm = TRUE)
      col[is.na(col)] <- med
      mat[, j] <- col
    }
  }
  
  # --- Row clustering (individual pairs)
  d_rows <- dist(mat, method = "euclidean")
  hc_rows <- hclust(d_rows, method = "ward.D2")
  row_groups <- cutree(hc_rows, k = n_row_clusters)
  
  # --- Column clustering (KEGG modules)
  d_cols <- dist(t(mat), method = "euclidean")
  hc_cols <- hclust(d_cols, method = "ward.D2")
  col_groups <- cutree(hc_cols, k = n_col_clusters)
  
  # --- Export submatrices
  biclust_id <- 1
  for (i in seq_len(n_row_clusters)) {
    for (j in seq_len(n_col_clusters)) {
      rows <- rownames(mat)[row_groups == i]
      cols <- colnames(mat)[col_groups == j]
      submat <- mat[rows, cols, drop = FALSE]
      if (length(rows) > 1 && length(cols) > 1) { # skip trivial 1x1 clusters
        fn <- sprintf("%s_r%d_c%d.csv", file_prefix, i, j)
        write.csv(submat, fn, row.names = TRUE)
        message("Exported bicluster row-group ", i, " × col-group ", j,
                " to ", fn, " (", length(rows), " rows × ", length(cols), " cols)")
        biclust_id <- biclust_id + 1
      }
    }
  }
  
  return(list(
    row_clusters = row_groups,
    col_clusters = col_groups,
    hc_rows = hc_rows,
    hc_cols = hc_cols
  ))
}

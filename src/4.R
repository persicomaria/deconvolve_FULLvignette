summarize_clusters <- function(proximity, row_clusters, topModSort = 5, kegg_info_df = NULL) {
  cluster_module_prox <- aggregate(proximity, by = list(cluster = row_clusters), mean)
  
  top_modules_per_cluster <- apply(cluster_module_prox[, -1], 1, function(x) {
    n <- min(topModSort, length(x))
    names(sort(x, decreasing = TRUE))[1:n]
  }, simplify = FALSE)
  names(top_modules_per_cluster) <- cluster_module_prox$cluster
  
  cluster_top_long <- stack(top_modules_per_cluster)
  colnames(cluster_top_long) <- c("module", "cluster")
  
  if (!is.null(kegg_info_df)) {
    cluster_top_long <- cluster_top_long %>%
      left_join(kegg_info_df, by = c("module"))
  }
  
  return(cluster_top_long)
}

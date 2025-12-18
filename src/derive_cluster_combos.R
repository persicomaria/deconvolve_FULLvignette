derive_cluster_combos <- function(mat, compound_clusters, cluster_labels) {
  
  combos <- list()
  
  for (cl in sort(unique(compound_clusters))) {
    
    cl_label <- cluster_labels[as.character(cl)]
    cmp_set  <- names(compound_clusters[compound_clusters == cl])
    submat   <- mat[cmp_set, , drop = FALSE]
    
    for (ind in colnames(submat)) {
      
      tab <- table(submat[, ind])
      dominant <- names(tab)[which.max(tab)]
      
      combos[[length(combos) + 1]] <- list(
        cluster     = cl_label,
        cluster_id  = cl,
        tCat        = dominant,
        individual  = ind,
        compounds   = cmp_set
      )
    }
  }
  
  combos
}

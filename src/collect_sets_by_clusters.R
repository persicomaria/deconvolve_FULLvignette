collect_sets_by_cluster <- function(cluster_combos, patterns) {
  
  sets_by_cluster <- list()
  
  for (cmb in cluster_combos) {
    
    cl <- cmb$cluster
    
    if (is.null(sets_by_cluster[[cl]])) {
      sets_by_cluster[[cl]] <- character()
    }
    
    expand <- expand.grid(
      tCat = cmb$tCat,
      individual = cmb$individual,
      compound = cmb$compounds,
      stringsAsFactors = FALSE
    )
    
    bacteria <- Reduce(
      union,
      lapply(seq_len(nrow(expand)), function(i) {
        h <- patterns[[expand$tCat[i]]][[expand$individual[i]]]$met
        if (has.key(expand$compound[i], h)) h[[expand$compound[i]]] else character()
      }),
      init = character()
    )
    
    sets_by_cluster[[cl]] <- union(sets_by_cluster[[cl]], bacteria)
  }
  
  sets_by_cluster
}

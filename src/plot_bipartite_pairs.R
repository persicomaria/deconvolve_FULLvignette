plot_bipartite_pairs <- function(df, groupX_index, groupY_index, pair_indices) {
  healthy_names <- colnames(df)[groupX_index]
  patient_names <- colnames(df)[groupY_index]
  
  mat <- matrix(0, nrow = length(healthy_names), ncol = length(patient_names),
                dimnames = list(healthy_names, patient_names))
  
  for (i in seq_along(pair_indices)) {
    j <- pair_indices[i]
    mat[i, j] <- 1
  }
  
  bip <- network(mat,
                 matrix.type = "bipartite",
                 ignore.eval = FALSE,
                 names.eval = "weights")
  
  ggnet2(bip,
         label = TRUE,
         color = "bipartite",
         size = 4,
         label.size = 3,
         shape = "bipartite",
         edge.color = "gray50")
}

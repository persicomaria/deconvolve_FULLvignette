proximity_matrix <- function(pr, pcRange = 1:2) {
  indiv_coords <- as.matrix(pr$x[, pcRange])
  mod_coords   <- as.matrix(pr$rotation[, pcRange])
  
  prox <- matrix(NA, nrow = nrow(indiv_coords), ncol = nrow(mod_coords),
                 dimnames = list(rownames(indiv_coords), rownames(mod_coords)))
  for (i in seq_len(nrow(indiv_coords))) {
    for (j in seq_len(nrow(mod_coords))) {
      prox[i, j] <- sum(indiv_coords[i, ] * mod_coords[j, ]) /
        (sqrt(sum(indiv_coords[i, ]^2)) * sqrt(sum(mod_coords[j, ]^2)))
    }
  }
  return(prox)
}

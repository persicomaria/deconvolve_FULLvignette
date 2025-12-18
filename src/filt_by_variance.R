
# ---- Function 2: filter modules by variance ----
filter_modules_by_variance <- function(module_mat, threshold) {
  variances <- apply(module_mat, 2, var, na.rm = TRUE)
  non_constant <- which(variances > threshold)
  filtered_mat <- module_mat[, non_constant, drop = FALSE]
  return(filtered_mat)
}
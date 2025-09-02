#------------------------------
# 6) Stratification
#------------------------------
pca_on_gaps <- function(mat, center = TRUE, scale. = TRUE, top_modules = NULL) {
  use_mat <- mat
  if (!is.null(top_modules)) {
    # If numeric, treat as count; if character, as id vector
    if (is.numeric(top_modules)) {
      mod_idx <- order(colMeans(abs(mat), na.rm = TRUE), decreasing = TRUE)
      sel_mods <- colnames(mat)[head(mod_idx, top_modules)]
    } else {
      sel_mods <- intersect(colnames(mat), top_modules)
    }
    use_mat <- mat[, sel_mods, drop = FALSE]
  }
  # Remove columns with all NA and rows with all NA
  use_mat <- use_mat[, colSums(!is.na(use_mat)) > 0, drop = FALSE]
  use_mat <- use_mat[rowSums(!is.na(use_mat)) > 0, , drop = FALSE]
  # Impute remaining NAs with column medians
  for (j in seq_len(ncol(use_mat))) {
    col <- use_mat[, j]
    if (anyNA(col)) {
      med <- median(col, na.rm = TRUE)
      col[is.na(col)] <- med
      use_mat[, j] <- col
    }
  }
  pr <- stats::prcomp(use_mat, center = center, scale. = scale.)
  list(prcomp = pr, data = use_mat)
}

cluster_rows_hclust <- function(mat, k = 2, method = "euclidean", linkage = "ward.D2", top_modules = NULL) {
  use_mat <- mat
  if (!is.null(top_modules)) {
    if (is.numeric(top_modules)) {
      mod_idx <- order(colMeans(abs(mat), na.rm = TRUE), decreasing = TRUE)
      sel_mods <- colnames(mat)[head(mod_idx, top_modules)]
    } else {
      sel_mods <- intersect(colnames(mat), top_modules)
    }
    use_mat <- mat[, sel_mods, drop = FALSE]
  }
  # Impute NAs with column medians
  for (j in seq_len(ncol(use_mat))) {
    col <- use_mat[, j]
    if (anyNA(col)) {
      med <- median(col, na.rm = TRUE)
      col[is.na(col)] <- med
      use_mat[, j] <- col
    }
  }
  d <- dist(use_mat, method = method)
  hc <- hclust(d, method = linkage)
  cut <- cutree(hc, k = k)
  list(hclust = hc, cutree = cut)
}

kmeans_rows <- function(mat, k = 3, nstart = 20, top_modules = NULL) {
  use_mat <- mat
  if (!is.null(top_modules)) {
    if (is.numeric(top_modules)) {
      mod_idx <- order(colMeans(abs(mat), na.rm = TRUE), decreasing = TRUE)
      sel_mods <- colnames(mat)[head(mod_idx, top_modules)]
    } else {
      sel_mods <- intersect(colnames(mat), top_modules)
    }
    use_mat <- mat[, sel_mods, drop = FALSE]
  }
  # Impute NAs with column medians
  for (j in seq_len(ncol(use_mat))) {
    col <- use_mat[, j]
    if (anyNA(col)) {
      med <- median(col, na.rm = TRUE)
      col[is.na(col)] <- med
      use_mat[, j] <- col
    }
  }
  km <- kmeans(use_mat, centers = k, nstart = nstart)
  km
}

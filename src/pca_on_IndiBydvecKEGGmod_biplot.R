#source("~/deconvolve_github_persicomaria/FULL/codechuncks/src/pca_on_IndiBydvecKEGGmod.R")
#pca_res <- pca_on_gaps(indi2KEGGmod_mat, top_modules = 50)
#str(pca_res)

# Example: extract scores and loadings
#scores <- as.data.frame(pca_res$prcomp$x)             # PCA scores (observations)
#scores$indi <- rownames(pca_res$prcomp$x)             # observation labels

# Individuals (scores)

#scores <- pca_res$scores
#dim(scores)
#scores$group <- ifelse(grepl("^hea", scores$indi), "Healthy", "CRC")
pca_on_gaps <- function(mat, center = TRUE, scale. = TRUE, top_modules = NULL, pcRange=1:2) {
  
  if (length(pcRange) != 2 || !is.numeric(pcRange)) {
    stop("pcRange must be a numeric vector of length 2, e.g. 1:2 or 2:3")
  }
  
  use_mat <- mat
  if (!is.null(top_modules)) {
    # If numeric, take top N modules by variability
    if (is.numeric(top_modules)) {
      mod_idx <- order(colMeans(abs(mat), na.rm = TRUE), decreasing = TRUE)
      sel_mods <- colnames(mat)[head(mod_idx, top_modules)]
    } else {
      sel_mods <- intersect(colnames(mat), top_modules)
    }
    use_mat <- mat[, sel_mods, drop = FALSE]
  }
  
  # Clean matrix (remove empty cols/rows, impute NAs with column medians)
  use_mat <- use_mat[, colSums(!is.na(use_mat)) > 0, drop = FALSE]
  use_mat <- use_mat[rowSums(!is.na(use_mat)) > 0, , drop = FALSE]
  for (j in seq_len(ncol(use_mat))) {
    col <- use_mat[, j]
    if (anyNA(col)) {
      med <- median(col, na.rm = TRUE)
      col[is.na(col)] <- med
      use_mat[, j] <- col
    }
  }
  
  # PCA
  pr <- stats::prcomp(use_mat, center = center, scale. = scale.)
  
  # Scores (individuals in PCA space)
  scores <- as.data.frame(pr$x) %>%
    tibble::rownames_to_column("pair")
  
  # Loadings (modules in PCA space)
  loadings <- as.data.frame(pr$rotation) %>%
    tibble::rownames_to_column("kegg_module")
  
  # Compute proximity: cosine similarity between individuals and modules
  # (because PCA already centers/scales, cosine is appropriate)
  indiv_coords <- as.matrix(pr$x[,pcRange])   # first 2 PCs for individuals #  1:2
  mod_coords   <- as.matrix(pr$rotation[, pcRange]) # loadings as module coordinates
  rownames(indiv_coords) <- rownames(pr$x)
  rownames(mod_coords)   <- rownames(pr$rotation)
  
  proximity <- matrix(NA, nrow = nrow(indiv_coords), ncol = nrow(mod_coords),
                      dimnames = list(rownames(indiv_coords), rownames(mod_coords)))
  for (i in seq_len(nrow(indiv_coords))) {
    for (j in seq_len(nrow(mod_coords))) {
      proximity[i, j] <- sum(indiv_coords[i, ] * mod_coords[j, ]) /
        (sqrt(sum(indiv_coords[i, ]^2)) * sqrt(sum(mod_coords[j, ]^2)))
    }
  }
  
  return(list(
    prcomp = pr,
    data = use_mat,
    scores = scores,
    loadings = loadings,
    proximity = proximity   # cosine similarity between individuals and modules
  ))
}

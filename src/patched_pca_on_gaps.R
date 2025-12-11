#usage with pls option
## Build group labels from rownames
#group_labels <- ifelse(grepl("^hea", rownames(indi2km)), "Healthy", "Patient")

#pca_res <- pca_on_gaps(indi2km,
#                       top_modules = 50,
#                       pcRange = 1:2,
#                       method = "plsda",
#                       group_labels = group_labels)
#pca_res <- pca_on_gaps(indi2km,
#                       top_modules = 50,
#                       pcRange = 1:2,
#                       method = "pca")

#
# Needs mixOmics for PLS-DA
# install.packages("mixOmics")
#library(mixOmics)
#library(dplyr)
#library(tibble)

pca_on_gaps <- function(mat, center = TRUE, scale. = TRUE,
                        top_modules = NULL, pcRange = 1:2,
                        method = c("pca", "plsda"),
                        group_labels = NULL) {
  
  method <- match.arg(method)
  
  if (length(pcRange) != 2 || !is.numeric(pcRange)) {
    stop("pcRange must be a numeric vector of length 2, e.g. 1:2 or 2:3")
  }
  
  # --- Optional: feature selection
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
  
  # --- Clean up (remove empty cols/rows, impute NA with medians)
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
  
  if (method == "pca") {
    # --- Standard PCA
    pr <- stats::prcomp(use_mat, center = center, scale. = scale.)
    
    scores <- as.data.frame(pr$x) %>%
      rownames_to_column("pair")
    loadings <- as.data.frame(pr$rotation) %>%
      rownames_to_column("kegg_module")
    
    indiv_coords <- as.matrix(pr$x[, pcRange])
    mod_coords   <- as.matrix(pr$rotation[, pcRange])
    
  } else if (method == "plsda") {
    # --- PLS-DA
    if (is.null(group_labels)) {
      stop("For method = 'plsda', you must provide group_labels (factor of classes).")
    }
    Y <- factor(group_labels)
    plsda_res <- mixOmics::plsda(use_mat, Y, ncomp = max(pcRange))
    
    # Extract scores (variates) and loadings
    scores <- as.data.frame(plsda_res$variates$X) %>%
      rownames_to_column("pair")
    loadings <- as.data.frame(plsda_res$loadings$X) %>%
      rownames_to_column("kegg_module")
    
    indiv_coords <- as.matrix(plsda_res$variates$X[, pcRange])
    mod_coords   <- as.matrix(plsda_res$loadings$X[, pcRange])
    
    # Save plsda object as "prcomp" slot for consistency downstream
    pr <- plsda_res
  }
  
  # --- Compute cosine proximity (individual ↔ module)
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
    proximity = proximity
  ))
}


# install.packages("mixOmics")
#library(mixOmics)

# X = feature matrix, Y = factor of group labels
#X <- indi2km
#Y <- factor(ifelse(grepl("^hea", rownames(X)), "Healthy", "Patient"))

# Fit PLS-DA model
#plsda_res <- plsda(X, Y, ncomp = 2)

# Plot
#plotIndiv(plsda_res, comp = 1:2, 
#          group = Y, 
#          ind.names = FALSE, 
#          legend = TRUE, 
#          title = "PLS-DA (Healthy vs Patient)")

#if (use_discriminant) {
  # Run PLS-DA instead of PCA
 # plsda_res <- plsda(indi2km, Y, ncomp = 2)
  # Use plsda_res$variates$X as scores
  # Use plsda_res$loadings$X as loadings
  # Compute "proximity" same way, or directly cluster individuals
#}


# ==============================================================================
# Flexible Data Ingestion and Preparation Helper
# ==============================================================================

#' Standardize Microbiome Cohort Input into Matrix Format
#'
#' Accepts a matrix, data.frame, or list of sample data frames and converts
#' it into a Taxa x Samples relative abundance matrix aligned with Smat.
#'
#' @param input_data Matrix, data.frame, or list of sample data frames.
#' @param smat Metabolic dictionary matrix (Metabolites x Taxa).
#' @param default_prefix Prefix used if sample names are missing (e.g., "Sample").
#' @return A rescaled relative abundance matrix (Taxa x Samples) summing to 100%.
standardize_cohort_matrix <- function(input_data, smat, default_prefix = "Sample") {
  
  smat_taxa <- colnames(smat)
  
  # Case 1: Input is a List of Data Frames (User's current format)
  if (is.list(input_data) && !is.data.frame(input_data)) {
    n_samples <- length(input_data)
    sample_names <- names(input_data)
    if (is.null(sample_names)) {
      sample_names <- paste0(default_prefix, seq_len(n_samples))
    }
    
    mat <- matrix(0, nrow = length(smat_taxa), ncol = n_samples,
                  dimnames = list(smat_taxa, sample_names))
    
    for (i in seq_len(n_samples)) {
      df <- input_data[[i]]
      # Extract species names from rownames or V1
      taxa_ids <- if (!is.null(rownames(df))) rownames(df) else df[[1]]
      abundances <- df[[2]]
      
      names(abundances) <- taxa_ids
      common <- intersect(taxa_ids, smat_taxa)
      if (length(common) > 0) {
        mat[common, i] <- abundances[common]
      }
    }
    
    # Case 2: Input is already a Matrix or Data Frame (Taxa x Samples)
  } else if (is.matrix(input_data) || is.data.frame(input_data)) {
    mat_raw <- as.matrix(input_data)
    sample_names <- colnames(mat_raw)
    if (is.null(sample_names)) {
      sample_names <- paste0(default_prefix, seq_len(ncol(mat_raw)))
    }
    
    mat <- matrix(0, nrow = length(smat_taxa), ncol = ncol(mat_raw),
                  dimnames = list(smat_taxa, sample_names))
    
    common <- intersect(rownames(mat_raw), smat_taxa)
    if (length(common) > 0) {
      mat[common, ] <- mat_raw[common, , drop = FALSE]
    }
    
  } else {
    stop("Unsupported input_data format. Pass a matrix, data.frame, or list of sample data.frames.")
  }
  
  # Rescale all columns to sum to 100%
  col_sums <- colSums(mat, na.rm = TRUE)
  col_sums[col_sums == 0] <- 1  # Guard against zero-division
  mat_rescaled <- sweep(mat, 2, col_sums, `/`) * 100
  
  return(mat_rescaled)
}


#' Generate Cohort Pairs and Alignment Map
#'
#' @param start_cohort Matrix or List for baseline/healthy cohort.
#' @param target_cohort Matrix or List for target/diseased cohort.
#' @param smat Metabolic dictionary matrix (Metabolites x Taxa).
#' @param custom_pairs Optional 2-column data.frame(Start, Target) for specific pairs.
#' @param exclude_taxa Vector of taxa names to prune (e.g., tanoue10).
#' @return A list containing pruned Smat, rescaled matrices, and candidate pairs.
prepareCohortData <- function(start_cohort, 
                              target_cohort, 
                              smat, 
                              custom_pairs = NULL, 
                              exclude_taxa = NULL,
                              start_prefix = "hea",
                              target_prefix = "pat") {
  
  # 1. Standardize and Rescale Matrices
  W_start <- standardize_cohort_matrix(start_cohort, smat, default_prefix = start_prefix)
  W_target <- standardize_cohort_matrix(target_cohort, smat, default_prefix = target_prefix)
  
  # 2. Prune Incompatible Taxa Safely
  smat_taxa <- colnames(smat)
  if (!is.null(exclude_taxa) && length(exclude_taxa) > 0) {
    taxa_to_keep <- setdiff(smat_taxa, exclude_taxa)
    message(sprintf("Pruning %d excluded taxa from Smat and profiles.", length(smat_taxa) - length(taxa_to_keep)))
    
    smat_pruned <- smat[, taxa_to_keep, drop = FALSE]
    W_start     <- W_start[taxa_to_keep, , drop = FALSE]
    W_target    <- W_target[taxa_to_keep, , drop = FALSE]
  } else {
    smat_pruned <- smat
  }
  
  # 3. Generate Pairwise Mapping
  if (is.null(custom_pairs)) {
    # Generate full Cartesian product automatically from actual sample names
    pairs_df <- expand.grid(
      Start  = colnames(W_start),
      Target = colnames(W_target),
      stringsAsFactors = FALSE
    )
    pairs_df$Pair_ID <- paste0(pairs_df$Start, "_", pairs_df$Target)
  } else {
    stopifnot(c("Start", "Target") %in% colnames(custom_pairs))
    pairs_df <- custom_pairs
    if (!"Pair_ID" %in% colnames(pairs_df)) {
      pairs_df$Pair_ID <- paste0(pairs_df$Start, "_", pairs_df$Target)
    }
  }
  
  # 4. Project Reference Metabolome Profiles (D = S * W)
  D_target <- smat_pruned %*% W_target
  D_start  <- smat_pruned %*% W_start
  
  list(
    Smat     = smat_pruned,
    W_start  = W_start,
    W_target = W_target,
    D_start  = D_start,
    D_target = D_target,
    pairs    = pairs_df
  )
}
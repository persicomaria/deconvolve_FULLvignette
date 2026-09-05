setwd("~/deconvolve_github_persicomaria/testing_fullVignette_dcvltn_project")
load("vec_store_dGRNLR_hea2Closest.rda")
library(MOFA2)
library(tidyverse)

# ------------------------------------------------------------------------------
# Step 0: Ensure vec_store has your explicit Sample Names
# ------------------------------------------------------------------------------
if (exists("swmat_store") && !is.null(names(swmat_store))) {
  names(vec_store) <- names(swmat_store)
} else {
  names(vec_store) <- indiStringPairs
}

# ------------------------------------------------------------------------------
# Step 1: Execute diff_all Computation
# ------------------------------------------------------------------------------
diff_all <- load_or_compute(
  varname    = "diff_all",
  envir      = .GlobalEnv,
  force      = TRUE, # Re-computes with the new sample names
  compute_fn = function() {
    lapply(names(vec_store), function(ele) {
      v <- vec_store[[ele]]
      
      # Strip state prefixes for feature alignment
      key_hat   <- sub("^dGRNLR_hat_",   "dGRNLR_", names(v$hat))
      key_start <- sub("^dGRNLR_start_", "dGRNLR_", names(v$start))
      key_ref   <- sub("^dGRNLR_ref_",   "dGRNLR_", names(v$ref))
      
      names(v$hat)   <- key_hat
      names(v$start) <- key_start
      names(v$ref)   <- key_ref
      
      # Hat minus Start
      shared_hs       <- intersect(key_hat, key_start)
      hat_minus_start <- v$hat[shared_hs] - v$start[shared_hs]
      
      # Ref minus Start
      union_rs     <- union(key_ref, key_start)
      ref_pad      <- setNames(rep(0, length(union_rs)), union_rs)
      start_pad_rs <- setNames(rep(0, length(union_rs)), union_rs)
      ref_pad[key_ref]        <- v$ref
      start_pad_rs[key_start] <- v$start
      ref_minus_start <- ref_pad - start_pad_rs
      
      # Hat minus Ref
      union_hr    <- union(key_hat, key_ref)
      hat_pad     <- setNames(rep(0, length(union_hr)), union_hr)
      ref_pad_hr  <- setNames(rep(0, length(union_hr)), union_hr)
      hat_pad[key_hat]    <- v$hat
      ref_pad_hr[key_ref] <- v$ref
      hat_minus_ref <- hat_pad - ref_pad_hr
      
      list(
        hat_minus_start = hat_minus_start,
        ref_minus_start = ref_minus_start,
        hat_minus_ref   = hat_minus_ref
      )
    }) |> setNames(names(vec_store))
  }
)

# ------------------------------------------------------------------------------
# Step 2: Build Y_delta Matrix (Aligned to MOFA feature names)
# ------------------------------------------------------------------------------
mofa_feats <- unlist(features_names(model_6fctrs_myChoyce))

delta_list <- lapply(names(diff_all), function(s_name) {
  v <- diff_all[[s_name]]$hat_minus_start
  # Append MOFA suffix: "dGRNLR_C00012_1121101" -> "dGRNLR_C00012_1121101_hat_minus_start"
  names(v) <- paste0(names(v), "_hat_minus_start")
  return(v)
})
names(delta_list) <- names(diff_all)

Y_delta <- do.call(rbind, delta_list)
rownames(Y_delta) <- names(diff_all)

common_feats <- intersect(colnames(Y_delta), mofa_feats)
cat("Direct match count with MOFA:", length(common_feats), "out of", length(mofa_feats), "\n")

# ------------------------------------------------------------------------------
# Step 3: Compute Personal Contributions & Equifinality Table
# ------------------------------------------------------------------------------
target_factor <- "Factor1" # Change to your disease-relevant factor name if different

# Extract Factor Scores (Z) & Weights (W)
Z_mat <- get_factors(model_6fctrs_myChoyce, factors = target_factor)[[1]]
W_df  <- get_weights(model_6fctrs_myChoyce, factors = target_factor, views = "all")
W_vec <- unlist(lapply(W_df, function(x) x[, target_factor]))

# Subset features and compute contribution matrix C_ij = Y_ij * W_j
Y_sub <- Y_delta[, common_feats]
W_sub <- W_vec[common_feats]
C_mat <- sweep(Y_sub, 2, W_sub, `*`)

# Align rownames between Z_mat and C_mat if necessary
overlap_samples <- intersect(rownames(Z_mat), rownames(C_mat))

# Select top 5 patients with highest positive factor scores
top_pts <- head(overlap_samples[order(Z_mat[overlap_samples, target_factor], decreasing = TRUE)], 5)

equifinality_table <- map_dfr(top_pts, function(pt) {
  contribs <- C_mat[pt, ]
  top3 <- head(sort(contribs, decreasing = TRUE), 3)
  
  tibble(
    Sample_ID      = pt,
    Factor_Score   = round(Z_mat[pt, target_factor], 3),
    Primary_Driver = names(top3)[1],
    Contrib_1      = round(top3[1], 3),
    Second_Driver  = names(top3)[2],
    Contrib_2      = round(top3[2], 3),
    Third_Driver   = names(top3)[3],
    Contrib_3      = round(top3[3], 3)
  )
})

print(equifinality_table)
str(diff_all)
save(diff_all,file="diff_all_dGRNLR_hea2Closest.rda")
save(equifinality_table,file="equifinality_table_dGRNLR_hea2Closest.rda")



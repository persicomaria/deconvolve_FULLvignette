library(MOFA2)
library(tidyverse)

# ------------------------------------------------------------------------------
# 1. Fetch MOFA Feature Names as Reference
# ------------------------------------------------------------------------------
mofa_feats <- unlist(features_names(model_6fctrs_myChoyce))

# ------------------------------------------------------------------------------
# 2. Extract hat_minus_start from diff_all & Format Names
# ------------------------------------------------------------------------------
delta_list <- lapply(names(diff_all), function(s_name) {
  # Extract pre-computed difference vector
  v <- diff_all[[s_name]]$hat_minus_start
  
  # Append suffix to match MOFA feature naming template
  names(v) <- paste0(names(v), "_hat_minus_start")
  return(v)
})

names(delta_list) <- names(diff_all)

# Combine into matrix (Rows = Samples, Cols = Features)
Y_delta <- do.call(rbind, delta_list)
rownames(Y_delta) <- names(diff_all)

# Check overlap with MOFA features
common_feats <- intersect(colnames(Y_delta), mofa_feats)
cat("Direct match count:", length(common_feats), "out of", length(mofa_feats), "\n")

# ------------------------------------------------------------------------------
# 3. Compute Contribution Matrix (C = Y_delta * W) & Generate Table
# ------------------------------------------------------------------------------
target_factor <- "Factor1"  # Set to your relevant disease factor

# Extract Factor Scores (Z) and Weights (W)
Z_mat <- get_factors(model_6fctrs_myChoyce, factors = target_factor)[[1]]
W_df  <- get_weights(model_6fctrs_myChoyce, factors = target_factor, views = "all")
W_vec <- unlist(lapply(W_df, function(x) x[, target_factor]))

# Subset to shared features and compute term-by-term contribution
Y_sub <- Y_delta[, common_feats]
W_sub <- W_vec[common_feats]
C_mat <- sweep(Y_sub, 2, W_sub, `*`)

# Extract top drivers for top 5 scoring patients
top_pts <- head(rownames(Z_mat)[order(Z_mat[, target_factor], decreasing = TRUE)], 5)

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
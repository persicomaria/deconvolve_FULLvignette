# =============================================================================
# USAGE
# =============================================================================
# result <- select_best_mofa_views(
#   vec_store        = vec_store,
#   MIN_NONZERO      = 3,
#   TOP_N_FEATURES   = 10000,
#   N_FACTORS        = 10,
#   HC_K             = 7,
#   SEED             = 42,
#   outfile_A        = "mofa_optionA.hdf5",
#   outfile_B        = "mofa_optionB.hdf5"
# )
#
# print(result$comparison)
# cat(result$explanation)
#
# # Use the winning model downstream
# if (result$recommendation == "A") {
#   mofa_obj <- result$mofa_A
# } else {
#   mofa_obj <- result$mofa_B
# }

# =============================================================================
# select_best_mofa_views()
# =============================================================================
# Compares two view combinations for the hea27-specific MOFA analysis:
#
#   Option A (current) : hat_minus_start  +  ref_minus_start
#   Option B (proposed): hat_minus_start  +  hat_minus_ref
#
# For each option the function:
#   1. Derives the required difference vectors from vec_store
#   2. Applies the same filtering pipeline (prevalence + variance)
#   3. Trains MOFA with identical hyperparameters
#   4. Compares outputs on four criteria:
#        (a) Total variance explained (sum R² across all factors and views)
#        (b) Inter-view factor correlation (lower = more independent views)
#        (c) Silhouette score at optimal k with cosine distance
#        (d) Fraction of "weak" factors (R² < 0.01 in both views)
#   5. Returns a summary table and both trained MOFA objects
#
# INPUTS:
#   vec_store        : list of per-individual named vectors (hat, start, ref)
#                      as produced by Step 2 of the main pipeline
#   MIN_NONZERO      : prevalence filter threshold (default 3)
#   TOP_N_FEATURES   : variance filter threshold per view (default 10000)
#   N_FACTORS        : number of MOFA factors to train (default 10)
#   HC_K             : number of clusters for silhouette evaluation (default 7)
#   SEED             : random seed for reproducibility (default 42)
#   outfile_A        : path for Option A MOFA model hdf5
#   outfile_B        : path for Option B MOFA model hdf5
#
# OUTPUT:
#   A list with:
#     $comparison    : data.frame summarising all four criteria for A and B
#     $mofa_A        : trained MOFA2 object for Option A
#     $mofa_B        : trained MOFA2 object for Option B
#     $recommendation: character, "A" or "B" with explanation
# =============================================================================

library(MOFA2)
library(cluster)
library(dplyr)

select_best_mofa_views <- function(
    vec_store,
    MIN_NONZERO    = 3,
    TOP_N_FEATURES = 10000,
    N_FACTORS      = 10,
    HC_K           = 7,
    SEED           = 42,
    outfile_A      = "mofa_viewA.hdf5",
    outfile_B      = "mofa_viewB.hdf5"
) {
# ===========================================================================
# STEP 1 — Derive all three difference vectors per individual
# ===========================================================================
cat("=== STEP 1: Deriving difference vectors ===\n")

diff_all <- lapply(names(vec_store), function(ele) {
  v <- vec_store[[ele]]
  
  # Strip component label → neutral alignment key
  key_hat   <- sub("^dGRNLR_hat_",   "dGRNLR_", names(v$hat))
  key_start <- sub("^dGRNLR_start_", "dGRNLR_", names(v$start))
  key_ref   <- sub("^dGRNLR_ref_",   "dGRNLR_", names(v$ref))
  
  names(v$hat)   <- key_hat
  names(v$start) <- key_start
  names(v$ref)   <- key_ref
  
  # ── hat − start (shared by both options) ─────────────────────────────────
  shared_hs        <- intersect(key_hat, key_start)
  hat_minus_start  <- v$hat[shared_hs] - v$start[shared_hs]
  
  # ── ref − start (Option A second view) ───────────────────────────────────
  # Union-based zero padding (attractor narrative)
  union_rs     <- union(key_ref, key_start)
  ref_pad      <- setNames(rep(0, length(union_rs)), union_rs)
  start_pad_rs <- setNames(rep(0, length(union_rs)), union_rs)
  ref_pad[key_ref]      <- v$ref
  start_pad_rs[key_start] <- v$start
  ref_minus_start <- ref_pad - start_pad_rs
  
  # ── hat − ref (Option B second view) ─────────────────────────────────────
  # Union-based zero padding — symmetric with ref-start approach:
  #   taxon in ref but absent from hat : 0 - ref_value
  #     → full residual gap for taxa the algorithm never introduced
  #   taxon in hat but absent from ref : hat_value - 0
  #     → hat overshot into taxa not in reference (negative convergence)
  #   taxon in both                    : hat_value - ref_value
  #     → partial convergence residual
  # This correctly encodes convergence quality including for patients like
  # pat6 (ratio=0.08) where hat got very close to ref across many taxa.
  union_hr       <- union(key_hat, key_ref)
  hat_pad        <- setNames(rep(0, length(union_hr)), union_hr)
  ref_pad_hr     <- setNames(rep(0, length(union_hr)), union_hr)
  hat_pad[key_hat]    <- v$hat
  ref_pad_hr[key_ref] <- v$ref
  hat_minus_ref  <- hat_pad - ref_pad_hr
  
  list(
    hat_minus_start = hat_minus_start,
    ref_minus_start = ref_minus_start,
    hat_minus_ref   = hat_minus_ref
  )
})
names(diff_all) <- names(vec_store)
#head(str(diff_all))
#str(diff_all)
#List of 22
#$ hea27_pat1 :List of 3
#..$ hat_minus_start: Named num [1:297845] 0 117.96 -7.15 0 -46.47 ...
#.. ..- attr(*, "names")= chr [1:297845] "dGRNLR_C00012_1203611" "dGRNLR_C00014_1203611" "dGRNLR_C00016_1203611" "dGRNLR_C00018_1203611" ...
#..$ ref_minus_start: Named num [1:1329815] 0 0 0 0 0 0 0 0 0 0 ...
#.. ..- attr(*, "names")= chr [1:1329815] "dGRNLR_C00012_1002367" "dGRNLR_C00014_1002367" "dGRNLR_C00016_1002367" "dGRNLR_C00018_1002367" ...
#..$ hat_minus_ref  : Named num [1:1329815] 0 188.2 -11.4 0 -74.1 ...
#.. ..- attr(*, "names")= chr [1:1329815] "dGRNLR_C00012_1203611" "dGRNLR_C00014_1203611" "dGRNLR_C00016_1203611" "dGRNLR_C00018_1203611" ...
#$ hea27_pat2 :List of 3
#..$ hat_minus_start: Named num [1:297845] 0 150.4 -9.11 0 -59.25 ...

# ===========================================================================
# STEP 2 — Build raw features × samples matrices for all three views
# ===========================================================================


build_raw_matrix <- function(diff_list, slot_name, fill = 0) {
  vecs         <- lapply(diff_list, `[[`, slot_name)
  all_features <- sort(unique(unlist(lapply(vecs, names))))
  all_samples  <- names(vecs)
  mat <- matrix(fill,
                nrow = length(all_features),
                ncol = length(all_samples),
                dimnames = list(all_features, all_samples))
  for (smp in all_samples) {
    v   <- vecs[[smp]]
    idx <- match(names(v), all_features)
    mat[idx, smp] <- v
  }
  cat(sprintf("  %-20s : %d features × %d samples (raw)\n",
              slot_name, nrow(mat), ncol(mat)))
  mat
}

mat_hat_start <- build_raw_matrix(diff_all, "hat_minus_start")
mat_ref_start <- build_raw_matrix(diff_all, "ref_minus_start")
#                      hea27_pat1 hea27_pat2  hea27_pat3 hea27_pat4 hea27_pat5
#dGRNLR_C00012_1002367          0          0 0.000000000          0          0
#dGRNLR_C00012_1006003          0          0 0.000000000          0          0
#dGRNLR_C00012_1032069          0          0 0.000000000          0          0
#dGRNLR_C00012_1034346          0          0 0.004628643          0          0
#dGRNLR_C00012_1035184          0          0 0.000000000          0          0
mat_hat_ref   <- build_raw_matrix(diff_all, "hat_minus_ref")

#mat_hat_start[1:5,1:5]
#mat_ref_start[1:5,1:5]
#mat_hat_ref[1:5,1:5]
#                      hea27_pat1 hea27_pat2   hea27_pat3 hea27_pat4 hea27_pat5
#dGRNLR_C00012_1002367          0          0  0.000000000          0          0
#dGRNLR_C00012_1006003          0          0  0.000000000          0          0
#dGRNLR_C00012_1032069          0          0  0.000000000          0          0
#dGRNLR_C00012_1034346          0          0 -0.004628643          0          0
#dGRNLR_C00012_1035184          0          0  0.000000000          0          0

# ===========================================================================
# STEP 3 — Apply prevalence + variance filter to each matrix
# ===========================================================================
cat("=== STEP 3: Filtering matrices ===\n")
#MIN_NONZERO<-3
#TOP_N_FEATURES<-10000
filter_matrix <- function(mat, label) {
  # Prevalence filter
  nonzero  <- rowSums(mat != 0)
  mat      <- mat[nonzero >= MIN_NONZERO, , drop = FALSE]
  # Variance filter
  if (nrow(mat) > TOP_N_FEATURES) {
    top_idx <- order(apply(mat, 1, var, na.rm = TRUE),
                     decreasing = TRUE)[1:TOP_N_FEATURES]
    mat <- mat[top_idx, , drop = FALSE]
  }
  cat(sprintf("  %-20s : %d features after filtering\n", label, nrow(mat)))
  mat
}

mat_hs_filt <- filter_matrix(mat_hat_start, "hat_minus_start")
mat_rs_filt <- filter_matrix(mat_ref_start, "ref_minus_start")
mat_hr_filt <- filter_matrix(mat_hat_ref,   "hat_minus_ref")
#dim(mat_hr_filt);dim(mat_hs_filt);dim(mat_rs_filt)
#mat_rs_filt[1:5,1:5]
#                    hea27_pat1 hea27_pat2 hea27_pat3 hea27_pat4 hea27_pat5
#dGRNLR_C00021_411470  -17.90349  111.51698  -32.72926  -32.72926  -32.72926
#dGRNLR_C00124_411470  -15.34585   95.58599  -28.05365  -28.05365  -28.05365
#dGRNLR_C00019_411470   13.51896  -84.20670   24.71393   24.71393   24.71393
#dGRNLR_C00021_657322  479.54058  150.04791   93.67295  157.74266  388.39966
#dGRNLR_C00124_349741    0.00000    0.00000  513.42952   89.08370 1410.54582

# ===========================================================================
# STEP 4 — Train MOFA for both options
# ===========================================================================

train_mofa <- function(view_list, outfile, seed = SEED, n_factors = N_FACTORS) {
  mofa_obj   <- create_mofa(view_list)
  data_opts  <- get_default_data_options(mofa_obj)
  model_opts <- get_default_model_options(mofa_obj)
  model_opts$num_factors <- n_factors
  train_opts <- get_default_training_options(mofa_obj)
  train_opts$seed        <- seed
  train_opts$verbose     <- FALSE
  mofa_obj <- prepare_mofa(mofa_obj,
                           data_options     = data_opts,
                           model_options    = model_opts,
                           training_options = train_opts)
  run_mofa(mofa_obj, outfile = outfile, use_basilisk = FALSE)
}

#outfile_A <- "./DataRR/mofa_optionA.hdf5"
#outfile_B <- "./DataRR/mofa_optionB.hdf5"
#outfile_C <- "./DataRR/mofa_optionC.hdf5"
#N_FACTORS<-10
#SEED<-42

cat("  Training Option A (hat-start + ref-start)...\n")
mofa_A <- train_mofa(
  list("hat_minus_start" = mat_hs_filt,
       "ref_minus_start" = mat_rs_filt),
  outfile = outfile_A
)

cat("  Training Option B (hat-start + hat-ref)...\n")
mofa_B <- train_mofa(
  list("hat_minus_start" = mat_hs_filt,
       "hat_minus_ref"   = mat_hr_filt),
  outfile = outfile_B
)

#cat("  Training Option C (hat-start + hat-ref + ref-start)...\n")
#mofa_C <- train_mofa(
#  list("hat_minus_start" = mat_hs_filt,
#       "hat_minus_ref"   = mat_hr_filt,
#  "ref_minus_start" = mat_rs_filt),
#  outfile = outfile_C
#)

#3: In .quality_control(object, verbose = verbose) :
#  The model contains highly correlated factors (see `plot_factor_cor(MOFAobject)`). 
#We recommend that you train the model with less factors and that you let it train for a longer time.

# ===========================================================================
# STEP 5 — Compare on four criteria
# ===========================================================================
cat("=== STEP 5: Comparing options ===\n")

evaluate_mofa <- function(mofa_obj, label) {
  
  var_exp   <- get_variance_explained(mofa_obj)$r2_per_factor[[1]]
  total_r2  <- sum(var_exp, na.rm = TRUE)
  
  # (a) Total variance explained
  total_var <- sum(get_variance_explained(mofa_obj)$r2_total[[1]],
                   na.rm = TRUE)
  
  # (b) Inter-view factor correlation
  # High correlation → views are redundant; low → views are complementary
  factors_mat <- get_factors(mofa_obj)[[1]]
  view_names  <- colnames(var_exp)
  if (length(view_names) == 2) {
    r2_v1 <- var_exp[, view_names[1]]
    r2_v2 <- var_exp[, view_names[2]]
    inter_view_cor <- cor(r2_v1, r2_v2, use = "complete.obs")
  } else {
    inter_view_cor <- NA_real_
  }
  
  # (c) Silhouette score at HC_K with cosine distance
  d_cosine <- as.dist(1 - cor(t(factors_mat), method = "pearson"))
  hc       <- hclust(d_cosine, method = "ward.D2")
  cl       <- cutree(hc, k = HC_K)
  sil      <- mean(silhouette(cl, d_cosine)[, 3])
  
  # (d) Fraction of weak factors (R² < 0.01 in ALL views)
  weak_frac <- mean(apply(var_exp, 1,
                          function(r) all(r < 0.01, na.rm = TRUE)))
  
  cat(sprintf("\n  [%s]\n", label))
  cat(sprintf("    Total R²             : %.4f\n", total_var))
  cat(sprintf("    Inter-view R² corr   : %.4f\n", inter_view_cor))
  cat(sprintf("    Silhouette (k=%d)     : %.4f\n", HC_K, sil))
  cat(sprintf("    Weak factor fraction : %.4f\n", weak_frac))
  
  data.frame(
    option           = label,
    total_r2         = total_var,
    interView_cor    = inter_view_cor,
    silhouette       = sil,
    weak_frac        = weak_frac,
    stringsAsFactors = FALSE
  )
}

#HC_K<-7
res_A <- evaluate_mofa(mofa_A, "Option A (hat-start + ref-start)")
#[Option A (hat-start + ref-start)]
#Total R²             : 38.8042
#Inter-view R² corr   : 0.9766
#Silhouette (k=7)     : 0.4387
#Weak factor fraction : 0.0000

res_B <- evaluate_mofa(mofa_B, "Option B (hat-start + hat-ref)")
#[Option B (hat-start + hat-ref)]
#Total R²             : 49.4386
#Inter-view R² corr   : 0.2034
#Silhouette (k=7)     : 0.3388
#Weak factor fraction : 0.0000

comparison <- bind_rows(res_A, res_B)
#                            option total_r2 interView_cor silhouette weak_frac
#1 Option A (hat-start + ref-start) 38.80416     0.9765788  0.4387003         0
#2   Option B (hat-start + hat-ref) 49.43863     0.2033753  0.3388484         0
# ===========================================================================
# STEP 6 — Recommendation
# ===========================================================================
# Scoring: higher total_r2, lower interView_cor, higher silhouette,
#          lower weak_frac are all better.
# Normalise each criterion to [0,1] and compute weighted score.

norm <- function(x, higher_is_better = TRUE) {
  r <- (x - min(x)) / (max(x) - min(x) + 1e-9)
  if (!higher_is_better) r <- 1 - r
  r
}

scores <- with(comparison,
               norm(total_r2,      TRUE)  * 0.30 +
                 norm(interView_cor, FALSE) * 0.30 +   # lower cor is better
                 norm(silhouette,    TRUE)  * 0.30 +
                 norm(weak_frac,     FALSE) * 0.10     # lower weak_frac is better
)

winner     <- c("A", "B")[which.max(scores)]
winner_row <- comparison[which.max(scores), ]

explanation <- sprintf(paste0(
  "Option %s recommended.\n",
  "  Total R²: A=%.4f vs B=%.4f  ",
  "(higher=better, weight 30%%)\n",
  "  Inter-view cor: A=%.4f vs B=%.4f  ",
  "(lower=better, weight 30%%)\n",
  "  Silhouette: A=%.4f vs B=%.4f  ",
  "(higher=better, weight 30%%)\n",
  "  Weak factor fraction: A=%.4f vs B=%.4f  ",
  "(lower=better, weight 10%%)"
),
winner,
comparison$total_r2[1],      comparison$total_r2[2],
comparison$interView_cor[1], comparison$interView_cor[2],
comparison$silhouette[1],    comparison$silhouette[2],
comparison$weak_frac[1],     comparison$weak_frac[2]
)

cat("\n=== RECOMMENDATION ===\n")
cat(explanation, "\n")
#Option B recommended.
#Total R²: A=38.8042 vs B=49.4386  (higher=better, weight 30%)
#Inter-view cor: A=0.9766 vs B=0.2034  (lower=better, weight 30%)
#Silhouette: A=0.4387 vs B=0.3388  (higher=better, weight 30%)
#Weak factor fraction: A=0.0000 vs B=0.0000  (lower=better, weight 10%) 

list(
  comparison     = comparison,
  mofa_A         = mofa_A,
  mofa_B         = mofa_B,
  recommendation = winner,
  explanation    = explanation
)

#$comparison
#option total_r2 interView_cor silhouette weak_frac
#1 Option A (hat-start + ref-start) 38.80416     0.9765788  0.4387003         0
#2   Option B (hat-start + hat-ref) 49.43863     0.2033753  0.3388484         0

#$mofa_A
#Trained MOFA with the following characteristics: 
#  Number of views: 2 
#Views names: hat_minus_start ref_minus_start 
#Number of features (per view): 10000 10000 
#Number of groups: 1 
#Groups names: group1 
#Number of samples (per group): 22 
#Number of factors: 7 


#$mofa_B
#Trained MOFA with the following characteristics: 
#  Number of views: 2 
#Views names: hat_minus_start hat_minus_ref 
#Number of features (per view): 10000 10000 
#Number of groups: 1 
#Groups names: group1 
#Number of samples (per group): 22 
#Number of factors: 10 


#$recommendation
#[1] "B"

#$explanation
#[1] "Option B recommended.\n  Total R²: A=38.8042 vs B=49.4386  (higher=better, weight 30%)\n  Inter-view cor: A=0.9766 vs B=0.2034  (lower=better, weight 30%)\n  Silhouette: A=0.4387 vs B=0.3388  (higher=better, weight 30%)\n  Weak factor fraction: A=0.0000 vs B=0.0000  (lower=better, weight 10%)"


}


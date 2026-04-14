# =============================================================================
# Pipeline: "d to d-granular" — MOFA input generation from all healthy individuals SWmats
# =============================================================================
# OVERVIEW
#   Step 1 : Load all per healthy individual result2 objects and store SWmat components
#            in a structured list (the "subfolder" in memory / on disk)
#   Step 2 : Vectorise each of the three SWmat components per individual,
#            naming each entry as  dGRNLR_<component>_<KeggID>_<ncbiTaxonID>
#   Step 3 : Compute the two difference vectors per individual:
#              view1 : dGRNLR_hat  - dGRNLR_start
#              view2 : dGRNLR_ref  - dGRNLR_start
#   Step 4 : Assemble the two MOFA views as features × samples matrices,
#            filling absent taxon×compound combinations with 0,
#            and build the MOFA2 object ready for training
# =============================================================================
setwd("/home/maria/deconvolve_github_persicomaria/FULL/codechuncks")
library(reticulate)
use_condaenv("mofa_env", required = TRUE)  # must come BEFORE library(MOFA2)

library(MOFA2)
library(patchwork)
source("./src/mofa_dGRNLR_build_metadata.R")
# =============================================================================
# STEP 0 — Derive metadata for individual of interest
# =============================================================================
load("./DataRR/pred_err_matrix.rda")
load("./DataRR/indiStringPairs.rda")
indiStringPairs
# metadata <- build_mofa_metadata_optimal_trajectories(
#   indiStringPairs  = indiStringPairs,
#   wirbel_csv_path  = "./DataRR/wirbel_meta.csv",
#   pred_err_matrix  = pred_err_matrix,   # already loaded matrix
#   extra_cols       = NULL               # or "all" or c("country", ...)
# )
#
# # Save for downstream use
# save(metadata, file = "metadata_optimal_trajectories.rda")

# =============================================================================
# USAGE
# =============================================================================

# indiStringPairs <- c(
#   "hea1_pat17",  "hea2_pat1",   "hea3_pat9",   "hea4_pat8",
#   "hea5_pat9",   "hea6_pat1",   "hea7_pat6",   "hea8_pat10",
#   "hea9_pat1",   "hea10_pat13", "hea11_pat18", "hea12_pat10",
#   "hea13_pat1",  "hea14_pat1",  "hea15_pat9",  "hea16_pat10",
#   "hea17_pat1",  "hea18_pat9",  "hea19_pat1",  "hea20_pat9",
#   "hea21_pat11", "hea22_pat10", "hea23_pat11", "hea24_pat6",
#   "hea25_pat1",  "hea26_pat8",  "hea27_pat6",  "hea28_pat8",
#   "hea29_pat8",  "hea30_pat10", "hea31_pat8",  "hea32_pat8"
# )
source("./src/mofa_dGRNLR_build_metadata_optimal.R")
metadata <- build_mofa_metadata_optimal_trajectories(
  indiStringPairs  = indiStringPairs,
  wirbel_csv_path  = "./DataRR/wirbel_meta.csv",
  pred_err_matrix  = pred_err_matrix,   # already loaded matrix
  extra_cols       = NULL               # or "all" or c("country", ...)
)
#
# # Save for downstream use
save(metadata, file = "./DataRR/metadata_optimal_trajectories.rda")
#Pairs parsed: 32
#Healthy individuals: hea1, hea2, hea3, hea4, hea5, hea6, hea7, hea8, hea9, hea10, hea11, hea12, hea13, hea14, hea15, hea16, hea17, hea18, hea19, hea20, hea21, hea22, hea23, hea24, hea25, hea26, hea27, hea28, hea29, hea30, hea31, hea32
#CRC patients (best match): pat17, pat1, pat9, pat8, pat9, pat1, pat6, pat10, pat1, pat13, pat18, pat10, pat1, pat1, pat9, pat10, pat1, pat9, pat1, pat9, pat11, pat10, pat11, pat6, pat1, pat8, pat6, pat8, pat8, pat10, pat8, pat8

#Prediction error range: 0.000874 -- 0.015871
#New names:                                                                                         
#  • `` -> `...1`
#Wirbel metadata loaded: 54 rows x 28 columns
#Wirbel columns included: ajcc, tnm, age, age_category, gender, BMI
#Available but not requested: antibiotics_current_use, country

#=== Metadata summary ===
#  Rows (healthy-patient pairs) : 32
#Columns                      : 13

#AJCC stage distribution across pairs:

#  i  ii iii  iv 
#2  20   5   5 

#Patient reuse (how many healthy individuals share the same best patient):

#  pat1  pat8 pat10  pat9  pat6 pat11 pat13 pat17 pat18 
#    8     6     5     5     3     2     1     1     1 
#NOTE: 6 patient(s) appear in more than one pair.
#This is expected -- multiple healthy individuals may share
#the same best-match CRC patient.
#Each row is still a UNIQUE healthy individual.

#Prediction error summary:
#  Min.   1st Qu.    Median      Mean   3rd Qu.      Max. 
#0.0008736 0.0030750 0.0046880 0.0052849 0.0070605 0.0158711 
#High pred_err (>Q90): 4 samples

#No NAs detected.

#View(metadata)


# =============================================================================
# STEP 1 — Loading SWmat components for all paired patients
# =============================================================================

indiStringPairs

BASE_DIR <- "/home/maria/deconvolve_github_persicomaria/FULL/codechuncks/ReverseB_Smat_18Sept2025"

fileNameList_result2_indiStringPairs <- setNames(
  file.path(BASE_DIR,
            paste0("proc_res_WvecRescaled_ReverseB_smat18Sept2025_",
                   indiStringPairs, ".rda")),
  indiStringPairs
)
cat("=== STEP 1: Loading SWmat components for all individuals ===\n")

swmat_store <- setNames(
  lapply(indiStringPairs, function(ele) {
    
    fpath2 <- fileNameList_result2_indiStringPairs[ele]
    
    if (!file.exists(fpath2)) {
      warning(sprintf("[%s] File not found: %s — skipping.", ele, fpath2))
      return(NULL)
    }
    
    # Load into a temporary environment to avoid polluting .GlobalEnv
    tmp_env <- new.env(parent = emptyenv())
    load(fpath2, envir = tmp_env)
    
    if (!exists("result2", envir = tmp_env)) {
      warning(sprintf("[%s] Object 'result2' not found in %s — skipping.", ele, fpath2))
      return(NULL)
    }
    
    r2 <- tmp_env$result2
    
    required_slots <- c("wSmatHat", "wSmatStart", "wSmatRef")
    missing_slots  <- setdiff(required_slots, names(r2))
    if (length(missing_slots) > 0) {
      warning(sprintf("[%s] Missing slots: %s — skipping.",
                      ele, paste(missing_slots, collapse = ", ")))
      return(NULL)
    }
    
    list(
      hat   = r2$wSmatHat,
      start = r2$wSmatStart,
      ref   = r2$wSmatRef
    )
  }),
  indiStringPairs
)

# Remove individuals that failed to load
n_before <- length(swmat_store)
swmat_store <- Filter(Negate(is.null), swmat_store)
cat(sprintf("  Loaded %d / %d individuals successfully.\n",
            length(swmat_store), n_before))

# =============================================================================
# STEP 2 — Vectorise each SWmat component and verify feature naming
# =============================================================================
# For a given individual, wSmatHat has:
#   rows    → KEGG compound IDs  (e.g. "C00014")
#   columns → NCBI taxon IDs     (e.g. "1034346")
#
# The vectorised name for entry [keggID, taxonID] in the "hat" component is:
#   dGRNLR_hat_<keggID>_<taxonID>
#
# vectorise_smat() unrolls one matrix into a named numeric vector following
# this pattern, then sanity-checks that all names match the expected regex.
# =============================================================================

cat("\n=== STEP 2: Vectorising SWmat components ===\n")

#' Vectorise one SWmat matrix into a named numeric vector.
#'
#' @param mat   Numeric matrix (rows = KEGG IDs, cols = NCBI taxon IDs).
#'              Column names must NOT carry suffixes (_hat/_start/_ref) yet.
#' @param comp  Character(1). Component label: "hat", "start", or "ref".
#' @param indi  Character(1). Individual identifier (used in warnings only).
#' @return Named numeric vector. Names follow dGRNLR_<comp>_<keggID>_<taxonID>.
vectorise_smat <- function(mat, comp, indi = "") {
  
  kegg_ids  <- rownames(mat)   # e.g. "C00014"
  taxon_ids <- colnames(mat)   # e.g. "1034346"  (raw, no suffix)
  
  if (is.null(kegg_ids) || is.null(taxon_ids))
    stop(sprintf("[%s] Matrix for component '%s' is missing row/col names.", indi, comp))
  
  # Build the full name grid: for each (taxon, kegg) pair
  # (outer over columns so the vector runs taxon-major, matching as.vector(mat))
  feature_names <- as.vector(
    outer(kegg_ids, taxon_ids,
          FUN = function(k, t) paste("dGRNLR", comp, k, t, sep = "_"))
  )
  
  vec <- as.vector(mat)        # column-major unrolling, matches outer() above
  names(vec) <- feature_names
  
  # ── Naming sanity check ──────────────────────────────────────────────────
  # KEGG IDs  : compounds (C), glycans (G), drugs (D), reactions (R), etc. → [A-Z]\d+
  # Taxon IDs : NCBI numeric (e.g. 1034346)  OR  UniProt proteome (e.g. UP000008960)
  expected_pattern <- "^dGRNLR_(hat|start|ref)_[A-Z]\\d+_(\\d+|UP\\d+)$"
  bad <- which(!grepl(expected_pattern, names(vec)))
  if (length(bad) > 0) {
    warning(sprintf(
      "[%s | %s] %d feature name(s) do not match expected pattern. First bad: '%s'",
      indi, comp, length(bad), names(vec)[bad[1]]
    ))
  } else {
    cat(sprintf("  [%s | %s] %d features — naming OK.\n",
                indi, comp, length(vec)))
  }
  
  vec
}
############################## APPLY AT single HEALTHY INDIVIDUAL LEVEL considering all possible with patients PAIRING ################### 
# Apply to all individuals and all three components
vec_store <- lapply(names(swmat_store), function(ele) {
  mats <- swmat_store[[ele]]
  list(
    hat   = vectorise_smat(mats$hat,   "hat",   ele),
    start = vectorise_smat(mats$start, "start", ele),
    ref   = vectorise_smat(mats$ref,   "ref",   ele)
  )
})
names(vec_store) <- names(swmat_store)
head(vec_store)
#dGRNLR_ref_C02162_1002367 dGRNLR_ref_C02163_1002367 dGRNLR_ref_C02165_1002367 
#0                         0                         0 
#dGRNLR_ref_C02166_1002367 dGRNLR_ref_C02167_1002367 dGRNLR_ref_C02170_1002367 
#0                         0                         0 
#dGRNLR_ref_C02179_1002367 dGRNLR_ref_C02183_1002367 dGRNLR_ref_C02188_1002367 
#0                         0                         0 
#dGRNLR_ref_C02189_1002367 dGRNLR_ref_C02191_1002367 dGRNLR_ref_C02205_1002367 
#0                         0                         0 
#dGRNLR_ref_C02209_1002367 
#0 
#[ reached 'max' / getOption("max.print") -- omitted 1194575 entries ]
save(vec_store,file="./DataRR/vec_store_allHealthyWithClosestPatient.rda")

# =============================================================================
# STEP 3 — Compute difference vectors , filtering and training mofa option A and B and C
# =============================================================================
# The two views are computed INDEPENDENTLY because ref has a different taxon
# universe from hat/start:
# I WANT that some of the species present only in ref might behave as "attractors" and start only might behave as "repulsors"
#   hat and start  → same individual-specific taxa  (hat ∩ start is trivial)
#   ref            → fixed reference microbiome taxa (partially different set)
#
#   view1 (hat_minus_start) : two-way intersect  hat ∩ start  → subtract
#   view2 (ref_minus_start) : union-based zero-padding over ref ∪ start
#                             → three signal types:
#                               ref-only   features : ref_val - 0  (attractor pull)
#                               start-only features : 0 - start_val (repulsion)
#                               shared     features : ref_val - start_val
#
# The component-neutral key used for alignment is: dGRNLR_<keggID>_<taxonID>
# (i.e. the "hat_", "start_", "ref_" label is stripped before matching).
# =============================================================================

cat("\n=== STEP 3: Computing difference vectors, filtering and training mofa option A and B and C ===\n")

source("./src/mofa_dGRNLR_view_selection.v4.R")
result <- select_best_mofa_views(
     vec_store        = vec_store,
     MIN_NONZERO      = 3,
     TOP_N_FEATURES   = 10000,
     N_FACTORS        = 10,
     HC_K             = 7,
     SEED             = 42,
     outfile_A        = "mofa_optionA.hdf5",
     outfile_B        = "mofa_optionB.hdf5"
   )
#hat_minus_start      : 297845 features × 22 samples (raw)
#ref_minus_start      : 1329815 features × 22 samples (raw)  
 
  print(result$comparison)
   cat(result$explanation)
  
   # Use the winning model downstream
   if (result$recommendation == "A") {
     mofa_obj <- result$mofa_A
   } else {
     mofa_obj <- result$mofa_B
   }
#str(result$mofa_B)
#   What negative R² means in MOFA:
 #    MOFA's R² is computed the same way as in regression: it measures how much better the factor 
   # model explains the data compared to simply predicting the mean for every sample. The formula 
   #is:
# R2=1−SSresidualSStotalR^2 = 1 - \frac{\text{SS}_{\text{residual}}}{\text{SS}_{\text{total}}}R2=1−SStotal​SSresidual​​
# When R² is negative it means SSresidual>SStotal\text{SS}_{\text{residual}} > \text{SS}_{\text{total}}
# SSresidual​>SStotal​ — the factor model's predictions are **worse than just predicting the mean**.
   # The model is actively misleading rather than helpful.
   
#   Why does this happen for Option A specifically?
#     The inter-view correlation of 1.0000 for Option A is the direct cause. When hat_minus_start 
   # and ref_minus_start are perfectly correlated (as we saw in the earlier diagnostics), MOFA tries 
   # to find factors that explain both views simultaneously but the two views are so redundant that 
   # the model becomes numerically unstable. The factor loadings get pushed to extreme values to 
   # try to reconcile what are essentially the same data presented twice, and the resulting 
   # reconstruction is worse than the null model.
 #  This is also why the negative R² appeared in this optimal-trajectory setup but not in the 
   # hea27 setup — in the hea27 case the 22 patients provided enough variation to partially 
   # decorrelate the two views. Here with 32 pairs where start is always the same healthy 
   # individual's microbiome scaled to different patient reference spaces, the correlation is 
   # even more severe.
#Option B's numbers are healthy by comparison:
     
#     Total R² = 48.75% — the model explains nearly half the variance, which is good for 32 samples
#   Inter-view cor = 0.852 — still fairly high but not pathological; hat_minus_start and 
   # hat_minus_ref share the hat term which creates some unavoidable correlation
#   Silhouette = 0.331 — modest but reasonable for a high-dimensional factor space
   
#   One concern worth raising: Option B's inter-view correlation of 0.852 is higher than it was 
   # in the hea27 analysis (0.203). This suggests that in the optimal-trajectory setup, 
   # hat_minus_start and hat_minus_ref are more correlated than before — likely because for the
   # "best match" pairs the algorithm converges well, meaning hat ≈ ref for most pairs, which
   # makes hat_minus_ref ≈ 0 everywhere and both views end up dominated by the hat signal.
   #You can verify this quickly, see this code...
   
  # If the ratio is much lower than the 0.41 median we saw for hea27, 
   # it confirms that the optimal pairs converge better and hat_minus_ref is consequently a
   # weaker second view. In that case you might want to consider whether Option A with
   # a variance-stabilising transformation (e.g. dividing each view by its standard deviation 
   # before feeding MOFA) might recover a meaningful model despite the perfect correlation issue.
   # But let's see the ratio output first. 
   
# Check convergence quality for optimal trajectory pairs
# If ratio is consistently small, hat ≈ ref → hat_minus_ref carries little signal
hat_ref_signal   <- sapply(names(vec_store), function(ele) {
     v       <- vec_store[[ele]]
     key_hat <- sub("^dGRNLR_hat_", "dGRNLR_", names(v$hat))
     key_ref <- sub("^dGRNLR_ref_", "dGRNLR_", names(v$ref))
     names(v$hat) <- key_hat
     names(v$ref) <- key_ref
     shared  <- intersect(key_hat, key_ref)
     if (length(shared) == 0) return(NA_real_)
     mean(abs(v$hat[shared] - v$ref[shared]))
   })
   
   ref_start_signal <- sapply(names(vec_store), function(ele) {
     v         <- vec_store[[ele]]
     key_start <- sub("^dGRNLR_start_", "dGRNLR_", names(v$start))
     key_ref   <- sub("^dGRNLR_ref_",   "dGRNLR_", names(v$ref))
     names(v$start) <- key_start
     names(v$ref)   <- key_ref
     shared <- intersect(key_start, key_ref)
     if (length(shared) == 0) return(NA_real_)
     mean(abs(v$ref[shared] - v$start[shared]))
   })
   
   cat("Ratio hat-ref / ref-start (optimal trajectories):\n")
   print(summary(hat_ref_signal / ref_start_signal))
   cat("\nPer pair:\n")
   print(round(sort(hat_ref_signal / ref_start_signal), 3))

#@
#This is a very clear and decisive result. The median ratio is 0.049 — meaning the algorithm 
   # closed 95% of the gap between start and ref for these optimal pairs. Compare this to 
   # the hea27-all-patients analysis where the median ratio was 0.41 (59% closure).
#These optimal trajectories are nearly perfectly converged.  
#   What this means for your view choice:
#     hat_minus_ref is essentially a near-zero vector for almost every pair. The maximum ratio is 
   #only 0.104 — even the worst-converging pair (hea5_pat9) still closed 90% of the gap. 
   # This means hat_minus_ref carries almost no signal — it is numerical noise around zero — which 
   # directly explains the high inter-view correlation of 0.852 in Option B. Both views end up 
   #dominated by the hat signal because ref ≈ hat everywhere.
#   The biological interpretation is actually beautiful: your selection criterion worked perfectly. 
   # The "optimal trajectories" are the pairs where the deconvolution algorithm most successfully 
   # transforms the healthy microbiome into the CRC microbiome. The near-zero hat_minus_ref is not
   # a problem — it is the confirmation that you selected the right pairs.
  # The practical consequence for MOFA is that neither Option A nor Option B is ideal here:
     
  #   Option A: perfect inter-view correlation → negative R², numerically unstable
 #  Option B: near-zero second view → inter-view correlation 0.852, second view adds little
 # The right approach for this dataset is a single-view MOFA using only hat_minus_start, which is
   # the view that actually carries signal — how much each healthy individual's microbiome shifted 
   # towards its best-match CRC patient. This directly encodes the trajectory magnitude and 
   # direction, which is what you want to decompose across the 32 pairs.  
 
  # With a single view MOFA becomes equivalent to a probabilistic PCA on the hat_minus_start 
   # feature matrix — which is exactly the right decomposition for asking 
   # "what axes of variation exist in how 32 healthy individuals shift towards their best CRC match?"
   # The factors will directly represent distinct modes of healthy-to-CRC microbiome transition across your cohort.
#   Shall I also update the select_best_mofa_views() function to detect this situation automatically —
   # when the hat_minus_ref signal is negligible (ratio median < 0.1) it recommends single-view
   # MOFA instead of comparing A vs B?
     
#@   
   
   
save(result,file="mofa_dGRNLR_automatic_viewComb_allHeaPairedClosest.rda")
##################################################################################################
################################# DUAL HEATMAP improved by Eva 10-4-2026##########################
##################################################################################################
library(ComplexHeatmap)
library(circlize)
library(grid)

mofa_B <- result$mofa_B

factors_matrix <- get_factors(mofa_B)[[1]]   # samples × factors
n_factors      <- ncol(factors_matrix)
cat("Factors retained after training:", n_factors, "\n")
head(factors_matrix)

score_matrix <- as.matrix(factors_matrix)
score_matrix_scaled <- scale(score_matrix)
score_matrix_scaled <- as.matrix(score_matrix_scaled)

#### deriving the hc_final ########################################################
d_cosine <- as.dist(1 - cor(t(factors_matrix), method = "pearson"))
hc_final <- hclust(d_cosine, method = "ward.D2")
HC_K     <- 7
hc_clusters    <- cutree(hc_final, k = HC_K)

#load("metadata_wit_predErr.rda")
metadata$route <- factor(paste0("Route_", hc_clusters[metadata$sample]))

var_exp   <- get_variance_explained(mofa_B)$r2_per_factor[[1]]

# ── View name constants (change here if views are renamed upstream) ───────────
VIEW_TRAJ  <- "hat_minus_start"   # individual trajectory view
VIEW_ATTR  <- "ref_minus_start"   # attractor distance view
VIEW_CNVRGNZ  <- "hat_minus_ref"   # algo convergence view
# Route colour palette (supports up to 4 routes; extend if needed)
ROUTE_COLOURS <- c(
  "Route_1" = "#E41A1C",
  "Route_2" = "#377EB8",
  "Route_3" = "#FFD700",
  "Route_4" = "#4DAF4A",
  "Route_5" = "#66C",
  "Route_6" = "#FC8",
  "Route_7" = "#E78"
)

STAGE_COLOURS <- c("i" = "#66C2A5", "ii" = "#FC8D62",
                   "iii" = "#8DA0CB", "iv" = "#E78AC3")
STAGE_SHAPES  <- c("i" = 16, "ii" = 17, "iii" = 15, "iv" = 18)

#@
####################end for deriving hc_final  ####################################################

#################### start for deriving abund_mat  ####################################################
indiStringPairs

fileNameList_result_indiStringPairs <- setNames(
  file.path(BASE_DIR,
            paste0("dcvltn_WvecRescaled_Smat18Sept2025_",
                   indiStringPairs, ".rda")),
  indiStringPairs
)

#@

#
cat("=== Loading wRef abundances for all hea27 pairs ===\n")

wref_list <- lapply(indiStringPairs, function(ele) {
  
  fpath <- fileNameList_result_indiStringPairs[ele]
  if (!file.exists(fpath)) {
    warning(sprintf("[%s] File not found — skipping.", ele))
    return(NULL)
  }
  
  tmp_env <- new.env(parent = emptyenv())
  load(fpath, envir = tmp_env)
  
  if (!exists("result", envir = tmp_env) ||
      is.null(tmp_env$result$wRef)) {
    warning(sprintf("[%s] wRef not found — skipping.", ele))
    return(NULL)
  }
  
  tmp_env$result$wRef   # named numeric vector: taxon_id -> abundance
})
names(wref_list) <- indiStringPairs

# Remove NULLs
wref_list <- Filter(Negate(is.null), wref_list)
cat(sprintf("  Loaded wRef for %d individuals.\n", length(wref_list)))

# Union of all taxa across all individuals
all_taxa <- sort(unique(unlist(lapply(wref_list, names))))

# Build taxa × samples matrix (fill absent taxa with 0)
wref_mat <- matrix(0,
                   nrow = length(all_taxa),
                   ncol = length(wref_list),
                   dimnames = list(all_taxa, names(wref_list)))

for (smp in names(wref_list)) {
  v   <- wref_list[[smp]]
  idx <- match(names(v), all_taxa)
  wref_mat[idx, smp] <- v
}

cat(sprintf("  wRef matrix: %d taxa × %d samples\n",
            nrow(wref_mat), ncol(wref_mat)))
### wRef matrix: 285 taxa x 32 samples

mofa_weights <- get_weights(mofa_B, as.data.frame = TRUE) %>%
  as_tibble() %>%
  rename(feature = feature, view = view, factor = factor, loading = value)

cat("mofa_weights dimensions:", nrow(mofa_weights), "rows x", 
    ncol(mofa_weights), "cols\n")
print(head(mofa_weights, 3))


load("~/deconvolve_github_persicomaria/FULL/codechuncks/DataRR/CHEMnamsKEGGCMPDwithGlycansWithInv.rda")
load("~/deconvolve_github_persicomaria/FULL/codechuncks/DataRR/newNAMSnewNAMSinv.rda")

#@
extract_top_features <- function(factor_name, view_name, n_top = 20) {
  mofa_weights %>%
    dplyr::filter(factor == factor_name, view == view_name) %>%   # <- explicit
    arrange(desc(abs(loading))) %>%
    slice_head(n = n_top) %>%
    mutate(
      direction      = ifelse(loading > 0, "positive", "negative"),
      feature_clean  = sub("_(hat_minus_start|ref_minus_start)$", "",
                           as.character(feature)),
      kegg_id        = sub("^dGRNLR_([^_]+)_.*$", "\\1", feature_clean),
      taxon_id       = sub("^dGRNLR_[^_]+_(.+)$", "\\1", feature_clean),
      chem_name      = unname(CHEMnamsKEGGCMPD[kegg_id]),
      species_name   = unname(newNAMS[taxon_id]),
      readable_label = paste0(
        ifelse(is.na(species_name), taxon_id,  species_name), " | ",
        ifelse(is.na(chem_name),    kegg_id,   chem_name)
      )
    )
}

all_factor_drivers <- lapply(colnames(factors_matrix), function(fac) {
  traj_df <- extract_top_features(fac, VIEW_TRAJ, n_top = 20) %>%
    mutate(signal_type = "trajectory")
  cnvrgnz_df <- extract_top_features(fac, VIEW_CNVRGNZ, n_top = 20) %>%
    mutate(signal_type = "convergence")
  bind_rows(traj_df, cnvrgnz_df)
})
names(all_factor_drivers) <- colnames(factors_matrix)

# Check which filter is currently active
#find("filter")

# Check what weights is in your environment
#class(weights)
#head(weights, 2)

# And check if it is visible
#find("weights")
# Should show "package:dplyr" first
# If it shows "package:stats" first — that's your culprit

# ── Tunable parameters ────────────────────────────────────────────────────────
TOP_N_PER_FACTOR <- 5    # top N bacteria per factor for right heatmap

# Extract top N taxon_ids per factor from all_factor_drivers
# Use the trajectory view (hat_minus_start) as primary; attractor as fallback
top_taxa_per_factor <- lapply(names(all_factor_drivers), function(fac) {
  df <- all_factor_drivers[[fac]] %>%
    # prefer trajectory signal for abundance interpretation
    filter(signal_type == "trajectory") %>%
    slice_max(abs(loading), n = TOP_N_PER_FACTOR) %>%
    select(factor, taxon_id, species_name, loading) %>%
    mutate(source_factor = fac)
  
  # fallback: if trajectory has fewer than TOP_N, top up from attractor
  if (nrow(df) < TOP_N_PER_FACTOR) {
    extra <- all_factor_drivers[[fac]] %>%
      filter(signal_type == "attractor") %>%
      slice_max(abs(loading), n = TOP_N_PER_FACTOR - nrow(df)) %>%
      select(factor, taxon_id, species_name, loading) %>%
      mutate(source_factor = fac)
    df <- bind_rows(df, extra)
  }
  df
})
names(top_taxa_per_factor) <- names(all_factor_drivers)

# Combine into one data.frame preserving factor order
top_taxa_df <- bind_rows(top_taxa_per_factor) %>%
  # keep first occurrence if same taxon appears in multiple factors
  distinct(taxon_id, .keep_all = FALSE) %>%
  # re-join to get all columns back after dedup
  { left_join(data.frame(taxon_id = .$taxon_id), 
              bind_rows(top_taxa_per_factor) %>% 
                distinct(taxon_id, .keep_all = TRUE),
              by = "taxon_id") }

cat(sprintf("\nTop taxa selected: %d (across %d factors, top %d each)\n",
            nrow(top_taxa_df), length(all_factor_drivers), TOP_N_PER_FACTOR))

# Verify all selected taxa are in wref_mat
missing_taxa <- setdiff(top_taxa_df$taxon_id, rownames(wref_mat))
if (length(missing_taxa) > 0)
  warning(sprintf("%d selected taxa not found in wRef matrix: %s",
                  length(missing_taxa),
                  paste(missing_taxa, collapse = ", ")))

taxa_to_show <- intersect(top_taxa_df$taxon_id, rownames(wref_mat))

# =============================================================================
# BLOCK 4 — RIGHT HEATMAP: wRef abundances
# =============================================================================

# ── 4a. Subset and reorder wref_mat ──────────────────────────────────────────
# Rows: selected taxa (ordered by factor then by loading)
# Cols: CRC patients only (exclude hea27 itself), in same row order as left HM

# Column order: match the hc_final sample order from left heatmap
# Left heatmap rows = "heaM_patN"; right heatmap cols = same "heaM_patN"
sample_order <- rownames(score_matrix)   # already reordered by hc_final

# Subset wref_mat to selected taxa and ordered samples
abund_mat <- wref_mat[taxa_to_show, sample_order, drop = FALSE]


################### end for deriving abund_mat  ####################################################


# ordering matrix so that it fits hc_final
score_matrix_scaled <- score_matrix_scaled[hc_final$labels, , drop = FALSE]

# creating right panel matrix, ordering so that it fits hc_final
abund_mat_log <- log10(abund_mat)
abund_mat_right <- t(abund_mat_log)[rownames(score_matrix_scaled),]
abund_mat_right[is.infinite(abund_mat_right)] <- NA


# ──  Build readable row labels for taxa ────────────────────────────────────
row_labels_right <- ifelse(
  is.na(newNAMS[rownames(abund_mat)]),
  rownames(abund_mat),
  newNAMS[rownames(abund_mat)]
)

colnames(abund_mat_right) <- row_labels_right

factor_names <- colnames(score_matrix_scaled)


# ── Column annotation for right heatmap: factor block labels ──────────────
# Which factor does each taxon come from?
factor_block <- top_taxa_df$source_factor[match(taxa_to_show,
                                                top_taxa_df$taxon_id)]
annotation_row_right <- data.frame(
  Source_factor = factor(factor_block),
  row.names     = taxa_to_show,
  stringsAsFactors = FALSE
)
meta_aligned <- metadata[match(rownames(factors_matrix), metadata$sample), ]
colnames(meta_aligned)

# ──  Row annotations ───────────────────────────────────────────────────────
annotation_row <- data.frame(
  Route     = as.character(meta_aligned$route),
  CRC_stage = as.character(meta_aligned$CRC_stage),
  Pred_err  = meta_aligned$pred_err,
  row.names = meta_aligned$sample,
  stringsAsFactors = FALSE
)

# ordering annotation so that it fits hc_final
annotation_row_ord <- annotation_row[hc_final$labels,]

original_colnames   <- colnames(score_matrix)

classify_factor <- function(r2_row) {
  traj <- r2_row[VIEW_TRAJ]
  #attr <- r2_row[VIEW_ATTR]
  cnvrgnz<- r2_row[VIEW_CNVRGNZ]
  if (max(traj, cnvrgnz, na.rm = TRUE) < 0.01) return("weak")
  ratio <- traj / (traj + cnvrgnz + 1e-9)
  # In the single-individual setup (hea27 vs all patients):
  #   "patient_driven" : factor captures which CRC patient's attractor
  #                      shifted hea27's trajectory (hat_minus_start view)
  #   "attractor"      : factor captures how far hea27 is from each CRC
  #                      patient in reference space (ref_minus_start view)
  #   "mixed"          : factor loads on both views comparably
  # "cnvrgnz"  factor captures how well the algorithm converged
  if (ratio > 0.65)      return("patient_driven")
  if (ratio < 0.35)      return("cnvrgnz")
  return("mixed")
}

factor_classes <- apply(var_exp, 1, classify_factor)
cat("\nFactor classification:\n")
print(factor_classes)

total_r2_per_factor <- rowSums(var_exp, na.rm = TRUE)


display_colnames <- paste0(
  original_colnames, "\n",
  "(", factor_classes[original_colnames], ")\n",
  "R²=", round(total_r2_per_factor[original_colnames] * 100, 1), "%"
)



annotation_col <- data.frame(
  Factor_class = factor(factor_classes[factor_names]),
  R2_traj      = var_exp[factor_names, VIEW_TRAJ],
  R2_cnvrgnz   = var_exp[factor_names, VIEW_CNVRGNZ],
  row.names    = display_colnames,
  stringsAsFactors = FALSE
)
head(rownames(var_exp))
head(original_colnames)

# annotation needs clean colnames
rownames(annotation_col) <- factor_names
# ──  Colours ───────────────────────────────────────────────────────────────
route_cols <- c(
  "Route_1" = "#E41A1C", "Route_2" = "#377EB8", "Route_3" = "#FFD700",
  "Route_4" = "#4DAF4A", "Route_5" = "#6666CC", "Route_6" = "#FFCC88",
  "Route_7" = "#EE7788"
)
stage_cols <- c(
  "0" = "#B3B3B3", "i" = "#66C2A5", "ii" = "#FC8D62",
  "iii" = "#8DA0CB", "iv" = "#E78AC3"
)
class_levels  <- unique(factor_classes)
class_palette <- setNames(
  brewer.pal(max(3, length(class_levels)), "Set2")[seq_along(class_levels)],
  class_levels
)

row_ha_left <- rowAnnotation(
  Route = annotation_row_ord$Route,
  CRC_stage = annotation_row_ord$CRC_stage,
  Pred_err = annotation_row_ord$Pred_err,
  spacer = anno_empty(width = unit(3, "mm"),  border = FALSE),  # 👈 space between heatmap and annotation
  col = list(
    Route = route_cols,
    CRC_stage = stage_cols,
    Pred_err = circlize::colorRamp2(
      range(annotation_row_ord$Pred_err, na.rm = TRUE),
      c("white", "black")
    )
  ),
  
  annotation_name_side = "bottom"
)

top_ha_left <- HeatmapAnnotation(
  Factor_class = annotation_col$Factor_class,
  R2_traj = annotation_col$R2_traj,
  R2_cnvrgnz = annotation_col$R2_cnvrgnz,
  spacer = anno_empty(width = unit(1, "mm"),  border = FALSE),  # 👈 space between heatmap and annotation
  col = list(
    Factor_class = class_palette,
    
    R2_traj = circlize::colorRamp2(
      range(annotation_col$R2_traj, na.rm = TRUE),
      c("white", "#1b9e77")
    ),
    
    R2_cnvrgnz = circlize::colorRamp2(
      range(annotation_col$R2_cnvrgnz, na.rm = TRUE),
      c("white", "#E6AB02")
    )
  ),
  annotation_name_side = "left"
)

col_fun_left <- circlize::colorRamp2(
  seq(-3, 3, length.out = 100),
  colorRampPalette(rev(brewer.pal(11, "RdBu")))(100)
)


custom_col_labels <- HeatmapAnnotation(
  labels = anno_text(
    display_colnames,
    rot = 0,
    just = "center",
    gp = gpar(fontsize = 9),
    location = 0.8 # moving the column labels along Y axis (closer of further from the bottom of the heatmap. The smaller the parameter, the further they are.)
  ),
  annotation_height = unit(2.8, "cm"),
  which = "column"
)

ht_left <- Heatmap(
  score_matrix_scaled,
  name = "z-score",
  col = col_fun_left,
  
  left_annotation = row_ha_left,
  top_annotation = top_ha_left,
  bottom_annotation = custom_col_labels,
  
  cluster_rows = as.dendrogram(hc_final),
  #cluster_rows = FALSE,
  cluster_columns = TRUE,
  
  show_row_names = TRUE,
  show_column_names = FALSE,
  
  column_names_rot = 0,
  column_names_max_height = unit(1, "npc"),
  column_names_centered = TRUE,
  
  border = FALSE
)

ht_left


# ──  Column annotation for right heatmap: factor block labels ──────────────
# Which factor does each taxon come from?
factor_block <- top_taxa_df$source_factor[match(taxa_to_show,
                                                top_taxa_df$taxon_id)]
annotation_row_right <- data.frame(
  Source_factor = factor(factor_block),
  row.names     = taxa_to_show,
  stringsAsFactors = FALSE
)

# Colour each factor block distinctly
n_factors_shown <- length(unique(factor_block))
factor_block_cols <- setNames(
  colorRampPalette(brewer.pal(min(9, n_factors_shown), "Set1"))(n_factors_shown),
  unique(factor_block)
)



top_ha_right <- HeatmapAnnotation(
  Source_factor = annotation_row_right$Source_factor,
  spacer = anno_empty(width = unit(1, "mm"),  border = FALSE),  # 👈 space between heatmap and annotation
  col = list(Source_factor = factor_block_cols),
  annotation_name_side = "right"
)

col_fun_right <- circlize::colorRamp2(
  quantile(abund_mat_right, probs = c(0, 0.5, 0.95), na.rm = TRUE),
  c("white", "#FEE08B", "#D73027")
)

ht_right <- Heatmap(
  abund_mat_right,
  name = "log10(abund)",
  col = col_fun_right,
  na_col = "grey95",
  
  top_annotation = top_ha_right,
  
  cluster_rows = FALSE,
  cluster_columns = FALSE,
  
  show_row_names = TRUE,
  show_column_names = TRUE,
  
  row_names_side = "right",
  row_names_gp = gpar(fontsize = 10),
  
  column_names_gp = gpar(fontsize = 10, fontface = "italic"),
  column_names_rot = 45,
  
  border = FALSE
)

ht_combined <- ht_left + ht_right # ht_right is ordered according to ht_left only here, if plotted alone, is not ordered


pdf("Double_heatmap_mofa.pdf", width=18.66, height=16.18)
draw(
  ht_combined,
  heatmap_legend_side = "right",
  annotation_legend_side = "right",
  merge_legends = FALSE,
  gap = unit(10, "mm"),  #gap between heatmaps
)
dev.off()

### do you want to try if a single view makes sense? ###############################################
   # Single-view MOFA for optimal trajectories
   # hat_minus_start is the only meaningful view here:
   # it encodes the trajectory shift for each optimal healthy-CRC pair
   
   mofa_optimal <- create_mofa(
     list("hat_minus_start" = mat_hs_filt)  # single view
   )
   
   data_opts  <- get_default_data_options(mofa_optimal)
   model_opts <- get_default_model_options(mofa_optimal)
   model_opts$num_factors <- 10
   train_opts <- get_default_training_options(mofa_optimal)
   train_opts$seed <- 42
   
   mofa_optimal <- prepare_mofa(
     mofa_optimal,
     data_options     = data_opts,
     model_options    = model_opts,
     training_options = train_opts
   )
   
   mofa_optimal <- run_mofa(mofa_optimal,
                            outfile      = "mofa_optimal_trajectories.hdf5",
                            use_basilisk = TRUE)  
### end or single view makes sense #######################################################   
   
   


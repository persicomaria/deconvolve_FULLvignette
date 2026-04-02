# =============================================================================
# Pipeline: "d to d-granular" — MOFA input generation from per-individual SWmats
# =============================================================================
# OVERVIEW
#   Step 1 : Load all per-individual result2 objects and store SWmat components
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
metadata <- build_mofa_metadata_hea27(
     wirbel_csv_path = "./DataRR/wirbel_meta.csv",
     pred_err_matrix = pred_err_matrix,   # already loaded matrix
     healthy_id      = "hea27",
     n_patients      = 22,
     extra_cols      = NULL
   )

#New names:                                                                                                                                       
#  • `` -> `...1`
#Wirbel metadata loaded: 54 rows x 28 columns
#CRC patients found in Wirbel metadata: 22
#Columns included: ajcc, tnm, age, age_category, gender, BMI
#Available but not requested: antibiotics_current_use, country

#=== Metadata summary ===
#  Rows (CRC patients) : 22
#Columns             : 13

#AJCC stage distribution:
  
#  0   i  ii iii  iv 
#1   3   9   5   4 

#Prediction error summary:
#  Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
#0.01587 0.07606 0.11112 0.10773 0.14759 0.20526 
#High pred_err (>Q90): 3 samples

#No NAs detected

save(metadata,file = "metadata_wit_predErr.rda")

# =============================================================================
# STEP 1 — Loading SWmat components for all paired patients
# =============================================================================

BASE_DIR <- "/home/maria/deconvolve_github_persicomaria/FULL/codechuncks/ReverseB_Smat_18Sept2025"

hea27.all<-paste0("hea27_", paste0("pat", 1:22))
#[1] "hea27_pat1"  "hea27_pat2"  "hea27_pat3"  "hea27_pat4"  "hea27_pat5"  "hea27_pat6"  "hea27_pat7"  "hea27_pat8" 
#[9] "hea27_pat9"  "hea27_pat10" "hea27_pat11" "hea27_pat12" "hea27_pat13" "hea27_pat14" "hea27_pat15" "hea27_pat16"
#[17] "hea27_pat17" "hea27_pat18" "hea27_pat19" "hea27_pat20" "hea27_pat21" "hea27_pat22"

indiOfInterest.all<-hea27.all

fileNameList_result2_indiOfInterest.all <- setNames(
  file.path(BASE_DIR,
            paste0("proc_res_WvecRescaled_ReverseB_smat18Sept2025_",
                   indiOfInterest.all, ".rda")),
  indiOfInterest.all
)
cat("=== STEP 1: Loading SWmat components for all individuals ===\n")

swmat_store <- setNames(
  lapply(indiOfInterest.all, function(ele) {
    
    fpath2 <- fileNameList_result2_indiOfInterest.all[ele]
    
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
  indiOfInterest.all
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
#dGRNLR_start_C00264_1034346 dGRNLR_start_C00266_1034346 dGRNLR_start_C00267_1034346 dGRNLR_start_C00268_1034346 dGRNLR_start_C00269_1034346 
#0.000000000                -0.001745090                 0.003490181                 0.000000000                 0.000000000 

save(vec_store,file="vec_store_indi27.rda")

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
str(result$mofa_B)

save(result,file="mofa_dGRNLR_automatic_viewComb_selection.rda")
 #  ===  Comparing options ===
     
#     [Option A (hat-start + ref-start)]
#   Total R²             : 38.8042
#   Inter-view R² corr   : 0.9766
#   Silhouette (k=7)     : 0.4387
#   Weak factor fraction : 0.0000
   
#   [Option B (hat-start + hat-ref)]
#   Total R²             : 49.4386
#   Inter-view R² corr   : 0.2034
#   Silhouette (k=7)     : 0.3388
#   Weak factor fraction : 0.0000
   
 #  === RECOMMENDATION ===
#     Option B recommended.
#   Total R²: A=38.8042 vs B=49.4386  (higher=better, weight 30%)
#   Inter-view cor: A=0.9766 vs B=0.2034  (lower=better, weight 30%)
#   Silhouette: A=0.4387 vs B=0.3388  (higher=better, weight 30%)
#   Weak factor fraction: A=0.0000 vs B=0.0000  (lower=better, weight 10%) 
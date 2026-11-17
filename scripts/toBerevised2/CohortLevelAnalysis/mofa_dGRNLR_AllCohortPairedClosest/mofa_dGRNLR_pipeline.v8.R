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

source("./src/split_by_meaning.R")

## ----requiredRobj-----------------------------------------------------------------------------------------------------------

load("/home/maria/deconvolve_github_persicomaria/FULL/codechuncks/DataRR/meta_df.rda")
colnames(meta_df)
#[1] "sample"    "patient"   "CRC_stage" "pred_err" 

load("./DataRR/wirbel_meta.rdata")
length(colnames(wirbel_meta))
# 27
head(colnames(wirbel_meta))
#[1] "RUNS"          "wirbelSamples" "SAMPLENAME"    "PROJECTNAME"   "study_name"    "sample_id" 
load("./DataRR/indiStringPairs.rda")
load("./DataRR/mfa_hcpc_input_output_Febr2026.rda")

#str(mfa_input)
#'data.frame':	32 obs. of  1209 variables:
#  $ Start_1002367_Prevotella_stercorea                                             : num  -2.7 -2.69 10.33 5.62 -2.67 ...
#$ Start_1006003_Citrobacter_freundii                                             : num  -2.7 6.23 -2.05 -2.67 4.83 ...
#$ Start_1032069_Campylobacter_ureolyticus                                        : num  -2.7 -2.69 -2.05 -2.67 -2.67 

group_sizes<-c(951, 258)
group_names<-c("Microbiome", "Metabolites")

# ── USER-DEFINED PATHS AND IDENTIFIERS ───────────────────────────────────────

indiStringPairsHardCoded <- c(
  "hea1_pat17",  "hea2_pat1",   "hea3_pat9",   "hea4_pat8",
  "hea5_pat9",   "hea6_pat1",   "hea7_pat6",   "hea8_pat10",
  "hea9_pat1",   "hea10_pat13", "hea11_pat18", "hea12_pat10",
  "hea13_pat1",  "hea14_pat1",  "hea15_pat9",  "hea16_pat10",
  "hea17_pat1",  "hea18_pat9",  "hea19_pat1",  "hea20_pat9",
  "hea21_pat11", "hea22_pat10", "hea23_pat11", "hea24_pat6",
  "hea25_pat1",  "hea26_pat8",  "hea27_pat6",  "hea28_pat8",
  "hea29_pat8",  "hea30_pat10", "hea31_pat8",  "hea32_pat8"
)
identical(indiStringPairsHardCoded,indiStringPairs)
#TRUE


BASE_DIR <- "/home/maria/deconvolve_github_persicomaria/FULL/codechuncks/ReverseB_Smat_18Sept2025"

fileNameList_result2 <- setNames(
  file.path(BASE_DIR,
            paste0("proc_res_WvecRescaled_ReverseB_smat18Sept2025_",
                   indiStringPairs, ".rda")),
  indiStringPairs
)


# =============================================================================
# STEP 1 — Load per-individual result2 objects; extract and store SWmat components
# =============================================================================
# Each element of `swmat_store` is a list with three matrices:
#   $hat   : wSmatHat   (rows = KEGG compound IDs, cols = NCBI taxon IDs)
#   $start : wSmatStart
#   $ref   : wSmatRef
#
# Column names are kept as raw NCBI taxon IDs (no suffix added here —
# suffixes were needed only in the original cbind workflow).
# =============================================================================

cat("=== STEP 1: Loading SWmat components for all individuals ===\n")

swmat_store <- setNames(
  lapply(indiStringPairs, function(ele) {

    fpath2 <- fileNameList_result2[ele]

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
############################## APPLY AT COHORT LEVEL , CONSIDERING HEALTHY INDIVIDUALS PAIRED WITH THE ONE BEST REFERENCE ################### 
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
# =============================================================================
# STEP 3 — Compute difference vectors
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

cat("\n=== STEP 3: Computing difference vectors ===\n")

diff_store <- lapply(names(vec_store), function(ele) {
  vecs <- vec_store[[ele]]

  # Strip component label to get neutral alignment keys
  key_hat   <- sub("^dGRNLR_hat_",   "dGRNLR_", names(vecs$hat))
  key_start <- sub("^dGRNLR_start_", "dGRNLR_", names(vecs$start))
  key_ref   <- sub("^dGRNLR_ref_",   "dGRNLR_", names(vecs$ref))

  names(vecs$hat)   <- key_hat
  names(vecs$start) <- key_start
  names(vecs$ref)   <- key_ref

  # ── View 1: hat − start  (two-way alignment, should be identical sets) ──
  shared_hat_start <- intersect(key_hat, key_start)
  if (length(shared_hat_start) == 0)
    stop(sprintf("[%s] No overlapping features between hat and start.", ele))

  n_dropped_v1 <- length(key_hat) - length(shared_hat_start)
  if (n_dropped_v1 > 0)
    warning(sprintf("[%s] view1 (hat-start): %d features dropped (hat/start mismatch).",
                    ele, n_dropped_v1))

  hat_minus_start <- vecs$hat[shared_hat_start] - vecs$start[shared_hat_start]

  # ── View 2: ref − start  (union-based zero-padding, fully symmetric) ──
  #
  # Three signal types encoded in the difference vector:
  #   ref_value - start_value  : taxon in both        → partial attractor pull
  #   ref_value - 0            : taxon only in ref    → full attractor pull
  #                              ("algorithm pulls individual towards this taxon")
  #   0         - start_value  : taxon only in start  → repulsion signal
  #                              ("reference has none of this taxon")
  #
  union_ref_start <- union(key_ref, key_start)

  ref_padded   <- setNames(rep(0, length(union_ref_start)), union_ref_start)
  start_padded <- setNames(rep(0, length(union_ref_start)), union_ref_start)

  ref_padded[key_ref]     <- vecs$ref
  start_padded[key_start] <- vecs$start

  n_ref_only   <- length(setdiff(key_ref,   key_start))
  n_start_only <- length(setdiff(key_start, key_ref))
  n_shared     <- length(intersect(key_ref,  key_start))

  cat(sprintf(paste0("  [%s]\n",
                     "    view1 (hat-start)  : %d features\n",
                     "    view2 (ref-start)  : %d features total",
                     " | %d shared | %d ref-only (attractor) | %d start-only (repulsion)\n"),
              ele,
              length(hat_minus_start),
              length(union_ref_start),
              n_shared, n_ref_only, n_start_only))

  ref_minus_start <- ref_padded - start_padded

  list(
    hat_minus_start = hat_minus_start,
    ref_minus_start = ref_minus_start
  )
})
names(diff_store) <- names(vec_store)

# =============================================================================
# STEP 3.5 — Feature filtering before MOFA assembly
# =============================================================================
# Diagnostics revealed two compounding sparsity problems:
#
#   1. Always-zero features (zero in ALL 32 samples):
#        View 1: 812,787 / 1,040,360 features (78%)
#        View 2: 1,099,334 / 1,329,815 features (83%)
#      These carry zero variance and must be removed unconditionally.
#
#   2. Extreme variance concentration: top 1% of features explain ~97% of
#      total variance, driven by a handful of highly variable taxa (e.g.
#      taxon 411470). Without a variance ceiling, MOFA factors will be
#      almost entirely determined by these extreme features.
#
# Strategy (applied independently per view):
#   Step A — prevalence filter : keep features non-zero in >= MIN_NONZERO samples
#   Step B — variance filter   : of survivors, keep top TOP_N_FEATURES by variance
#
# Both thresholds are tunable. Diagnostics suggest:
#   MIN_NONZERO    = 3   (non-zero in at least 3/32 samples)
#   TOP_N_FEATURES = 10000 per view (adjust based on MOFA performance)
#
# The two views are filtered INDEPENDENTLY so neither dominates the other.
# Their retention curves are similar enough that the same thresholds apply.
# =============================================================================

cat("\n=== STEP 3.5: Feature filtering ===\n")

# ── Tunable thresholds ────────────────────────────────────────────────────────
MIN_NONZERO    <- 3      # minimum number of samples where feature must be non-zero
TOP_N_FEATURES <- 10000  # maximum features per view retained after variance filter

#' Filter a features x samples matrix by prevalence then by top variance.
#'
#' @param mat          Numeric matrix (features x samples).
#' @param min_nonzero  Integer. Keep features non-zero in at least this many samples.
#' @param top_n        Integer. After prevalence filter, keep only top_n by variance.
#' @param view_label   Character. Used for reporting only.
#' @return Filtered numeric matrix.
filter_mofa_matrix <- function(mat, min_nonzero, top_n, view_label = "") {

  n_start <- nrow(mat)

  # Step A: prevalence filter
  nonzero_counts <- rowSums(mat != 0)
  keep_prevalence <- nonzero_counts >= min_nonzero
  mat <- mat[keep_prevalence, , drop = FALSE]
  n_after_prevalence <- nrow(mat)

  # Step B: variance filter — keep top_n features by across-sample variance
  if (nrow(mat) > top_n) {
    feat_vars  <- apply(mat, 1, var, na.rm = TRUE)
    top_idx    <- order(feat_vars, decreasing = TRUE)[1:top_n]
    mat        <- mat[top_idx, , drop = FALSE]
  }
  n_after_variance <- nrow(mat)

  cat(sprintf(paste0("  [%s]\n",
                     "    Start              : %d features\n",
                     "    After prevalence   : %d (non-zero in >= %d samples)\n",
                     "    After variance     : %d (top %d by variance)\n"),
              view_label,
              n_start, n_after_prevalence, min_nonzero,
              n_after_variance, top_n))

  mat
}

# =============================================================================
# STEP 4 — Assemble MOFA input matrices and create MOFA2 object
# =============================================================================
# MOFA2::create_mofa() expects a list of matrices, one per view:
#   rows    = features  (union of all dGRNLR_<keggID>_<taxonID> keys)
#   columns = samples   (one per individual, named by indiStringPairs)
#
# Individuals missing a particular feature (taxon not present) are filled
# with 0 as requested.
# =============================================================================

cat("\n=== STEP 4: Assembling MOFA input matrices ===\n")

#' Build a features × samples matrix from a list of named numeric vectors.
#'
#' @param diff_list Named list (one element per individual) of named numeric
#'                  vectors (the difference vectors from Step 3).
#' @param view_slot Character(1). Which slot to extract: "hat_minus_start" or
#'                  "ref_minus_start".
#' @param fill      Scalar. Value for missing feature × sample combinations.
#' @return Numeric matrix, rows = features, cols = samples.
build_mofa_matrix <- function(diff_list, view_slot, fill = 0) {

  # Collect all vectors for this view
  view_vecs <- lapply(diff_list, `[[`, view_slot)

  # Union of all feature keys across individuals
  all_features <- sort(unique(unlist(lapply(view_vecs, names))))
  all_samples  <- names(view_vecs)

  cat(sprintf("    View '%s': %d features × %d samples.\n",
              view_slot, length(all_features), length(all_samples)))

  # Pre-allocate with fill value
  mat <- matrix(fill,
                nrow = length(all_features),
                ncol = length(all_samples),
                dimnames = list(all_features, all_samples))

  # Fill in each individual's values
  for (smp in all_samples) {
    v   <- view_vecs[[smp]]
    idx <- match(names(v), all_features)    # guaranteed non-NA by construction
    mat[idx, smp] <- v
  }

  mat
}

mat_view1 <- build_mofa_matrix(diff_store, "hat_minus_start", fill = 0)
mat_view2 <- build_mofa_matrix(diff_store, "ref_minus_start", fill = 0)

cat(sprintf("\n  View 1 (hat - start) : %d features × %d samples (unfiltered)\n",
            nrow(mat_view1), ncol(mat_view1)))
#View 'hat_minus_start': 1040360 features × 32 samples.
cat(sprintf("  View 2 (ref - start) : %d features × %d samples (unfiltered)\n",
            nrow(mat_view2), ncol(mat_view2)))
#View 2 (ref - start) : 1329815 features × 32 samples (unfiltered)

# ── Apply Step 3.5 filters ───────────────────────────────────────────────────
cat("\n--- Applying feature filters ---\n")
mat_view1 <- filter_mofa_matrix(mat_view1, MIN_NONZERO, TOP_N_FEATURES, "hat_minus_start")
mat_view2 <- filter_mofa_matrix(mat_view2, MIN_NONZERO, TOP_N_FEATURES, "ref_minus_start")

# ── Final dimension report ───────────────────────────────────────────────────
cat(sprintf("\n  View 1 (hat - start) : %d features × %d samples (filtered)\n",
            nrow(mat_view1), ncol(mat_view1)))
cat(sprintf("  View 2 (ref - start) : %d features × %d samples (filtered)\n",
            nrow(mat_view2), ncol(mat_view2)))
#--- Applying feature filters ---
#  > mat_view1 <- filter_mofa_matrix(mat_view1, MIN_NONZERO, TOP_N_FEATURES, "hat_minus_start")
#[hat_minus_start]
#Start              : 1040360 features
#After prevalence   : 162767 (non-zero in >= 3 samples)
#After variance     : 10000 (top 10000 by variance)
#> mat_view2 <- filter_mofa_matrix(mat_view2, MIN_NONZERO, TOP_N_FEATURES, "ref_minus_start")
#[ref_minus_start]
#Start              : 1329815 features
#After prevalence   : 180025 (non-zero in >= 3 samples)
#After variance     : 10000 (top 10000 by variance)
#> # ── Final dimension report ───────────────────────────────────────────────────
#  > cat(sprintf("\n  View 1 (hat - start) : %d features × %d samples (filtered)\n",
#                +             nrow(mat_view1), ncol(mat_view1)))#

#View 1 (hat - start) : 10000 features × 32 samples (filtered)
#> cat(sprintf("  View 2 (ref - start) : %d features × %d samples (filtered)\n",
#              +             nrow(mat_view2), ncol(mat_view2)))
#View 2 (ref - start) : 10000 features × 32 samples (filtered)

# ── Build MOFA2 object ───────────────────────────────────────────────────────
mofa_input <- list(
  "hat_minus_start" = mat_view1,
  "ref_minus_start" = mat_view2
)

mofa_obj <- create_mofa(mofa_input)

cat("\n=== MOFA2 object created successfully ===\n")
print(mofa_obj)
#print(mofa_obj)
#Untrained MOFA model with the following characteristics: 
#  Number of views: 2 
#Views names: hat_minus_start ref_minus_start 
#Number of features (per view): 10000 10000 
#Number of groups: 1 
#Groups names: group1 
#Number of samples (per group): 32

# ── (Optional) Configure and train ───────────────────────────────────────────
# Uncomment and adapt the block below when ready to train.
#
 data_opts  <- get_default_data_options(mofa_obj)
 model_opts <- get_default_model_options(mofa_obj)
 model_opts$num_factors <- 10          # adjust as needed
 train_opts <- get_default_training_options(mofa_obj)
 train_opts$seed <- 42
#
 mofa_obj <- prepare_mofa(mofa_obj,
                           data_options     = data_opts,
                           model_options    = model_opts,
                           training_options = train_opts)
#
 #Warning message:
#   In prepare_mofa(mofa_obj, data_options = data_opts, model_options = model_opts,  :
#                     The total number of samples is very small for learning 10 factors.  
#                   Try to reduce the number of factors to obtain meaningful results. It should not exceed ~8.
 
 mofa_obj <- run_mofa(mofa_obj, outfile = "./DataRR/mofa_dGRNLR_model_32healthyVersusOneBestRef.hdf5", use_basilisk = FALSE)
# Saving model in ./DataRR/mofa_dGRNLR_model_32healthyVersusOneBestRef.hdf5...
# 7 factors were found to explain no variance and they were removed for downstream analysis. You can disable this option by setting load_model(..., remove_inactive_factors = FALSE)

# ── Save intermediate objects for inspection / re-use ────────────────────────
save(swmat_store, vec_store, diff_store, mofa_input, mofa_obj,
     file = "./DataRR/mofa_dGRNLR_pipeline_objects_filterAppliedDefault_32healthyVersusOneBestRef.RData")

cat("\nAll intermediate objects saved to mofa_dGRNLR_pipeline_objects.RData\n")
#@@

# Cohort Level: multi omics factors analysis


- [Purpose](#purpose)
- [Workflow overview](#workflow-overview)
- [Inputs](#inputs)
- [Outputs](#outputs)
- [Assumptions](#assumptions)
- [Methodological decisions](#methodological-decisions)
- [Main functions](#main-functions)
- [Example](#example)
- [Interpretation](#interpretation)

# Purpose

> **Objective.** Describe the scientific objective of this workflow and
> the question it addresses within the deconvolution pipeline.

# Workflow overview

``` mermaid
flowchart TD
    A["Collect trajectory data from dcvltn result"]
    B["Feature engineering (this workflow)"]
    C["View construction"]
    D["MOFA model selection\nNumber of factors"]
    E["Post-hoc analyses"]
    F["Visualization"]
    G["PDF and/or PNG files"]

    A --> B
    B --> C
    C --> D
    D --> E
    E --> F
    F --> G

    G --> H{"Biological interpretation"}

    H --> I["Latent factors interpretable?"]
    H --> L["Correlations with metadata?"]
    H --> M["Loadings support a biological narrative?"]
```

# Inputs

| Input | File / object | Description |
|-------|---------------|-------------|
|       |               |             |

# Outputs

| Output | Type | Description |
|--------|------|-------------|
|        |      |             |

# Assumptions

> [!NOTE]
>
> List the assumptions that must hold before executing this workflow
> (e.g. upstream objects that must be in the R environment,
> pre-processing steps that must have completed).

# Methodological decisions

Explain the principal methodological choices adopted in this workflow
and their rationale (e.g. distance metric, clustering algorithm, colour
scale).

# Main functions

| Function / source | Role |
|-------------------|------|
|                   |      |

# Example

``` r
PROJECT_ROOT <- "/home/maria/deconvolve_github_persicomaria/FULL/clean_codechuncks"
BASE_DIR <- "/home/maria/deconvolve_github_persicomaria/FULL/codechuncks/ReverseB_Smat_18Sept2025"
SRC_DIR <- file.path(PROJECT_ROOT, "src")
DATA_DIR <- file.path(PROJECT_ROOT, "DataRR")
METADATA<-"/home/maria/deconvolve_github_persicomaria/FULL/clean_codechuncks/DataRR/wirbel_meta.csv"
# Quarto staging environment
DOCS_DIR <- "/home/maria/deconvolve_github_persicomaria/testing_fullVignette_dcvltn_project/docs"

FIG_DIR <- file.path(DOCS_DIR, "../figures")

# Load code

library(MOFA2)


# Load input workflow data
load(file.path(DATA_DIR, "indiStringPairs.rda"))
load(file.path(DATA_DIR, "pred_err_df_closest.rda"))
load(file.path(DATA_DIR, "wirbel_meta_public.rda"))
```

Describe one representative use case. Non-executed code illustrating the
calling pattern:

``` r
fileNameList_result2_indiOfInterest.all <- setNames(
  file.path(BASE_DIR,
            paste0("proc_res_WvecRescaled_ReverseB_smat18Sept2025_",
                   indiStringPairs, ".rda")),
  indiStringPairs
)
cat("=== STEP 1: Loading SWmat components for all individuals ===\n")
```

    === STEP 1: Loading SWmat components for all individuals ===

``` r
swmat_store <- setNames(
  lapply(indiStringPairs, function(ele) {
    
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

source(file.path(SRC_DIR, "vectorise_smat.R"))


# Apply to all individuals and all three components
vec_store <- lapply(names(swmat_store), function(ele) {
  mats <- swmat_store[[ele]]
  list(
    hat   = vectorise_smat(mats$hat,   "hat",   ele),
    start = vectorise_smat(mats$start, "start", ele),
    ref   = vectorise_smat(mats$ref,   "ref",   ele)
  )
})
```

      [hea1_pat17 | hat] 436280 features — naming OK.
      [hea1_pat17 | start] 436280 features — naming OK.
      [hea1_pat17 | ref] 1195575 features — naming OK.
      [hea2_pat1 | hat] 474035 features — naming OK.
      [hea2_pat1 | start] 474035 features — naming OK.
      [hea2_pat1 | ref] 1195575 features — naming OK.
      [hea3_pat9 | hat] 486620 features — naming OK.
      [hea3_pat9 | start] 486620 features — naming OK.
      [hea3_pat9 | ref] 1195575 features — naming OK.
      [hea4_pat8 | hat] 436280 features — naming OK.
      [hea4_pat8 | start] 436280 features — naming OK.
      [hea4_pat8 | ref] 1195575 features — naming OK.
      [hea5_pat9 | hat] 457255 features — naming OK.
      [hea5_pat9 | start] 457255 features — naming OK.
      [hea5_pat9 | ref] 1195575 features — naming OK.
      [hea6_pat1 | hat] 448865 features — naming OK.
      [hea6_pat1 | start] 448865 features — naming OK.
      [hea6_pat1 | ref] 1195575 features — naming OK.
      [hea7_pat6 | hat] 356575 features — naming OK.
      [hea7_pat6 | start] 356575 features — naming OK.
      [hea7_pat6 | ref] 1195575 features — naming OK.
      [hea8_pat10 | hat] 432085 features — naming OK.
      [hea8_pat10 | start] 432085 features — naming OK.
      [hea8_pat10 | ref] 1195575 features — naming OK.
      [hea9_pat1 | hat] 440475 features — naming OK.
      [hea9_pat1 | start] 440475 features — naming OK.
      [hea9_pat1 | ref] 1195575 features — naming OK.
      [hea10_pat13 | hat] 440475 features — naming OK.
      [hea10_pat13 | start] 440475 features — naming OK.
      [hea10_pat13 | ref] 1195575 features — naming OK.
      [hea11_pat18 | hat] 364965 features — naming OK.
      [hea11_pat18 | start] 364965 features — naming OK.
      [hea11_pat18 | ref] 1195575 features — naming OK.
      [hea12_pat10 | hat] 423695 features — naming OK.
      [hea12_pat10 | start] 423695 features — naming OK.
      [hea12_pat10 | ref] 1195575 features — naming OK.
      [hea13_pat1 | hat] 440475 features — naming OK.
      [hea13_pat1 | start] 440475 features — naming OK.
      [hea13_pat1 | ref] 1195575 features — naming OK.
      [hea14_pat1 | hat] 474035 features — naming OK.
      [hea14_pat1 | start] 474035 features — naming OK.
      [hea14_pat1 | ref] 1195575 features — naming OK.
      [hea15_pat9 | hat] 411110 features — naming OK.
      [hea15_pat9 | start] 411110 features — naming OK.
      [hea15_pat9 | ref] 1195575 features — naming OK.
      [hea16_pat10 | hat] 415305 features — naming OK.
      [hea16_pat10 | start] 415305 features — naming OK.
      [hea16_pat10 | ref] 1195575 features — naming OK.
      [hea17_pat1 | hat] 394330 features — naming OK.
      [hea17_pat1 | start] 394330 features — naming OK.
      [hea17_pat1 | ref] 1195575 features — naming OK.
      [hea18_pat9 | hat] 457255 features — naming OK.
      [hea18_pat9 | start] 457255 features — naming OK.
      [hea18_pat9 | ref] 1195575 features — naming OK.
      [hea19_pat1 | hat] 402720 features — naming OK.
      [hea19_pat1 | start] 402720 features — naming OK.
      [hea19_pat1 | ref] 1195575 features — naming OK.
      [hea20_pat9 | hat] 411110 features — naming OK.
      [hea20_pat9 | start] 411110 features — naming OK.
      [hea20_pat9 | ref] 1195575 features — naming OK.
      [hea21_pat11 | hat] 444670 features — naming OK.
      [hea21_pat11 | start] 444670 features — naming OK.
      [hea21_pat11 | ref] 1195575 features — naming OK.
      [hea22_pat10 | hat] 448865 features — naming OK.
      [hea22_pat10 | start] 448865 features — naming OK.
      [hea22_pat10 | ref] 1195575 features — naming OK.
      [hea23_pat11 | hat] 398525 features — naming OK.
      [hea23_pat11 | start] 398525 features — naming OK.
      [hea23_pat11 | ref] 1195575 features — naming OK.
      [hea24_pat6 | hat] 406915 features — naming OK.
      [hea24_pat6 | start] 406915 features — naming OK.
      [hea24_pat6 | ref] 1195575 features — naming OK.
      [hea25_pat1 | hat] 457255 features — naming OK.
      [hea25_pat1 | start] 457255 features — naming OK.
      [hea25_pat1 | ref] 1195575 features — naming OK.
      [hea26_pat8 | hat] 432085 features — naming OK.
      [hea26_pat8 | start] 432085 features — naming OK.
      [hea26_pat8 | ref] 1195575 features — naming OK.
      [hea27_pat6 | hat] 297845 features — naming OK.
      [hea27_pat6 | start] 297845 features — naming OK.
      [hea27_pat6 | ref] 1195575 features — naming OK.
      [hea28_pat8 | hat] 436280 features — naming OK.
      [hea28_pat8 | start] 436280 features — naming OK.
      [hea28_pat8 | ref] 1195575 features — naming OK.
      [hea29_pat8 | hat] 482425 features — naming OK.
      [hea29_pat8 | start] 482425 features — naming OK.
      [hea29_pat8 | ref] 1195575 features — naming OK.
      [hea30_pat10 | hat] 465645 features — naming OK.
      [hea30_pat10 | start] 465645 features — naming OK.
      [hea30_pat10 | ref] 1195575 features — naming OK.
      [hea31_pat8 | hat] 419500 features — naming OK.
      [hea31_pat8 | start] 419500 features — naming OK.
      [hea31_pat8 | ref] 1195575 features — naming OK.
      [hea32_pat8 | hat] 440475 features — naming OK.
      [hea32_pat8 | start] 440475 features — naming OK.
      [hea32_pat8 | ref] 1195575 features — naming OK.

``` r
names(vec_store) <- names(swmat_store)
```

``` r
#####
load_or_compute <- function(varname, compute_fn, envir = parent.frame(),
                            force = FALSE) {
  if (!force && exists(varname, envir = envir, inherits = FALSE)) {
    cat(sprintf("[%s] already exists in environment — reusing it.\n", varname))
    return(get(varname, envir = envir, inherits = FALSE))
  }
  
  cat(sprintf("[%s] not found — computing now.\n", varname))
  result <- compute_fn()
  assign(varname, result, envir = envir)
  result
}



diff_all <- load_or_compute(
  varname    = "diff_all",
  envir      = .GlobalEnv,
  compute_fn = function() {
    lapply(names(vec_store), function(ele) {
      v <- vec_store[[ele]]
      key_hat   <- sub("^dGRNLR_hat_",   "dGRNLR_", names(v$hat))
      key_start <- sub("^dGRNLR_start_", "dGRNLR_", names(v$start))
      key_ref   <- sub("^dGRNLR_ref_",   "dGRNLR_", names(v$ref))
      names(v$hat)   <- key_hat
      names(v$start) <- key_start
      names(v$ref)   <- key_ref
      
      shared_hs       <- intersect(key_hat, key_start)
      hat_minus_start <- v$hat[shared_hs] - v$start[shared_hs]
      
      union_rs     <- union(key_ref, key_start)
      ref_pad      <- setNames(rep(0, length(union_rs)), union_rs)
      start_pad_rs <- setNames(rep(0, length(union_rs)), union_rs)
      ref_pad[key_ref]        <- v$ref
      start_pad_rs[key_start] <- v$start
      ref_minus_start <- ref_pad - start_pad_rs
      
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
```

    [diff_all] not found — computing now.

``` r
source(file.path(SRC_DIR, "mofa_dGRNLR_view_selection_v12.R"))
seeds <- c(42) # c(1, 7, 42, 123, 2024)
n_factors_candidates <- c(4, 5, 6)  # from your Step-1 elbow analysis

robustness_check <- list()
#diff_all <- NULL  # computed once on the first call below, then reused
for (nf in n_factors_candidates) {
  for (s in seeds) {
    key <- sprintf("nf%d_seed%d", nf, s)
    result <- select_best_mofa_views(
      vec_store   = vec_store,
      diff_all    = diff_all,
      N_FACTORS   = nf,
      HC_K        = 7,
      SEED        = s,
      outfile_dir = DATA_DIR
    )
    diff_all <- diff_all #result$diff_all   # reuse Step 1's output on every later iteration
    robustness_check[[key]] <- result
  }
}

diagnostics <- do.call(rbind, lapply(robustness_check, `[[`, "comparison"))
print(diagnostics)
#                            option total_r2 view_redundancy_cor max_factor_cor mean_factor_cor silhouette weak_frac
#nf4_seed42.1 hat-start + ref-start 55.83512           0.9998255     0.01651785      0.01210630  0.6882471         0
#nf4_seed42.2   hat-start + hat-ref 42.12485           0.9384034     0.03185513      0.01805688  0.6861615         0
#nf4_seed42.3   hat-ref + ref-start 41.04002           0.9371831     0.02570189      0.01668649  0.6849063         0
#nf5_seed42.1 hat-start + ref-start 54.23235           0.9999562     0.33296908      0.07268758  0.6930930         0
#nf5_seed42.2   hat-start + hat-ref 40.73381           0.9151643     0.10514807      0.02900111  0.6794850         0
#nf5_seed42.3   hat-ref + ref-start 41.46783           0.9145432     0.27918225      0.08047814  0.5494876         0
#nf6_seed42.1 hat-start + ref-start 52.44080           0.9999772     0.07975261      0.02096332  0.4404751         0
#nf6_seed42.2   hat-start + hat-ref 44.81485           0.8872331     0.14802388      0.03547735  0.5985228         0
#nf6_seed42.3   hat-ref + ref-start 41.16331           0.9150500     0.41530241      0.05961182  0.5135623         0
#             n_factors_requested n_factors_retained n_factors_dropped had_warnings warnings_text
#nf4_seed42.1                   4                  4                 0        FALSE              
#nf4_seed42.2                   4                  4                 0        FALSE              
#nf4_seed42.3                   4                  4                 0        FALSE              
#nf5_seed42.1                   5                  5                 0        FALSE              
#nf5_seed42.2                   5                  5                 0        FALSE              
#nf5_seed42.3                   5                  5                 0        FALSE              
#nf6_seed42.1                   6                  6                 0        FALSE              
#nf6_seed42.2                   6                  6                 0        FALSE              
#nf6_seed42.3                   6                  6                 0        FALSE 

write.csv(diagnostics, file = file.path(DATA_DIR, "robustness_diagnostics.csv"),
          row.names = FALSE)
save(robustness_check, diagnostics,
     file = file.path(DATA_DIR, "chunck3_dGRNLR_modelSelHea2Closest.rda"))
```

``` r
# chunck3a above is eval=FALSE (retraining 3 models x 3 factor-counts is
# expensive and not something to redo on every render). This chunk instead
# loads the robustness_check/diagnostics objects it already computed and
# saved to disk, so chunck3b below has something real to work with even on
# a from-scratch render. Re-enable chunck3a (and re-run this document once)
# whenever vec_store, seeds, or n_factors_candidates actually change.
load(file.path(DATA_DIR, "chunck3_dGRNLR_modelSelHea2Closest.rda"))
```

``` r
#print(diagnostics)
print(diagnostics)
names(robustness_check)
#                           option total_r2 view_redundancy_cor max_factor_cor mean_factor_cor silhouette weak_frac
#nf4_seed42.1 hat-start + ref-start 55.83512           0.9998255     0.01651785      0.01210630  0.6882471         0
#nf4_seed42.2   hat-start + hat-ref 42.12485           0.9384034     0.03185513      0.01805688  0.6861615         0
#nf4_seed42.3   hat-ref + ref-start 41.04002           0.9371831     0.02570189      0.01668649  0.6849063         0
#nf5_seed42.1 hat-start + ref-start 54.23235           0.9999562     0.33296908      0.07268758  0.6930930         0
#nf5_seed42.2   hat-start + hat-ref 40.73381           0.9151643     0.10514807      0.02900111  0.6794850         0
#nf5_seed42.3   hat-ref + ref-start 41.46783           0.9145432     0.27918225      0.08047814  0.5494876         0
#nf6_seed42.1 hat-start + ref-start 52.44080           0.9999772     0.07975261      0.02096332  0.4404751         0
#nf6_seed42.2   hat-start + hat-ref 44.81485           0.8872331     0.14802388      0.03547735  0.5985228         0
#nf6_seed42.3   hat-ref + ref-start 41.16331           0.9150500     0.41530241      0.05961182  0.5135623         0
#             n_factors_requested n_factors_retained n_factors_dropped had_warnings warnings_text
#nf4_seed42.1                   4                  4                 0        FALSE              
#nf4_seed42.2                   4                  4                 0        FALSE              
#nf4_seed42.3                   4                  4                 0        FALSE              
#nf5_seed42.1                   5                  5                 0        FALSE              
#nf5_seed42.2                   5                  5                 0        FALSE              
#nf5_seed42.3                   5                  5                 0        FALSE              
#nf6_seed42.1                   6                  6                 0        FALSE              
#nf6_seed42.2                   6                  6                 0        FALSE              
#nf6_seed42.3                   6                  6                 0        FALSE 

#best_key   <- robustness_check[["nf6_seed42"]]$recommendation
#model_6fctrs_best <- robustness_check[["nf6_seed42"]]$models[[best_key]]

# Or ask for one specific view combination regardless of which one "won":
model_6fctrs_myChoyce <- robustness_check[["nf6_seed42"]]$models[["hat-start + hat-ref"]]
```

``` r
library(rlang)
library(MOFA2)
library(ggplot2)
library(ggrepel)
library(dplyr)
library(tidyr)
library(tibble)
library(pheatmap)
library(cluster)
library(umap)
library(RColorBrewer)
library(cowplot)
library(readr)
library(data.table)
library(ggpubr)
library(ComplexHeatmap)
library(circlize)
library(grid)
METADATA<-"/home/maria/deconvolve_github_persicomaria/FULL/clean_codechuncks/DataRR/wirbel_meta.csv"
load(file.path(DATA_DIR, "newNAMSnewNAMSinv.rda"))
load(file.path(DATA_DIR, "CHEMnamsKEGGCMPDwithGlycansWithInv.rda"))
load(file.path(DATA_DIR, "pred_err_matrix.rda"))
load(file.path(DATA_DIR, "indiStringPairs.rda"))
source(file.path(SRC_DIR, "mofa_dGRNLR_build_metadata_optimal.R"))
source(file.path(SRC_DIR, "extract_top_features.R"))

# Load core datasets
model_a_6fctrs <- model_6fctrs_myChoyce #robustness_check[["nf6_seed42"]]$mofa_A 

metadata <- build_mofa_metadata_optimal_trajectories(
  indiStringPairs  = indiStringPairs,
  wirbel_csv_path  = METADATA,
  pred_err_matrix  = pred_err_matrix,   # already loaded matrix
  extra_cols       = NULL               # or "all" or c("country", ...)
)
```

    Pairs parsed: 32
    Healthy individuals: hea1, hea2, hea3, hea4, hea5, hea6, hea7, hea8, hea9, hea10, hea11, hea12, hea13, hea14, hea15, hea16, hea17, hea18, hea19, hea20, hea21, hea22, hea23, hea24, hea25, hea26, hea27, hea28, hea29, hea30, hea31, hea32
    CRC patients (best match): pat17, pat1, pat9, pat8, pat9, pat1, pat6, pat10, pat1, pat13, pat18, pat10, pat1, pat1, pat9, pat10, pat1, pat9, pat1, pat9, pat11, pat10, pat11, pat6, pat1, pat8, pat6, pat8, pat8, pat10, pat8, pat8

    Prediction error range: 0.000874 -- 0.015871

    Wirbel metadata loaded: 54 rows x 28 columns
    Wirbel columns included: ajcc, tnm, age, age_category, gender, BMI
    Available but not requested: antibiotics_current_use, country

    === Metadata summary ===
    Rows (healthy-patient pairs) : 32
    Columns                      : 13

    AJCC stage distribution across pairs:

      i  ii iii  iv 
      2  20   5   5 

    Patient reuse (how many healthy individuals share the same best patient):

     pat1  pat8 pat10  pat9  pat6 pat11 pat13 pat17 pat18 
        8     6     5     5     3     2     1     1     1 
      NOTE: 6 patient(s) appear in more than one pair.
       This is expected -- multiple healthy individuals may share
       the same best-match CRC patient.
       Each row is still a UNIQUE healthy individual.

    Prediction error summary:
         Min.   1st Qu.    Median      Mean   3rd Qu.      Max. 
    0.0008736 0.0030750 0.0046880 0.0052849 0.0070605 0.0158711 
    High pred_err (>Q90): 4 samples

    No NAs detected.

``` r
# This workflow can be fed models trained on either of two view schemes
# (see chunck3b / Methodological decisions):
#   - "hat-ref + ref-start"  -> use VIEW_REF  <- "ref_minus_start"
#   - "hat-start + hat-ref"  -> use VIEW_TRAJ <- "hat_minus_start"   (this run)
# Whichever variable is active must match the views actually present in
# model_a_6fctrs (chosen just below in this chunk) — the two are NOT
# interchangeable and mixing them up silently breaks classify_factor()
# (a view name that doesn't exist in the model returns NA, not zero).
#VIEW_REF <- "ref_minus_start"
VIEW_TRAJ    <- "hat_minus_start"
VIEW_CNVRGNZ <- "hat_minus_ref"


# =============================================================================
# ── 1. FACTOR DRIVERS
# =============================================================================


mofa_weights <- get_weights(model_a_6fctrs, as.data.frame = TRUE) %>%
  as_tibble() %>%
  rename(loading = value)

factors_matrix <- get_factors(model_a_6fctrs)[[1]]

all_factor_drivers <- lapply(colnames(factors_matrix), function(fac) {
  # NOTE: "rfrnc"/"R2_ref" naming below is inherited from the ref-start
  # framing; in this run it actually holds the hat-start ("trajectory")
  # signal, per VIEW_TRAJ above — kept as-is to avoid a wider rename of
  # downstream signal_type filters, but worth remembering when reading.
  rfrnc_df <- extract_top_features(fac, VIEW_TRAJ, n_top = 55) %>% mutate(signal_type = "rfrnc")
  cnvrgnz_df <- extract_top_features(fac, VIEW_CNVRGNZ, n_top = 55) %>% mutate(signal_type = "convergence")
  bind_rows(rfrnc_df, cnvrgnz_df)
})
names(all_factor_drivers) <- colnames(factors_matrix)

# =============================================================================
# ── 2. CLUSTERING & LEFT ANNOTATIONS
# =============================================================================
score_matrix_scaled <- scale(as.matrix(factors_matrix))
d_cosine <- as.dist(1 - cor(t(factors_matrix), method = "pearson"))
hc_final <- hclust(d_cosine, method = "ward.D2")

HC_K <- 7
hc_clusters <- cutree(hc_final, k = HC_K)
score_matrix_scaled <- score_matrix_scaled[hc_final$labels, , drop = FALSE]

metadata$route <- factor(paste0("Route_", hc_clusters))
meta_aligned <- metadata[match(rownames(factors_matrix), metadata$sample), ]
annotation_row_ord <- data.frame(
  Route     = as.character(meta_aligned$route),
  CRC_stage = as.character(meta_aligned$CRC_stage),
  Pred_err  = meta_aligned$pred_err,
  row.names = meta_aligned$sample,
  stringsAsFactors = FALSE
)[hc_final$labels, ]

var_exp <- get_variance_explained(model_a_6fctrs)$r2_per_factor[[1]]
classify_factor <- function(r2_row) {
  #traj <- r2_row[VIEW_TRAJ]; cnvrgnz <- r2_row[VIEW_CNVRGNZ]
  rfrnc<- r2_row[VIEW_TRAJ]; cnvrgnz <- r2_row[VIEW_CNVRGNZ]
  if (max(rfrnc, cnvrgnz, na.rm = TRUE) < 0.01) return("weak")
  ratio <- rfrnc / (rfrnc + cnvrgnz + 1e-9)
  if (ratio > 0.65) return("patient_driven")
  if (ratio < 0.35) return("cnvrgnz")
  return("mixed")
}
factor_classes <- apply(var_exp, 1, classify_factor)

total_r2_per_factor <- rowSums(var_exp, na.rm = TRUE)
original_colnames   <- colnames(factors_matrix)
display_colnames    <- paste0(original_colnames, "\n(", factor_classes[original_colnames], ")\nR²=", round(total_r2_per_factor[original_colnames] * 100, 1), "%")

annotation_col <- data.frame(
  Factor_class = factor(factor_classes[original_colnames]),
  R2_ref       = var_exp[rownames(var_exp), VIEW_TRAJ],
  R2_cnvrgnz   = var_exp[rownames(var_exp), VIEW_CNVRGNZ],
  row.names    = display_colnames,
  stringsAsFactors = FALSE
)

route_cols <- c("Route_1"="#E41A1C","Route_2"="#377EB8","Route_3"="gold3","Route_4"="#4DAF4A","Route_5"="#6666CC","Route_6"="magenta","Route_7"="brown")
stage_cols <- c("0"="#B3B3B3","i"="#66C2A5","ii"="#FC8D62","iii"="#8DA0CB","iv"="#E78AC3")
class_palette <- setNames(brewer.pal(max(3, length(unique(factor_classes))), "Set2")[seq_along(unique(factor_classes))], unique(factor_classes))

row_ha_left <- rowAnnotation(
  Route = annotation_row_ord$Route, CRC_stage = annotation_row_ord$CRC_stage, Pred_err = annotation_row_ord$Pred_err,
  spacer = anno_empty(width = unit(3, "mm"), border = FALSE),
  col = list(Route = route_cols, CRC_stage = stage_cols, Pred_err = colorRamp2(range(annotation_row_ord$Pred_err, na.rm=TRUE), c("white", "black"))),
  annotation_name_side = "bottom"
)
top_ha_left <- HeatmapAnnotation(
  Factor_class = annotation_col$Factor_class, R2_ref = annotation_col$R2_ref, R2_cnvrgnz = annotation_col$R2_cnvrgnz,
  spacer = anno_empty(width = unit(1, "mm"), border = FALSE),
  col = list(Factor_class = class_palette, R2_ref = colorRamp2(range(annotation_col$R2_ref, na.rm=TRUE), c("white", "#1b9e77")), R2_cnvrgnz = colorRamp2(range(annotation_col$R2_cnvrgnz, na.rm=TRUE), c("white", "#E6AB02"))),
  annotation_name_side = "left"
)
custom_col_labels <- HeatmapAnnotation(labels = anno_text(display_colnames, rot = 0, just = "center", gp = gpar(fontsize = 9), location = 0.8), annotation_height = unit(2.8, "cm"), which = "column")

# PANEL 1: HT LEFT
colnames(score_matrix_scaled) <- display_colnames
ht_left <- Heatmap(
  score_matrix_scaled, name = "z-score", col = colorRamp2(seq(-3, 3, length.out=100), colorRampPalette(rev(brewer.pal(11, "RdBu")))(100)),
  left_annotation = row_ha_left, top_annotation = top_ha_left, bottom_annotation = custom_col_labels,
  cluster_rows = as.dendrogram(hc_final), cluster_columns = TRUE, show_row_names = TRUE, show_column_names = FALSE, border = FALSE
)

# =============================================================================
# ── 3. RIGHT HEATMAP (RESTORED NO-TRANSPOSE ROW ALIGNMENT)
# =============================================================================
TOP_N_PER_FACTOR <- 55
top_taxa_per_factor <- lapply(names(all_factor_drivers), function(fac) {
  raw_df <- all_factor_drivers[[fac]]
  rfrnc_df <- raw_df %>% filter(signal_type == "rfrnc") %>% slice_max(abs(loading), n = TOP_N_PER_FACTOR, with_ties = FALSE) %>% select(factor, taxon_id, species_name, loading, kegg_id) %>% mutate(source_factor = fac)
  if (nrow(rfrnc_df) < TOP_N_PER_FACTOR) {
    needed <- TOP_N_PER_FACTOR - nrow(rfrnc_df)
    extra_df <- raw_df %>% filter(signal_type == "cnvrgnz") %>% filter(!taxon_id %in% rfrnc_df$taxon_id) %>% slice_max(abs(loading), n = needed, with_ties = FALSE) %>% select(factor, taxon_id, species_name, loading, kegg_id) %>% mutate(source_factor = fac)
    return(bind_rows(rfrnc_df, extra_df))
  }
  return(rfrnc_df)
})
names(top_taxa_per_factor) <- names(all_factor_drivers)
top_taxa_df <- bind_rows(top_taxa_per_factor) %>% filter(!is.na(kegg_id) & !is.na(taxon_id))
source(file.path(SRC_DIR, "load_vector_inclusive.v9.R"))
#source("~/deconvolve_github_persicomaria/FULL/clean_codechuncks/src/") 
#indiStringPairs   #_hea27 <- paste0("hea27_pat", 1:22)
wref_list   <- load_vector_inclusive("wref", indiStringPairs)
wstart_list <- load_vector_inclusive("wstart", indiStringPairs)

all_taxa <- sort(unique(unlist(lapply(c(wref_list, wstart_list), names))))
source(file.path(SRC_DIR, "build_matrix.R"))
#source("~/deconvolve_github_persicomaria/FULL/clean_codechuncks/src/")
wref_mat    <- build_matrix(wref_list)
wstart_mat  <- build_matrix(wstart_list)

lfc_mat <- wref_mat - wstart_mat
abund_mat <- lfc_mat

# Restore original row mapping where rows are the 22 samples, columns are bacteria
abund_mat_right <- t(abund_mat)
current_rows    <- rownames(abund_mat_right)
row_labels_right <- newNAMS[current_rows]
row_labels_right[is.na(row_labels_right)] <- current_rows[is.na(row_labels_right)]
rownames(abund_mat_right) <- row_labels_right

# Match matrix selection from your original script
all_expanded_taxa <- unique(top_taxa_df$taxon_id)
abund_mat_right_sub <- abund_mat_right[, intersect(all_expanded_taxa, colnames(abund_mat_right)), drop = FALSE]
all_bacteria <- colnames(abund_mat_right_sub)

# Re-create your original, beautifully filled indicator matrix
factor_to_bacteria_list <- top_taxa_df %>%
  mutate(source_factor = gsub("\\n.*", "", source_factor)) %>% 
  group_by(source_factor) %>% summarise(bacteria = list(unique(taxon_id)), .groups = "drop")

indicator_mat <- matrix(0, nrow = length(all_bacteria), ncol = length(paste0("Factor", 1:5)), dimnames = list(all_bacteria, paste0("Factor", 1:5)))
for (i in seq_len(nrow(factor_to_bacteria_list))) {
  fac <- factor_to_bacteria_list$source_factor[i]; bact_ids <- factor_to_bacteria_list$bacteria[[i]]
  valid_bact <- intersect(bact_ids, all_bacteria)
  if (fac %in% colnames(indicator_mat) && length(valid_bact) > 0) {
    indicator_mat[valid_bact, fac] <- 1
  }
}

# Restore the gorgeous indicator top annotation exactly as you had it
indicator_col_fun <- c("0" = "white", "1" = "brown")
ha_indicator <- HeatmapAnnotation(
  df = as.data.frame(indicator_mat),
  col = setNames(replicate(ncol(indicator_mat), indicator_col_fun, simplify = FALSE), colnames(indicator_mat)),
  annotation_name_side = "right"
)

# Apply symlog to the sub-matrix
source(file.path(SRC_DIR, "chmCore.R"))
#source("~/deconvolve_github_persicomaria/FULL/clean_codechuncks/src/")
source(file.path(SRC_DIR, "colorRampEVA.R"))
#source("~/deconvolve_github_persicomaria/FULL/clean_codechuncks/src/")
a <- 0.01
symlog <- function(x) sign(x) * log10(1 + abs(x)/a)
abund_mat_right_sub_t <- symlog(abund_mat_right_sub)

colorsFun = colorRampPalette(c("blue","aquamarine","grey","white","yellow","violetred1","magenta"))  
breaks_vec = c(-100,-10,-1,  0,   1, 10, 100)
t_breaks <- symlog(breaks_vec)
define_colFun = colorRamp2(t_breaks, colorsFun(n=length(t_breaks)))

# PANEL 2: HT RIGHT (Aligned seamlessly with ht_left rows!)
ht_right <- Heatmap(
  abund_mat_right_sub_t, col = define_colFun, top_annotation = ha_indicator,
  cluster_rows = FALSE, cluster_columns = FALSE, show_row_names = TRUE, show_column_names = TRUE,
  row_names_side = "right", column_names_rot = 45, border = FALSE
)

# Combined horizontal heatmaps (matching row lengths of 22 perfectly)
ht_combined <- ht_left + ht_right

# =============================================================================
# ── 4. METABOLITE × BACTERIA (BOTTOM RIGHT SHIFT MATRIX)
# =============================================================================
df_clean_balanced <- bind_rows(top_taxa_per_factor) %>%
  filter(!is.na(kegg_id) & !is.na(taxon_id)) %>%
  group_by(source_factor) %>% slice_max(abs(loading), n = 5, with_ties = FALSE) %>% ungroup()

taxon_mapping <- sapply(colnames(abund_mat_right_sub), function(id) {
  name <- newNAMS[id]; if (!is.na(name) && name != "") paste0(id, "_", name) else id
})
kegg_mapping <- sapply(sort(unique(df_clean_balanced$kegg_id)), function(id) {
  name <- CHEMnamsKEGGCMPD[id]; if (!is.na(name) && name != "") paste0(id, "_", name) else id
})

target_cols <- as.character(taxon_mapping)
target_rows <- as.character(kegg_mapping)
metab_bact_mat <- matrix(NA_character_, nrow = length(target_rows), ncol = length(target_cols), dimnames = list(target_rows, target_cols))

mat_rows <- rownames(metab_bact_mat); mat_cols <- colnames(metab_bact_mat)
for (i in seq_len(nrow(df_clean_balanced))) {
  curr_id <- df_clean_balanced$kegg_id[i]; curr_tax <- as.character(df_clean_balanced$taxon_id[i]); new_val <- as.character(df_clean_balanced$source_factor[i])
  row_idx <- which(grepl(curr_id, mat_rows)); col_idx <- which(grepl(curr_tax, mat_cols))
  if (length(row_idx) > 0 && length(col_idx) > 0) {
    current_val <- metab_bact_mat[row_idx, col_idx]
    if (is.na(current_val)) { metab_bact_mat[row_idx, col_idx] <- new_val }
    else if (!grepl(new_val, current_val)) { metab_bact_mat[row_idx, col_idx] <- paste0(current_val, "/", new_val) }
  }
}
base_colors <- brewer.pal(6, "Set2")
names(base_colors) <- paste0("Factor", 1:6)
col_fun_bottom <- c(base_colors,"Factor2/Factor3/Factor4"="blue","Factor2/Factor3/Factor4/Factor6"="salmon")
legend_items   <- c("Factor1", "Factor2", "Factor3", "Factor4", "Factor5", "Factor6", "Factor2/Factor3/Factor4","Factor2/Factor3/Factor4/Factor6")
legend_labels  <- c("Factor 1", "Factor 2", "Factor 3", "Factor 4", "Factor 5", "Factor 6","Shared (F2 & F3 & F4)","Shared (F2 & F3 & F4 & F6)")

# PANEL 4: HT BOTTOM RIGHT
ht_bottom_right <- Heatmap(
  metab_bact_mat, name = "Factor Profile", col = col_fun_bottom, na_col = "white",
  heatmap_legend_param = list(at = legend_items, labels = legend_labels, title = "Factor Distribution"),
  width = unit(ncol(metab_bact_mat) * 5, "mm"), height = unit(nrow(metab_bact_mat) * 5, "mm"),
  cluster_rows = FALSE, cluster_columns = FALSE, show_row_names = TRUE, show_column_names = TRUE,
  row_names_gp = gpar(fontsize = 8), column_names_gp = gpar(fontsize = 8), column_names_rot = 45, column_names_side = "bottom",
  border = FALSE, rect_gp = gpar(col = "gray90", lwd = 0.5)
)

# =============================================================================
# ── 5. UMAP ORDINATION
# =============================================================================
factors_to_use <- colnames(factors_matrix)
cluster_input  <- as.matrix(factors_matrix[, factors_to_use, drop = FALSE])
umap_config <- umap.defaults
umap_config$n_neighbors <- min(10, nrow(cluster_input) - 1)
umap_config$random_state <- 42
umap_res <- umap(cluster_input, config = umap_config)

umap_df <- as.data.frame(factors_matrix) %>% rownames_to_column("sample") %>% left_join(metadata, by = "sample")
umap_df$UMAP1 <- umap_res$layout[rownames(cluster_input), 1]
umap_df$UMAP2 <- umap_res$layout[rownames(cluster_input), 2]

STAGE_SHAPES  <- c("i" = 16, "ii" = 17, "iii" = 15, "iv" = 18,"0" = 21)
p_umap <- ggplot(umap_df, aes(x = UMAP1, y = UMAP2)) +
  geom_point(aes(color = route, shape = CRC_stage), size = 4, alpha = 0.85) +
  ggrepel::geom_text_repel(aes(label = sample), size = 2.2, max.overlaps = 20) +
  scale_color_manual(values = route_cols) +
  scale_shape_manual(values = STAGE_SHAPES) +
  labs(title = "MOFA2 UMAP factor space", color = "Route", shape = "CRC Stage") +
  theme_classic(base_size = 12) + theme(legend.position = "right", plot.margin = margin(5, 5, 5, 5))

umap_grob <- ggplotGrob(p_umap)

# =============================================================================
# ── 6. VIEWPORT GRID RENDER
# =============================================================================
#pdf("mofa5fc_4MULTI_PANEL_cl7_FINAL_RESTORED.pdf", width = 18.66, height = 20)
grid.newpage()

pushViewport(viewport(
  layout = grid.layout(nrow = 2, ncol = 2, heights = unit(c(2, 1), "null"), widths = unit(c(1, 1), "null"))
))

# TOP COMBINED HEATMAPS (Panels 1 & 2 side-by-side sharing identical row space)
pushViewport(viewport(layout.pos.row = 1))
draw(ht_combined, newpage = FALSE, heatmap_legend_side = "right", annotation_legend_side = "right", merge_legends = FALSE, gap = unit(10, "mm"))
popViewport()

# BOTTOM LEFT: UMAP Ordination (Panel 3)
pushViewport(viewport(layout.pos.row = 2, layout.pos.col = 1))
grid.draw(umap_grob)
popViewport()

# BOTTOM RIGHT: Metabolite-Bacterial Shared Niche Matrix (Panel 4)
pushViewport(viewport(layout.pos.row = 2, layout.pos.col = 2))
legend_forced <- Legend(
  title = "Factor Status", at = legend_items, labels = legend_labels, legend_gp = gpar(fill = col_fun_bottom)
)
draw(ht_bottom_right, newpage = FALSE, heatmap_legend_list = list(legend_forced))
popViewport()
```

![](cole-multi-omics-factors-analysis_dgrnlr_v4_files/figure-commonmark/chunck4-1.png)

``` r
#dev.off()
cat("Success! Restored layout compiled cleanly.\n")
```

    Success! Restored layout compiled cleanly.

# Interpretation

Explain how the outputs should be read — computationally (what the
numbers mean) and biologically (what they imply for the CRC cohort).

<div id="refs" class="references csl-bib-body hanging-indent">

<div id="ref-argelaguet2018" class="csl-entry">

<span class="nocase">Argelaguet, Ricard et al.</span> 2018. “Multi-Omics
Factor Analysis.” *Molecular Systems Biology* 14 (8): e8124.

</div>

</div>

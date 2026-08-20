# Cohort Level: microbiome metabolome pca biplots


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
    A[Input data] --> B[Processing]
    B --> C[Results]
    C --> D[Biological interpretation]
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

Describe one representative use case. Non-executed code illustrating the
calling pattern:

``` r
library(conflicted)
conflict_prefer("select",   "dplyr")
conflict_prefer("filter",   "dplyr")
conflict_prefer("rename",   "dplyr")
conflict_prefer("mutate",   "dplyr")
conflict_prefer("summarise","dplyr")
conflict_prefer("lag",      "dplyr")
conflict_prefer("dist", "stats")
# ── 3. All library() calls in one place ─────────────────────────────────────
library(ComplexHeatmap)
library(circlize)
library(RColorBrewer)
library(dplyr)
library(tibble)
library(tidyr)
library(purrr)
library(readr)
library(stringr)
library(ggplot2)
library(compositions)
library(zCompositions)
library(ggplot2)
library(dplyr)
library(ggrepel) # ← Add this line

# Resolve conflicts only after every package has been attached.
conflicts_prefer(base::`%*%`)
conflicts_prefer(stats::var)


#library(here) 

# Base & Project paths
BASE_DIR     <- "/home/maria/deconvolve_github_persicomaria/FULL/codechuncks"
RDATA_DIR    <- file.path(BASE_DIR, "ReverseB_Smat_18Sept2025")

# Safely expand tilde for home directory
ROOT_PROJECT <- path.expand("~/deconvolve_github_persicomaria/testing_fullVignette_dcvltn_project")

DATA_DIR     <- file.path(ROOT_PROJECT, "data")
SRC_DIR      <- file.path(ROOT_PROJECT, "src")
#FIG_DIR      <- file.path(ROOT_PROJECT, "..", "figures2")
FIG_DIR      <- file.path(ROOT_PROJECT, "figures")
# ── 2. Source R Scripts ──────────────────────────────────────────────────────
source(file.path(SRC_DIR, "helpers_pcabiplot.v4.R"))
source(file.path(SRC_DIR, "load_vector_inclusive.v9.R"))
#source(file.path(SRC_DIR, "make_pca_biplot.v6.R"))
source(file.path(SRC_DIR, "wVec2Mat_dVec2Mat.R"))
source(file.path(SRC_DIR, "make_pca_biplot_v9.R"))
source(file.path(SRC_DIR, "make_pca_biplot_microbiome.v5.R"))
# ── 3. Load Data ─────────────────────────────────────────────────────────────
load(file.path(DATA_DIR, "newNAMSnewNAMSinv.rda"))
load(file.path(DATA_DIR, "CHEMnamsKEGGCMPDwithGlycansWithInv.rda"))
load(file.path(DATA_DIR, "indiStringPairs.rda"))
load(file.path(DATA_DIR, "newSmatrix18Sept2025YesFilterForLowCurrencyMetabNoDupl.rda"))

Smat <- as.matrix(SMAT2025lowCurrencyMetabFilteredOut.nodupl)
dim(Smat)
```

    [1] 4195  320

``` r
load(file.path(DATA_DIR, "pred_err_matrix.rda"))

# Objects needed by all downstream chunks. Quarto renders in a clean R
# session, so these must be created before any analysis chunk uses them.
wref_list <- load_vector_inclusive(
  "wref", indiStringPairs,
  cache_name = "wref_list", RDATA_DIR
)
what_list <- load_vector_inclusive(
  "what", indiStringPairs,
  cache_name = "what_list", RDATA_DIR
)
wstart_list <- load_vector_inclusive(
  "wstart", indiStringPairs,
  cache_name = "wstart_list", RDATA_DIR
)

# Define shared functions before their first call (not later in chunck4).
filter_by_variance <- function(mat, threshold = 0) {
  feature_vars <- apply(mat, 1, stats::var, na.rm = TRUE)
  keep <- which(feature_vars > threshold)

  if (length(keep) < nrow(mat)) {
    message(sprintf(
      "Variance filter: keeping %d / %d features (threshold = %g)",
      length(keep), nrow(mat), threshold
    ))
  }

  mat[keep, , drop = FALSE]
}

# ── 4. Data Processing ───────────────────────────────────────────────────────
pred_err_matrix_revB <- pred_err_matrix

# Subset rows 'hea1'..'hea32' and columns 'pat1'..'pat22'
rows_to_keep <- paste0("hea", 1:32)
cols_to_keep <- paste0("pat", 1:22)

PEMB <- pred_err_matrix_revB[rows_to_keep, cols_to_keep]
dim(PEMB)
```

    [1] 32 22

``` r
# Extract minimum error match per row
closestB        <- apply(PEMB, 1, function(x) names(sort(x))[1])
closestB.values <- apply(PEMB, 1, function(x) sort(x)[1])

closestB.df <- data.frame(
  source = names(closestB),
  target = as.vector(closestB),
  values = as.vector(closestB.values),
  stringsAsFactors = FALSE
)

closestB.df$sample <- paste0(closestB.df$source, "_", closestB.df$target)

pred_err_df <- closestB.df[, c("sample", "values")]
colnames(pred_err_df)[2] <- "pred_err"

tail(pred_err_df)
```

            sample     pred_err
    27  hea27_pat6 0.0158711187
    28  hea28_pat8 0.0042462861
    29  hea29_pat8 0.0008736017
    30 hea30_pat10 0.0038769756
    31  hea31_pat8 0.0011115349
    32  hea32_pat8 0.0082716110

``` r
# Check if PEMB has missing values or infinite values
PEMB_clean <- PEMB
PEMB_clean[is.na(PEMB_clean) | is.infinite(PEMB_clean)] <- 0

# If you don't strictly need to highlight min/max prediction error points, pass NULL:
# pred_error = NULL
```

``` r
######################## DERIVE MATRIX OF WREF ######################################################
wmat_ref   <- wlist_to_wmat(wref_list,   Smat, "wref")
wmat_ref[1:5,1:5]
```

            wref__hea1_pat17 wref__hea2_pat1 wref__hea3_pat9 wref__hea4_pat8
    1002367                0               0               0               0
    1006003                0               0               0               0
    1032069                0               0               0               0
    1033732                0               0               0               0
    1034346                0               0               0               0
            wref__hea5_pat9
    1002367               0
    1006003               0
    1032069               0
    1033732               0
    1034346               0

``` r
wmat_hat   <- wlist_to_wmat(what_list,   Smat, "what")
wmat_start   <- wlist_to_wmat(wstart_list,   Smat, "wstart")

dmat_ref   <- wmat_to_dvec_mat(Smat, wmat_ref)
dmat_ref[1:5,1:5]
```

           wref__hea1_pat17 wref__hea2_pat1 wref__hea3_pat9 wref__hea4_pat8
    C00012         25.93796        59.62223        19.55998        29.66437
    C00014       2676.47232      3457.80785      2653.81828      3055.85187
    C00016       -156.33304       -92.69392      -104.58187       -86.50897
    C00018        258.02016        16.61556       159.88010       136.08029
    C00019      -2948.63777     -2489.99460     -3284.59478     -3318.78873
           wref__hea5_pat9
    C00012        19.55998
    C00014      2653.81828
    C00016      -104.58187
    C00018       159.88010
    C00019     -3284.59478

``` r
dmat_hat   <- wmat_to_dvec_mat(Smat, wmat_hat)
dmat_hat[1:5,1:5]
```

           what__hea1_pat17 what__hea2_pat1 what__hea3_pat9 what__hea4_pat8
    C00012          26.1846        60.24615        19.27937        29.46434
    C00014        2676.7158      3465.20989      2653.09906      3054.13358
    C00016        -156.3909       -95.45823      -106.98443       -84.66506
    C00018         257.3362        18.80812       161.75654       134.61495
    C00019       -2947.8197     -2493.08174     -3284.46942     -3318.81502
           what__hea5_pat9
    C00012         18.5304
    C00014       2651.2112
    C00016       -103.5264
    C00018        151.6879
    C00019      -3285.3603

``` r
dmat_start   <- wmat_to_dvec_mat(Smat, wmat_start)

# One anchor hea (confirmed to have all 22 pat files) gives us every patient's wRef
pat_all_pairs   <- paste0("hea1_pat", 1:22)
wref_all22_list <- load_vector_inclusive("wref", pat_all_pairs, cache_name = "wref_all22_list", RDATA_DIR)
length(wref_all22_list)  # sanity check — expect 22
```

    [1] 22

``` r
wmat_ref_all22 <- wlist_to_wmat(wref_all22_list, Smat, "wref")
dmat_ref_all22 <- wmat_to_dvec_mat(Smat, wmat_ref_all22)

wmat_ref_all22[1:5,1:5]
```

            wref__hea1_pat1 wref__hea1_pat2 wref__hea1_pat3 wref__hea1_pat4
    1002367               0               0     0.000000000               0
    1006003               0               0     0.000000000               0
    1032069               0               0     0.000000000               0
    1033732               0               0     0.000000000               0
    1034346               0               0     0.001542881               0
            wref__hea1_pat5
    1002367               0
    1006003               0
    1032069               0
    1033732               0
    1034346               0

``` r
dmat_ref_all22[1:5,1:5]
```

           wref__hea1_pat1 wref__hea1_pat2 wref__hea1_pat3 wref__hea1_pat4
    C00012        59.62223        70.35479        75.56830        36.38461
    C00014      3457.80785      2954.83203      3286.55875      3013.63066
    C00016       -92.69392       -88.90995       -76.80298       -89.68899
    C00018        16.61556       157.28083       157.71130       139.85606
    C00019     -2489.99460     -2856.66689     -2565.14899     -2933.94478
           wref__hea1_pat5
    C00012         16.7017
    C00014       2862.1679
    C00016       -144.3263
    C00018        143.5319
    C00019      -2638.6108

``` r
length(wref_list)
```

    [1] 32

``` r
library(ggplot2)
library(dplyr)
library(ggrepel)
library(tidyr)

params <- list(
  show_loadings = TRUE,
  loading_mode  = "top_n",
top_n         = 1L,
criterion     = "quadrant_top_n",#"magnitude",params$criterion <-
pcRange       = 1:2,
arrow_scale   = 128L,
var_threshold = 10L,
save_pdf      = TRUE,
exp_flag      = "wvectors"
)

############################# preamble #################
# ── 1. Create & Filter w-matrix ───────────────────────────────────────────────
wmat_ref   <- wlist_to_wmat(wref_list,   Smat, "wref")
dim(wmat_ref)
```

    [1] 320  32

``` r
wmat_hat   <- wlist_to_wmat(what_list,   Smat, "what")
wmat_start <- wlist_to_wmat(wstart_list, Smat, "wstart")

# Stack horizontally (species in rows x samples in columns)
wvec_mat_features_x_samples <- cbind(wmat_ref, wmat_start, wmat_hat)

params$var_threshold<-0.5

thresh <- if (!is.null(params$var_threshold)) params$var_threshold else 0
species_vars <- apply(wvec_mat_features_x_samples, 1, stats::var, na.rm = TRUE)
wvec_mat_filtered <- wvec_mat_features_x_samples[species_vars > thresh, ]
dim(wvec_mat_filtered)
```

    [1] 45 96

``` r
message(sprintf("✔ wvec_mat_filtered ready: %d species × %d samples", 
                nrow(wvec_mat_filtered), ncol(wvec_mat_filtered)))
# wvec_mat_filtered ready: 45 species × 96 samples with params$var_threshold<-0.5

#@ 20-8-26
library(compositions) # or use the custom clr function below

# 1. Ensure matrix orientation: Samples as ROWS, Species as COLUMNS
# If wvec_mat_filtered has species in rows and samples in columns:
samples_x_species <- t(wvec_mat_filtered)

# 2. Add small pseudocount and compute CLR across species for each sample
clr_transform <- function(mat) {
  min_val <- min(mat[mat > 0], na.rm = TRUE) / 2
  mat_adj <- ifelse(mat == 0, min_val, mat)
  
  # Geometric mean for each sample (row-wise)
  geom_means <- apply(mat_adj, 1, function(row) exp(mean(log(row))))
  
  # Divide each species value by the sample's geometric mean, then take log
  log(mat_adj / geom_means)
}

mat_clr <- clr_transform(samples_x_species)

# 3. Perform PCA on the CLR-transformed matrix
# (center = TRUE, scale. = FALSE is standard for CLR/Aitchison PCA)

pr_w <- prcomp(mat_clr, center = TRUE, scale. = FALSE)

#@ end for 20-8-26


#mat_for_pca_w <- t(wvec_mat_filtered)
#pr_w          <- prcomp(mat_for_pca_w, center = TRUE, scale. = TRUE)

var_exp_w <- round(100 * (pr_w$sdev^2 / sum(pr_w$sdev^2)), 1)
pc1_lab_w <- sprintf("PC1 (%.1f%%)", var_exp_w[1])
pc2_lab_w <- sprintf("PC2 (%.1f%%)", var_exp_w[2])
```

``` r
source(file.path(SRC_DIR, "make_pca_biplot_microbiome.v5.R"))

biplot_microbiome_out <- make_pca_biplot_microbiome(
  pr_w                 = pr_w,
  pcRange              = params$pcRange,
  top_n                = 10,
  manual_taxa          = c("411470","349741"),  # Force-includes Ruminococcus gnavus Akkermansia_muciniphila 
  bact_name_map        = newNAMS,
  show_segments        = NULL,
  show_all_candidates  = TRUE,
  exp_flag             = "allHea2Closest",
  save_pdf             = params$save_pdf,
  save_png             = TRUE,
  fig_dir              = FIG_DIR
)

biplot_microbiome_out$plot
```

![](cl-microbiome-metabolomes-pca-biplot-v2_files/figure-commonmark/chunck2b-1.png)

``` r
wmat_ref_all22 <- wlist_to_wmat(wref_all22_list, Smat, "wref")
dmat_ref_all22 <- wmat_to_dvec_mat(Smat, wmat_ref_all22)

# wstart / what unchanged — still driven by the 32 targeted trajectories
wmat_hat   <- wlist_to_wmat(what_list,   Smat, "what")
wmat_start <- wlist_to_wmat(wstart_list, Smat, "wstart")
dmat_hat   <- wmat_to_dvec_mat(Smat, wmat_hat)
dmat_start <- wmat_to_dvec_mat(Smat, wmat_start)

dvec_mat_features_x_samples <- cbind(dmat_ref_all22, dmat_start, dmat_hat)  # 22 + 32 + 32 = 86 samples
dvec_mat_filtered <- filter_by_variance(dvec_mat_features_x_samples, threshold = params$var_threshold)
#Variance filter: keeping 3399 / 4195 features (threshold = 0.5)
mat_for_pca <- t(dvec_mat_filtered)
pr <- prcomp(mat_for_pca, center = TRUE, scale. = TRUE)

scores_raw <- as.data.frame(pr$x) %>%
  tibble::rownames_to_column("sample")

selected_pats <- unique(sub(".*_pat", "", indiStringPairs))  # the 9 attractor pats

scores_wstart_what <- scores_raw %>%
  dplyr::filter(grepl("^(wstart|what)__", sample)) %>%
  dplyr::mutate(
    category = sub("__.*", "", sample),
    hea_pat  = sub(".*__", "", sample),
    hea      = sub("_pat.*", "", hea_pat),
    label_clean = dplyr::case_when(
      category == "wstart" ~ hea,
      category == "what"   ~ hea_pat
    )
  )

scores_wref_all <- scores_raw %>%
  dplyr::filter(grepl("^wref__", sample)) %>%
  dplyr::mutate(
    pat         = sub(".*_pat", "", sample),
    category    = dplyr::if_else(pat %in% selected_pats, "wref", "candidate"),
    label_clean = paste0("pat", pat)
  )

prepared_scores <- dplyr::bind_rows(scores_wstart_what, scores_wref_all)

table(prepared_scores$category) 
```


    candidate      what      wref    wstart 
           13        32         9        32 

``` r
# `pr` and `prepared_scores` come from chunck3, where the PCA includes all
# 22 patient reference profiles (9 selected attractors and 13 candidates).
stopifnot(
  sum(prepared_scores$category == "candidate") == 13L,
  sum(prepared_scores$category == "wref") == 9L
)

biplot_out <- make_pca_biplot(
  pr                   = pr,
  scores_input         = prepared_scores,
  pcRange              = params$pcRange,
  arrow_scale          = params$arrow_scale,
  loading_scale_factor = 9.0,
  show_loadings        = params$show_loadings,
  loading_mode         = params$loading_mode,
  top_n                = params$top_n,
  criterion            = "sector_top_n",
  chem_name_map        = CHEMnamsKEGGCMPD,
  show_segments        = FALSE,
  show_all_candidates  = TRUE,   # ← the 13 non-attractor patients
  exp_flag             = "allHea2Closest",
  save_pdf             = params$save_pdf,
  save_png             = TRUE
)

biplot_out$plot
```

![](cl-microbiome-metabolomes-pca-biplot-v2_files/figure-commonmark/chunck4-1.png)

# Interpretation

Explain how the outputs should be read — computationally (what the
numbers mean) and biologically (what they imply for the CRC cohort).

<div id="refs" class="references csl-bib-body hanging-indent">

<div id="ref-argelaguet2018" class="csl-entry">

<span class="nocase">Argelaguet, Ricard et al.</span> 2018. “Multi-Omics
Factor Analysis.” *Molecular Systems Biology* 14 (8): e8124.

</div>

</div>

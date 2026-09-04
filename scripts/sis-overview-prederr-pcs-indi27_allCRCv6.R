## flowchart TD
##     RAW["Per-pair deconvolution results<br/>(.rda files on disk)"]
##     PAIRS["hea27_sweep_pairs<br/>(hea27 vs all 22 patients)"]
##     GLOBAL["indiStringPairs<br/>(32-pair global optimal matches)"]
## 
##     F1["load_vector_inclusive"]
##     LISTS["wref_list / what_list / wstart_list"]
## 
##     F2["wlist_to_wmat"]
##     WMAT["w-matrices<br/>(species x samples)"]
## 
##     F3["wmat_to_dvec_mat"]
##     DMAT["d-matrices<br/>(KEGG modules x samples)"]
## 
##     F4["clr_transform + prcomp"]
##     PRW["pr_w<br/>(microbiome PCA)"]
## 
##     F5["filter_by_variance + prcomp"]
##     PR["pr<br/>(metabolome PCA)"]
## 
##     F6["make_pca_biplot_microbiome"]
##     F7["make_pca_biplot (metabolome)"]
## 
##     OUT1["Microbiome PCA biplot"]
##     OUT2["Metabolome PCA biplot"]
## 
##     RAW --> F1
##     PAIRS --> F1
##     F1 --> LISTS
## 
##     LISTS --> F2
##     F2 --> WMAT
## 
##     WMAT --> F3
##     F3 --> DMAT
## 
##     WMAT --> F4
##     F4 --> PRW
## 
##     DMAT --> F5
##     F5 --> PR
## 
##     GLOBAL --> F6
##     PRW --> F6
##     F6 --> OUT1
## 
##     GLOBAL --> F7
##     PR --> F7
##     F7 --> OUT2
## 
##     classDef functionNode fill:#DBEAFE,stroke:#2563EB,stroke-width:2px,color:#111827
##     classDef objectNode fill:#F3F4F6,stroke:#6B7280,stroke-width:2px,color:#111827
## 
##     class F1,F2,F3,F4,F5,F6,F7 functionNode
##     class RAW,PAIRS,GLOBAL,LISTS,WMAT,DMAT,PRW,PR,OUT1,OUT2 objectNode

## ----setup, echo=TRUE, eval=TRUE----------------------------------------------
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
library(ggrepel)

# Resolve conflicts only after every package has been attached.
conflicts_prefer(base::`%*%`)
conflicts_prefer(stats::var)

# Base & Project paths
BASE_DIR     <- "/home/maria/deconvolve_github_persicomaria/FULL/codechuncks"
RDATA_DIR    <- file.path(BASE_DIR, "ReverseB_Smat_18Sept2025")

# Safely expand tilde for home directory
ROOT_PROJECT <- path.expand("~/deconvolve_github_persicomaria/testing_fullVignette_dcvltn_project")

DATA_DIR     <- file.path(ROOT_PROJECT, "data")
SRC_DIR      <- file.path(ROOT_PROJECT, "src")
FIG_DIR      <- file.path(ROOT_PROJECT, "figures")

# ── Source R Scripts ─────────────────────────────────────────────────────────
source(file.path(SRC_DIR, "helpers_pcabiplot.v4.R"))
source(file.path(SRC_DIR, "load_vector_inclusive.v9.R"))
source(file.path(SRC_DIR, "wVec2Mat_dVec2Mat.R"))
source(file.path(SRC_DIR, "make_pca_biplot_metabolome.v10.R"))              # metabolome biplot (updated colour palette)
source(file.path(SRC_DIR, "make_pca_biplot_microbiome.v8.R"))   # microbiome biplot (updated colour palette + global_selected_pairs)

# ── Load Data ─────────────────────────────────────────────────────────────
load(file.path(DATA_DIR, "newNAMS_updated_inv.rda"))
load(file.path(DATA_DIR, "CHEMnamsKEGGCMPD_inv_new.rda"))
load(file.path(DATA_DIR, "newSmatrix18Sept2025YesFilterForLowCurrencyMetabNoDupl.rda"))
load(file.path(DATA_DIR, "pred_err_matrix.rda"))

# The 32-pair GLOBAL optimal-matching table: for every hea, the one pat
# the deconvolution algorithm selected as its closest attractor. This is
# the reference used to decide which patient is a true attractor versus
# a non-attractor candidate, and must NOT be confused with the local
# sweep pairs below.
load(file.path(DATA_DIR, "indiStringPairs.rda"))
stopifnot(
  length(indiStringPairs) == 32,
  length(unique(sub("_pat.*", "", indiStringPairs))) == 32
)

# The LOCAL sweep for this showcase: hea27 tested against all 22
# patients (not just its one global match). Deliberately named
# differently from `indiStringPairs` so the two objects can never be
# silently swapped.
hea27_sweep_pairs <- paste0("hea27_", paste0("pat", 1:22))

Smat <- as.matrix(SMAT2025lowCurrencyMetabFilteredOut.nodupl)
dim(Smat)

# Objects needed by all downstream chunks.
wref_list <- load_vector_inclusive(
  "wref", hea27_sweep_pairs,
  cache_name = "wref_list", RDATA_DIR
)
what_list <- load_vector_inclusive(
  "what", hea27_sweep_pairs,
  cache_name = "what_list", RDATA_DIR
)
wstart_list <- load_vector_inclusive(
  "wstart", "hea27_pat1",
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


## ----chunck1, echo=TRUE, eval=TRUE--------------------------------------------
######################## DERIVE MATRIX OF WREF ######################################################
length(wref_list)

wmat_ref   <- wlist_to_wmat(wref_list,   Smat, "wref")
wmat_ref[1:5,1:5]

wmat_hat   <- wlist_to_wmat(what_list,   Smat, "what")

wmat_start   <- wlist_to_wmat(wstart_list,   Smat, "wstart")

dmat_ref   <- wmat_to_dvec_mat(Smat, wmat_ref)
dmat_ref[1:5,1:5]

dmat_hat   <- wmat_to_dvec_mat(Smat, wmat_hat)
dmat_hat[1:5,1:5]

dmat_start   <- wmat_to_dvec_mat(Smat, wmat_start)


## ----chunck2a, echo=TRUE, eval=TRUE-------------------------------------------
library(ggplot2)
library(dplyr)
library(ggrepel)
library(tidyr)

params <- list(
  show_loadings = TRUE,
  loading_mode  = "top_n",
  top_n         = 1L,
  criterion     = "quadrant_top_n",
  pcRange       = 1:2,
  arrow_scale   = 128L,
  var_threshold = 10L,
  save_pdf      = TRUE,
  exp_flag      = "wvectors"
)

# Stack horizontally (species in rows x samples in columns)
wvec_mat_features_x_samples <- cbind(wmat_ref, wmat_start, wmat_hat)

params$var_threshold <- 0.5

thresh <- if (!is.null(params$var_threshold)) params$var_threshold else 0
species_vars <- apply(wvec_mat_features_x_samples, 1, stats::var, na.rm = TRUE)
wvec_mat_filtered <- wvec_mat_features_x_samples[species_vars > thresh, ]
dim(wvec_mat_filtered)
message(sprintf("✔ wvec_mat_filtered ready: %d species × %d samples", 
                nrow(wvec_mat_filtered), ncol(wvec_mat_filtered)))

library(compositions) # or use the custom clr function below

# 1. Ensure matrix orientation: Samples as ROWS, Species as COLUMNS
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

var_exp_w <- round(100 * (pr_w$sdev^2 / sum(pr_w$sdev^2)), 1)
pc1_lab_w <- sprintf("PC1 (%.1f%%)", var_exp_w[1])
pc2_lab_w <- sprintf("PC2 (%.1f%%)", var_exp_w[2])


## ----chunck2b, echo=TRUE, eval=TRUE, fig.width=20, fig.height=18--------------
biplot_microbiome_out <- make_pca_biplot_microbiome(
  pr_w                   = pr_w,
  pcRange                = params$pcRange,
  top_n                  = 10,
  manual_taxa            = c("411470","349741"),  # Force-include R. gnavus, A. muciniphila
  bact_name_map          = newNAMS_updated,
  show_segments          = NULL,
  show_all_candidates    = TRUE,
  global_selected_pairs  = indiStringPairs,   # the 32-pair canonical optimal list
  exp_flag               = "indi27towardsAllPatients",
  save_pdf               = params$save_pdf,
  save_png               = TRUE,
  fig_dir                = FIG_DIR
)
biplot_microbiome_out$plot


## ----chunck3, echo=TRUE, eval=TRUE--------------------------------------------
dvec_mat_features_x_samples <- cbind(dmat_ref, dmat_start, dmat_hat)
dvec_mat_filtered <- filter_by_variance(dvec_mat_features_x_samples, threshold = params$var_threshold)

mat_for_pca <- t(dvec_mat_filtered)
pr <- prcomp(mat_for_pca, center = TRUE, scale. = TRUE)

scores_raw <- as.data.frame(pr$x) %>%
  tibble::rownames_to_column("sample")

#scores_wstart_what <- scores_raw %>%
#  dplyr::filter(grepl("^(wstart|what)__", sample)) %>%
#  dplyr::mutate(
#    category = sub("__.*", "", sample),
#    hea_pat  = sub(".*__", "", sample),
#    hea      = sub("_pat.*", "", hea_pat),
    # "what" always keeps the full hea_pat label (e.g. "hea27_pat9"): this
    # identifies the algorithm's predicted/estimated composition when
    # targeting that specific patient — distinct scientific content from
    # the gold "pat9" point (the real patient reference itself).
 #   label_clean = dplyr::case_when(
  #    category == "wstart" ~ hea,
  #    category == "what"   ~ hea_pat
  #  )
  #)


scores_wstart_what <- scores_raw %>%
  dplyr::filter(grepl("^(wstart|what)__", sample)) %>%
  dplyr::mutate(
    category = sub("__.*", "", sample),
    hea_pat  = sub(".*__", "", sample),
    hea      = sub("_pat.*", "", hea_pat),
    label_clean = dplyr::case_when(
      category == "wstart" ~ hea,
      category == "what"   ~ hea_pat        # ← must be hea_pat, e.g. "hea27_pat9"
    )
  )


scores_wref_all <- scores_raw %>%
  dplyr::filter(grepl("^wref__", sample)) %>%
  dplyr::mutate(
    hea_pat     = sub(".*__", "", sample),
    pat         = sub(".*_pat", "", sample),
    category    = dplyr::if_else(hea_pat %in% indiStringPairs, "wref", "candidate"),
    label_clean = paste0("pat", pat)
  )

prepared_scores <- dplyr::bind_rows(scores_wstart_what, scores_wref_all)

table(prepared_scores$category)
# expect: wstart = 1, what = 22, wref = 1, candidate = 21


## ----chunck4, echo=TRUE, eval=TRUE, fig.width=20, fig.height=18---------------
# how it has been solved:2002  
#rm -rf sis-overview-prederr-pcs-indi27_allCRCv4_cache
 #  rm -rf sis-overview-prederr-pcs-indi27_allCRCv4_files
 #  quarto render sis-overview-prederr-pcs-indi27_allCRCv4.qmd --cache-refresh
 #  ls -ltra
#  rsync -avuz sis-overview-prederr-pcs-indi27_allCRCv4* /home/maria/deconvolve_github_persicomaria/deconvolve_FULLvignette/docs/

# try this #| cache.extra: file.mtime(file.path(SRC_DIR, "make_pca_biplot_metabolome.v10.R"))

# `pr` and `prepared_scores` come from chunck3, where the PCA includes all
# 22 patient reference profiles for hea27 (1 selected attractor, 21 candidates).
stopifnot(
  sum(prepared_scores$category == "candidate") == 21L,
  sum(prepared_scores$category == "wref") == 1L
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
  chem_name_map        = CHEMnamsKEGGCMPD_new,
  show_segments        = FALSE,
  show_all_candidates  = TRUE,
  exp_flag             = "indi27towardsAllPatients",
  save_pdf             = params$save_pdf,
  save_png             = TRUE,
  fig_dir              = FIG_DIR
)
biplot_out$plot


## ----example-chunk, echo=TRUE, eval=FALSE-------------------------------------
# # Replace eval=FALSE with eval=TRUE once filled via fill_chunks.sh
# hea_id_sweep_pairs <- paste0("hea5_", paste0("pat", 1:22))
# # ... repeat the load / reshape / PCA / biplot steps above with
# # hea_id_sweep_pairs in place of hea27_sweep_pairs.


## -----------------------------------------------------------------------------
#| label: session-info
#| eval: true
sessionInfo()


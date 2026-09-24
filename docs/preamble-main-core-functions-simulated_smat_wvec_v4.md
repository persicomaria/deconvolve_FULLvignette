# microbiomeDeconvolution core functions showcases


- [Overview & Methodological
  Background](#overview--methodological-background)
- [Architecture & Module Dependency](#architecture--module-dependency)
- [Purpose](#purpose)
- [Workflow overview](#workflow-overview)
- [Inputs](#inputs)
- [Outputs](#outputs)
- [Assumptions](#assumptions)
- [Methodological decisions](#methodological-decisions)
- [Main functions](#main-functions)
- [Example](#example)
- [Interpretation](#interpretation)

# Overview & Methodological Background

This document provides complete documentation and testing workflows for
**`microbiomeDeconvolution core functions`**, an R framework for
estimating microbial community composition from metabolomic profiles
using constrained convex optimization.

Given a matrix of microbial metabolic signatures
$S \in \mathbb{R}^{m \times p}$ (where $m$ is the number of metabolic
features and $p$ is the number of taxa), a target metabolic profile
$d \in \mathbb{R}^m$ is modeled as:

$$d \approx S w \quad \text{subject to} \quad w \ge 0, \quad \sum_{j=1}^p w_j = 100$$

Legitimated names for microbial metabolic signatures are: microbial
programs,latent structure connecting metabolites to taxa….. To test the
core optimization algorithms under realistic microbial abundance
structures, ground-truth bacterial composition vectors ($w$) can be
simulated using a **two-component gamma-mixture distribution**:

$$u_j \sim \begin{cases} \Gamma(3, 10), & \text{with probability } 0.05, \\ \Gamma(1, 0.5), & \text{with probability } 0.95, \end{cases}$$

where the second parameter represents scale\[cite: 4\]. The unnormalized
vector $u$ is normalized to sum to $100\%$, modeling a realistic
community composed of a few high-abundance dominant taxa alongside a
long tail of low-abundance taxa\[cite: 4\].

------------------------------------------------------------------------

# Architecture & Module Dependency

The microbiomeDeconvolution pipeline relies on three core scripts:

1.  **`omp_saveDetails.R`**: R6-based implementation of Orthogonal
    Matching Pursuit (OMP) for feature dictionary pre-selection\[cite:
    1\].
2.  **`deconvoluteCORE.R`**: Low-level mathematical solver using `CVXR`
    for non-negative convex optimization\[cite: 3\].
3.  **`deconvoluteMAIN.R`**: High-level wrapper managing start/reference
    community alignments, extra taxa, and contribution matrix outputs
    ($C_{\text{Start}}, C_{\text{Hat}}, C_{\text{Ref}}$)\[cite: 2\].

# Purpose

> **Objective.** Describe the scientific objective of this workflow and
> the question it addresses within the deconvolution pipeline.

# Workflow overview

``` mermaid
flowchart TD
    Smat["S-matrix (Metabolites x Taxa)"]
    wRef["wRef (Ground Truth)"]
    wStart["wStart (Initial Composition)"]

    subgraph Core Pipeline
        MAIN["deconvoluteMAIN()"]
        CORE["deconvoluteCORE()"]
        OMP["omp() [R6 Class]"]
        CVX["CVXR Solver (OSQP)"]
    end

    Out["Results List (wHat, predErr, C_Hat, Subgroups)"]

    Smat --> MAIN
    wRef --> MAIN
    wStart --> MAIN
    MAIN --> CORE
    CORE -- ompCall = TRUE --> OMP
    CORE --> CVX
    CVX --> Out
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
library(conflicted)

library(pheatmap)
library(knitr)
library(CVXR)
library(R6)

# Resolve conflicts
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

# ── Source Core Deconvolution Framework Functions ───────────────────────────
source(file.path(SRC_DIR, "omp_saveDetails.R"))
source(file.path(SRC_DIR, "deconvoluteCOREv2.R"))
source(file.path(SRC_DIR, "deconvoluteMAINv3.R"))

# ── Source Helper R Scripts ──────────────────────────────────────────────────

# ── Load Data ────────────────────────────────────────────────────────────────
#load(file.path(DATA_DIR, "newNAMSnewNAMSinv.rda"))
#load(file.path(DATA_DIR, "CHEMnamsKEGGCMPDwithGlycansWithInv.rda"))
load(file.path(DATA_DIR, "newSmatrix18Sept2025YesFilterForLowCurrencyMetabNoDupl.rda"))
#load(file.path(DATA_DIR, "pred_err_matrix.rda"))

Smat <- as.matrix(SMAT2025lowCurrencyMetabFilteredOut.nodupl)

# Global optimal-matching table
load(file.path(DATA_DIR, "indiStringPairs.rda"))
stopifnot(
  length(indiStringPairs) == 32,
  length(unique(sub("_pat.*", "", indiStringPairs))) == 32
)
```

Strategy 1: Forward-Simulate $d_{\text{Ref}}$ directly from
$w_{\text{Ref}}$ (Exact Ground Truth Recovery Test). Instead of
generating $w_{\text{Start}}$ and $w_{\text{Ref}}$ as two completely
uncorrelated vectors, simulate a ground-truth composition vector
$w_{\text{Ref}}$ from the Gamma mixture, generate the target profile
$d_{\text{Ref}} = S_{\text{sim}} w_{\text{Ref}}$, and add a small
controlled Gaussian noise vector $\epsilon$.This guarantees that a
sparse, valid solution $\hat{w} \approx w_{\text{Ref}}$ exists within
the convex hull of $S_{\text{sim}}$.

``` r
# Sampling function for Gamma Mixture Distribution
sample_gamma_mixture <- function(taxa_names, p_dominant = 0.05) {
  p <- length(taxa_names)
  is_dominant <- rbinom(p, size = 1, prob = p_dominant)
  
  u <- numeric(p)
  n_dom <- sum(is_dominant == 1)
  n_low <- sum(is_dominant == 0)
  
  if (n_dom > 0) u[is_dominant == 1] <- rgamma(n_dom, shape = 3, scale = 10)
  if (n_low > 0) u[is_dominant == 0] <- rgamma(n_low, shape = 1, scale = 0.5)
  
  w <- (u / sum(u)) * 100
  names(w) <- taxa_names
  return(w)
}

set.seed(42)

# 1. Generate S-matrix (50 metabolites x 15 taxa)
n_rows <- 50
n_cols <- 15
Smat_sim <- matrix(
  sample(c(rep(0, round(n_rows * n_cols * 0.75)), rnorm(n_rows * n_cols * 0.25, mean = 20, sd = 5))),
  nrow = n_rows, ncol = n_cols
)
colnames(Smat_sim) <- paste0("Bacterium", seq_len(n_cols))
rownames(Smat_sim) <- paste0("Metabolite", seq_len(n_rows))
Smat_sim[1:5,1:5]
```

                Bacterium1 Bacterium2 Bacterium3 Bacterium4 Bacterium5
    Metabolite1          0    0.00000   18.57874   17.93066    0.00000
    Metabolite2          0   14.34131    0.00000    0.00000    0.00000
    Metabolite3          0    0.00000    0.00000    0.00000    0.00000
    Metabolite4          0   24.47783   17.28586    0.00000   17.84765
    Metabolite5          0    0.00000    0.00000    0.00000   14.64109

``` r
# 2. Sample ground truth wRef using the Gamma mixture model
sim_taxa <- colnames(Smat_sim)
wRef_sim <- sample_gamma_mixture(sim_taxa, p_dominant = 0.2)

# 3. Create a realistic wStart by perturbing wRef (simulating baseline observation)
# Perturb active taxa and add noise
wStart_sim <- wRef_sim + rnorm(length(wRef_sim), mean = 0, sd = 1)
wStart_sim[wStart_sim < 0] <- 0
wStart_sim <- (wStart_sim / sum(wStart_sim)) * 100

# 4. Run Deconvolution
res_sim <- deconvoluteMAIN(
  Smat = Smat_sim,
  wRef = wRef_sim,
  wStart = wStart_sim,
  ompCall = FALSE,
  solver = "ECOS",
  zero_threshold = 1e-3,
  renormalize = TRUE
)


names(res_sim)
```

     [1] "wRef"                "dRef"                "wHat"               
     [4] "wStart"              "shrd"                "case.spcfc"         
     [7] "ref.spcfc"           "xtrs"                "kHat"               
    [10] "dHat"                "dStart"              "predErr"            
    [13] "estErr"              "admissible_bacteria" "selected_bacteria"  
    [16] "solver_info"         "omp_info"            "C_Start"            
    [19] "C_Hat"               "C_Ref"               "xtrs_overlap"       
    [22] "xtrs_effective"      "subgroups"           "feature_weights"    

Strategy 2: Introduce Metabolic Block Structure (Co-Expression
Clustering)

``` r
# Create structured S-matrix with metabolic signatures
set.seed(42)
Smat_sim <- matrix(0, nrow = 50, ncol = 15)
colnames(Smat_sim) <- paste0("Bacterium", 1:15)
rownames(Smat_sim) <- paste0("Metabolite", 1:50)

# Taxa 1-5 produce Metabolites 1-15
Smat_sim[1:15, 1:5] <- matrix(rgamma(15 * 5, shape = 2, scale = 5), nrow = 15)

# Taxa 6-10 produce Metabolites 16-35
Smat_sim[16:35, 6:10] <- matrix(rgamma(20 * 5, shape = 2, scale = 5), nrow = 20)

# Taxa 11-15 produce Metabolites 36-50
Smat_sim[36:50, 11:15] <- matrix(rgamma(15 * 5, shape = 2, scale = 5), nrow = 15)
```

Now re run deconvolution on the new Smat_sim; adding simple block
structures to $S_{\text{sim}}$ makes the dictionary columns
distinguishable during optimization; then just visualize…

``` r
res_sim <- deconvoluteMAIN(
  Smat = Smat_sim,
  wRef = wRef_sim,
  wStart = wStart_sim,
  ompCall = FALSE,
  solver = "ECOS",#"OSQP",
  zero_threshold = 1e-5,
  renormalize = TRUE
)

names(res_sim)
```

     [1] "wRef"                "dRef"                "wHat"               
     [4] "wStart"              "shrd"                "case.spcfc"         
     [7] "ref.spcfc"           "xtrs"                "kHat"               
    [10] "dHat"                "dStart"              "predErr"            
    [13] "estErr"              "admissible_bacteria" "selected_bacteria"  
    [16] "solver_info"         "omp_info"            "C_Start"            
    [19] "C_Hat"               "C_Ref"               "xtrs_overlap"       
    [22] "xtrs_effective"      "subgroups"           "feature_weights"    

``` r
head(res_sim$wHat)
```

    Bacterium1 Bacterium2 Bacterium3 Bacterium4 Bacterium5 Bacterium6 
    0.52234564 0.08369821 0.59712525 0.64067890 2.51659310 0.66086944 

``` r
# Output summary metrics
cat("Synthetic Test Prediction Error (predErr):", res_sim$predErr, "\n")
```

    Synthetic Test Prediction Error (predErr): 0.00648624 

``` r
cat("Synthetic Test Estimation Error (estErr):  ", res_sim$estErr, "\n")
```

    Synthetic Test Estimation Error (estErr):   0.0134893 

``` r
# Format comparison matrix for heatmap
comp_sim <- cbind(
  `Start (wStart)`   = res_sim$wStart,
  `Estimated (wHat)` = res_sim$wHat,
  `Reference (wRef)` = res_sim$wRef
)

# Retain active taxa and sort by ground truth wRef
#comp_active <- comp_sim[rowSums(comp_sim) > 0, ]
#comp_active <- comp_active[order(comp_active[, "Reference (wRef)"], decreasing = TRUE), ]

pheatmap::pheatmap(
  comp_sim, #comp_active,
  color = colorRampPalette(c("#FFFFFF", "#FEE0D2", "#FC9272", "#DE2D26"))(100),
  cluster_rows = FALSE,
  cluster_cols = FALSE,
  display_numbers = TRUE,  # Shows exact percentages in cell boxes
  number_format = "%.1f",
  fontsize_number = 8,
  border_color = "grey90",
  main = "Synthetic Vignette: Ground Truth vs. Deconvoluted Composition"
)
```

![](preamble-main-core-functions-simulated_smat_wvec_v4_files/figure-commonmark/chunck2-1.png)

``` r
set.seed(42)

# 1. Generate S-matrix (50 metabolites x 15 taxa)
n_rows <- 50
n_cols <- 15
Smat_sim <- matrix(
  sample(c(rep(0, round(n_rows * n_cols * 0.75)), rnorm(n_rows * n_cols * 0.25, mean = 20, sd = 5))),
  nrow = n_rows, ncol = n_cols
)
colnames(Smat_sim) <- paste0("Bacterium", seq_len(n_cols))
rownames(Smat_sim) <- paste0("Metabolite", seq_len(n_rows))

# 2. Sample ground truth wRef using Gamma mixture
sim_taxa <- colnames(Smat_sim)
wRef_sim <- sample_gamma_mixture(sim_taxa, p_dominant = 0.2)

# 3. Forward-project dRef and add METABOLIC NOISE (Controlled Gaussian Noise)
dRef_exact <- as.numeric(Smat_sim %*% ((wRef_sim / sum(wRef_sim)) * 100))

# Noise magnitude factor (adjust 0.05 - 0.20 to tune how tough the deconvolution gets)
noise_factor <- 0.10  # 10% proportional noise
dRef_noisy <- dRef_exact + rnorm(length(dRef_exact), mean = 0, sd = noise_factor * mean(abs(dRef_exact)))
dRef_noisy[dRef_noisy < 0] <- 0

# 4. Perturb wStart (Compositional noise)
wStart_sim <- wRef_sim + rnorm(length(wRef_sim), mean = 0, sd = 3) # Increased sd for more start variation
wStart_sim[wStart_sim < 0] <- 0
wStart_sim <- (wStart_sim / sum(wStart_sim)) * 100

# 5. Execute Deconvolution
res_sim <- deconvoluteMAIN(
  Smat = Smat_sim,
  wRef = wRef_sim,
  wStart = wStart_sim,
  ompCall = FALSE,
  solver = "ECOS",
  zero_threshold = 1e-3,
  renormalize = TRUE
)

compVec_sim <- cbind(
  wStart = res_sim$wStart,
  wHat   = res_sim$wHat,
  wRef   = res_sim$wRef
)

pheatmap::pheatmap(
  compVec_sim,
  color = colorRampPalette(c("#FFFFFF", "#FEE0D2", "#FC9272", "#DE2D26"))(100),
  cluster_rows = FALSE,
  cluster_cols = FALSE,
  display_numbers = TRUE,  # Shows exact percentages in cell boxes
  number_format = "%.1f",
  fontsize_number = 8,
  border_color = "grey90",
 main = "Synthetic Community Reconstruction",
  
  # --- Save figure directly to FIG_DIR ---
  #filename = file.path(FIG_DIR, "synthetic_community_reconstruction.png"),
  #width = 7,    # Width in inches
  #height = 8    # Height in inches
)
```

![](preamble-main-core-functions-simulated_smat_wvec_v4_files/figure-commonmark/chunck3-1.png)

``` r
# Save the active plot to FIG_DIR
dev.copy(png, file.path(FIG_DIR, "synthetic_community_reconstruction.png"), width = 7, height = 8, units = "in", res = 300)
```

    png 
      3 

``` r
dev.off()
```

    png 
      2 

``` r
# User loads their data (any format)
load("../data/reordered.listOfDataFramesBoth.rda")
load("../data/newSmatrix18Sept2025YesFilterForLowCurrencyMetabNoDupl.rda")

#load(file.path(DATA_DIR, "newNAMS_updated_inv.rda"))
#load(file.path(DATA_DIR, "CHEMnamsKEGGCMPD_inv_new.rda"))

#load(file.path(DATA_DIR, "probiotics.10.rda"))
#load(file.path(DATA_DIR, "segata2019_16fusobact_total23.rda"))

source(file.path(SRC_DIR, "flexible_data_ingestion.R"))

## ----chunck4, echo=TRUE, eval=TRUE----------------------------------------------------------------------------------------------------------------------------------------------------------------
# User loads their data (any format)
load("../data/reordered.listOfDataFramesBoth.rda")
load("../data/newSmatrix18Sept2025YesFilterForLowCurrencyMetabNoDupl.rda")

# Single preparation step (handles pruning, rescaling, and pair generation)
cohort_data <- prepareCohortData(
  start_cohort  = reordered.listOfDataFramesH,
  target_cohort = reordered.listOfDataFramesCRC,
  smat          = SMAT2025lowCurrencyMetabFilteredOut.nodupl,
  exclude_taxa  = NULL,#c(tanoue8, tanoue10),
  start_prefix  = "hea",
  target_prefix = "pat"
)

# Run a single pair directly from the prepared object:
#pair_idx <- 1
#start_id <- cohort_data$pairs$Start[pair_idx]
#target_id <- cohort_data$pairs$Target[pair_idx]

#w_start <- cohort_data$W_start[, start_id]
#w_ref   <- cohort_data$W_target[, target_id]

#res <- deconvoluteMAIN(
#  Smat   = cohort_data$Smat,
#  wStart = w_start[w_start > 0],
#  wRef   = w_ref,
#  solver = "ECOS"
#)
```

Describe one representative use case. Non-executed code illustrating the
calling pattern:

``` r
library(conflicted)

library(pheatmap)
library(knitr)
library(CVXR)
library(R6)

# Resolve conflicts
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

# ── Source Core Deconvolution Framework Functions ───────────────────────────
source(file.path(SRC_DIR, "omp_saveDetails.R"))
source(file.path(SRC_DIR, "deconvoluteCOREv2.R"))
source(file.path(SRC_DIR, "deconvoluteMAINv3.R"))


# ── Load Data ────────────────────────────────────────────────────────────────
#load(file.path(DATA_DIR, "newNAMSnewNAMSinv.rda"))
#load(file.path(DATA_DIR, "CHEMnamsKEGGCMPDwithGlycansWithInv.rda"))
load(file.path(DATA_DIR, "newSmatrix18Sept2025YesFilterForLowCurrencyMetabNoDupl.rda"))
#load(file.path(DATA_DIR, "pred_err_matrix.rda"))

Smat <- as.matrix(SMAT2025lowCurrencyMetabFilteredOut.nodupl)
which(duplicated(colnames(Smat)))
```

    integer(0)

``` r
# Global optimal-matching table
#load(file.path(DATA_DIR, "indiStringPairs.rda"))
#stopifnot(
  #length(indiStringPairs) == 32,
  #length(unique(sub("_pat.*", "", indiStringPairs))) == 32
#)

load(file.path(DATA_DIR, "newNAMS_updated_inv.rda"))
load(file.path(DATA_DIR, "CHEMnamsKEGGCMPD_inv_new.rda"))

load(file.path(DATA_DIR, "probiotics.10.rda"))
load(file.path(DATA_DIR, "segata2019_16fusobact_total23.rda"))

#source(file.path(SRC_DIR, "flexible_data_ingestion.R"))

## ----chunck4, echo=TRUE, eval=TRUE----------------------------------------------------------------------------------------------------------------------------------------------------------------
# User loads their data (any format)
#load("../data/reordered.listOfDataFramesBoth.rda")
#load("../data/newSmatrix18Sept2025YesFilterForLowCurrencyMetabNoDupl.rda")

# Single preparation step (handles pruning, rescaling, and pair generation)
#cohort_data <- prepareCohortData(
#  start_cohort  = reordered.listOfDataFramesH,
#  target_cohort = reordered.listOfDataFramesCRC,
 # smat          = SMAT2025lowCurrencyMetabFilteredOut.nodupl,
 # exclude_taxa  = NULL,#c(tanoue8, tanoue10),
  #start_prefix  = "hea",
  #target_prefix = "pat"
#)

#str(cohort_data)


# Run a single pair directly from the prepared object:
pair_idx <- 1
start_id <- cohort_data$pairs$Start[pair_idx]
target_id <- cohort_data$pairs$Target[pair_idx]

w_start <- cohort_data$W_start[, start_id]
w_ref   <- cohort_data$W_target[, target_id]

extras.33 <- unique(c(extras_exp1_b_reverse, probiotics))

dim(cohort_data$Smat)
```

    [1] 4195  320

``` r
res <- deconvoluteMAIN(
  Smat   = cohort_data$Smat,
  wStart = w_start[w_start > 0],
  wRef   = w_ref,
  xtrs    = extras.33,
  solver = "ECOS"
)

str(res)
```

    List of 24
     $ wRef               : Named num [1:320] 0 0 0 0 0 0 0 0 0 0 ...
      ..- attr(*, "names")= chr [1:320] "1002367" "1006003" "1032069" "1033732" ...
     $ dRef               : Named num [1:4195] 59.6 3456.7 -92.6 16.7 -2489.4 ...
      ..- attr(*, "names")= chr [1:4195] "C00012" "C00014" "C00016" "C00018" ...
     $ wHat               : Named num [1:320] 0 0 0 0 0 0 0 0 0 0 ...
      ..- attr(*, "names")= chr [1:320] "1002367" "1006003" "1032069" "1033732" ...
     $ wStart             : Named num [1:320] 0 0 0 0.033 0 ...
      ..- attr(*, "names")= chr [1:320] "1002367" "1006003" "1032069" "1033732" ...
     $ shrd               : chr [1:31] "1203611" "1256908" "1349822" "264199" ...
     $ case.spcfc         : chr [1:42] "1033732" "1121101" "1125630" "1130798" ...
     $ ref.spcfc          : chr [1:33] "1130804" "1226323" "1295826" "1302863" ...
     $ xtrs               : chr [1:33] "1122984" "1123263" "1278306" "242619" ...
     $ kHat               : int 52
     $ dHat               : Named num [1:4195] 59.2 3460 -92.5 20.7 -2483.5 ...
      ..- attr(*, "names")= chr [1:4195] "C00012" "C00014" "C00016" "C00018" ...
     $ dStart             : Named num [1:4195] 157 4204 -234 178 -4009 ...
      ..- attr(*, "names")= chr [1:4195] "C00012" "C00014" "C00016" "C00018" ...
     $ predErr            : num 0.00562
     $ estErr             : num 0.0459
     $ admissible_bacteria: chr [1:106] "1033732" "1121101" "1125630" "1130798" ...
     $ selected_bacteria  : chr [1:106] "1033732" "1121101" "1125630" "1130798" ...
     $ solver_info        :List of 6
      ..$ value     : num 63.8
      ..$ status    : chr "optimal"
      ..$ solver    : chr "ECOS"
      ..$ solve_time: num 0.157
      ..$ setup_time: num 0.0102
      ..$ num_iters : int 15
     $ omp_info           :List of 4
      ..$ performed        : logi FALSE
      ..$ n_selected       : int 106
      ..$ selected_bacteria: chr [1:106] "1033732" "1121101" "1125630" "1130798" ...
      ..$ final_error      : num NA
     $ C_Start            : num [1:4195, 1:320] 0 0 0 0 0 0 0 0 0 0 ...
      ..- attr(*, "dimnames")=List of 2
      .. ..$ : chr [1:4195] "C00012" "C00014" "C00016" "C00018" ...
      .. ..$ : chr [1:320] "1002367" "1006003" "1032069" "1033732" ...
     $ C_Hat              : num [1:4195, 1:320] 0 0 0 0 0 0 0 0 0 0 ...
      ..- attr(*, "dimnames")=List of 2
      .. ..$ : chr [1:4195] "C00012" "C00014" "C00016" "C00018" ...
      .. ..$ : chr [1:320] "1002367" "1006003" "1032069" "1033732" ...
     $ C_Ref              : num [1:4195, 1:320] 0 0 0 0 0 0 0 0 0 0 ...
      ..- attr(*, "dimnames")=List of 2
      .. ..$ : chr [1:4195] "C00012" "C00014" "C00016" "C00018" ...
      .. ..$ : chr [1:320] "1002367" "1006003" "1032069" "1033732" ...
     $ xtrs_overlap       : chr(0) 
     $ xtrs_effective     : chr [1:33] "1122984" "1123263" "1278306" "242619" ...
     $ subgroups          : Named chr [1:243] "hat_shrd" "hat_shrd" "hat_shrd" "hat_shrd" ...
      ..- attr(*, "names")= chr [1:243] "1203611_hat" "1256908_hat" "1349822_hat" "264199_hat" ...
     $ feature_weights    : NULL

``` r
head(sort(res$wHat,decreasing = T))
```

       483216    411479    435590    657322    411460    702447 
    42.087406 19.327363 11.209936 10.726254  2.825736  1.821055 

``` r
#483216    411479    435590    657322    411460    702447 
#42.087406 19.327363 11.209936 10.726254  2.825736  1.821055 
```

``` r
# ==============================================================================
# Simple Directional Pairwise Test Script (hea* -> pat*)
# ==============================================================================

# Define sample IDs for Healthy and CRC groups
healthy_ids <- c("hea1","hea2")
crc_ids     <- c("pat1", "pat2")

# Generate strictly directed pair identifiers (heaX_patY)
pairs_list <- unlist(lapply(healthy_ids, function(h) {
  lapply(crc_ids, function(p) {
    paste0(h, "_", p)
  })
}))

# Output inspection:
print(pairs_list)
```

    [1] "hea1_pat1" "hea1_pat2" "hea2_pat1" "hea2_pat2"

``` r
# Expected Result:
# [1] "hea1_pat1" "hea1_pat2"
# ------------------------------------------------------------------------------
# Test Deconvolution Loop with lapply over generated pairs
# ------------------------------------------------------------------------------

# Using our cohort_data prepared object or rescaled matrices:
results_list <- lapply(pairs_list, function(pair) {
  
  # Split "hea1_pat1" into healthy (start) and CRC (ref)
  ids <- unlist(strsplit(pair, "_"))
  hea_id <- ids[1]  # "hea1"
  pat_id <- ids[2]  # "pat1" or "pat2"
  
  # Extract wStart and wRef from cohort_data
  w_start_full <- cohort_data$W_start[, hea_id]
  w_ref        <- cohort_data$W_target[, pat_id]
  
  # Non-zero species in starting community
  w_start <- w_start_full[w_start_full > 0]
  
  
  # Extract wStart and wRef from WvectorsCollectorDF_rescaled
  #w_start_full <- #WvectorsCollectorDF_rescaled[, hea_id]
  #w_ref        <- #WvectorsCollectorDF_rescaled[, pat_id]
  
  # Non-zero species in starting community
  #w_start <- w_start_full[w_start_full > 0]
  
  # Candidate extras list
  extras.33 <- unique(c(extras_exp1_b_reverse, probiotics))
  
  message(sprintf("Running pair: %s (Start: %s | Target: %s)", pair, hea_id, pat_id))
  
  # Execute deconvoluteMAIN
  res <- deconvoluteMAIN(
    Smat            = cohort_data$Smat,
    wRef            = w_ref,
    wStart          = w_start,
    xtrs            = extras.33,
    feature_weights = NULL,
    ompCall         = FALSE,
    solver          = "ECOS",
    zero_threshold  = 1e-5,
    renormalize     = TRUE
  )
  
  return(res)
})

# Assign names to output list
names(results_list) <- pairs_list
```

Dereve dcvltn results for all the cohort according to the experimental
design named ReverseB. Non-executed code illustrating the calling
pattern:

``` r
# ==============================================================================
# Directory Setup & Single-File Saving Deconvolution Loop
# ==============================================================================

# Define project root and data directory path
ROOT_PROJECT <- path.expand("~/deconvolve_github_persicomaria/testing_fullVignette_dcvltn_project")
DATA_DIR     <- file.path(ROOT_PROJECT, "data")

# Create target subfolder for output .rda files if it does not exist
out_dir <- file.path(DATA_DIR, "dcvltn_results_23Sept2026")
if (!dir.exists(out_dir)) {
  dir.create(out_dir, recursive = TRUE)
}

# Define sample IDs for Healthy and CRC groups (clean string concatenation)
healthy_ids <- paste0("hea", 1:32)
crc_ids     <- paste0("pat", 1:22)

# Generate strictly directed pair identifiers (heaX_patY)
pairs_list <- unlist(lapply(healthy_ids, function(h) {
  lapply(crc_ids, function(p) {
    paste0(h, "_", p)
  })
}))

# Output inspection (704 total directional pairs)
message(sprintf("Generated %d directional pairs for deconvolution.", length(pairs_list)))

# Candidate extras list
extras.33 <- unique(c(extras_exp1_b_reverse, probiotics))

# Execute deconvolution with individual file saving
results_list <- lapply(pairs_list, function(pair) {
  
  # Construct output file path: dcvltn_reverseB_heaX_patY.rda
  file_name <- paste0("dcvltn_reverseB_", pair, ".rda")
  file_path <- file.path(out_dir, file_name)
  
  # Check if pair result already exists on disk
  if (file.exists(file_path)) {
    message(sprintf("[SKIP] File already exists: %s", file_name))
    
    # Optionally load existing result to keep results_list populated
    load(file_path) # loads 'res'
    return(res)
  }
  
  # Split "hea1_pat1" into healthy (start) and CRC (ref)
  ids    <- unlist(strsplit(pair, "_"))
  hea_id <- ids[1]
  pat_id <- ids[2]
  
  # Extract wStart and wRef from cohort_data
  w_start_full <- cohort_data$W_start[, hea_id]
  w_ref        <- cohort_data$W_target[, pat_id]
  
  # Non-zero species in starting community
  w_start <- w_start_full[w_start_full > 0]
  
  message(sprintf("[RUN] Processing pair: %s (Start: %s | Target: %s)", pair, hea_id, pat_id))
  
  # Execute deconvoluteMAIN
  res <- deconvoluteMAIN(
    Smat            = cohort_data$Smat,
    wRef            = w_ref,
    wStart          = w_start,
    xtrs            = extras.33,
    feature_weights = NULL,
    ompCall         = FALSE,
    solver          = "ECOS",
    zero_threshold  = 1e-5,
    renormalize     = TRUE
  )
  
  # Save individual pair result to data subfolder
  save(res, file = file_path)
  
  return(res)
})

# Assign pair names to returned list
names(results_list) <- pairs_list
```

Describe one representative use case. Non-executed code illustrating the
calling pattern:

``` r
sessionInfo()
```

    R version 4.6.1 (2026-06-24)
    Platform: x86_64-pc-linux-gnu
    Running under: Ubuntu 24.04.5 LTS

    Matrix products: default
    BLAS:   /usr/lib/x86_64-linux-gnu/blas/libblas.so.3.12.0 
    LAPACK: /usr/lib/x86_64-linux-gnu/lapack/liblapack.so.3.12.0  LAPACK version 3.12.0

    locale:
     [1] LC_CTYPE=en_US.UTF-8       LC_NUMERIC=C              
     [3] LC_TIME=en_US.UTF-8        LC_COLLATE=en_US.UTF-8    
     [5] LC_MONETARY=en_US.UTF-8    LC_MESSAGES=en_US.UTF-8   
     [7] LC_PAPER=en_US.UTF-8       LC_NAME=C                 
     [9] LC_ADDRESS=C               LC_TELEPHONE=C            
    [11] LC_MEASUREMENT=en_US.UTF-8 LC_IDENTIFICATION=C       

    time zone: Europe/Prague
    tzcode source: system (glibc)

    attached base packages:
    [1] stats     graphics  grDevices utils     datasets  methods   base     

    other attached packages:
    [1] R6_2.6.1         CVXR_1.9.1       knitr_1.51       pheatmap_1.0.13 
    [5] conflicted_1.2.0

    loaded via a namespace (and not attached):
     [1] cli_3.6.6          ECOSolveR_0.6.1    rlang_1.3.0        xfun_0.60         
     [5] clarabel_0.11.2    otel_0.2.0         highs_1.14.0-2     scs_3.2.7         
     [9] S7_0.2.2           jsonlite_2.0.0     glue_1.8.1         backports_1.5.1   
    [13] htmltools_0.5.9    gmp_0.7-5.1        scales_1.4.0       rmarkdown_2.31    
    [17] grid_4.6.1         evaluate_1.0.5     fastmap_1.2.0      yaml_2.3.12       
    [21] lifecycle_1.0.5    memoise_2.0.1      compiler_4.6.1     codetools_0.2-20  
    [25] RColorBrewer_1.1-3 Rcpp_1.1.2         osqp_1.0.0         rstudioapi_0.19.0 
    [29] lattice_0.22-9     farver_2.1.2       digest_0.6.39      checkmate_2.3.4   
    [33] Matrix_1.7-6       tools_4.6.1        gtable_0.3.6       cachem_1.1.0      

# Interpretation

Explain how the outputs should be read — computationally (what the
numbers mean) and biologically (what they imply for the CRC cohort).

<div id="refs" class="references csl-bib-body hanging-indent">

<div id="ref-argelaguet2018" class="csl-entry">

<span class="nocase">Argelaguet, Ricard et al.</span> 2018. “Multi-Omics
Factor Analysis.” *Molecular Systems Biology* 14 (8): e8124.

</div>

</div>

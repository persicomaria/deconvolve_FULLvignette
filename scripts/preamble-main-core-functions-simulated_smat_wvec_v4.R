## flowchart TD
##     Smat["S-matrix (Metabolites x Taxa)"]
##     wRef["wRef (Ground Truth)"]
##     wStart["wStart (Initial Composition)"]
## 
##     subgraph Core Pipeline
##         MAIN["deconvoluteMAIN()"]
##         CORE["deconvoluteCORE()"]
##         OMP["omp() [R6 Class]"]
##         CVX["CVXR Solver (OSQP)"]
##     end
## 
##     Out["Results List (wHat, predErr, C_Hat, Subgroups)"]
## 
##     Smat --> MAIN
##     wRef --> MAIN
##     wStart --> MAIN
##     MAIN --> CORE
##     CORE -- ompCall = TRUE --> OMP
##     CORE --> CVX
##     CVX --> Out

## ----setup, echo=TRUE, eval=TRUE------------------------------------------------------------------------------------------------------------------------------------------------------------------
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



## ----chunck0, echo=TRUE, eval=TRUE----------------------------------------------------------------------------------------------------------------------------------------------------------------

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



## ----chunck1, echo=TRUE, eval=TRUE----------------------------------------------------------------------------------------------------------------------------------------------------------------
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


## ----chunck2, echo=TRUE, eval=TRUE----------------------------------------------------------------------------------------------------------------------------------------------------------------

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
head(res_sim$wHat)

# Output summary metrics
cat("Synthetic Test Prediction Error (predErr):", res_sim$predErr, "\n")
cat("Synthetic Test Estimation Error (estErr):  ", res_sim$estErr, "\n")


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


## ----chunck3, echo=TRUE, eval=TRUE----------------------------------------------------------------------------------------------------------------------------------------------------------------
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

# Save the active plot to FIG_DIR
dev.copy(png, file.path(FIG_DIR, "synthetic_community_reconstruction.png"), width = 7, height = 8, units = "in", res = 300)
dev.off()

## ----setupRealData, echo=TRUE, eval=TRUE-------------------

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

# Global optimal-matching table
load(file.path(DATA_DIR, "indiStringPairs.rda"))
stopifnot(
  length(indiStringPairs) == 32,
  length(unique(sub("_pat.*", "", indiStringPairs))) == 32
)

load(file.path(DATA_DIR, "newNAMS_updated_inv.rda"))
load(file.path(DATA_DIR, "CHEMnamsKEGGCMPD_inv_new.rda"))

load(file.path(DATA_DIR, "probiotics.10.rda"))
load(file.path(DATA_DIR, "segata2019_16fusobact_total23.rda"))

source(file.path(SRC_DIR, "flexible_data_ingestion.R"))

# ── Source Core Deconvolution Framework Functions ───────────────────────────
source(file.path(SRC_DIR, "omp_saveDetails.R"))
source(file.path(SRC_DIR, "deconvoluteCOREv2.R"))
source(file.path(SRC_DIR, "deconvoluteMAINv3.R"))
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

str(cohort_data)

# Run a single pair directly from the prepared object:
pair_idx <- 1
start_id <- cohort_data$pairs$Start[pair_idx]
target_id <- cohort_data$pairs$Target[pair_idx]

w_start <- cohort_data$W_start[, start_id]
w_ref   <- cohort_data$W_target[, target_id]

extras.33 <- unique(c(extras_exp1_b_reverse, probiotics))

res <- deconvoluteMAIN(
  Smat   = cohort_data$Smat,
  wStart = w_start[w_start > 0],
  wRef   = w_ref,
  xtrs    = extras.33,
  solver = "ECOS"
)

str(res)
head(sort(res$wHat,decreasing = T))
#483216    411479    435590    657322    411460    702447 
#42.087406 19.327363 11.209936 10.726254  2.825736  1.821055 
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
# Expected Result:
# [1] "hea1_pat1" "hea1_pat2"


# ------------------------------------------------------------------------------
# Test Deconvolution Loop with lapply over generated pairs
# ------------------------------------------------------------------------------
dim(Smat)
# Using our cohort_data prepared object or rescaled matrices:
results_list <- lapply(pairs_list, function(pair) {
  
  # Split "hea1_pat1" into healthy (start) and CRC (ref)
  ids <- unlist(strsplit(pair, "_"))
  hea_id <- ids[1]  # "hea1"
  pat_id <- ids[2]  # "pat1" or "pat2"
  
  # Extract wStart and wRef from WvectorsCollectorDF_rescaled
  w_start_full <- cohort_data$W_start[, hea_id] #WvectorsCollectorDF_rescaled[, hea_id]
  w_ref        <- cohort_data$W_target[, pat_id]#WvectorsCollectorDF_rescaled[, pat_id]
  
  # Non-zero species in starting community
  w_start <- w_start_full[w_start_full > 0]
  
  # Candidate extras list
  extras.33 <- unique(c(extras_exp1_b_reverse, probiotics))
  
  message(sprintf("Running pair: %s (Start: %s | Target: %s)", pair, hea_id, pat_id))
  
  # Execute deconvoluteMAIN
  res <- deconvoluteMAIN(
    Smat            = Smat,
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

save(results_list,file = "results_list_23Sept2026.rda")

names(res)

#[1] "wRef"                "dRef"                "wHat"                "wStart"              "shrd"                "case.spcfc"          "ref.spcfc"           "xtrs"               
#[9] "kHat"                "dHat"                "dStart"              "predErr"             "estErr"              "admissible_bacteria" "selected_bacteria"   "solver_info"        
#[17] "omp_info"            "C_Start"             "C_Hat"               "C_Ref"               "xtrs_overlap"        "xtrs_effective"      "subgroups"           "feature_weights"  

## ----chunck5, echo=TRUE, eval=TRUE----------------------------------------------------------------------------------------------------------------------------------------------------------------
sessionInfo()

#getwd()

#```{r deriveDCVLTNresultsAllCohort, echo=TRUE, eval=TRUE}

# Define sample IDs for Healthy and CRC groups
healthy_ids <- paste0("hea",1:32,sep="")#c("hea1","hea2")

crc_ids     <- paste0("pat",1:22,sep="")#c("pat1", "pat2")

# Generate strictly directed pair identifiers (heaX_patY)
pairs_list <- unlist(lapply(healthy_ids, function(h) {
  lapply(crc_ids, function(p) {
    paste0(h, "_", p)
  })
}))

# Output inspection:
print(pairs_list)

results_list <- lapply(pairs_list, function(pair) {
  
  # Split "hea1_pat1" into healthy (start) and CRC (ref)
  ids <- unlist(strsplit(pair, "_"))
  hea_id <- ids[1]  # "hea1"
  pat_id <- ids[2]  # "pat1" or "pat2"
  
  # Extract wStart and wRef from WvectorsCollectorDF_rescaled
  w_start_full <- cohort_data$W_start[, hea_id] #WvectorsCollectorDF_rescaled[, hea_id]
  w_ref        <- cohort_data$W_target[, pat_id]#WvectorsCollectorDF_rescaled[, pat_id]
  
  # Non-zero species in starting community
  w_start <- w_start_full[w_start_full > 0]
  
  # Candidate extras list
  extras.33 <- unique(c(extras_exp1_b_reverse, probiotics))
  
  message(sprintf("Running pair: %s (Start: %s | Target: %s)", pair, hea_id, pat_id))
  
  # Execute deconvoluteMAIN
  res <- deconvoluteMAIN(
    Smat            = Smat,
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

save(results_list,file = "results_list_23Sept2026.rda")


#```




## flowchart TD
##     %% -----------------------------
##     %% Inputs
##     %% -----------------------------
##     RAW["Raw per-patient<br/>trajectory files<br/>(RAW_FOLDER)"]
##     %% -----------------------------
##     %% Load & classify
##     %% -----------------------------
##     F1["load_trajectory_<br/>folder"]
##     CR["combined_raw"]
##     F2["classify_trajectory_<br/>status"]
##     CB["combined<br/>(+ delta, status, taxon)"]
##     %% -----------------------------
##     %% Wide matrices
##     %% -----------------------------
##     F3["long_to_matrix"]
##     WW["wHat_wide"]
##     DW["delta_wide"]
##     %% -----------------------------
##     %% Active-taxa filtering
##     %% -----------------------------
##     F4["filter_active_taxa"]
##     AT["ACTIVE_TAXA"]
##     F4B["cap_top_n_taxa<br/>(optional, TOP_N_TAXA)"]
##     %% -----------------------------
##     %% Annotations
##     %% -----------------------------
##     F5["compute_subgroup_<br/>lookup"]
##     SG["sg_lookup"]
##     F6["make_row_<br/>annotation"]
##     RA["row annotations<br/>(A · B · C)"]
##     F7["build_status_<br/>count_matrix"]
##     SMC["sm_C"]
##     F8["make_status_<br/>annotation"]
##     SCA["status_col_anno"]
##     %% -----------------------------
##     %% Heatmap construction
##     %% -----------------------------
##     F9["build_abundance_<br/>heatmap"]
##     F10["build_delta_<br/>heatmap"]
##     F11["build_status_count_<br/>heatmap"]
##     HTA["Heatmap A<br/>wHat abundance"]
##     HTB["Heatmap B<br/>delta wHat-wStart"]
##     HTC["Heatmap C<br/>status counts"]
##     %% -----------------------------
##     %% CSV export & LaTeX summary
##     %% -----------------------------
##     EXP["trajHM_A/B/C.csv<br/>(DATA_DIR)"]
##     F12["export_latex_table<br/>(Chunk 5)"]
##     TEX["LaTeX table<br/>fragments (.tex)"]
##     CSVFULL["Integrated_<br/>Metagenomic_<br/>Analysis_Full.csv"]
## 
##     %% Load & classify
##     RAW --> F1 --> CR
##     CR --> F2 --> CB
## 
##     %% Wide matrices
##     CB --> F3
##     F3 --> WW
##     F3 --> DW
## 
##     %% Active-taxa filtering
##     CB --> F4 --> AT
##     AT --> F4B
##     F4B -.-> WW
##     F4B -.-> DW
##     AT -.-> WW
##     AT -.-> DW
## 
##     %% Annotations
##     CB --> F5 --> SG
##     SG --> F6 --> RA
##     CB --> F7 --> SMC
##     SMC --> F8 --> SCA
## 
##     %% Heatmap construction
##     WW --> F9
##     RA --> F9 --> HTA
##     DW --> F10
##     RA --> F10 --> HTB
##     SMC --> F11
##     SCA --> F11
##     RA --> F11 --> HTC
## 
##     %% Export & Chunk 5 summary
##     WW --> EXP
##     DW --> EXP
##     SMC --> EXP
##     EXP --> F12
##     F12 --> TEX
##     F12 --> CSVFULL
## 
##     %% Styling
##     classDef functionNode fill:#DBEAFE,stroke:#2563EB,stroke-width:2px,color:#111827
##     classDef objectNode fill:#F3F4F6,stroke:#6B7280,stroke-width:2px,color:#111827
##     classDef optionalNode fill:#FEF3C7,stroke:#D97706,stroke-width:2px,color:#111827
##     class F1,F2,F3,F4,F5,F6,F7,F8,F9,F10,F11,F12 functionNode
##     class RAW,CR,CB,WW,DW,AT,SG,RA,SMC,SCA,HTA,HTB,HTC,EXP,TEX,CSVFULL objectNode
##     class F4B optionalNode

## ----chunk0_setup, echo=FALSE, message=FALSE, warning=FALSE-------------------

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

# ── 1. Paths outside the repo ───────────────────────────────────────────────
BASE_DIR   <- "/home/maria/deconvolve_github_persicomaria/FULL/codechuncks"
RDATA_DIR  <- file.path(BASE_DIR, "ReverseB_Smat_18Sept2025")

# ── 2. Paths inside the repo ────────────────────────────────────────────────
ROOT_PROJECT <- "~/deconvolve_github_persicomaria/testing_fullVignette_dcvltn_project"
DATA_DIR     <- file.path(ROOT_PROJECT, "data")
SRC_DIR      <- file.path(ROOT_PROJECT, "src")
FIG_DIR      <- file.path(ROOT_PROJECT, "figures")
RAW_FOLDER   <- file.path(ROOT_PROJECT, "data/raw_trajHM")
CLR_FOLDER   <- file.path(ROOT_PROJECT, "data/clr_trajHM")

# ── 2b. Source helper functions from SRC_DIR ────────────────────────────────
source(file.path(SRC_DIR, "make_taxon_labels.R"))
source(file.path(SRC_DIR, "long_to_matrix.R"))
source(file.path(SRC_DIR, "load_trajectory_folder.R"))
source(file.path(SRC_DIR, "classify_trajectory_status.R"))
source(file.path(SRC_DIR, "filter_active_taxa.R"))
source(file.path(SRC_DIR, "build_subgroup_annotation.R"))
source(file.path(SRC_DIR, "build_status_count_matrix.R"))
source(file.path(SRC_DIR, "make_status_annotation.R"))
source(file.path(SRC_DIR, "build_trajectory_heatmaps.R"))

# ── Load Data ─────────────────────────────────────────────────────────────
load(file.path(DATA_DIR, "newNAMS_updated_inv.rda"))
load(file.path(DATA_DIR, "CHEMnamsKEGGCMPD_inv_new.rda"))




## ----chunck1, echo=FALSE, eval=FALSE, output=FALSE----------------------------
# # =============================================================================
# # chunck1 — Data preparation for trajectory heatmap
# # Depends on: chunk0_setup.R (here, conflicted, libraries, path constants)
# # Produces:
# #   RAW_FOLDER/  relAbu_distanceSummary_allPairs_<id>.csv  (one per patient pair)
# #   CLR_FOLDER/  clr_transformed_zerosRplcmnt_<id>.csv     (one per patient pair)
# #   singleIndiList2compositionsHM.rda                      (project root)
# #   trajectory_heatmaps.pdf                                (project root)
# # =============================================================================
# 
# # FIX 1: setwd() removed entirely — here() anchors all paths from chunk0_setup
# 
# # FIX 2: indiStringPairs — the load() was commented out; made explicit
# #load(file.path(DATA_DIR, "indiStringPairs.rda"))
# 
# # FIX 3: absolute /home/maria/ paths replaced with here()-based constants
# #fileNameList_result <- setNames(
# #  file.path(RDATA_DIR,
# #            paste0("dcvltn_WvecRescaled_Smat18Sept2025_", indiStringPairs, ".rda")),
# #  indiStringPairs
# #)
# 
# #fileNameList_result2 <- setNames(
# #  file.path(RDATA_DIR,
# #            paste0("proc_res_WvecRescaled_ReverseB_smat18Sept2025_",
# #                   indiStringPairs, ".rda")),
# #  indiStringPairs
# #)
# 
# # FIX 3 cont.: ~/... load() calls replaced
# #load(file.path(DATA_DIR, "newNAMSnewNAMSinv.rda"))
# #load(file.path(DATA_DIR, "CHEMnamsKEGGCMPDwithGlycansWithInv.rda"))
# 
# # FIX 3 cont.: absolute source() replaced
# #source(file.path(SRC_DIR, "derive_wVecHeatmap_withModulatedBacteria.R"))
# 
# # =============================================================================
# # STEP 0.A — Build per-individual raw trajectory CSVs
# # =============================================================================
# # FIX 4: RAW_FOLDER already defined in chunk0_setup with here(); create it now
# #dir.create(RAW_FOLDER, showWarnings = FALSE, recursive = TRUE)
# 
# #all_modulated_bacteria <- list()
# #all_heatmap_data       <- list()
# #all_top_bacteria       <- list()
# 
# #elements <- names(fileNameList_result)
# 
# #for (ele in elements) {
# 
# #  cat("\n========================================\n")
# #  cat("Processing:", ele, "\n")
# #  cat("========================================\n")
# 
#   #fpath <- fileNameList_result[ele]
#   #load(fpath)
# 
#   #output <- derive_wVecHeatmap_withModulatedBacteria(
#   #  result       = result,
#   #  element_name = ele,
#   #  newNAMS      = newNAMS,
#   #  threshold    = 3.5,
#   #  output_pdf   = TRUE,
#   #  export_distance_table = TRUE,
#   #  output_dir    = paste0(RAW_FOLDER, "/"),   # FIX 4: was "./rawdata_CohortLevel_..."
#   #  top_n        = 3
#   #)
# 
#   #all_modulated_bacteria[[ele]] <- output$modulated_bacteria
#   #all_heatmap_data[[ele]]       <- output$heatmap_data
#   #all_top_bacteria[[ele]]       <- output$top_bacteria
# 
#   #cat("Found", output$n_modulated, "modulated bacteria\n")
# #}
# 
# # =============================================================================
# # STEP 0.B — CLR transformation of raw trajectory CSVs
# # =============================================================================
# # FIX 4 cont.: input_folder / output_folder replaced with here()-rooted constants
# #dir.create(CLR_FOLDER, showWarnings = FALSE, recursive = TRUE)
# 
# #files <- list.files(
# #  path       = RAW_FOLDER,
# #  pattern    = "relAbu_distanceSummary_allPairs_.*\\.csv",
# #  full.names = TRUE
# #)
# 
# # Build global bacteria set
# #all_bacteria <- c()
# #for (f in files) {
# #  df           <- read.csv(f, stringsAsFactors = FALSE)
# #  all_bacteria <- union(all_bacteria, df$bacteria)
# #}
# #all_bacteria <- sort(all_bacteria)
# #cat("Total bacteria across cohort:", length(all_bacteria), "\n")
# 
# # Cohort-level pseudocount
# #all_nonzero_vals <- c()
# #for (f in files) {
# #  df       <- read.csv(f, stringsAsFactors = FALSE)
# #  obs_vals <- c(df$wStart, df$wRef)
# #  obs_vals <- obs_vals[obs_vals > 0]
# #  all_nonzero_vals <- c(all_nonzero_vals, obs_vals)
# #}
# #cohort_min  <- min(all_nonzero_vals)
# #pseudocount <- min(cohort_min / 10, 1e-6)
# #cat("Cohort minimum non-zero value:", cohort_min, "\n")
# #cat("Pseudocount used for zero replacement:", pseudocount, "\n")
# 
# # ── Helper functions ─────────────────────────────────────────────────────────
# #aitchison_distance <- function(clr1, clr2) sqrt(sum((clr1 - clr2)^2))
# 
# #safe_transform <- function(comp_vector, comp_name = "unknown", pc = pseudocount) {
# #  comp_vector[comp_vector < 0] <- 0
# #  if (sum(comp_vector) == 0) {
# #    cat("    Warning:", comp_name, "is all zeros, using uniform distribution\n")
# #    comp_vector <- rep(1, length(comp_vector))
# #  }
#  # comp_vector[comp_vector == 0] <- pc
# #  comp_closed <- comp_vector / sum(comp_vector)
# #  if (any(comp_closed <= 0)) stop(paste("Cannot proceed with log transformation:", comp_name))
# #  log_comp <- log(comp_closed)
# #  if (any(is.nan(log_comp)) || any(is.infinite(log_comp)))
# #    stop(paste("Log transformation failed:", comp_name))
# #  clr_comp <- log_comp - mean(log_comp)
# #  as.vector(clr_comp)
# #}
# 
# #safe_transform_estimated <- function(comp_vector, comp_name = "wHat", pc = pseudocount) {
# #  comp_vector[comp_vector < 0] <- 0
# #  if (sum(comp_vector) == 0) {
# #    cat("    Warning:", comp_name, "is all zeros, using uniform distribution\n")
# #    comp_vector <- rep(1, length(comp_vector))
# #  }
# #  comp_vector[comp_vector < pc] <- pc
# #  comp_closed <- comp_vector / sum(comp_vector)
# #  if (any(comp_closed <= 0)) stop(paste("Cannot proceed with log transformation:", comp_name))
# #  log_comp <- log(comp_closed)
# #  if (any(is.nan(log_comp)) || any(is.infinite(log_comp)))
# #    stop(paste("Log transformation failed:", comp_name))
# #  clr_comp <- log_comp - mean(log_comp)
# #  as.vector(clr_comp)
# #}
# 
# #process_individual <- function(file_path, bacteria_universe, pc = pseudocount) {
# #  df <- read.csv(file_path, stringsAsFactors = FALSE)
# #  individual_id <- gsub(
# #    "relAbu_distanceSummary_allPairs_|\\.csv", "",
# #    basename(file_path)
# #  )
# #  wStart <- rep(0, length(bacteria_universe)); names(wStart) <- bacteria_universe
# #  wHat   <- rep(0, length(bacteria_universe)); names(wHat)   <- bacteria_universe
# #  wRef   <- rep(0, length(bacteria_universe)); names(wRef)   <- bacteria_universe
# 
#  # match_idx        <- match(df$bacteria, bacteria_universe)
# #  wStart[match_idx] <- df$wStart
# #  wHat[match_idx]   <- df$wHat
# #  wRef[match_idx]   <- df$wRef
# 
# #  wStart_clr <- safe_transform(wStart,          "wStart", pc)
# #  wRef_clr   <- safe_transform(wRef,            "wRef",   pc)
# #  wHat_clr   <- safe_transform_estimated(wHat,  "wHat",   pc)
# 
# #  dist_wHat_wStart <- aitchison_distance(wHat_clr, wStart_clr)
# #  dist_wHat_wRef   <- aitchison_distance(wHat_clr, wRef_clr)
# #  dist_wRef_wStart <- aitchison_distance(wRef_clr, wStart_clr)
# 
# #  E_micro   <- 1 - (dist_wHat_wRef   / dist_wRef_wStart)
# #  eta_micro <-      dist_wRef_wStart  / dist_wHat_wStart
# #  if (!is.finite(E_micro))   E_micro   <- NA
# #  if (!is.finite(eta_micro)) eta_micro <- NA
# 
#   #feature_names <- c(paste0("Start_", bacteria_universe),
#   #                   paste0("Hat_",   bacteria_universe),
#   #                   paste0("Ref_",   bacteria_universe))
#   #final_vector  <- c(wStart_clr, wHat_clr, wRef_clr)
# 
#   #output_df <- data.frame(
#   #  individual                 = individual_id,
#   #  E_micro                    = E_micro,
#   #  eta_micro                  = eta_micro,
#    # aitchison_dist_wHat_wStart = dist_wHat_wStart,
#   #  aitchison_dist_wHat_wRef   = dist_wHat_wRef,
#   #  aitchison_dist_wRef_wStart = dist_wRef_wStart,
#   #  t(final_vector)
#   #)
#   #colnames(output_df)[-(1:6)] <- feature_names
#   #output_df
# #}
# 
# # Process all individuals
# #for (f in files) {
# #  cat("Processing:", f, "\n")
# #  individual_id <- gsub(
# #    "relAbu_distanceSummary_allPairs_|\\.csv", "",
# #    basename(f)
# #  )
# #  processed_df <- process_individual(f, all_bacteria)
# #  output_file  <- file.path(
# #    CLR_FOLDER,
# #    paste0("clr_transformed_zerosRplcmnt_", individual_id, ".csv")
# #  )
#  # write.csv(processed_df, output_file, row.names = FALSE)
# #  cat("  → Saved:", output_file, "\n")
# #  cat("     E_micro   (effectiveness):", round(processed_df$E_micro,   4), "\n")
# #  cat("     eta_micro (efficiency)    :", round(processed_df$eta_micro, 4), "\n")
# #}
# #cat("\nAll files processed successfully!\n")
# 


## ----chunck2, echo=FALSE, eval=TRUE, fig.width=12, fig.height=14, output=TRUE, cache.extra=tools::md5sum(list.files(RAW_FOLDER, full.names=TRUE, recursive=TRUE))----
# cache.extra: with global cache=TRUE (see YAML), knitr only invalidates this
# chunk's cache when the CHUNK CODE TEXT changes -- it does NOT look at the
# contents of RAW_FOLDER on disk. Hashing every file in RAW_FOLDER here forces
# a cache refresh whenever the raw trajectory CSVs themselves change, even if
# this chunk's code stays identical, so htA/htB/htC and trajHM_A/B/C.csv never
# silently go stale.
# capped
TOP_N_TAXA    <- 50
TOP_N_RANK_BY <- "total_abundance"
## ============================================================================
##  chunk_trajectory_heatmapsABC.v2.R                               [WRAPPER]
## ============================================================================

library(data.table)
library(dplyr)
library(stringr)
library(ComplexHeatmap)
library(circlize)
library(grid)

## ---- 1. Inherit paths and configure options ---------------------------------
stopifnot(exists("RAW_FOLDER"), exists("ROOT_PROJECT"))

#FIGS_DIR <- file.path(ROOT_PROJECT, "figures", "trajectory_heatmaps")
#if (!dir.exists(FIGS_DIR)) dir.create(FIGS_DIR, recursive = TRUE, showWarnings = FALSE)

DATETIME_TAG <- format(Sys.time(), "%d%b%Y%H%M%S")
EPSILON      <- 1e-9   

## Primary prevalence & abundance filter controls (overridable before source()-ing)
if (!exists("PREVALENCE_MIN_TRAJ"))  PREVALENCE_MIN_TRAJ  <- 3
if (!exists("PREVALENCE_THRESHOLD")) PREVALENCE_THRESHOLD <- 1e-6
if (!exists("ABUNDANCE_MIN_TOTAL"))  ABUNDANCE_MIN_TOTAL  <- 1e-4
if (!exists("ABUNDANCE_AGG"))        ABUNDANCE_AGG        <- "sum"

## Second-stage cap options (Set TOP_N_TAXA <- NULL for full heatmap)
if (!exists("TOP_N_TAXA", inherits = FALSE)) TOP_N_TAXA <- NULL
if (!exists("TOP_N_RANK_BY"))                 TOP_N_RANK_BY <- "abs_delta"

# Print user-selected configuration to console
if (is.null(TOP_N_TAXA)) {
  message("▶ Heatmap Mode: FULL (showing all taxa passing prevalence & abundance filters)")
} else {
  message("▶ Heatmap Mode: CAPPED (Top ", TOP_N_TAXA, " taxa ranked by ", TOP_N_RANK_BY, ")")
}

## ---- 2. Load and classify trajectories --------------------------------------
if (!exists("combined_raw")) {
  combined_raw <- load_trajectory_folder(RAW_FOLDER)
}

combined <- classify_trajectory_status(combined_raw, epsilon = EPSILON)

## ---- 3. Wide matrices construction -----------------------------------------
wHat_wide <- long_to_matrix(
  combined[, c("taxon", "trajectory", "wHat")],
  "taxon", "trajectory", "wHat", fill = 0
)

delta_wide <- long_to_matrix(
  combined[, c("taxon", "trajectory", "delta")],
  "taxon", "trajectory", "delta", fill = 0
)

## ---- 4. Apply filtering & optional capping ----------------------------------
ACTIVE_TAXA <- filter_active_taxa(
  combined,
  prevalence_min_traj  = PREVALENCE_MIN_TRAJ,
  prevalence_threshold = PREVALENCE_THRESHOLD,
  abundance_min_total  = ABUNDANCE_MIN_TOTAL,
  abundance_agg        = ABUNDANCE_AGG
)

# Call cap_top_n_taxa ONLY if TOP_N_TAXA is explicitly specified
if (!is.null(TOP_N_TAXA)) {
  ACTIVE_TAXA <- cap_top_n_taxa(
    combined    = combined,
    active_taxa = ACTIVE_TAXA,
    top_n       = TOP_N_TAXA,
    rank_by     = TOP_N_RANK_BY
  )
}

# Align wide matrices with ACTIVE_TAXA while maintaining rank order
wHat_wide  <- wHat_wide[intersect(ACTIVE_TAXA, rownames(wHat_wide)), , drop = FALSE]
delta_wide <- delta_wide[intersect(ACTIVE_TAXA, rownames(delta_wide)), , drop = FALSE]

# Belt-and-braces: drop zero rows
wHat_wide  <- wHat_wide[rowSums(abs(wHat_wide)) > EPSILON, , drop = FALSE]
delta_wide <- delta_wide[rowSums(abs(delta_wide)) > EPSILON, , drop = FALSE]

message("Heatmap A final rows: ", nrow(wHat_wide))
message("Heatmap B final rows: ", nrow(delta_wide))

## ---- 5. Count matrix for Heatmap C ------------------------------------------
n_traj <- length(unique(combined$trajectory))
sm_C   <- build_status_count_matrix(combined,
                                    statuses = c("increased", "decreased",
                                                 "extra", "removed"))

## ---- 5b. Export matrices consumed by the Chunk 5 LaTeX summary table -------
## NOTE: previously these three write.csv() calls lived, commented out, at the
## bottom of build_status_count_heatmap() in ../src/build_trajectory_heatmaps.R
## and used bare filenames (e.g. "trajHM_A.csv") with no path — which meant
## they would land wherever the R session's working directory happened to be
## at render time (often ROOT_PROJECT/docs), NOT in DATA_DIR. A plotting
## function is also the wrong place for a data-export side effect. The export
## is done here instead, right after the matrices are finalised, explicitly
## rooted at DATA_DIR. The three files are consumed downstream by
## deriveLatexSummaryTable_compositionalShiftAnalysis.R (Chunk 5).
if (!dir.exists(DATA_DIR)) dir.create(DATA_DIR, recursive = TRUE, showWarnings = FALSE)

write.csv(wHat_wide,  file = file.path(DATA_DIR, "trajHM_A.csv"), row.names = TRUE)
write.csv(delta_wide, file = file.path(DATA_DIR, "trajHM_B.csv"), row.names = TRUE)
write.csv(sm_C,       file = file.path(DATA_DIR, "trajHM_C.csv"), row.names = TRUE)

message("Exported trajHM_A/B/C.csv to: ", DATA_DIR)

## ---- 6. Annotations and Heatmap Generation ----------------------------------
sg_lookup <- compute_subgroup_lookup(combined)

htA <- build_abundance_heatmap(wHat_wide,  make_row_annotation(rownames(wHat_wide),  sg_lookup))
htB <- build_delta_heatmap(delta_wide,     make_row_annotation(rownames(delta_wide), sg_lookup))
htC <- build_status_count_heatmap(sm_C,    make_row_annotation(rownames(sm_C),       sg_lookup),
                                  n_traj = n_traj)

## ---- 7. Dynamic Filenames and High-Res PNG Export ---------------------------
PAGE_W   <- 8
page_h_A <- max(4, nrow(wHat_wide)  * 0.18 + 3)
page_h_B <- max(4, nrow(delta_wide) * 0.18 + 3)
page_h_C <- max(5, nrow(sm_C)       * 0.18 + 2)

if (is.null(TOP_N_TAXA)) {
  fn1 <- paste0("trajectory_heatmapA_abundance_FULL_", DATETIME_TAG, ".png")
  fn2 <- paste0("trajectory_heatmapB_delta_FULL_", DATETIME_TAG, ".png")
} else {
  cap_tag <- paste0("Top", TOP_N_TAXA, "_", TOP_N_RANK_BY, "_")
  fn1 <- paste0("trajectory_heatmapA_abundance_", cap_tag, DATETIME_TAG, ".png")
  fn2 <- paste0("trajectory_heatmapB_delta_", cap_tag, DATETIME_TAG, ".png")
}

#png_A <- file.path(FIGS_DIR, fn1)
#png(png_A, width = PAGE_W, height = page_h_A, units = "in", res = 300)
draw(htA, heatmap_legend_side = "right", annotation_legend_side = "right")
#dev.off()

#png_B <- file.path(FIGS_DIR, fn2)
#png(png_B, width = PAGE_W, height = page_h_B, units = "in", res = 300)
draw(htB, heatmap_legend_side = "right", annotation_legend_side = "right")
#dev.off()

#png_C <- file.path(FIGS_DIR, paste0("trajectory_heatmapC_statuscounts_", DATETIME_TAG, ".png"))
#png(png_C, width = PAGE_W, height = page_h_C, units = "in", res = 300)

#dev.off()



## ----chunck4, echo=FALSE, eval=TRUE, fig.width=10, fig.height=24,output=TRUE----
draw(htC, heatmap_legend_side = "right", annotation_legend_side = "right")


## ----chunck5, echo=FALSE, eval=TRUE, output=TRUE, cache.extra=tools::md5sum(file.path(DATA_DIR, c("trajHM_A.csv","trajHM_B.csv","trajHM_C.csv")))----
# cache.extra: same rationale as chunck2 -- hashes the three trajHM_A/B/C.csv
# exports so this chunk's cache invalidates whenever chunck2 rewrites them,
# even though chunck5's own code text hasn't changed.
# =============================================================================
# chunck5 — LaTeX summary-table derivation for the manuscript
# Source: deriveLatexSummaryTable_compositionalShiftAnalysis.R
# Depends on: chunck2 (DATA_DIR, n_traj) and the trajHM_A/B/C.csv files
#             exported in chunck2, step 6b.
# Produces:
#   DATA_DIR/Integrated_Metagenomic_Analysis_Full.csv   (full species-level table)
#   DATA_DIR/tables_latex/<name>.tex                    (one .tex fragment per
#                                                          manuscript subset table,
#                                                          ready for \input{})
#   HTML previews of each subset table, rendered inline below.
# =============================================================================

library(matrixStats)
library(kableExtra)

TABLES_DIR <- file.path(DATA_DIR, "tables_latex")
if (!dir.exists(TABLES_DIR)) dir.create(TABLES_DIR, recursive = TRUE, showWarnings = FALSE)

# ---- 1. Load Heatmap A/B/C exports from chunck2 -----------------------------
df_a <- read.csv(file.path(DATA_DIR, "trajHM_A.csv")) %>% rename(species = 1)
df_b <- read.csv(file.path(DATA_DIR, "trajHM_B.csv")) %>% rename(species = 1)
df_c <- read.csv(file.path(DATA_DIR, "trajHM_C.csv")) %>% rename(species = 1)

# N_PATIENTS: reuse n_traj computed in chunck2 when available, else fall back
# to the number of trajectory columns in Heatmap A.
N_PATIENTS <- if (exists("n_traj")) n_traj else (ncol(df_a) - 1)

# ---- 2. Compute exact baseline & quantitative shifts (A & B) ----------------
mat_a <- df_a %>% column_to_rownames("species") %>% as.matrix()
mat_b <- df_b %>% column_to_rownames("species") %>% as.matrix()

mat_wstart <- mat_a - mat_b  # wStart = wHat - Delta

ab_metrics <- tibble(
  species                = rownames(mat_a),
  mean_wstart_initial    = rowMeans(mat_wstart),
  mean_what_estimated    = rowMeans(mat_a),
  mean_delta_shift       = rowMeans(mat_b),
  pct_relative_change    = ((mean_what_estimated - mean_wstart_initial) / (mean_wstart_initial + 1e-6)) * 100,
  max_single_expansion   = rowMaxs(mat_b),
  max_single_contraction = rowMins(mat_b)
)

# ---- 3. Merge with categorical counts from Heatmap C ------------------------
integrated_results <- df_c %>%
  left_join(ab_metrics, by = "species") %>%
  mutate(
    freq_increased    = increased / N_PATIENTS,
    freq_decreased    = decreased / N_PATIENTS,
    freq_removed      = removed / N_PATIENTS,
    freq_extra        = extra / N_PATIENTS,
    inconsistency_idx = pmin(increased, decreased)  # high when both inc & dec are high
  )

# ---- 4. Extract subset tables for the manuscript ----------------------------
top20_increased <- integrated_results %>%
  arrange(desc(increased), desc(coalesce(mean_delta_shift, 0))) %>%
  slice_head(n = 20)

top20_removed <- integrated_results %>%
  arrange(desc(removed), desc(freq_removed)) %>%
  slice_head(n = 20)

core_increased_70 <- integrated_results %>%
  filter(freq_increased >= 0.70)

core_removed_70 <- integrated_results %>%
  filter(freq_removed >= 0.70)

extras_taxa <- integrated_results %>%
  filter(extra > 0) %>%
  arrange(desc(extra)) %>%
  select(species, extra, freq_extra)

shared_core_responders <- integrated_results %>%
  filter(freq_increased >= 0.70 | freq_decreased >= 0.60) %>%
  mutate(response_class = if_else(freq_increased >= 0.70, "Conserved Expansion", "Conserved Contraction"))

inconsistent_taxa <- integrated_results %>%
  filter(increased >= 10 & decreased >= 10) %>%
  arrange(desc(inconsistency_idx), desc(abs(mean_delta_shift)))

patient_specific <- integrated_results %>%
  filter((increased + decreased == 1) | removed == 1 | extra == 1)

# ---- 5. Export the full integrated analysis (CSV, into DATA_DIR) -----------
write.csv(
  integrated_results,
  file.path(DATA_DIR, "Integrated_Metagenomic_Analysis_Full.csv"),
  row.names = FALSE
)

# ---- 6. LaTeX table derivation ----------------------------------------------
# Writes a standalone .tex fragment per subset table (for \input{} into the
# manuscript) AND prints an HTML preview inline, since this document renders
# to gfm/html rather than pdf.
export_latex_table <- function(df, caption, label, filename, digits = 3) {
  df_rounded <- df %>% mutate(across(where(is.numeric), ~ round(.x, digits)))

  # 1) Standalone .tex fragment for \input{} into the manuscript. Writing to
  #    disk has no effect on the document's own render, so this is always
  #    safe regardless of the current output format.
  tex_code <- kbl(
    df_rounded, format = "latex", booktabs = TRUE,
    caption = caption, label = label, longtable = TRUE
  ) %>%
    kable_styling(latex_options = c("hold_position", "repeat_header"))

  writeLines(as.character(tex_code), file.path(TABLES_DIR, paste0(filename, ".tex")))

  # 2) Inline preview: format-aware, since a kableExtra HTML table (raw HTML)
  #    fails when this document renders to the gfm/commonmark target ("Functions
  #    that produce HTML output found in document targeting commonmark output").
  #    Only emit styled HTML when actually rendering to an HTML-based format;
  #    fall back to a plain markdown pipe table (safe for gfm) otherwise.
  if (knitr::is_html_output()) {
    kbl(df_rounded, format = "html", caption = caption) %>%
      kable_styling(bootstrap_options = c("striped", "hover", "condensed"),
                    full_width = FALSE, font_size = 12)
  } else {
    knitr::kable(df_rounded, format = "pipe", caption = caption)
  }
}

export_latex_table(top20_increased,       "Top 20 most frequently increased species",  "tab:top20-increased",  "top20_increased")
export_latex_table(top20_removed,         "Top 20 most frequently removed species",    "tab:top20-removed",    "top20_removed")
export_latex_table(core_increased_70,     "Core increased species (>=70% trajectories)", "tab:core-increased-70", "core_increased_70")
export_latex_table(core_removed_70,       "Core removed species (>=70% trajectories)",  "tab:core-removed-70",  "core_removed_70")
export_latex_table(shared_core_responders,"Shared core responders (conserved expansion/contraction)", "tab:shared-core", "shared_core_responders")
export_latex_table(inconsistent_taxa,     "Inconsistent / context-dependent taxa",     "tab:inconsistent",     "inconsistent_taxa")
export_latex_table(patient_specific,      "Patient-specific / niche signatures",       "tab:patient-specific", "patient_specific")

cat("LaTeX table fragments written to:", TABLES_DIR, "\n")
cat("Full integrated CSV written to:  ", file.path(DATA_DIR, "Integrated_Metagenomic_Analysis_Full.csv"), "\n")


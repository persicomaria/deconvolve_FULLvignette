## ============================================================================
##  chunk_trajectory_heatmapsABC.R                                  [WRAPPER]
##
##  Called from the Quarto document (in ./docs/) as:
##     source("../scripts/chunk_trajectory_heatmapsABC.R")
##
##  Expects the setup chunk (chunk 0) to already have created, among others:
##     ROOT_PROJECT, RAW_FOLDER          <- used here, nothing hardcoded
##  Expects chunk 1 (input generation) may already have created `combined_raw`;
##  if not, this wrapper loads it itself from RAW_FOLDER.
##
##  All actual logic lives in ../src/ (one function per file); this script
##  only orchestrates the pipeline and stays wrapper-thin:
##     ../src/load_trajectory_folder.R
##     ../src/classify_trajectory_status.R
##     ../src/make_taxon_labels.R
##     ../src/long_to_matrix.R
##     ../src/build_subgroup_annotation.R
##     ../src/build_status_count_matrix.R
##     ../src/make_status_annotation.R
##     ../src/build_trajectory_heatmaps.R
##
##  Status categories:
##     A  increased | B  decreased | C  extra | D  removed (was "depleted")
##
##  Three heatmaps produced:
##     A  wHat abundance per taxon x trajectory
##     B  delta (wHat - wStart) per taxon x trajectory
##     C  count of trajectories in which each taxon fell into each status
##        (columns: increased | decreased | extra | removed)
##
##  Output: PNG files (no PDF) written to ROOT_PROJECT/figures/trajectory_heatmaps,
##  embedded inline via knitr::include_graphics(). All-zero rows are dropped
##  from all three matrices before plotting -> no blank/white bands.
## ============================================================================

## ---- 0. Libraries ------------------------------------------------------------
library(data.table)
library(dplyr)
library(stringr)
library(ComplexHeatmap)
library(circlize)
library(grid)

## ---- 1. Source helper functions from ../src/ (nothing hardcoded here) -------
source("../src/make_taxon_labels.R")
source("../src/long_to_matrix.R")
source("../src/load_trajectory_folder.R")
source("../src/classify_trajectory_status.R")
source("../src/filter_active_taxa.v2.R")
source("../src/build_subgroup_annotation.R")
source("../src/build_status_count_matrix.R")
source("../src/make_status_annotation.R")
source("../src/build_trajectory_heatmaps.R")

## ---- 2. Paths (inherited from setup chunk; nothing hardcoded here) ----------
stopifnot(exists("RAW_FOLDER"), exists("ROOT_PROJECT"))

FIGS_DIR <- file.path(ROOT_PROJECT, "figures", "trajectory_heatmaps")
if (!dir.exists(FIGS_DIR)) dir.create(FIGS_DIR, recursive = TRUE, showWarnings = FALSE)

DATETIME_TAG <- format(Sys.time(), "%d%b%Y%H%M%S")
EPSILON  <- 1e-9   # numerical zero / removed boundary

## Heatmap A/B row filter (tune these to control figure size / white space).
## Each can be pre-set before source()-ing this script (e.g. in the Quarto
## chunk, or in chunk 0) to override the defaults below.
if (!exists("PREVALENCE_MIN_TRAJ"))  PREVALENCE_MIN_TRAJ  <- 3        # min # trajectories where level > threshold
if (!exists("PREVALENCE_THRESHOLD")) PREVALENCE_THRESHOLD <- 1e-4 #1e-6     # "non-zero" cutoff, level = max(wStart, wHat)
if (!exists("ABUNDANCE_MIN_TOTAL"))  ABUNDANCE_MIN_TOTAL  <- 1e-3 #1e-4     # 0.01% -- aggregated abundance across trajectories
if (!exists("ABUNDANCE_AGG"))        ABUNDANCE_AGG        <- "mean" #"sum"    # "sum" (as specified) or "mean" (robust to n_traj)

## Optional second-stage cap if the above filters still leave too many rows.
## Set TOP_N_TAXA <- NULL (default) to disable.
if (!exists("TOP_N_TAXA"))    TOP_N_TAXA    <- 20 # NULL        # e.g. 60 to cap Heatmaps A/B to 60 rows
if (!exists("TOP_N_RANK_BY")) TOP_N_RANK_BY <- "abs_delta" # "total_abundance"  # or "abs_delta"

## ---- 3. Load trajectories (reuse `combined_raw` from chunk 1 if present) ----
if (!exists("combined_raw")) {
  combined_raw <- load_trajectory_folder(RAW_FOLDER)
}

message("Rows: ", nrow(combined_raw), " | Trajectories: ",
        length(unique(combined_raw$trajectory)))

## ---- 4. Status classification: increased / decreased / removed / extra -----
combined <- classify_trajectory_status(combined_raw, epsilon = EPSILON)

## ---- 5. Wide matrices for Heatmap A (abundance) & B (delta) -----------------
## ---- 5. Wide matrices for Heatmap A (abundance) & B (delta) -----------------
wHat_wide <- long_to_matrix(
  combined[, c("taxon", "trajectory", "wHat")],
  "taxon", "trajectory", "wHat", fill = 0
)

delta_wide <- long_to_matrix(
  combined[, c("taxon", "trajectory", "delta")],
  "taxon", "trajectory", "delta", fill = 0
)

## Step 5a: Get active taxa from primary filter
ACTIVE_TAXA <- filter_active_taxa(
  combined,
  prevalence_min_traj  = PREVALENCE_MIN_TRAJ,
  prevalence_threshold = PREVALENCE_THRESHOLD,
  abundance_min_total  = ABUNDANCE_MIN_TOTAL,
  abundance_agg        = ABUNDANCE_AGG
)

## Step 5b: Cap to Top N if requested
if (!is.null(TOP_N_TAXA) && length(ACTIVE_TAXA) > 0) {
  ACTIVE_TAXA <- cap_top_n_taxa(
    combined    = combined, 
    active_taxa = ACTIVE_TAXA,
    top_n       = TOP_N_TAXA, 
    rank_by     = TOP_N_RANK_BY
  )
}

## Step 5c: Subset matrices keeping exact rank order
wHat_wide  <- wHat_wide[intersect(ACTIVE_TAXA, rownames(wHat_wide)), , drop = FALSE]
delta_wide <- delta_wide[intersect(ACTIVE_TAXA, rownames(delta_wide)), , drop = FALSE]

## Belt-and-braces: drop any lingering all-zero rows
wHat_wide  <- wHat_wide[rowSums(abs(wHat_wide)) > EPSILON, , drop = FALSE]
delta_wide <- delta_wide[rowSums(abs(delta_wide)) > EPSILON, , drop = FALSE]

message("Heatmap A final rows: ", nrow(wHat_wide))
message("Heatmap B final rows: ", nrow(delta_wide))

## ---- 5b. Count matrix for Heatmap C (status counts across trajectories) ----
##  Columns: A increased | B decreased | C extra | D removed (no_change excluded)
n_traj <- length(unique(combined$trajectory))
sm_C   <- build_status_count_matrix(combined,
                                     statuses = c("increased", "decreased",
                                                   "extra", "removed"))
message("Heatmap C rows (taxa touched >=1 trajectory): ", nrow(sm_C))

## ---- 6. Subgroup row annotation ---------------------------------------------
sg_lookup <- compute_subgroup_lookup(combined)

## ---- 7. Build Heatmap A (abundance), B (delta), C (status counts) ----------
htA <- build_abundance_heatmap(wHat_wide,  make_row_annotation(rownames(wHat_wide),  sg_lookup))
htB <- build_delta_heatmap(delta_wide,     make_row_annotation(rownames(delta_wide), sg_lookup))
htC <- build_status_count_heatmap(sm_C,    make_row_annotation(rownames(sm_C),       sg_lookup),
                                   n_traj = n_traj)

## ---- 8. Save as PNG (no PDF) into a figures sub-folder, Quarto-ready --------
PAGE_W   <- 8
page_h_A <- max(4, nrow(wHat_wide)  * 0.18 + 3)
page_h_B <- max(4, nrow(delta_wide) * 0.18 + 3)
page_h_C <- max(5, nrow(sm_C)       * 0.18 + 2)


# #TOP_N_TAXA TOP_N_RANK_BY
if(is.null(TOP_N_TAXA)){
 fn1<- paste0("trajectory_heatmapA_abundance_", DATETIME_TAG, ".png")
  
}else if(!is.null(TOP_N_TAXA)){
  cmbString<-paste0(TOP_N_TAXA,'_',TOP_N_RANK_BY,'_')
  fn1<- paste0("trajectory_heatmapA_abundance_",cmbString, DATETIME_TAG, ".png")
}



png_A <- file.path(FIGS_DIR,fn1 )
png(png_A, width = PAGE_W, height = page_h_A, units = "in", res = 300)
draw(htA, heatmap_legend_side = "right", annotation_legend_side = "right")
dev.off()
message("Saved: ", png_A)


# paste0("trajectory_heatmapB_delta_Top60", DATETIME_TAG, ".png")
if(is.null(TOP_N_TAXA)){
  fn2<- paste0("trajectory_heatmapB_delta_", DATETIME_TAG, ".png")
  
}else if(!is.null(TOP_N_TAXA)){
  cmbString<-paste0(TOP_N_TAXA,'_',TOP_N_RANK_BY,'_')
  fn2<- paste0("trajectory_heatmapB_delta_",cmbString, DATETIME_TAG, ".png")
}


png_B <- file.path(FIGS_DIR,fn2 )
png(png_B, width = PAGE_W, height = page_h_B, units = "in", res = 300)
draw(htB, heatmap_legend_side = "right", annotation_legend_side = "right")
dev.off()
message("Saved: ", png_B)

png_C <- file.path(FIGS_DIR, paste0("trajectory_heatmapC_statuscounts_", DATETIME_TAG, ".png"))
png(png_C, width = PAGE_W, height = page_h_C, units = "in", res = 300)
draw(htC, heatmap_legend_side = "right", annotation_legend_side = "right")
dev.off()
message("Saved: ", png_C)

## ---- 9. Embed all three figures in the rendered Quarto document ------------
knitr::include_graphics(c(png_A, png_B, png_C))

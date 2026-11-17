## ============================================================================
##  chunk_trajectory_heatmapsABC.v2.R                               [WRAPPER]
## ============================================================================

library(data.table)
library(dplyr)
library(stringr)
library(ComplexHeatmap)
library(circlize)
library(grid)

## ---- 1. Source helper functions from ../src/ --------------------------------
source("../src/make_taxon_labels.R")
source("../src/long_to_matrix.R")
source("../src/load_trajectory_folder.R")
source("../src/classify_trajectory_status.R")
source("../src/filter_active_taxa.R")
source("../src/build_subgroup_annotation.R")
source("../src/build_status_count_matrix.R")
source("../src/make_status_annotation.R")
source("../src/build_trajectory_heatmaps.R")

## ---- 2. Inherit paths and configure options ---------------------------------
stopifnot(exists("RAW_FOLDER"), exists("ROOT_PROJECT"))

FIGS_DIR <- file.path(ROOT_PROJECT, "figures", "trajectory_heatmaps")
if (!dir.exists(FIGS_DIR)) dir.create(FIGS_DIR, recursive = TRUE, showWarnings = FALSE)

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

## ---- 3. Load and classify trajectories --------------------------------------
if (!exists("combined_raw")) {
  combined_raw <- load_trajectory_folder(RAW_FOLDER)
}

combined <- classify_trajectory_status(combined_raw, epsilon = EPSILON)

## ---- 4. Wide matrices construction -----------------------------------------
wHat_wide <- long_to_matrix(
  combined[, c("taxon", "trajectory", "wHat")],
  "taxon", "trajectory", "wHat", fill = 0
)

delta_wide <- long_to_matrix(
  combined[, c("taxon", "trajectory", "delta")],
  "taxon", "trajectory", "delta", fill = 0
)

## ---- 5. Apply filtering & optional capping ----------------------------------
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

## ---- 6. Count matrix for Heatmap C ------------------------------------------
n_traj <- length(unique(combined$trajectory))
sm_C   <- build_status_count_matrix(combined,
                                    statuses = c("increased", "decreased",
                                                 "extra", "removed"))

## ---- 7. Annotations and Heatmap Generation ----------------------------------
sg_lookup <- compute_subgroup_lookup(combined)

htA <- build_abundance_heatmap(wHat_wide,  make_row_annotation(rownames(wHat_wide),  sg_lookup))
htB <- build_delta_heatmap(delta_wide,     make_row_annotation(rownames(delta_wide), sg_lookup))
htC <- build_status_count_heatmap(sm_C,    make_row_annotation(rownames(sm_C),       sg_lookup),
                                  n_traj = n_traj)

## ---- 8. Dynamic Filenames and High-Res PNG Export ---------------------------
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

png_A <- file.path(FIGS_DIR, fn1)
#png(png_A, width = PAGE_W, height = page_h_A, units = "in", res = 300)
draw(htA, heatmap_legend_side = "right", annotation_legend_side = "right")
#dev.off()

png_B <- file.path(FIGS_DIR, fn2)
#png(png_B, width = PAGE_W, height = page_h_B, units = "in", res = 300)
draw(htB, heatmap_legend_side = "right", annotation_legend_side = "right")
#dev.off()

png_C <- file.path(FIGS_DIR, paste0("trajectory_heatmapC_statuscounts_", DATETIME_TAG, ".png"))
#png(png_C, width = PAGE_W, height = page_h_C, units = "in", res = 300)
draw(htC, heatmap_legend_side = "right", annotation_legend_side = "right")
#dev.off()

## ---- 9. Embed in Quarto -----------------------------------------------------
knitr::include_graphics(c(png_A, png_B, png_C))
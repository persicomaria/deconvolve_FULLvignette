################################################################################
##  Trajectory Analysis – ComplexHeatmap Workflow (Quarto Modular Edition)
##
##  PURPOSE:
##    Load per-trajectory metrics and construct publication-ready PNG heatmaps:
##      • Heatmap A: Target Abundance (wHat) [All-zero rows removed]
##      • Heatmap B: Compositional Shift Delta (wHat - wStart) [All-zero rows removed]
##      • Heatmap C: Touched Taxa Status Counts across Trajectories (CLR-aware)
##                   Categories: increased, decreased, removed, extra
##
##  PATHS INTEGRATED FROM SETUP CHUNK:
##    - ROOT_PROJECT
##    - RAW_FOLDER  (Source of raw trajectory CSVs)
##    - CLR_FOLDER  (CLR transformed datasets)
##    - DATA_DIR    (Processed output directory)
################################################################################

library(data.table)
library(dplyr)
library(stringr)
library(ComplexHeatmap)
library(circlize)
library(grid)

# ==============================================================================
# SECTION 1: VERIFY & FALLBACK SETUP PATH VARIABLES
# ==============================================================================

# Ensure setup variables exist from Chunk 0; fallback to relative paths if missing
if (!exists("ROOT_PROJECT")) ROOT_PROJECT <- getwd()
if (!exists("RAW_FOLDER"))   RAW_FOLDER   <- file.path(ROOT_PROJECT, "togithub_rawdata_singleIndividualLevel_trajectoryAnalysis")
if (!exists("CLR_FOLDER"))   CLR_FOLDER   <- file.path(ROOT_PROJECT, "togithub_inputDataCLRtransf_TrajectoryHeatmap_ShiftsIn_wVect_Compositions_allHea2Closest")
if (!exists("DATA_DIR"))     DATA_DIR     <- file.path(ROOT_PROJECT, "DataRR")

message("── Path Verification ──────────────────────────────────────────")
message("ROOT_PROJECT : ", ROOT_PROJECT)
message("RAW_FOLDER   : ", RAW_FOLDER)
message("CLR_FOLDER   : ", CLR_FOLDER)
message("───────────────────────────────────────────────────────────────")

# ==============================================================================
# SECTION 2: GLOBAL PARAMETERS & PALETTES
# ==============================================================================

# Thresholds for status determination
EPSILON <- 1e-9   # Numerical zero threshold

# Color Palettes
SUBGROUP_COLOURS <- c(
  shared       = "#4DACA5",
  ref_specific = "#D9A04B",
  xtrs         = "#A44DA0"
)

STATUS_COLOURS <- c(
  increased = "#1A9850",  # Green
  decreased = "#FC8D59",  # Orange/Red-Orange
  removed   = "#D73027",  # Red
  extra     = "#7B2D8B"   # Purple
)

# Active statuses required by workflow
ACTIVE_STATUSES <- c("increased", "decreased", "removed", "extra")


# ==============================================================================
# SECTION 2: MODULAR HELPER FUNCTIONS
# ==============================================================================

#' Collision-Safe Taxon Label Generator
#' Truncates taxon strings and appends IDs in case of name duplication.
make_taxon_labels <- function(bacteria_vec) {
  id_part   <- str_extract(bacteria_vec, "^\\d+")
  name_part <- str_replace(bacteria_vec, "^\\d+_", "") %>%
    str_replace_all("_", " ") %>%
    str_trunc(55)
  dup_labels <- name_part[duplicated(name_part) | duplicated(name_part, fromLast = TRUE)]
  ifelse(
    name_part %in% dup_labels,
    paste0(str_trunc(name_part, 48), " (", id_part, ")"),
    name_part
  )
}

#' Convert Long Dataframe to Base R Matrix
long_to_matrix <- function(df, row_col, col_col, val_col, fill = 0) {
  rows <- unique(df[[row_col]])
  cols <- unique(df[[col_col]])
  mat  <- matrix(fill, nrow = length(rows), ncol = length(cols),
                 dimnames = list(rows, cols))
  ir   <- match(df[[row_col]], rows)
  ic   <- match(df[[col_col]], cols)
  for (k in seq_len(nrow(df))) mat[ir[k], ic[k]] <- df[[val_col]][k]
  mat
}

#' Remove zero-only rows (and columns optional)
filter_nonzero_rows <- function(mat) {
  non_zero_rows <- rowSums(abs(mat), na.rm = TRUE) > 0
  mat[non_zero_rows, , drop = FALSE]
}

#' Build Row Subgroup Annotation
make_row_anno <- function(taxa_vec, sg_counts) {
  sg_sub <- sg_counts[match(taxa_vec, sg_counts$taxon), ]
  sg_vec <- sg_sub$subgroup
  names(sg_vec) <- taxa_vec
  rowAnnotation(
    Subgroup = sg_vec,
    col      = list(Subgroup = SUBGROUP_COLOURS),
    show_legend = TRUE,
    annotation_legend_param = list(
      Subgroup = list(title = "Subgroup", labels_gp = gpar(fontsize = 9))
    )
  )
}

#' Load and Aggregate Trajectory CSVs
load_trajectory_folder <- function(folder) {
  expected_cols <- c("bacteria", "subgroup", "wRef", "wStart", "wHat")
  
  files <- list.files(folder, pattern = "\\.(csv|tsv|txt)$", full.names = TRUE)
  if (length(files) == 0) stop("No CSV/TSV trajectory files found in: ", folder)
  
  rbindlist(lapply(files, function(f) {
    traj_id <- tools::file_path_sans_ext(basename(f))
    
    # fread with quote handling
    dt <- fread(f, sep = "auto", header = TRUE, fill = TRUE, quote = "\"")
    
    # Strip quotes and trim whitespace from column names
    setnames(dt, names(dt), str_replace_all(trimws(names(dt)), '"', ''))
    
    # Map column variants
    cmap <- c(Bacteria="bacteria", BACTERIA="bacteria", Subgroup="subgroup",
              SUBGROUP="subgroup", WRef="wRef", WREF="wRef", wref="wRef",
              WStart="wStart", WSTART="wStart", wstart="wStart",
              WHat="wHat", WHAT="wHat", what="wHat")
    for (nm in names(cmap)) if (nm %in% names(dt)) setnames(dt, nm, cmap[[nm]])
    
    missing_cols <- setdiff(expected_cols, names(dt))
    if (length(missing_cols) > 0) return(NULL)
    
    # Clean bacterial strings from stray quotes
    dt[, bacteria := str_replace_all(trimws(bacteria), '"', '')]
    dt <- dt[nchar(bacteria) > 0 & !bacteria %in% c("bacteria", "Bacteria", "BACTERIA")]
    dt[, trajectory := traj_id]
    dt
  }), fill = TRUE)
}


# ==============================================================================
# SECTION 3: DATA PROCESSING & MATRIX CONSTRUCTION
# ==============================================================================

# Ensure RAW_FOLDER variable is accessible from Quarto/environment
if (!exists("RAW_FOLDER")) stop("RAW_FOLDER path variable is missing. Check chunk0 setup.")

combined_raw <- load_trajectory_folder(RAW_FOLDER)

# Clean and compute statuses
combined <- combined_raw %>%
  filter(nchar(bacteria) > 0) %>%
  mutate(
    subgroup = str_replace_all(trimws(subgroup), '"', ''),
    across(c(wRef, wStart, wHat), ~ {
      x <- str_replace_all(trimws(as.character(.x)), '"', '')
      x[x == "" | toupper(x) == "NA"] <- "0"
      as.numeric(x)
    }),
    delta = wHat - wStart,
    
    # Precise, non-overlapping category logic
    status = case_when(
      # Category 1: Extra candidates selected by algorithm
      subgroup == "xtrs" & wHat > EPSILON ~ "extra",
      
      # Category 2: Increased taxa (started > 0 and increased)
      wStart > EPSILON & wHat > wStart ~ "increased",
      
      # Category 3: Removed taxa (started > 0 and dropped to ~0)
      wStart > EPSILON & wHat < EPSILON ~ "removed",
      
      # Category 4: Decreased taxa (started > 0, decreased, but NOT removed)
      wStart > EPSILON & wHat >= EPSILON & wHat < wStart ~ "decreased",
      
      # Default: No change / untouched
      TRUE ~ "no_change"
    ),
    taxon = make_taxon_labels(bacteria)
  )

# Taxon Subgroup Mapping for Annotations
sg_counts <- aggregate(n ~ taxon + subgroup,
                       data = transform(combined[, c("taxon", "subgroup")], n = 1L),
                       FUN = sum)
sg_counts <- sg_counts[order(sg_counts$taxon, -sg_counts$n), ]
sg_counts <- sg_counts[!duplicated(sg_counts$taxon), ]
#==============================================================================
  # SECTION 3: MODULAR HELPER FUNCTIONS
  # ==============================================================================

#' Filter Rows by Minimum Prevalence across Trajectories
#' 
#' @param mat Numeric matrix
#' @param min_trajectories Minimum number of trajectories (columns) where taxon value > EPSILON
#' @param min_sum Minimum row sum threshold
filter_prevalent_rows <- function(mat, min_trajectories = 2, min_sum = 1e-4) {
  if (nrow(mat) == 0) return(mat)
  
  # Count in how many trajectories this taxon exceeds numerical zero
  active_traj_count <- rowSums(abs(mat) > EPSILON, na.rm = TRUE)
  total_abundance   <- rowSums(abs(mat), na.rm = TRUE)
  
  # Keep row if present in at least `min_trajectories` AND meets total sum threshold
  keep_rows <- (active_traj_count >= min_trajectories) & (total_abundance >= min_sum)
  
  mat[keep_rows, , drop = FALSE]
}
# --- Generate Wide Matrices A and B ---
wHat_wide_raw  <- long_to_matrix(combined[, c("taxon", "trajectory", "wHat")], "taxon", "trajectory", "wHat")
delta_wide_raw <- long_to_matrix(combined[, c("taxon", "trajectory", "delta")], "taxon", "trajectory", "delta")

# Apply all-zero row removals
#wHat_wide  <- filter_nonzero_rows(wHat_wide_raw)
#delta_wide <- filter_nonzero_rows(delta_wide_raw)
# 🚨 OPTION A: FILTER SPARSE TAXA (Keep taxa active in >= 2 trajectories) 🚨
wHat_wide  <- filter_prevalent_rows(wHat_wide_raw,  min_trajectories = 2)
delta_wide <- filter_prevalent_rows(delta_wide_raw, min_trajectories = 2)

message("Heatmap A (wHat)  : ", nrow(wHat_wide), " taxa retained after prevalence filter")
message("Heatmap B (delta) : ", nrow(delta_wide), " taxa retained after prevalence filter")

# --- Generate Count Matrix C (Compact Status Matrix) ---
hits <- combined[combined$status %in% ACTIVE_STATUSES, c("taxon", "status")]
hits$n <- 1L
cnt_df <- aggregate(n ~ taxon + status, data = hits, FUN = sum)

sm_C_raw <- long_to_matrix(cnt_df, "taxon", "status", "n", fill = 0L)
sm_C_df  <- as.data.frame(sm_C_raw)

# Ensure all 4 requested active columns exist
for (col in ACTIVE_STATUSES) {
  if (!col %in% names(sm_C_df)) sm_C_df[[col]] <- 0L
}
sm_C <- as.matrix(sm_C_df[, ACTIVE_STATUSES, drop = FALSE])

# Filter out zero-only rows for Heatmap C
sm_C <- filter_nonzero_rows(sm_C)


# ==============================================================================
# SECTION 4: HEATMAP DEFINITIONS AND PNG GENERATION
# ==============================================================================

n_traj <- length(unique(combined$trajectory))

# --- Heatmap A: Target Abundance (wHat) ---
#col_fun_abundance <- colorRamp2(
#  c(0, max(wHat_wide, na.rm = TRUE) * 0.33, max(wHat_wide, na.rm = TRUE)),
#  c("white", "#74C2E1", "#003F5C")
#)

# Before: c("white", "#74C2E1", "#003F5C")
# After:  Light grey for zero makes the colored blocks jump out!
col_fun_abundance <- colorRamp2(
  c(0, max(wHat_wide) * 0.33, max(wHat_wide)),
  c("#F2F2F2", "#74C2E1", "#003F5C") 
)

htA <- Heatmap(
  wHat_wide,
  name                 = "wHat abundance",
  col                  = col_fun_abundance,
  cluster_rows         = TRUE,
  cluster_columns      = TRUE,
  show_row_dend        = TRUE,
  row_dend_width       = unit(15, "mm"),
  row_names_gp         = gpar(fontsize = 6.8),
  column_names_gp      = gpar(fontsize = 7.8, fontface = "bold"),
  column_names_rot     = 45,
  column_title         = "A — Target abundance (wHat) per trajectory (Non-zero rows)",
  column_title_gp      = gpar(fontsize = 11, fontface = "bold"),
  left_annotation      = make_row_anno(rownames(wHat_wide), sg_counts),
  heatmap_legend_param = list(title_gp = gpar(fontsize = 9, fontface = "bold"), labels_gp = gpar(fontsize = 8))
)

# Output Heatmap A PNG
png("HeatmapA_wHat_abundance.png", width = 12, height = max(6, nrow(wHat_wide) * 0.18 + 2), units = "in", res = 300)
draw(htA, heatmap_legend_side = "right", annotation_legend_side = "right")
dev.off()


# --- Heatmap B: Compositional Shift Delta ---
abs_max_delta <- max(abs(delta_wide), na.rm = TRUE)
if (is.infinite(abs_max_delta) || abs_max_delta < 1e-9) abs_max_delta <- 1

#col_fun_delta <- colorRamp2(
#  c(-abs_max_delta, 0, abs_max_delta),
#  c("#D73027", "white", "#1A9850")
#)
abs_max_delta <- max(abs(delta_wide), na.rm = TRUE)
if (is.infinite(abs_max_delta) || abs_max_delta < 1e-9) abs_max_delta <- 1

# Updated palette: 
#   Negative shift  -> Red (#D73027)
#   Zero change     -> Light Neutral Grey (#F0F0F0) [Replaces pure white]
#   Positive shift  -> Green (#1A9850)
col_fun_delta <- colorRamp2(
  c(-abs_max_delta, 0, abs_max_delta),
  c("#D73027", "#F0F0F0", "#1A9850")
)
htB <- Heatmap(
  delta_wide,
  name                 = "delta wHat-wStart",
  col                  = col_fun_delta,
  rect_gp          = gpar(col = "white", lwd = 0.5), # <--- Adds clean white gridlines between tiles
  cluster_rows         = TRUE,
  cluster_columns      = TRUE,
  row_names_gp         = gpar(fontsize = 6.7),
  column_names_gp      = gpar(fontsize = 7.8, fontface = "bold"),
  column_names_rot     = 45,
  column_title         = "B — Compositional shift delta (wHat - wStart) per trajectory",
  column_title_gp      = gpar(fontsize = 11, fontface = "bold"),
  left_annotation      = make_row_anno(rownames(delta_wide), sg_counts),
  heatmap_legend_param = list(title_gp = gpar(fontsize = 9, fontface = "bold"), labels_gp = gpar(fontsize = 8))
)

# Output Heatmap B PNG
png("HeatmapB_delta_shift.png", width = 12, height = max(6, nrow(delta_wide) * 0.18 + 2), units = "in", res = 300)
draw(htB, heatmap_legend_side = "right", annotation_legend_side = "right")
dev.off()


# --- Heatmap C: Counts Across Trajectories (CLR-aware) ---
col_fun_counts <- colorRamp2(
  c(0, ceiling(n_traj / 2), n_traj),
  c("white", "#FDB863", "#E66101")
)

status_col_anno <- columnAnnotation(
  Status = ACTIVE_STATUSES,
  col    = list(Status = STATUS_COLOURS),
  show_legend = TRUE,
  annotation_legend_param = list(Status = list(title = "Status", labels_gp = gpar(fontsize = 9)))
)

htC <- Heatmap(
  sm_C,
  name                 = "n trajectories",
  col                  = col_fun_counts,
  cluster_rows         = TRUE,
  cluster_columns      = TRUE,
  row_names_gp         = gpar(fontsize = 6.7),
  column_names_gp      = gpar(fontsize = 7.9, fontface = "bold"),
  column_title         = paste0("C — Touched taxa count by category across trajectories (n=", n_traj, ")"),
  column_title_gp      = gpar(fontsize = 11, fontface = "bold"),
  top_annotation       = status_col_anno,
  left_annotation      = make_row_anno(rownames(sm_C), sg_counts),
  heatmap_legend_param = list(title_gp = gpar(fontsize = 9, fontface = "bold"), labels_gp = gpar(fontsize = 8)),
  layer_fun = function(j, i, x, y, width, height, fill) {
    v    <- pindex(sm_C, i, j)
    show <- v > 0
    if (any(show)) {
      grid.text(
        label = as.character(v[show]),
        x = x[show], y = y[show],
        gp = gpar(fontsize = 7, fontface = "bold",
                  col = ifelse(v[show] >= n_traj * 0.5, "white", "grey20"))
      )
    }
  }
)

# Output Heatmap C PNG
png("HeatmapC_status_counts.png", width = 8, height = max(5, nrow(sm_C) * 0.18 + 2), units = "in", res = 300)
draw(htC, heatmap_legend_side = "right", annotation_legend_side = "right")
dev.off()

message("✓ All PNG heatmaps successfully generated and saved to current working directory.")
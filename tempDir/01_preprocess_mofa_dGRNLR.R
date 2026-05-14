# =============================================================================
# 01_preprocess_mofa_dGRNLR.R
#
# Pre-processing script for the MOFA-based dGRNLR workflow
# (healthy individuals vs. closest CRC patients)
#
# Run this script ONCE from RStudio or the terminal BEFORE rendering the
# Quarto report.  All heavy computation (file I/O, vectorisation, MOFA
# training) is performed here and the results are saved as .rda files that
# the Quarto document simply loads and visualises.
#
# Working directory is set once at the top; all relative paths resolve from
# there.  Adjust BASE_DIR if your data live elsewhere.
#
# Expected outputs (written to the working directory):
#   metadata_optimal_trajectories.rda
#   vec_store_allHealthyWithClosestPatient.rda
#   mofa_dGRNLR_automatic_viewComb_allHeaPairedClosest.rda
#   convergence_ratio_summary.rda
#   heatmap_inputs.rda
#   mofa_labeled.rda
# =============================================================================

# ── 0. Environment setup ─────────────────────────────────────────────────────

setwd("/home/maria/deconvolve_github_persicomaria/FULL/codechuncks/")

library(reticulate)
use_condaenv("mofa_env", required = TRUE)   # must come BEFORE library(MOFA2)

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

# ── Pair definitions (edit here if the cohort changes) ──────────────────────
indiStringPairs <- c(
  "hea1_pat17",  "hea2_pat1",   "hea3_pat9",   "hea4_pat8",
  "hea5_pat9",   "hea6_pat1",   "hea7_pat6",   "hea8_pat10",
  "hea9_pat1",   "hea10_pat13", "hea11_pat18", "hea12_pat10",
  "hea13_pat1",  "hea14_pat1",  "hea15_pat9",  "hea16_pat10",
  "hea17_pat1",  "hea18_pat9",  "hea19_pat1",  "hea20_pat9",
  "hea21_pat11", "hea22_pat10", "hea23_pat11", "hea24_pat6",
  "hea25_pat1",  "hea26_pat8",  "hea27_pat6",  "hea28_pat8",
  "hea29_pat8",  "hea30_pat10", "hea31_pat8",  "hea32_pat8"
)

BASE_DIR <- "/home/maria/deconvolve_github_persicomaria/FULL/codechuncks/ReverseB_Smat_18Sept2025"

# =============================================================================
# STEP 0 — Build metadata
# =============================================================================
cat("\n=== STEP 0: Building metadata ===\n")

load("./DataRR/pred_err_matrix.rda")
load("./DataRR/indiStringPairs.rda")

source("./src/mofa_dGRNLR_build_metadata_optimal.R")

metadata <- build_mofa_metadata_optimal_trajectories(
  indiStringPairs = indiStringPairs,
  wirbel_csv_path = "./DataRR/wirbel_meta.csv",
  pred_err_matrix = pred_err_matrix,
  extra_cols      = NULL
)

save(metadata, file = "metadata_optimal_trajectories.rda")
cat("  Saved: metadata_optimal_trajectories.rda\n")

# =============================================================================
# STEP 1 — Load SWmat components for all paired individuals
# =============================================================================
cat("\n=== STEP 1: Loading SWmat components ===\n")

fileNameList_result2 <- setNames(
  file.path(BASE_DIR,
            paste0("proc_res_WvecRescaled_ReverseB_smat18Sept2025_",
                   indiStringPairs, ".rda")),
  indiStringPairs
)

swmat_store <- setNames(
  lapply(indiStringPairs, function(ele) {

    fpath2 <- fileNameList_result2[ele]

    if (!file.exists(fpath2)) {
      warning(sprintf("[%s] File not found: %s — skipping.", ele, fpath2))
      return(NULL)
    }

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

    list(hat   = r2$wSmatHat,
         start = r2$wSmatStart,
         ref   = r2$wSmatRef)
  }),
  indiStringPairs
)

n_before    <- length(swmat_store)
swmat_store <- Filter(Negate(is.null), swmat_store)
cat(sprintf("  Loaded %d / %d individuals successfully.\n",
            length(swmat_store), n_before))

# =============================================================================
# STEP 2 — Vectorise SWmat components
# =============================================================================
cat("\n=== STEP 2: Vectorising SWmat components ===\n")

#' Vectorise one SWmat matrix into a named numeric vector.
#'
#' @param mat   Numeric matrix (rows = KEGG IDs, cols = NCBI taxon IDs).
#' @param comp  Character(1). Component label: "hat", "start", or "ref".
#' @param indi  Character(1). Individual identifier (used in warnings only).
#' @return Named numeric vector. Names follow dGRNLR_<comp>_<keggID>_<taxonID>.
vectorise_smat <- function(mat, comp, indi = "") {

  kegg_ids  <- rownames(mat)
  taxon_ids <- colnames(mat)

  if (is.null(kegg_ids) || is.null(taxon_ids))
    stop(sprintf("[%s] Matrix for component '%s' is missing row/col names.", indi, comp))

  feature_names <- as.vector(
    outer(kegg_ids, taxon_ids,
          FUN = function(k, t) paste("dGRNLR", comp, k, t, sep = "_"))
  )

  vec        <- as.vector(mat)
  names(vec) <- feature_names

  expected_pattern <- "^dGRNLR_(hat|start|ref)_[A-Z]\\d+_(\\d+|UP\\d+)$"
  bad <- which(!grepl(expected_pattern, names(vec)))
  if (length(bad) > 0) {
    warning(sprintf(
      "[%s | %s] %d feature name(s) do not match expected pattern. First bad: '%s'",
      indi, comp, length(bad), names(vec)[bad[1]]
    ))
  } else {
    cat(sprintf("  [%s | %s] %d features — naming OK.\n", indi, comp, length(vec)))
  }

  vec
}

vec_store <- lapply(names(swmat_store), function(ele) {
  mats <- swmat_store[[ele]]
  list(
    hat   = vectorise_smat(mats$hat,   "hat",   ele),
    start = vectorise_smat(mats$start, "start", ele),
    ref   = vectorise_smat(mats$ref,   "ref",   ele)
  )
})
names(vec_store) <- names(swmat_store)

save(vec_store, file = "vec_store_allHealthyWithClosestPatient.rda")
cat("  Saved: vec_store_allHealthyWithClosestPatient.rda\n")

# =============================================================================
# STEP 3 — Compute difference vectors, select best MOFA view combination
# =============================================================================
cat("\n=== STEP 3: Computing difference vectors and training MOFA (Options A & B) ===\n")

source("./src/mofa_dGRNLR_view_selection.v5.R")

result <- select_best_mofa_views(
  vec_store      = vec_store,
  MIN_NONZERO    = 3,
  TOP_N_FEATURES = 10000,
  N_FACTORS      = 10,
  HC_K           = 7,
  SEED           = 42,
  outfile_A      = "mofa_optionA.hdf5",
  outfile_B      = "mofa_optionB.hdf5"
)

print(result$comparison)
cat(result$explanation)

save(result, file = "mofa_dGRNLR_automatic_viewComb_allHeaPairedClosest.rda")
cat("  Saved: mofa_dGRNLR_automatic_viewComb_allHeaPairedClosest.rda\n")

# Select winning model (Option B is expected winner for this dataset)
mofa_B <- result$mofa_B

# =============================================================================
# STEP 4 — Convergence quality check
# =============================================================================
cat("\n=== STEP 4: Convergence quality check ===\n")

hat_ref_signal <- sapply(names(vec_store), function(ele) {
  v       <- vec_store[[ele]]
  key_hat <- sub("^dGRNLR_hat_", "dGRNLR_", names(v$hat))
  key_ref <- sub("^dGRNLR_ref_", "dGRNLR_", names(v$ref))
  names(v$hat) <- key_hat
  names(v$ref) <- key_ref
  shared  <- intersect(key_hat, key_ref)
  if (length(shared) == 0) return(NA_real_)
  mean(abs(v$hat[shared] - v$ref[shared]))
})

ref_start_signal <- sapply(names(vec_store), function(ele) {
  v         <- vec_store[[ele]]
  key_start <- sub("^dGRNLR_start_", "dGRNLR_", names(v$start))
  key_ref   <- sub("^dGRNLR_ref_",   "dGRNLR_", names(v$ref))
  names(v$start) <- key_start
  names(v$ref)   <- key_ref
  shared <- intersect(key_start, key_ref)
  if (length(shared) == 0) return(NA_real_)
  mean(abs(v$ref[shared] - v$start[shared]))
})

convergence_ratio <- hat_ref_signal / ref_start_signal
cat("Ratio hat-ref / ref-start (optimal trajectories):\n")
print(summary(convergence_ratio))
cat("\nPer pair:\n")
print(round(sort(convergence_ratio), 3))

save(convergence_ratio, hat_ref_signal, ref_start_signal,
     file = "convergence_ratio_summary.rda")
cat("  Saved: convergence_ratio_summary.rda\n")

# =============================================================================
# STEP 5 — Prepare heatmap inputs
# =============================================================================
cat("\n=== STEP 5: Preparing heatmap inputs ===\n")

# ── View name constants ──────────────────────────────────────────────────────
VIEW_TRAJ    <- "hat_minus_start"
VIEW_ATTR    <- "ref_minus_start"
VIEW_CNVRGNZ <- "hat_minus_ref"

HC_K <- 7

# ── Factor scores and clustering ─────────────────────────────────────────────
factors_matrix      <- get_factors(mofa_B)[[1]]
score_matrix        <- as.matrix(factors_matrix)
score_matrix_scaled <- as.matrix(scale(score_matrix))

d_cosine <- as.dist(1 - cor(t(factors_matrix), method = "pearson"))
hc_final <- hclust(d_cosine, method = "ward.D2")
hc_clusters <- cutree(hc_final, k = HC_K)

metadata$route <- factor(paste0("Route_", hc_clusters[metadata$sample]))

var_exp <- get_variance_explained(mofa_B)$r2_per_factor[[1]]

# ── wRef abundance matrix ────────────────────────────────────────────────────
fileNameList_result <- setNames(
  file.path(BASE_DIR,
            paste0("dcvltn_WvecRescaled_Smat18Sept2025_",
                   indiStringPairs, ".rda")),
  indiStringPairs
)

cat("=== Loading wRef abundances ===\n")

wref_list <- lapply(indiStringPairs, function(ele) {
  fpath <- fileNameList_result[ele]
  if (!file.exists(fpath)) {
    warning(sprintf("[%s] File not found — skipping.", ele))
    return(NULL)
  }
  tmp_env <- new.env(parent = emptyenv())
  load(fpath, envir = tmp_env)
  if (!exists("result", envir = tmp_env) || is.null(tmp_env$result$wRef)) {
    warning(sprintf("[%s] wRef not found — skipping.", ele))
    return(NULL)
  }
  tmp_env$result$wRef
})
names(wref_list) <- indiStringPairs
wref_list <- Filter(Negate(is.null), wref_list)
cat(sprintf("  Loaded wRef for %d individuals.\n", length(wref_list)))

all_taxa <- sort(unique(unlist(lapply(wref_list, names))))
wref_mat <- matrix(0,
                   nrow = length(all_taxa),
                   ncol = length(wref_list),
                   dimnames = list(all_taxa, names(wref_list)))
for (smp in names(wref_list)) {
  v   <- wref_list[[smp]]
  idx <- match(names(v), all_taxa)
  wref_mat[idx, smp] <- v
}
cat(sprintf("  wRef matrix: %d taxa × %d samples\n", nrow(wref_mat), ncol(wref_mat)))

# ── Load lookup tables ───────────────────────────────────────────────────────
load("~/deconvolve_github_persicomaria/FULL/codechuncks/DataRR/CHEMnamsKEGGCMPDwithGlycansWithInv.rda")
load("~/deconvolve_github_persicomaria/FULL/codechuncks/DataRR/newNAMSnewNAMSinv.rda")

# ── MOFA weights and top feature drivers ─────────────────────────────────────
mofa_weights <- get_weights(mofa_B, as.data.frame = TRUE) %>%
  as_tibble() %>%
  rename(feature = feature, view = view, factor = factor, loading = value)

extract_top_features <- function(factor_name, view_name, n_top = 20) {
  mofa_weights %>%
    dplyr::filter(factor == factor_name, view == view_name) %>%
    arrange(desc(abs(loading))) %>%
    slice_head(n = n_top) %>%
    mutate(
      direction      = ifelse(loading > 0, "positive", "negative"),
      feature_clean  = sub("_(hat_minus_start|ref_minus_start)$", "",
                           as.character(feature)),
      kegg_id        = sub("^dGRNLR_([^_]+)_.*$", "\\1", feature_clean),
      taxon_id       = sub("^dGRNLR_[^_]+_(.+)$", "\\1", feature_clean),
      chem_name      = unname(CHEMnamsKEGGCMPD[kegg_id]),
      species_name   = unname(newNAMS[taxon_id]),
      readable_label = paste0(
        ifelse(is.na(species_name), taxon_id, species_name), " | ",
        ifelse(is.na(chem_name),    kegg_id,  chem_name)
      )
    )
}

all_factor_drivers <- lapply(colnames(factors_matrix), function(fac) {
  traj_df    <- extract_top_features(fac, VIEW_TRAJ,    n_top = 20) %>% mutate(signal_type = "trajectory")
  cnvrgnz_df <- extract_top_features(fac, VIEW_CNVRGNZ, n_top = 20) %>% mutate(signal_type = "convergence")
  bind_rows(traj_df, cnvrgnz_df)
})
names(all_factor_drivers) <- colnames(factors_matrix)

TOP_N_PER_FACTOR <- 5

top_taxa_per_factor <- lapply(names(all_factor_drivers), function(fac) {
  df <- all_factor_drivers[[fac]] %>%
    dplyr::filter(signal_type == "trajectory") %>%
    slice_max(abs(loading), n = TOP_N_PER_FACTOR) %>%
    select(factor, taxon_id, species_name, loading) %>%
    mutate(source_factor = fac)
  if (nrow(df) < TOP_N_PER_FACTOR) {
    extra <- all_factor_drivers[[fac]] %>%
      dplyr::filter(signal_type == "attractor") %>%
      slice_max(abs(loading), n = TOP_N_PER_FACTOR - nrow(df)) %>%
      select(factor, taxon_id, species_name, loading) %>%
      mutate(source_factor = fac)
    df <- bind_rows(df, extra)
  }
  df
})
names(top_taxa_per_factor) <- names(all_factor_drivers)

top_taxa_df <- bind_rows(top_taxa_per_factor) %>%
  distinct(taxon_id, .keep_all = FALSE) %>%
  { left_join(data.frame(taxon_id = .$taxon_id),
              bind_rows(top_taxa_per_factor) %>% distinct(taxon_id, .keep_all = TRUE),
              by = "taxon_id") }

cat(sprintf("\nTop taxa selected: %d (across %d factors, top %d each)\n",
            nrow(top_taxa_df), length(all_factor_drivers), TOP_N_PER_FACTOR))

missing_taxa <- setdiff(top_taxa_df$taxon_id, rownames(wref_mat))
if (length(missing_taxa) > 0)
  warning(sprintf("%d selected taxa not found in wRef matrix: %s",
                  length(missing_taxa), paste(missing_taxa, collapse = ", ")))

taxa_to_show <- intersect(top_taxa_df$taxon_id, rownames(wref_mat))

# ── Align matrices to hc_final order ─────────────────────────────────────────
sample_order        <- rownames(score_matrix)
abund_mat           <- wref_mat[taxa_to_show, sample_order, drop = FALSE]

score_matrix_scaled <- score_matrix_scaled[hc_final$labels, , drop = FALSE]

abund_mat_log   <- log10(abund_mat)
abund_mat_right <- t(abund_mat_log)[rownames(score_matrix_scaled), ]
abund_mat_right[is.infinite(abund_mat_right)] <- NA

row_labels_right <- ifelse(
  is.na(newNAMS[rownames(abund_mat)]),
  rownames(abund_mat),
  newNAMS[rownames(abund_mat)]
)
colnames(abund_mat_right) <- row_labels_right

# ── Factor classification ────────────────────────────────────────────────────
classify_factor <- function(r2_row) {
  traj    <- r2_row[VIEW_TRAJ]
  cnvrgnz <- r2_row[VIEW_CNVRGNZ]
  if (max(traj, cnvrgnz, na.rm = TRUE) < 0.01) return("weak")
  ratio <- traj / (traj + cnvrgnz + 1e-9)
  if (ratio > 0.65) return("patient_driven")
  if (ratio < 0.35) return("cnvrgnz")
  return("mixed")
}

factor_classes        <- apply(var_exp, 1, classify_factor)
total_r2_per_factor   <- rowSums(var_exp, na.rm = TRUE)
original_colnames     <- colnames(score_matrix)
factor_names          <- colnames(score_matrix_scaled)

display_colnames <- paste0(
  original_colnames, "\n",
  "(", factor_classes[original_colnames], ")\n",
  "R²=", round(total_r2_per_factor[original_colnames] * 100, 1), "%"
)

# ── Annotation data frames ───────────────────────────────────────────────────
meta_aligned <- metadata[match(rownames(factors_matrix), metadata$sample), ]

annotation_row <- data.frame(
  Route     = as.character(meta_aligned$route),
  CRC_stage = as.character(meta_aligned$CRC_stage),
  Pred_err  = meta_aligned$pred_err,
  row.names = meta_aligned$sample,
  stringsAsFactors = FALSE
)
annotation_row_ord <- annotation_row[hc_final$labels, ]

annotation_col <- data.frame(
  Factor_class = factor(factor_classes[factor_names]),
  R2_traj      = var_exp[factor_names, VIEW_TRAJ],
  R2_cnvrgnz   = var_exp[factor_names, VIEW_CNVRGNZ],
  row.names    = factor_names,
  stringsAsFactors = FALSE
)

factor_block <- top_taxa_df$source_factor[match(taxa_to_show, top_taxa_df$taxon_id)]

annotation_row_right <- data.frame(
  Source_factor = factor(factor_block),
  row.names     = taxa_to_show,
  stringsAsFactors = FALSE
)

# ── Save everything the Quarto doc needs ─────────────────────────────────────
save(
  # matrices
  score_matrix_scaled,
  abund_mat_right,
  # clustering
  hc_final,
  hc_clusters,
  HC_K,
  # annotations
  annotation_row_ord,
  annotation_col,
  annotation_row_right,
  # display helpers
  display_colnames,
  factor_names,
  factor_classes,
  total_r2_per_factor,
  original_colnames,
  row_labels_right,
  taxa_to_show,
  top_taxa_df,
  factor_block,
  # variance explained
  var_exp,
  # view name constants
  VIEW_TRAJ, VIEW_ATTR, VIEW_CNVRGNZ,
  # metadata (updated with route)
  metadata,
  # all factor drivers (for downstream use)
  all_factor_drivers,
  file = "heatmap_inputs.rda"
)
cat("  Saved: heatmap_inputs.rda\n")

# =============================================================================
# STEP 6 — Rename MOFA features for visualisation
# =============================================================================
cat("\n=== STEP 6: Renaming MOFA features for visualisation ===\n")

rename_mofa_features <- function(mofa_obj,
                                 chem_lookup,
                                 species_lookup,
                                 max_species_chars = 12,
                                 max_chem_chars    = 10) {
  for (view_name in views_names(mofa_obj)) {
    old_names <- features_names(mofa_obj)[[view_name]]

    clean    <- sub("_(hat_minus_start|hat_minus_ref|ref_minus_start)$", "", old_names)
    kegg_id  <- sub("^dGRNLR_([^_]+)_.*$", "\\1", clean)
    taxon_id <- sub("^dGRNLR_[^_]+_(.+)$", "\\1", clean)

    chem_name    <- unname(chem_lookup[kegg_id])
    species_name <- unname(species_lookup[taxon_id])

    chem_short <- ifelse(
      is.na(chem_name), kegg_id,
      substr(chem_name, 1, max_chem_chars)
    )

    species_short <- mapply(function(sn, tid) {
      if (is.na(species_lookup[tid]))
        return(substr(tid, 1, max_species_chars))
      parts <- strsplit(sn, "_")[[1]]
      if (length(parts) >= 2)
        paste0(substr(parts[1], 1, 1), ".", parts[2])
      else
        substr(sn, 1, max_species_chars)
    }, species_name, taxon_id, SIMPLIFY = TRUE, USE.NAMES = FALSE)

    new_names <- make.unique(paste0(species_short, " | ", chem_short), sep = "_")
    features_names(mofa_obj)[[view_name]] <- new_names
  }
  mofa_obj
}

mofa_B_labeled <- rename_mofa_features(
  mofa_obj       = mofa_B,
  chem_lookup    = CHEMnamsKEGGCMPD,
  species_lookup = newNAMS
)

save(mofa_B, mofa_B_labeled, file = "mofa_labeled.rda")
cat("  Saved: mofa_labeled.rda\n")

# =============================================================================
cat("\n=== Pre-processing complete. You can now render the Quarto report. ===\n")
# =============================================================================

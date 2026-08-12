---
title: "Cohort Level: pca biplot for all the D vectors (dStart,dHat,dRef) of Healthy individuals towards their closest associated references "
format:
  gfm:
    toc: true
    toc-depth: 2
    keep-md: true
    fig-format: png
  html:
   theme: cosmo
   toc: true
   toc-depth: 3
   toc-location: left
   number-sections: true
   code-fold: true
   code-tools: true
   fig-width: 12
   fig-height: 9
   fig-responsive: true
   self-contained: true
execute:
  echo: true
  warning: false
  message: false
  cache: false

editor:
  markdown:
   wrap: 72

bibliography: mofa_references.bib
nocite: '@*'
---

# Purpose

> **Objective.**
> Describe the scientific objective of this workflow and the question it
> addresses within the deconvolution pipeline.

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
| | | |

# Outputs

| Output | Type | Description |
|--------|------|-------------|
| | | |

# Assumptions

::: {.callout-note}
List the assumptions that must hold before executing this workflow
(e.g. upstream objects that must be in the R environment, pre-processing
steps that must have completed).
:::

# Methodological decisions

Explain the principal methodological choices adopted in this workflow and
their rationale (e.g. distance metric, clustering algorithm, colour scale).

# Main functions

| Function / source | Role |
|-------------------|------|
| | |

# Example

Describe one representative use case. Non-executed code illustrating the
calling pattern:


::: {.cell}

```{.r .cell-code}
library(conflicted)
conflict_prefer("select",   "dplyr")
conflict_prefer("filter",   "dplyr")
conflict_prefer("rename",   "dplyr")
conflict_prefer("mutate",   "dplyr")
conflict_prefer("summarise","dplyr")
conflict_prefer("lag",      "dplyr")
conflict_prefer("dist", "stats")
conflicts_prefer(compositions::`%*%`)
conflicts_prefer(base::`%*%`)
conflicts_prefer(compositions::var)
conflicts_prefer(stats::var)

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

# Re-run your Chunk 2 execution
# ── 1. Paths outside the repo ───────────────────────────────────────────────
# ── 1. Setup & Path Definitions ─────────────────────────────────────────────
# Optional: install.packages("here") for automatic project-root tracking
library(here) 

# Base & Project paths
BASE_DIR     <- "/home/maria/deconvolve_github_persicomaria/FULL/codechuncks"
RDATA_DIR    <- file.path(BASE_DIR, "ReverseB_Smat_18Sept2025")

# Safely expand tilde for home directory
ROOT_PROJECT <- path.expand("~/deconvolve_github_persicomaria/testing_fullVignette_dcvltn_project")

DATA_DIR     <- file.path(ROOT_PROJECT, "data")
SRC_DIR      <- file.path(ROOT_PROJECT, "src")
#FIG_DIR      <- file.path(ROOT_PROJECT, "..", "figures2")
FIG_DIR      <- file.path(ROOT_PROJECT, "figures2")
# ── 2. Source R Scripts ──────────────────────────────────────────────────────
source(file.path(SRC_DIR, "helpers_pcabiplot.v4.R"))
source(file.path(SRC_DIR, "load_vector_inclusive.v9.R"))
source(file.path(SRC_DIR, "make_pca_biplot.v6.R"))
source(file.path(SRC_DIR, "wVec2Mat_dVec2Mat.R"))

# ── 3. Load Data ─────────────────────────────────────────────────────────────
load(file.path(DATA_DIR, "newNAMSnewNAMSinv.rda"))
load(file.path(DATA_DIR, "CHEMnamsKEGGCMPDwithGlycansWithInv.rda"))
load(file.path(DATA_DIR, "indiStringPairs.rda"))
load(file.path(DATA_DIR, "newSmatrix18Sept2025YesFilterForLowCurrencyMetabNoDupl.rda"))

Smat <- as.matrix(SMAT2025lowCurrencyMetabFilteredOut.nodupl)
dim(Smat)

load(file.path(DATA_DIR, "pred_err_matrix.rda"))

# ── 4. Data Processing ───────────────────────────────────────────────────────
pred_err_matrix_revB <- pred_err_matrix

# Subset rows 'hea1'..'hea32' and columns 'pat1'..'pat22'
rows_to_keep <- paste0("hea", 1:32)
cols_to_keep <- paste0("pat", 1:22)

PEMB <- pred_err_matrix_revB[rows_to_keep, cols_to_keep]
dim(PEMB)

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


# Check if PEMB has missing values or infinite values
PEMB_clean <- PEMB
PEMB_clean[is.na(PEMB_clean) | is.infinite(PEMB_clean)] <- 0

# If you don't strictly need to highlight min/max prediction error points, pass NULL:
# pred_error = NULL
```
:::



::: {.cell}

```{.r .cell-code}
wref_list <- load_vector_inclusive("wref", indiStringPairs, cache_name = "wref_list",RDATA_DIR)

what_list <- load_vector_inclusive("what", indiStringPairs, cache_name = "what_list",RDATA_DIR)

wstart_list <- load_vector_inclusive("wstart", indiStringPairs, cache_name = "wstart_list",RDATA_DIR)

#str(wstart_list)


######################## DERIVE MATRIX OF WREF ######################################################
wmat_ref   <- wlist_to_wmat(wref_list,   Smat, "wref")
wmat_hat   <- wlist_to_wmat(what_list,   Smat, "what")
wmat_start   <- wlist_to_wmat(wstart_list,   Smat, "wstart")

dmat_ref   <- wmat_to_dvec_mat(Smat, wmat_ref)
dmat_hat   <- wmat_to_dvec_mat(Smat, wmat_hat)
dmat_start   <- wmat_to_dvec_mat(Smat, wmat_start)
dmat_hat[1:5,1:5]

dvec_mat_features_x_samples <- cbind(dmat_ref, dmat_start, dmat_hat)
colnames(dvec_mat_features_x_samples)
cat(sprintf("Smat:  %d metabolites  ×  %d species\n",
            nrow(Smat), ncol(Smat)))
cat(sprintf(
  "d-vector matrix:  %d modules  ×  %d individuals (%d wref | %d wstart | %d what)\n",
  nrow(dvec_mat_features_x_samples),
  ncol(dvec_mat_features_x_samples),
  ncol(dmat_ref), ncol(dmat_start), ncol(dmat_hat)))

#d-vector matrix:  4195 modules  ×  45 individuals (22 wref | 1 wstart | 22 what)

cat("Categories present:",
    paste(unique(sub("__.*", "", colnames(dvec_mat_features_x_samples))),
          collapse = ", "), "\n")

filter_by_variance <- function(mat, threshold = 0) {
  feature_vars <- apply(mat, 1, var, na.rm = TRUE)
  keep <- which(feature_vars > threshold)
  if (length(keep) < nrow(mat))
    message(sprintf("Variance filter: keeping %d / %d features (threshold = %g)",
                    length(keep), nrow(mat), threshold))
  mat[keep, , drop = FALSE]
}


params <- list(
  show_loadings = TRUE,
  loading_mode  = "top_n",
  top_n         = 1L,
  criterion     = "quadrant_top_n",#"magnitude",params$criterion <-
  pcRange       = 1:2,
  arrow_scale   = 128L,
  var_threshold = 10L,
  save_pdf      = TRUE,
  exp_flag      = "dvectors"
)


dvec_mat_filtered <- filter_by_variance(dvec_mat_features_x_samples,
                                        threshold = params$var_threshold)
cat("Dimension of filtered d-vector matrix:", dim(dvec_mat_filtered), "\n")

stopifnot(
  exists("dvec_mat_filtered"),
  is.matrix(dvec_mat_filtered),
  nrow(dvec_mat_filtered) > 0
)
message("✔ dvec_mat_filtered ready: ", nrow(dvec_mat_filtered), " features × ",
        ncol(dvec_mat_filtered), " samples")
# ✔ dvec_mat_filtered ready: 2816 features × 45 samples
head(dvec_mat_filtered)
```
:::




::: {.cell}

```{.r .cell-code}
library(ggplot2)
library(dplyr)
library(ggrepel) # ← Add this line

# Re-run your Chunk 2 execution
# ── 1. Run PCA ───────────────────────────────────────────────────────────────
mat_for_pca <- t(dvec_mat_filtered)
pr          <- prcomp(mat_for_pca, center = TRUE, scale. = TRUE)

scores        <- as.data.frame(pr$x)
scores$sample <- rownames(scores)

# ── 2. Build segments data frame manually for all 32 individuals ─────────────
scores_all_hea <- scores %>%
  dplyr::filter(grepl("^(wstart|what|wref)__hea([1-9]|[12][0-9]|3[0-2])_pat", sample)) %>%
  dplyr::mutate(
    category = sub("__.*", "", sample),
    hea_pat  = sub(".*__(hea[0-9]+_pat[0-9]+).*", "\\1", sample),
    hea      = sub("_pat.*", "", hea_pat),
    pat      = sub(".*_pat", "", hea_pat)
  )

what_df  <- scores_all_hea %>% dplyr::filter(category == "what")
ref_df   <- scores_all_hea %>% dplyr::filter(category == "wref")
start_df <- scores_all_hea %>% dplyr::filter(category == "wstart")

segments <- what_df %>%
  dplyr::select(sample_what = sample, hea_pat, hea, pat, PC1_what = PC1, PC2_what = PC2) %>%
  dplyr::left_join(
    ref_df %>% dplyr::select(sample_ref = sample, hea_pat, PC1_ref = PC1, PC2_ref = PC2),
    by = "hea_pat"
  ) %>%
  dplyr::left_join(
    start_df %>% dplyr::select(sample_start = sample, hea_pat, PC1_start = PC1, PC2_start = PC2),
    by = "hea_pat"
  )

# ── 3. Call make_pca_biplot with show_segments = FALSE ───────────────────────
biplot_out <- make_pca_biplot(
  pr                   = pr,
  pcRange              = params$pcRange,
  arrow_scale          = params$arrow_scale,
  loading_scale_factor = 9.0,
  show_loadings        = params$show_loadings,
  loading_mode         = params$loading_mode,
  top_n                = params$top_n,
  criterion            = "sector_top_n",
  chem_name_map        = CHEMnamsKEGGCMPD,
  show_segments        = FALSE,               # ← Set to FALSE to bypass internal pivot crash
  exp_flag             = "allHea2Closest",
  save_pdf             = params$save_pdf,
  pred_error           = NULL
)

# ── 4. Render plot with your manual segment layers ───────────────────────────
biplot_out$plot +
  geom_segment(
    data = segments,
    aes(
      x = PC1_start, y = PC2_start,
      xend = PC1_what, yend = PC2_what
    ),
    linetype = "dashed",
    colour = "grey60"
  ) +
  geom_segment(
    data = segments,
    aes(
      x = PC1_what, y = PC2_what,
      xend = PC1_ref, yend = PC2_ref
    ),
    linetype = "dashed",
    colour = "grey60"
  )

# ── 1. Create the complete plot object ───────────────────────────────────────
final_plot <- biplot_out$plot +
  geom_segment(
    data = segments,
    aes(x = PC1_start, y = PC2_start, xend = PC1_what, yend = PC2_what),
    linetype = "dashed", colour = "grey60"
  ) +
  geom_segment(
    data = segments,
    aes(x = PC1_what, y = PC2_what, xend = PC1_ref, yend = PC2_ref),
    linetype = "dashed", colour = "grey60"
  )

# ── 2. Display plot in Quarto document ──────────────────────────────────────
final_plot

# ── 3. Save as PNG to FIG_DIR ────────────────────────────────────────────────
# Ensure directory exists before saving
if (!dir.exists(FIG_DIR)) {
  dir.create(FIG_DIR, recursive = TRUE)
}

# Save PNG
ggsave(
  filename = file.path(FIG_DIR, "pca_biplot_allHea.png"),
  plot     = final_plot,
  width    = 16,
  height   = 12,
  dpi      = 300
)
```
:::




::: {.cell}

```{.r .cell-code}
#library(ggplot2)
#library(dplyr)
#library(ggrepel) # ← Add this line

# Re-run your Chunk 2 execution
# ── 1. Run PCA ───────────────────────────────────────────────────────────────
#mat_for_pca <- t(dvec_mat_filtered)
#pr          <- prcomp(mat_for_pca, center = TRUE, scale. = TRUE)

# ── Extract and parse scores ──────────────────────────────────────────────────
scores_all_hea <- scores %>%
  dplyr::filter(grepl("^(wstart|what|wref)__hea([1-9]|[12][0-9]|3[0-2])", sample)) %>%
  dplyr::mutate(
    category = sub("__.*", "", sample),
    hea_pat  = ifelse(grepl("_pat", sample), sub(".*__(hea[0-9]+_pat[0-9]+).*", "\\1", sample), NA_character_),
    hea      = sub(".*__(hea[0-9]+).*", "\\1", sample),
    pat      = ifelse(grepl("_pat", sample), sub(".*_pat", "", sample), NA_character_)
  )

what_df  <- scores_all_hea %>% dplyr::filter(category == "what")
ref_df   <- scores_all_hea %>% dplyr::filter(category == "wref")
start_df <- scores_all_hea %>% dplyr::filter(category == "wstart")

# ── Join 'what' and 'wref' by full pair (hea_pat) ─────────────────────────────
segments <- what_df %>%
  dplyr::select(sample_what = sample, hea_pat, hea, pat, PC1_what = PC1, PC2_what = PC2) %>%
  dplyr::left_join(
    ref_df %>% dplyr::select(sample_ref = sample, hea_pat, PC1_ref = PC1, PC2_ref = PC2),
    by = "hea_pat"
  )

# ── Join 'wstart' (Try exact hea_pat first, fall back to hea if needed) ────────
if ("hea_pat" %in% colnames(start_df) && any(!is.na(start_df$hea_pat))) {
  segments <- segments %>%
    dplyr::left_join(
      start_df %>% dplyr::select(hea_pat, PC1_start = PC1, PC2_start = PC2),
      by = "hea_pat"
    )
} else {
  # Fallback: Join wstart purely by individual 'hea'
  segments <- segments %>%
    dplyr::left_join(
      start_df %>% dplyr::select(hea, PC1_start = PC1, PC2_start = PC2),
      by = "hea"
    )
}

# ── Remove any remaining rows with missing segment data ───────────────────────
segments_clean <- segments %>%
  dplyr::filter(!is.na(PC1_start) & !is.na(PC1_what) & !is.na(PC1_ref))

message(sprintf("Rendering %d complete trajectory segments out of %d total.", nrow(segments_clean), nrow(segments)))

final_plot <- biplot_out$plot +
  # Segment 1: wstart ──> what
  geom_segment(
    data = segments_clean,
    aes(x = PC1_start, y = PC2_start, xend = PC1_what, yend = PC2_what),
    linetype = "dashed",
    colour   = "grey",
    linewidth = 0.6,
    alpha    = 0.7,
    na.rm    = TRUE
  ) +
  # Segment 2: what ──> wref
  geom_segment(
    data = segments_clean,
    aes(x = PC1_what, y = PC2_what, xend = PC1_ref, yend = PC2_ref),
    linetype = "dashed",
    colour   = "firebrick",
    linewidth = 0.6,
    alpha    = 0.7,
    na.rm    = TRUE
  )

# Display & Save
final_plot

ggsave(
  filename = file.path(FIG_DIR, "pca_biplot_WithConnectors_allHea.png"),
  plot     = final_plot,
  width    = 16,
  height   = 12,
  dpi      = 300
)
```
:::




::: {.cell}

```{.r .cell-code}
# ── 1. Create w-matrices from loaded lists ────────────────────────────────────
#wmat_ref   <- wlist_to_wmat(wref_list,   Smat, "wref")
#wmat_hat   <- wlist_to_wmat(what_list,   Smat, "what")
#wmat_start <- wlist_to_wmat(wstart_list, Smat, "wstart")

# Stack horizontally (species in rows x samples in columns)
wvec_mat_features_x_samples <- cbind(wmat_ref, wmat_start, wmat_hat)

# ── 2. Variance Filtering (optional but recommended) ─────────────────────────
# Keep species with variance above threshold (or use var_threshold from params)
thresh <- if (!is.null(params$var_threshold)) params$var_threshold else 0
species_vars <- apply(wvec_mat_features_x_samples, 1, var, na.rm = TRUE)

wvec_mat_filtered <- wvec_mat_features_x_samples[species_vars > thresh, ]

message(sprintf(
  "✔ wvec_mat_filtered ready: %d species × %d samples",
  nrow(wvec_mat_filtered), ncol(wvec_mat_filtered)
))
```
:::



::: {.cell}

```{.r .cell-code}
library(ggplot2)
library(dplyr)
library(ggrepel)

# ── 1. Run PCA on transposed species matrix ───────────────────────────────────
mat_for_pca_w <- t(wvec_mat_filtered)
pr_w          <- prcomp(mat_for_pca_w, center = TRUE, scale. = TRUE)

library(ggplot2)
library(dplyr)
library(ggrepel)

# 1. Extract scores matrix
scores_w        <- as.data.frame(pr_w$x)
scores_w$sample <- rownames(scores_w)

# 2. Parse exact components using strsplit / regex
scores_all_hea_w <- scores_w %>%
  dplyr::filter(grepl("^(wstart|what|wref)__", sample)) %>%
  dplyr::mutate(
    # Extract category before '__'
    category = sub("__.*", "", sample),
    
    # Extract pair ID after '__' (e.g. "hea1_pat17")
    hea_pat  = sub(".*__", "", sample),
    
    # Extract individual ID (e.g. "hea1")
    hea      = sub("_pat.*", "", hea_pat),
    
    # Extract patient ID number (e.g. "17")
    pat      = sub(".*_pat", "", hea_pat)
  )

# Verify that points are now non-empty:
message(sprintf("Found %d sample score points in w-vector PCA.", nrow(scores_all_hea_w)))
head(scores_all_hea_w[, c("sample", "category", "hea_pat", "hea", "PC1", "PC2")])

# ── 3. Separate categories and build trajectory segments ──────────────────────
what_df  <- scores_all_hea_w %>% dplyr::filter(category == "what")
ref_df   <- scores_all_hea_w %>% dplyr::filter(category == "wref")
start_df <- scores_all_hea_w %>% dplyr::filter(category == "wstart")

# Pair wstart -> what -> wref by hea_pat
segments_w <- what_df %>%
  dplyr::select(sample_what = sample, hea_pat, hea, pat, PC1_what = PC1, PC2_what = PC2) %>%
  dplyr::left_join(
    ref_df %>% dplyr::select(sample_ref = sample, hea_pat, PC1_ref = PC1, PC2_ref = PC2),
    by = "hea_pat"
  )

# Attach wstart coordinates
if ("hea_pat" %in% colnames(start_df) && any(start_df$hea_pat %in% segments_w$hea_pat)) {
  segments_w <- segments_w %>%
    dplyr::left_join(
      start_df %>% dplyr::select(hea_pat, PC1_start = PC1, PC2_start = PC2),
      by = "hea_pat"
    )
} else {
  segments_w <- segments_w %>%
    dplyr::left_join(
      start_df %>% dplyr::select(hea, PC1_start = PC1, PC2_start = PC2),
      by = "hea"
    )
}

segments_w_clean <- segments_w %>%
  dplyr::filter(!is.na(PC1_start) & !is.na(PC1_what) & !is.na(PC1_ref))

# ── 4. Generate Biplot and Overlay Sample Points + Trajectories ───────────────
biplot_out_w <- make_pca_biplot(
  pr                   = pr_w,
  pcRange              = params$pcRange,
  arrow_scale          = params$arrow_scale,
  loading_scale_factor = 9.0,
  show_loadings        = params$show_loadings,
  loading_mode         = params$loading_mode,
  top_n                = params$top_n,
  criterion            = "sector_top_n",
  chem_name_map        = NULL,
  show_segments        = FALSE,
  exp_flag             = "allHea2Closest",
  save_pdf             = params$save_pdf,
  pred_error           = NULL
)

# Render plot with visible score points and labels
final_wvec_plot <- biplot_out_w$plot +
  # Trajectory line: wstart -> what
  geom_segment(
    data     = segments_w_clean,
    aes(x = PC1_start, y = PC2_start, xend = PC1_what, yend = PC2_what),
    linetype = "dashed", colour = "navy", linewidth = 0.5, alpha = 0.6, na.rm = TRUE
  ) +
  # Trajectory line: what -> wref
  geom_segment(
    data     = segments_w_clean,
    aes(x = PC1_what, y = PC2_what, xend = PC1_ref, yend = PC2_ref),
    linetype = "dashed", colour = "firebrick", linewidth = 0.5, alpha = 0.6, na.rm = TRUE
  ) +
  # Score points (hea individuals)
  geom_point(
    data  = scores_all_hea_w,
    aes(x = PC1, y = PC2, color = category),
    size  = 3,
    alpha = 0.85
  ) +
  # Individual sample labels
  geom_text_repel(
    data          = scores_all_hea_w,
    aes(x = PC1, y = PC2, label = hea_pat),
    size          = 2.8,
    max.overlaps  = 25,
    segment.color = "grey80"
  ) +
  scale_color_manual(values = c("wstart" = "gold3", "what" = "blue3", "wref" = "red3"))

# Display & Save
final_wvec_plot

ggsave(
  filename = file.path(FIG_DIR, "pca_biplot_wvectors_allHea.png"),
  plot     = final_wvec_plot,
  width    = 16,
  height   = 12,
  dpi      = 300
)
```
:::




::: {.cell}

```{.r .cell-code}
library(ggplot2)
library(dplyr)
library(ggrepel)

# ── 1. Calculate Variance Explained for Axis Labels ──────────────────────────
var_exp <- round(100 * (pr_w$sdev^2 / sum(pr_w$sdev^2)), 1)

# ── 2. Extract Top Species Loadings (Arrows) ──────────────────────────────────
loadings_df <- as.data.frame(pr_w$rotation)
loadings_df$species <- rownames(loadings_df)

# Calculate loading magnitude (distance from origin in PC1-PC2 space)
loadings_df <- loadings_df %>%
  dplyr::mutate(magnitude = sqrt(PC1^2 + PC2^2)) %>%
  dplyr::arrange(desc(magnitude))

# Select top N taxa to display (e.g., top 10 species)
top_taxa_n <- 10
top_loadings <- head(loadings_df, top_taxa_n)

# Arrow scaling factor so taxa arrows fit nicely around the sample score range
arrow_scale_factor <- min(max(abs(scores_all_hea_w$PC1)), max(abs(scores_all_hea_w$PC2))) / max(top_loadings$magnitude) * 1.5

top_loadings <- top_loadings %>%
  dplyr::mutate(
    PC1_scaled = PC1 * arrow_scale_factor,
    PC2_scaled = PC2 * arrow_scale_factor
  )

# ── 3. Build Full Biplot Canvas ──────────────────────────────────────────────
final_wvec_plot <- ggplot() +
  # --- Layer A: Trajectory Segments (wstart -> what -> wref) ---
  geom_segment(
    data     = segments_w_clean,
    aes(x = PC1_start, y = PC2_start, xend = PC1_what, yend = PC2_what),
    linetype = "dashed", colour = "navy", linewidth = 0.5, alpha = 0.6, na.rm = TRUE
  ) +
  geom_segment(
    data     = segments_w_clean,
    aes(x = PC1_what, y = PC2_what, xend = PC1_ref, yend = PC2_ref),
    linetype = "dashed", colour = "firebrick", linewidth = 0.5, alpha = 0.6, na.rm = TRUE
  ) +
  
  # --- Layer B: Taxa Loading Arrows & Labels ---
  geom_segment(
    data     = top_loadings,
    aes(x = 0, y = 0, xend = PC1_scaled, yend = PC2_scaled),
    arrow    = arrow(length = unit(0.2, "cm")),
    color    = "darkgreen", linewidth = 0.7, alpha = 0.8
  ) +
  geom_text_repel(
    data          = top_loadings,
    aes(x = PC1_scaled, y = PC2_scaled, label = species),
    color         = "darkgreen",
    fontface      = "bold",
    size          = 3.2,
    segment.color = "grey70",
    max.overlaps  = 20
  ) +
  
  # --- Layer C: Individual Sample Scores (hea1..hea32) ---
  geom_point(
    data    = scores_all_hea_w,
    aes(x = PC1, y = PC2, color = category),
    size    = 3.2,
    alpha   = 0.9
  ) +
  geom_text_repel(
    data          = scores_all_hea_w,
    aes(x = PC1, y = PC2, label = hea_pat),
    size          = 2.8,
    max.overlaps  = 25,
    segment.color = "grey80"
  ) +
  
  # --- Formatting & Aesthetics ---
  scale_color_manual(
    name   = "Category",
    values = c("wstart" = "gold3", "what" = "blue3", "wref" = "red3")
  ) +
  labs(
    title    = "w-Vector PCA Biplot (Species Composition Trajectories)",
    x        = sprintf("PC1 (%.1f%%)", var_exp[1]),
    y        = sprintf("PC2 (%.1f%%)", var_exp[2])
  ) +
  theme_bw(base_size = 13) +
  theme(
    panel.grid.minor = element_blank(),
    plot.title       = element_text(face = "bold", hjust = 0.5)
  )

# Display & Save
final_wvec_plot

if (!dir.exists(FIG_DIR)) dir.create(FIG_DIR, recursive = TRUE)

ggsave(
  filename = file.path(FIG_DIR, "pca_biplot_wvectors_allHea.png"),
  plot     = final_wvec_plot,
  width    = 16,
  height   = 12,
  dpi      = 300
)
```
:::


# Interpretation

Explain how the outputs should be read — computationally (what the numbers
mean) and biologically (what they imply for the CRC cohort).

# Cohort-level microbiome and metabolome PCA biplots


- [Purpose](#purpose)
- [Scope](#scope)
- [Workflow overview](#workflow-overview)
- [Inputs](#inputs)
- [Outputs](#outputs)
- [Assumptions](#assumptions)
- [Methodological decisions](#methodological-decisions)
- [Main functions](#main-functions)
- [Analysis](#analysis)
- [Interpretation](#interpretation)

# Purpose

> **Objective.** Compare the healthy starting communities, their
> deconvolution-derived communities, and CRC reference communities in
> two complementary PCA spaces: microbial composition and predicted
> metabolic potential. The workflow asks whether deconvolution moves
> each healthy profile toward its selected CRC reference and whether the
> selected references occupy distinct positions relative to the complete
> set of CRC candidate attractors.

# Scope

This is a cohort-level descriptive workflow. It visualises the geometry
of the deconvolution results but does not perform hypothesis testing,
estimate classification accuracy, or establish causal relationships.
Distances and directions in the biplots should therefore be interpreted
as exploratory patterns that can motivate targeted downstream analyses.

Two representations are analysed:

- **Microbiome space:** bacterial weight vectors (`wstart`, `what`, and
  `wref`) after a centred log-ratio (CLR) transformation.
- **Metabolome space:** derived PRMT metabolite-score vectors calculated
  as `Smat %*% w`, including all 22 CRC reference profiles so that the
  13 non-selected candidates remain visible as background attractors.

# Workflow overview

``` mermaid
flowchart TD
    A["Deconvolution weight vectors"] --> B["Align species and build w matrices"]
    S["Sensing matrix Smat"] --> C["Derive metabolite-score vectors"]
    B --> D["Variance filter and CLR"]
    B --> C
    D --> E["Microbiome PCA biplot"]
    C --> F["Variance filter and scaled PCA"]
    F --> G["Metabolome PCA biplot"]
    G --> H["Selected vs candidate attractors"]
```

The microbiome branch describes changes in community composition. The
metabolome branch projects the same communities through `Smat` to
compare their predicted metabolic consequences.

# Inputs

| Input | File / object | Description |
|----|----|----|
| Sensing matrix | `SMAT2025lowCurrencyMetabFilteredOut.nodupl`, converted to `Smat` | Metabolite-by-species matrix used to map microbial weights to PRMT metabolite scores |
| Selected healthy–CRC pairs | `indiStringPairs` | Pair identifiers such as `hea27_pat6`; these define the selected reference attractor for each healthy profile. Integrity-checked at load time (32 pairs, one per hea) |
| Deconvolution results | Files in `RDATA_DIR` | Pair-specific objects from which `wstart`, `what`, and `wref` vectors are loaded |
| All CRC references | `wref_all22_list` | The sole source of `wRef` for both biplots: reference profiles for `pat1`–`pat22`, loaded once through the `hea1` anchor files (`wRef` depends only on the patient, not the loading anchor) |
| Prediction errors | `pred_err_matrix` | Healthy-by-patient error matrix used to recover the closest reference for each healthy individual |
| Taxonomy labels | `newNAMS` | Named mapping from bacterial taxonomic identifiers to readable names |
| Metabolite labels | `CHEMnamsKEGGCMPD` | Named mapping from metabolite or module identifiers to readable labels |
| PCA helper functions | `helpers_pcabiplot.v4.R`, `make_pca_biplot_metabolome.v12.R`, `make_pca_biplot_microbiome.v12.R` | Loading selection, score preparation, plotting, and export functions |
| Matrix conversion functions | `load_vector_inclusive.v9.R`, `wVec2Mat_dVec2Mat.R` | Load weight vectors, align species, and compute derived metabolite-score matrices |

# Outputs

| Output | Type | Description |
|----|----|----|
| `pr_w` | `prcomp` object | PCA fitted to CLR-transformed microbial profiles |
| Microbiome PCA biplot | `ggplot` plus PDF/PNG export (`allHEALTHYindiTowardsClosests`) | Positions of starting, estimated, and reference microbial communities with selected taxon loadings |
| `pr` | `prcomp` object | PCA fitted to variance-filtered derived metabolite-score profiles |
| `prepared_scores` | data frame | PCA coordinates and plotting metadata for 32 starts, 32 estimates, 9 selected references, and 13 candidate references |
| Metabolome PCA biplot | `ggplot` plus PDF/PNG export (`HEALTHYindiTowardsClosests`) | Cohort trajectories in metabolic space, with selected metabolite loadings and the full candidate-attractor background |
| `pred_err_df` | data frame | Minimum prediction error and closest CRC target for each healthy profile |

# Assumptions

> [!NOTE]
>
> The workflow assumes that upstream deconvolution has completed and
> that all paths in the setup chunk point to the corresponding data and
> source files.

- Every weight vector is numeric and named by species identifier.
- `rownames(wmat)` and `colnames(Smat)` are identical after alignment;
  this invariant is checked before matrix multiplication.
- Microbial weights are non-negative and each retained sample contains
  at least one positive value, as required by the pseudocount-based CLR
  step.
- The `hea1_pat1`–`hea1_pat22` files contain the same patient-specific
  `wref` profiles that would be obtained using another healthy anchor —
  `wref_all22_list` is therefore the single source used to build
  `wmat_ref` for both biplots. It is intentionally **not** merged with
  `wref_list` (the 32 hea-specific selections): merging would duplicate
  every patient under two different column names (its own selecting hea
  and the `hea1` anchor), producing overlapping duplicate points once
  labelled `wref` and once `candidate`.
- `indiStringPairs` contains 32 trajectories directed toward nine unique
  CRC references. Consequently, the all-reference analysis expects 13
  non-selected candidate attractors. Because every `wref` row here
  shares one arbitrary anchor hea prefix (`hea1_patY`), attractor status
  is determined by patient number (`match_by = "pat"` in
  `make_pca_biplot_microbiome()`, and the equivalent patient-number
  comparison in the metabolome score-preparation chunk), not by
  `heaX_patY` string membership in `indiStringPairs`.
- PCA is descriptive and assumes that Euclidean geometry is meaningful
  after the stated transformation and scaling choices.
- The names in `newNAMS` and `CHEMnamsKEGGCMPD` correspond to the
  identifiers used in the PCA loading matrices.

# Methodological decisions

### Microbiome PCA

Species with variance no greater than `0.5` across the combined `wref`,
`wstart`, and `what` profiles are removed. A pseudocount equal to half
the smallest positive retained abundance is substituted for zeros. The
CLR transformation is then calculated within each sample. PCA is fitted
with centering but without unit-variance scaling because the CLR
transformation already places the compositional profiles in log-ratio
coordinates.

### Derived-metabolome PCA

Microbial profiles are mapped to metabolite-score vectors by matrix
multiplication, `d = Smat %*% w`. Features with variance no greater than
`0.5` are removed, and PCA is fitted with both centering and
unit-variance scaling so metabolites with large numerical ranges do not
dominate solely because of scale.

All 22 patient reference profiles are included in the PCA fit, sourced
once from `wref_all22_list` and shared by both the microbiome and
metabolome pipelines. References selected by `indiStringPairs` are
labelled `wref` (matched by patient number, since every `wref` row
shares one arbitrary loading-anchor hea prefix); the remaining
references are labelled `candidate`. Including both groups in the fitted
PCA makes the background candidates part of the same coordinate system
rather than projecting them after the fact.

Loading arrows are selected with the helper functions using the
configured principal components and sector-based ranking. Arrow lengths
are multiplied for readability and should not be compared directly with
unscaled score coordinates.

# Main functions

| Function / source | Role |
|----|----|
| `load_vector_inclusive()` | Loads `wstart`, `what`, or `wref` from pair-specific deconvolution files while retaining the requested pair identifiers |
| `wlist_to_wmat()` | Aligns named weight vectors to the species columns of `Smat` and binds them into a species-by-sample matrix |
| `wmat_to_dvec_mat()` | Computes the derived metabolite-score matrix `Smat %*% wmat` after checking identifier alignment |
| `filter_by_variance()` | Removes rows whose cohort variance is at or below the configured threshold |
| `clr_transform()` | Replaces zeros with a pseudocount and calculates sample-wise CLR coordinates |
| `prcomp()` | Fits the microbiome and metabolome principal-component models |
| `make_pca_biplot_microbiome()` | Builds and exports the CLR microbiome PCA biplot; `match_by = "pat"` selects patient-number-based attractor matching, needed whenever `wref` rows share one loading-anchor hea prefix |
| `make_pca_biplot()` | Builds and exports the metabolome biplot, including candidate references and selected loading vectors |

# Analysis

The following executable chunks load the cohort-level objects, construct
the microbiome and derived-metabolome matrices, fit both PCA models, and
generate the two biplots. Rendering occurs in a clean R session, so
shared packages, functions, and objects are initialised in the setup
chunk before their first use.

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


# Base & Project paths
BASE_DIR     <- "/home/maria/deconvolve_github_persicomaria/FULL/codechuncks"
RDATA_DIR    <- file.path(BASE_DIR, "ReverseB_Smat_18Sept2025")

# Safely expand tilde for home directory
ROOT_PROJECT <- path.expand("~/deconvolve_github_persicomaria/testing_fullVignette_dcvltn_project")

DATA_DIR     <- file.path(ROOT_PROJECT, "data")
SRC_DIR      <- file.path(ROOT_PROJECT, "src")
FIG_DIR      <- file.path(ROOT_PROJECT, "figures")
# ── 2. Source R Scripts ──────────────────────────────────────────────────────
source(file.path(SRC_DIR, "helpers_pcabiplot.v4.R"))
source(file.path(SRC_DIR, "load_vector_inclusive.v9.R"))
source(file.path(SRC_DIR, "wVec2Mat_dVec2Mat.R"))
source(file.path(SRC_DIR, "make_pca_biplot_metabolome.v14.R"))
source(file.path(SRC_DIR, "make_pca_biplot_microbiome.v14.R"))
# ── 3. Load Data ─────────────────────────────────────────────────────────────
load(file.path(DATA_DIR, "newNAMSnewNAMSinv.rda"))
load(file.path(DATA_DIR, "CHEMnamsKEGGCMPDwithGlycansWithInv.rda"))
load(file.path(DATA_DIR, "newSmatrix18Sept2025YesFilterForLowCurrencyMetabNoDupl.rda"))
load(file.path(DATA_DIR, "pred_err_matrix.rda"))

Smat <- as.matrix(SMAT2025lowCurrencyMetabFilteredOut.nodupl)
dim(Smat)
```

    [1] 4195  320

``` r
# The 32-pair GLOBAL optimal-matching table: for every hea, the one pat the
# deconvolution algorithm selected as its closest attractor. Guarded here so
# any upstream corruption of this object is caught immediately, before it can
# silently produce a wrong attractor/candidate split downstream.
load(file.path(DATA_DIR, "indiStringPairs.rda"))
stopifnot(
  length(indiStringPairs) == 32,
  length(unique(sub("_pat.*", "", indiStringPairs))) == 32
)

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

# All 22 patient wRef profiles, loaded once via a single anchor hea (wRef
# depends only on the patient, not on which hea's file it's read from — this
# is the sole source used to build wmat_ref/dmat_ref below, for both the
# microbiome and metabolome PCAs, so every patient appears exactly once.
pat_all_pairs   <- paste0("hea1_pat", 1:22)
wref_all22_list <- load_vector_inclusive("wref", pat_all_pairs, cache_name = "wref_all22_list", RDATA_DIR)
length(wref_all22_list)  # sanity check — expect 22
```

    [1] 22

``` r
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
######################## DERIVE MATRICES ######################################################
# wRef is sourced once, from wref_all22_list (all 22 patients, one anchor
# hea) rather than from wref_list. wref_list's own 32 hea-specific entries
# would duplicate the same underlying wRef vectors under different names —
# once per hea's own selection, once per patient here — producing overlapping
# duplicate points downstream. wref_all22_list alone is already a complete,
# non-duplicated superset covering every patient.
wmat_ref   <- wlist_to_wmat(wref_all22_list, Smat, "wref")
wmat_ref[1:5,1:5]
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
dim(wmat_ref)
```

    [1] 320  22

``` r
wmat_hat   <- wlist_to_wmat(what_list,   Smat, "what")
dim(wmat_hat)
```

    [1] 320  32

``` r
wmat_start <- wlist_to_wmat(wstart_list, Smat, "wstart")
dim(wmat_start)
```

    [1] 320  32

``` r
dmat_ref   <- wmat_to_dvec_mat(Smat, wmat_ref)
dmat_ref[1:5,1:5]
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
dim(dmat_ref)
```

    [1] 4195   22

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
dmat_start <- wmat_to_dvec_mat(Smat, wmat_start)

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

var_exp_w <- round(100 * (pr_w$sdev^2 / sum(pr_w$sdev^2)), 1)
pc1_lab_w <- sprintf("PC1 (%.1f%%)", var_exp_w[1])
pc2_lab_w <- sprintf("PC2 (%.1f%%)", var_exp_w[2])
```

``` r
biplot_microbiome_out <- make_pca_biplot_microbiome(
  pr_w                   = pr_w,
  pcRange                = params$pcRange,
  top_n                  = 10,
  manual_taxa            = c("411470","349741"),  # Force-includes Ruminococcus gnavus Akkermansia_muciniphila 
  bact_name_map          = newNAMS,
  show_segments          = NULL,
  show_all_candidates    = TRUE,
  global_selected_pairs  = indiStringPairs,  # the 32-pair canonical optimal list
  match_by               = "pat",            # patient-number matching: wref rows here all
                                              # share one arbitrary anchor hea (hea1), so a
                                              # true attractor is identified by patient number,
                                              # not by hea_pat string membership
  exp_flag               = "allHEALTHYindiTowardsClosestsPatients",
  save_pdf               = params$save_pdf,
  save_png               = TRUE,
  fig_dir                = FIG_DIR
)

biplot_microbiome_out$plot
```

![](cl-microbiome-metabolomes-pca-biplot-v5_files/figure-commonmark/chunck2b-1.png)

Now we derive the pca-biplot for the estimated metabolomes.

``` r
# wstart / what / wref (all 22 patients) all come from chunck1 — no
# rebuilding needed here.
dvec_mat_features_x_samples <- cbind(dmat_ref, dmat_start, dmat_hat)  # 22 + 32 + 32 = 86 samples
dvec_mat_filtered <- filter_by_variance(dvec_mat_features_x_samples, threshold = params$var_threshold)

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
  exp_flag             = "HEALTHYindiTowardsClosestsPatients",
  save_pdf             = params$save_pdf,
  save_png             = TRUE,
  fig_dir              = FIG_DIR
)

biplot_out$plot
```

![](cl-microbiome-metabolomes-pca-biplot-v5_files/figure-commonmark/chunck4-1.png)

# Interpretation

The score coordinates show similarities among whole-community profiles.
Two points close together have similar profiles in the analysed
representation; points separated along PC1 or PC2 differ primarily in
the features with large loadings on that axis. The percentages in the
axis labels report the fraction of total variance explained by each
principal component.

For each healthy–CRC trajectory:

- `wstart` is the healthy starting state;
- `what` is the community estimated by deconvolution;
- `wref` is the selected CRC reference attractor;
- `candidate` denotes a CRC reference that was available but not
  selected for that trajectory.

An estimated point positioned closer to its selected reference than its
starting point is geometrically consistent with movement toward that
reference. This visual pattern should be checked using the
full-dimensional prediction error rather than inferred from a
two-dimensional projection alone. Conversely, overlap in PC1–PC2 does
not guarantee similarity on later components.

The microbiome biplot identifies taxa associated with the dominant
compositional gradients after CLR transformation. The metabolome biplot
asks whether those compositional movements translate into corresponding
changes in predicted metabolic potential. Loading arrows indicate the
direction in which a taxon or metabolite score increases; profiles
projected in the same direction tend to have higher values for that
feature.

The 13 pale-gold candidate references provide context for attractor
selection. If a predicted profile lies closer to an unselected candidate
than to its selected reference in the displayed plane, this is a
diagnostic observation, not by itself evidence of incorrect selection:
the deconvolution criterion uses the full feature space, while the
biplot displays only two components.

Biological interpretation should focus on reproducible patterns across
both spaces—for example, trajectories that move toward the same CRC
subgroup in microbial and metabolic coordinates—and on loading features
supported by external biological knowledge. PCA associations are
descriptive and do not demonstrate that a taxon causes a predicted
metabolic change.

<div id="refs" class="references csl-bib-body hanging-indent">

<div id="ref-argelaguet2018" class="csl-entry">

<span class="nocase">Argelaguet, Ricard et al.</span> 2018. “Multi-Omics
Factor Analysis.” *Molecular Systems Biology* 14 (8): e8124.

</div>

</div>

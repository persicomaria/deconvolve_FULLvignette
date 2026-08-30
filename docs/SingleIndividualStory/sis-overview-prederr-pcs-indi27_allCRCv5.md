# Single Individual Story: overview visualization functions for multiple trajectories toward all CRC individual attractors


- [Purpose](#purpose)
- [Scope](#scope)
- [Workflow overview](#workflow-overview)
- [Setup](#setup)
- [Build w-vector and d-vector
  matrices](#build-w-vector-and-d-vector-matrices)
  - [Microbiome PCA biplot (species
    composition)](#microbiome-pca-biplot-species-composition)
  - [Metabolome PCA biplot (KEGG module
    d-vectors)](#metabolome-pca-biplot-kegg-module-d-vectors)
- [Inputs](#inputs)
- [Outputs](#outputs)
- [Assumptions](#assumptions)
- [Methodological decisions](#methodological-decisions)
- [Main functions](#main-functions)
- [Example](#example)
- [Interpretation](#interpretation)
- [Session information](#session-information)

# Purpose

> **Objective.** For one representative healthy individual (`hea27`),
> visualise in PCA space where the deconvolution algorithm’s predicted
> community (`wHat`/`dHat`) lands relative to the healthy starting
> community (`wStart`/`dStart`) and relative to every one of the 22 CRC
> patient reference communities (`wRef`/`dRef`), not just the single
> patient the algorithm selected as the closest match.
>
> Two parallel PCA biplots address this question at two different
> biological levels: the **microbiome** level (bacterial species
> composition, `w`-vectors, CLR/Aitchison geometry) and the
> **metabolome** level (KEGG module d-vector profiles, `d`-vectors,
> standard Euclidean PCA). Both biplots use the same visual grammar —
> green for the starting state, blue for the predicted (“hat”) state,
> and gold for patient reference states, with point size distinguishing
> the single *selected attractor* patient from the 21 *non-attractor*
> patients shown for context.

# Scope

This document is an applied showcase for a single healthy individual
(`hea27`) evaluated against **all** 22 CRC patient references, not only
the one the deconvolution algorithm selected as the optimal target. It
assumes the raw per-pair deconvolution results (`.rda` files, one per
`heaX_patY` combination) already exist on disk, and that the canonical
32-pair optimal-matching table (`indiStringPairs`) has already been
computed elsewhere in the pipeline and saved to `indiStringPairs.rda`.

The document does not perform cohort-level aggregation across multiple
healthy individuals, nor does it re-run the deconvolution itself — it
only loads, reshapes, and visualises results that already exist.

# Workflow overview

``` mermaid
flowchart TD
    RAW["Per-pair deconvolution results<br/>(.rda files on disk)"]
    PAIRS["hea27_sweep_pairs<br/>(hea27 vs all 22 patients)"]
    GLOBAL["indiStringPairs<br/>(32-pair global optimal matches)"]

    F1["load_vector_inclusive"]
    LISTS["wref_list / what_list / wstart_list"]

    F2["wlist_to_wmat"]
    WMAT["w-matrices<br/>(species x samples)"]

    F3["wmat_to_dvec_mat"]
    DMAT["d-matrices<br/>(KEGG modules x samples)"]

    F4["clr_transform + prcomp"]
    PRW["pr_w<br/>(microbiome PCA)"]

    F5["filter_by_variance + prcomp"]
    PR["pr<br/>(metabolome PCA)"]

    F6["make_pca_biplot_microbiome"]
    F7["make_pca_biplot (metabolome)"]

    OUT1["Microbiome PCA biplot"]
    OUT2["Metabolome PCA biplot"]

    RAW --> F1
    PAIRS --> F1
    F1 --> LISTS

    LISTS --> F2
    F2 --> WMAT

    WMAT --> F3
    F3 --> DMAT

    WMAT --> F4
    F4 --> PRW

    DMAT --> F5
    F5 --> PR

    GLOBAL --> F6
    PRW --> F6
    F6 --> OUT1

    GLOBAL --> F7
    PR --> F7
    F7 --> OUT2

    classDef functionNode fill:#DBEAFE,stroke:#2563EB,stroke-width:2px,color:#111827
    classDef objectNode fill:#F3F4F6,stroke:#6B7280,stroke-width:2px,color:#111827

    class F1,F2,F3,F4,F5,F6,F7 functionNode
    class RAW,PAIRS,GLOBAL,LISTS,WMAT,DMAT,PRW,PR,OUT1,OUT2 objectNode
```

Blue rectangles represent functions. Grey rounded nodes represent input,
intermediate, or output objects. Note that `hea27_sweep_pairs` (the 22
pairs used to build this individual’s PCA input) and `indiStringPairs`
(the global 32-pair optimal-matching table used only to decide which of
those 22 patients is the *true* selected attractor) are deliberately
kept as two separate objects — conflating them silently breaks the
attractor/candidate split (see Assumptions below).

# Setup

Loads all packages, project paths, source functions, and the data
objects shared by every downstream chunk. Quarto renders in a clean R
session, so anything used later must be created here.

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
load(file.path(DATA_DIR, "newNAMSnewNAMSinv.rda"))
load(file.path(DATA_DIR, "CHEMnamsKEGGCMPDwithGlycansWithInv.rda"))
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
```

    [1] 4195  320

``` r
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
```

# Build w-vector and d-vector matrices

Reshapes the per-pair deconvolution results (currently stored as named
lists, one entry per `heaX_patY` pair) into matrices with species (or
KEGG modules) in rows and samples in columns. `wlist_to_wmat` produces
the microbiome-level (species composition) matrix; `wmat_to_dvec_mat`
converts each w-vector into its corresponding KEGG-module d-vector,
which is what the metabolome biplot operates on later.

``` r
######################## DERIVE MATRIX OF WREF ######################################################
length(wref_list)
```

    [1] 22

``` r
wmat_ref   <- wlist_to_wmat(wref_list,   Smat, "wref")
wmat_ref[1:5,1:5]
```

            wref__hea27_pat1 wref__hea27_pat2 wref__hea27_pat3 wref__hea27_pat4
    1002367                0                0      0.000000000                0
    1006003                0                0      0.000000000                0
    1032069                0                0      0.000000000                0
    1033732                0                0      0.000000000                0
    1034346                0                0      0.001542881                0
            wref__hea27_pat5
    1002367                0
    1006003                0
    1032069                0
    1033732                0
    1034346                0

``` r
wmat_hat   <- wlist_to_wmat(what_list,   Smat, "what")

wmat_start   <- wlist_to_wmat(wstart_list,   Smat, "wstart")

dmat_ref   <- wmat_to_dvec_mat(Smat, wmat_ref)
dmat_ref[1:5,1:5]
```

           wref__hea27_pat1 wref__hea27_pat2 wref__hea27_pat3 wref__hea27_pat4
    C00012         59.62223         70.35479         75.56830         36.38461
    C00014       3457.80785       2954.83203       3286.55875       3013.63066
    C00016        -92.69392        -88.90995        -76.80298        -89.68899
    C00018         16.61556        157.28083        157.71130        139.85606
    C00019      -2489.99460      -2856.66689      -2565.14899      -2933.94478
           wref__hea27_pat5
    C00012          16.7017
    C00014        2862.1679
    C00016        -144.3263
    C00018         143.5319
    C00019       -2638.6108

``` r
dmat_hat   <- wmat_to_dvec_mat(Smat, wmat_hat)
dmat_hat[1:5,1:5]
```

           what__hea27_pat1 what__hea27_pat2 what__hea27_pat3 what__hea27_pat4
    C00012         41.46284         56.04616         78.33389         39.17913
    C00014       3595.88026       3062.01181       3319.62018       3034.94921
    C00016        -97.74184        -67.63497        -77.71555        -78.77725
    C00018        111.12147        127.70386        162.95428        175.96489
    C00019      -2740.45493      -2857.87956      -2547.35423      -2989.35011
           what__hea27_pat5
    C00012         39.55499
    C00014       2888.58647
    C00016        -67.41157
    C00018        170.91339
    C00019      -2693.52237

``` r
dmat_start   <- wmat_to_dvec_mat(Smat, wmat_start)
```

## Microbiome PCA biplot (species composition)

### Prepare the CLR-transformed w-vector matrix

Bacterial composition data are compositional (values sum to a fixed
total per sample), so a standard Euclidean PCA is not appropriate — a
centred-log-ratio (CLR) transform first maps the data into Aitchison
geometry, where Euclidean distances become meaningful. This chunk stacks
the three w-matrices (`wref`, `wstart`, `what`), removes
near-zero-variance species, applies the CLR transform, and runs PCA on
the transformed data.

``` r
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
```

    [1] 65 45

``` r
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
```

### Draw the microbiome PCA biplot

Calls `make_pca_biplot_microbiome`, passing the global 32-pair optimal
table (`indiStringPairs`) as `global_selected_pairs`. This is what lets
the function tell hea27’s *one* true attractor patient apart from the
other 21 patients that only appear here because this showcase
deliberately tested hea27 against all of them — without it, every
patient in this sweep would be (incorrectly) drawn as an attractor.

``` r
biplot_microbiome_out <- make_pca_biplot_microbiome(
  pr_w                   = pr_w,
  pcRange                = params$pcRange,
  top_n                  = 10,
  manual_taxa            = c("411470","349741"),  # Force-include R. gnavus, A. muciniphila
  bact_name_map          = newNAMS,
  show_segments          = NULL,
  show_all_candidates    = TRUE,
  global_selected_pairs  = indiStringPairs,   # the 32-pair canonical optimal list
  exp_flag               = "indi27towardsAllPatients",
  save_pdf               = params$save_pdf,
  save_png               = TRUE,
  fig_dir                = FIG_DIR
)
biplot_microbiome_out$plot
```

![](sis-overview-prederr-pcs-indi27_allCRCv5_files/figure-commonmark/chunck2b-1.png)

## Metabolome PCA biplot (KEGG module d-vectors)

### Prepare scores for the metabolome PCA

Mirrors the microbiome preparation above, but for the KEGG-module
d-vectors already computed in `chunck1` (`dmat_ref`, `dmat_start`,
`dmat_hat`). d-vectors are differences, not compositions, so no CLR
transform is needed here — a standard centred-and-scaled PCA is used
instead. The same `indiStringPairs` global table is used to split
hea27’s 22 patient references into the one true attractor (`wref`) and
21 non-attractor candidates (`candidate`).

``` r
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
```


    candidate      what      wref    wstart 
           21        22         1         1 

``` r
# expect: wstart = 1, what = 22, wref = 1, candidate = 21
```

### Draw the metabolome PCA biplot

``` r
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
  chem_name_map        = CHEMnamsKEGGCMPD,
  show_segments        = FALSE,
  show_all_candidates  = TRUE,
  exp_flag             = "indi27towardsAllPatients",
  save_pdf             = params$save_pdf,
  save_png             = TRUE,
  fig_dir              = FIG_DIR
)
biplot_out$plot
```

![](sis-overview-prederr-pcs-indi27_allCRCv5_files/figure-commonmark/chunck4-1.png)

# Inputs

| Input | File / object | Description |
|----|----|----|
| Deconvolution KO/species matrix | `Smat` | Species-by-currency-metabolite stoichiometric matrix, loaded from `newSmatrix18Sept2025YesFilterForLowCurrencyMetabNoDupl.rda` |
| Per-pair deconvolution results | `.rda` files under `RDATA_DIR` | One file per `heaX_patY` pair, each containing `wRef`, `wHat`, `wStart` slots |
| Local sweep pair list | `hea27_sweep_pairs` | The 22 `hea27_patY` pairs used to build this showcase’s PCA input |
| Global optimal-matching table | `indiStringPairs` | The 32-pair `heaX_patY` table identifying each hea’s one true selected attractor patient; loaded from `indiStringPairs.rda` |
| Taxonomic name mapping | `newNAMS` | Named vector mapping bacterial taxonomic IDs to scientific names |
| KEGG module / metabolite name mapping | `CHEMnamsKEGGCMPD` | Named vector mapping KEGG compound IDs to readable metabolite names |
| Prediction error matrix | `pred_err_matrix.rda` | Per-pair deconvolution prediction error, available for downstream diagnostics |
| Plot parameters | `params` | List controlling PCA range, loading display, variance threshold, and export options |

# Outputs

| Output | Type | Description |
|----|----|----|
| `pr_w` | `prcomp` object | Microbiome (CLR/Aitchison) PCA of `wRef`/`wStart`/`wHat` |
| `pr` | `prcomp` object | Metabolome (Euclidean) PCA of `dRef`/`dStart`/`dHat` |
| `biplot_microbiome_out$plot` | ggplot object | Microbiome PCA biplot: hea27 vs. all 22 patients, attractor highlighted |
| `biplot_out$plot` | ggplot object | Metabolome PCA biplot: hea27 vs. all 22 patients, attractor highlighted |
| PNG/PDF figures | files in `FIG_DIR` | Saved copies of both biplots, named by `exp_flag` |

# Assumptions

> [!NOTE]
>
> - The per-pair `.rda` deconvolution result files exist on disk for all
>   22 `hea27_patY` combinations (verified earlier in this project:
>   `wRef` is identical across every hea that targets a given patient,
>   so loading via any single anchor hea is valid).
> - `indiStringPairs` genuinely holds the 32-pair **global** optimal
>   matching table (one entry per hea) at the point it is used to split
>   attractor vs. candidate patients — enforced by the `stopifnot()`
>   guard in the setup chunk. This must never be confused with
>   `hea27_sweep_pairs`, which only enumerates this showcase’s local
>   22-patient sweep.
> - `Smat`, `newNAMS`, and `CHEMnamsKEGGCMPD` are already available as
>   `.rda` files at the paths configured in `DATA_DIR`.
> - The variance-filtering threshold (`params$var_threshold`) is set
>   once per PCA (microbiome CLR uses `0.5`; the metabolome PCA reuses
>   the same value after it is overwritten in `chunck2a` — adjust
>   independently if the two levels need different thresholds).

# Methodological decisions

- **CLR transform for microbiome PCA.** Bacterial abundances are
  compositional data (constrained to sum to a constant), so raw
  Euclidean PCA on abundances is not interpretable. A centred-log-ratio
  transform maps the data into Aitchison geometry first, where PCA
  distances are meaningful.
- **Standard centred/scaled PCA for metabolome PCA.** KEGG-module
  d-vectors represent differences rather than compositions, so no CLR
  transform is applied; PCA runs on centred and scaled d-vectors
  directly.
- **Variance-threshold feature filtering.** Both PCAs drop
  near-zero-variance features before decomposition, since these
  contribute noise rather than signal and inflate dimensionality without
  adding separation.
- **Attractor vs. candidate definition.** A patient is only drawn as a
  *selected attractor* (`wref`, gold, large) if their `heaX_patY` pair
  appears in the global `indiStringPairs` table. Every other patient
  tested in a given showcase sweep is drawn as a *non-attractor
  candidate* (`candidate`, gold, small). This distinction is
  intentionally based on the global table, not on local `wref__`
  tagging, because a showcase like this one (hea27 vs. all patients)
  tags every tested patient `wref__` regardless of whether the algorithm
  actually selected them.
- **Colour and size encoding.** Colour groups points by biological role
  (green = starting state, blue = predicted/“hat” state, gold = patient
  reference state); size and shape within the gold group additionally
  distinguish the one true attractor from non-attractor candidates, so
  the two dimensions of meaning (role, selection status) don’t have to
  share a single visual channel.

# Main functions

| Function / source | Role |
|----|----|
| `load_vector_inclusive` | Loads and caches per-pair `wRef`/`wHat`/`wStart` vectors from disk |
| `wlist_to_wmat` | Reshapes a named list of w-vectors into a species x samples matrix |
| `wmat_to_dvec_mat` | Converts a w-matrix into its corresponding KEGG-module d-vector matrix |
| `filter_by_variance` | Drops near-zero-variance features before PCA |
| `clr_transform` | Centred-log-ratio transform for compositional (microbiome) PCA |
| `make_pca_biplot_microbiome` | Builds the microbiome PCA biplot with attractor/candidate colour coding |
| `make_pca_biplot` | Builds the metabolome PCA biplot with attractor/candidate colour coding |

# Example

Describe one representative use case. Non-executed code illustrating the
calling pattern for a different healthy individual, once the showcase
sweep and global pairs table are re-pointed at that individual:

``` r
# Replace eval=FALSE with eval=TRUE once filled via fill_chunks.sh
hea_id_sweep_pairs <- paste0("hea5_", paste0("pat", 1:22))
# ... repeat the load / reshape / PCA / biplot steps above with
# hea_id_sweep_pairs in place of hea27_sweep_pairs.
```

# Interpretation

Each biplot should be read on two levels:

- **Computationally**, PC1 and PC2 summarise the directions of largest
  variance across all species (microbiome) or KEGG-module d-vector
  (metabolome) profiles shown. Arrows represent the top-loading features
  driving that variance; their direction and length indicate which
  species or metabolites separate the samples along each axis.
- **Biologically**, the distance between hea27’s starting point (green),
  its predicted landing (blue), and the selected attractor (large gold)
  shows how far the deconvolution algorithm moved the community, and how
  close it landed to its intended target. The 21 smaller, paler gold
  candidates provide the estimated metabolic landscape: where the
  *other* plausible CRC reference states sit relative to the one
  actually selected, making clear whether the algorithm’s choice was a
  distinctive attractor or one of many similarly-positioned options.

# Session information

``` r
sessionInfo()
```

    R version 4.6.1 (2026-06-24)
    Platform: x86_64-pc-linux-gnu
    Running under: Ubuntu 24.04.4 LTS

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
    [1] grid      stats     graphics  grDevices utils     datasets  methods  
    [8] base     

    other attached packages:
     [1] ggrepel_0.9.8         zCompositions_1.6.2   truncnorm_1.0-9      
     [4] NADA_1.6-1.2          survival_3.8-9        MASS_7.3-66          
     [7] compositions_2.0-9    ggplot2_4.0.3         stringr_1.6.0        
    [10] readr_2.2.0           purrr_1.2.2           tidyr_1.3.2          
    [13] tibble_3.3.1          dplyr_1.2.1           RColorBrewer_1.1-3   
    [16] circlize_0.4.18       ComplexHeatmap_2.29.0 conflicted_1.2.0     

    loaded via a namespace (and not attached):
     [1] tidyselect_1.2.1     farver_2.1.2         S7_0.2.2            
     [4] fastmap_1.2.0        tensorA_0.36.2.1     digest_0.6.39       
     [7] lifecycle_1.0.5      cluster_2.1.8.3      magrittr_2.0.5      
    [10] compiler_4.6.1       rlang_1.3.0          tools_4.6.1         
    [13] yaml_2.3.12          knitr_1.51           labeling_0.4.3      
    [16] withr_3.0.3          BiocGenerics_0.59.10 clarabel_0.11.2     
    [19] stats4_4.6.1         colorspace_2.1-3     scales_1.4.0        
    [22] iterators_1.0.14     cli_3.6.6            rmarkdown_2.31      
    [25] crayon_1.5.3         ragg_1.5.2           generics_0.1.4      
    [28] otel_0.2.0           rstudioapi_0.19.0    robustbase_0.99-7   
    [31] CVXR_1.9.1           tzdb_0.5.0           rjson_0.2.23        
    [34] scs_3.2.7            bayesm_3.1-7         cachem_1.1.0        
    [37] splines_4.6.1        parallel_4.6.1       matrixStats_1.5.0   
    [40] vctrs_0.7.3          Matrix_1.7-6         jsonlite_2.0.0      
    [43] IRanges_2.47.2       hms_1.1.4            GetoptLong_1.1.1    
    [46] S4Vectors_0.51.6     clue_0.3-68          systemfonts_1.3.2   
    [49] foreach_1.5.2        glue_1.8.1           DEoptimR_1.2-0      
    [52] codetools_0.2-20     stringi_1.8.7        shape_1.4.6.1       
    [55] gtable_0.3.6         osqp_1.0.0           gmp_0.7-5.1         
    [58] pillar_1.11.1        htmltools_0.5.9      R6_2.6.1            
    [61] textshaping_1.0.5    doParallel_1.0.17    evaluate_1.0.5      
    [64] lattice_0.22-9       png_0.1-9            backports_1.5.1     
    [67] highs_1.14.0-2       memoise_2.0.1        Rcpp_1.1.2          
    [70] checkmate_2.3.4      xfun_0.60            pkgconfig_2.0.3     
    [73] GlobalOptions_0.1.4 

<div id="refs" class="references csl-bib-body hanging-indent">

<div id="ref-argelaguet2018" class="csl-entry">

<span class="nocase">Argelaguet, Ricard et al.</span> 2018. “Multi-Omics
Factor Analysis.” *Molecular Systems Biology* 14 (8): e8124.

</div>

</div>

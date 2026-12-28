# Reference selection and variability in reconstruction performance


- [Workflow overview](#workflow-overview)
- [Inputs](#inputs)
- [Outputs](#outputs)
- [Assumptions](#assumptions)
- [Methodological decisions](#methodological-decisions)
- [Main functions](#main-functions)
- [Analysis](#analysis)
  - [Packages and settings](#packages-and-settings)
  - [Locate and load reconstruction
    results](#locate-and-load-reconstruction-results)
  - [Initial distances and saved
    profiles](#initial-distances-and-saved-profiles)
  - [Missing reference taxa](#missing-reference-taxa)
  - [Reference selection and pairwise
    associations](#reference-selection-and-pairwise-associations)
  - [Manuscript tables](#manuscript-tables)
    - [LaTeX and PDF version of the best-reference
      table](#latex-and-pdf-version-of-the-best-reference-table)
  - [Figure: initial similarity, missing reference taxa and
    reconstruction
    errors](#figure-initial-similarity-missing-reference-taxa-and-reconstruction-errors)
  - [Availability of reference abundance and
    attractors](#availability-of-reference-abundance-and-attractors)
    - [Metabolic distance to the nearest available
      substitute](#metabolic-distance-to-the-nearest-available-substitute)
  - [Cohort PCA inputs](#cohort-pca-inputs)
  - [Figure: microbial compositions](#figure-microbial-compositions)
  - [Figure “metabolic-potential PCA”: metabolic-potential
    profiles](#figure-metabolic-potential-pca-metabolic-potential-profiles)
  - [Figure “metabolic-potential PCA”: reference-specific
    panels](#figure-metabolic-potential-pca-reference-specific-panels)
  - [Figure: hea27 reconstructed towards all
    references](#figure-hea27-reconstructed-towards-all-references)
  - [Figure: reconstruction errors for
    hea27](#figure-reconstruction-errors-for-hea27)
  - [Additional reference-performance
    overview](#additional-reference-performance-overview)
  - [Numerical summary and session
    information](#numerical-summary-and-session-information)

This document recomputes the analysis of all 32 healthy starting
individuals and 22 CRC references (704 pairs), exports the tables and
profiles, and saves all figures as PNG files at 300 dpi. The pairwise
figure also shows how approximation error relates to the reference taxa
that are not available for reconstruction. The same availability measure
is then used to describe the references that are selected repeatedly
(attractors).

Save this document in
`docs/1_ResultsCRC/1_ReferenceSelectionAndVariabilityInReconstructionPerformance/`.
The default `work_dir: "../../.."` locates the repository root relative
to this document; it can also be set to an absolute local repository
path. All other path parameters are relative to `work_dir`. The plotting
function is read from `src/`, and input files and annotations from
`data/`.

The three reusable `.rdata` files are saved in the repository’s `data/`
directory. Chapter tables and session information are saved in the
chapter’s `results/` directory, and PNG figures in its `figures/`
directory. The rendered Markdown uses relative `figures/...png` links.
Upload the `.qmd`, rendered `.md` and `figures/` together, preserving
their directory structure.

# Workflow overview

```mermaid
---
config:
  flowchart:
    wrappingWidth: 300
---
flowchart TD
    A["`704 pairwise reconstruction results`"] --> B["`Assemble composition,
metabolic-profile
and error matrices`"]
    C["`Taxon and metabolite labels`"] --> G["`PCA figures and reference-specific panels`"]
    B --> D["`Initial Euclidean and Aitchison distances`"]
    B --> K["`Reference taxa missing from
the admissible set`"]
    K --> F
    K --> H
    B --> E["`Select best references
and summarise errors`"]
    D --> F["`Distance ranks and
pooled Spearman associations`"]
    E --> F
    K --> L["`Availability of reference abundance,
attractors and nearest
available substitutes`"]
    E --> L
    L --> I
    B --> G
    E --> G
    D --> H["`Reusable R objects in data/`"]
    B --> H
    E --> I["`Tables in chapter results/`"]
    F --> I
    G --> J["`PNG figures and rendered Markdown`"]
```

# Inputs

All file parameters except `work_dir` are relative to the repository
root. The workflow loads its inputs from disk; no analysis objects need
to be present in the R environment beforehand.

| Input | File / object | Description |
|----|----|----|
| Pairwise reconstruction results | `data/dcvltn_results_2Oct2026/`: `.rda` or `.rdata` files containing `res` | One completed reconstruction for each of the 32 healthy × 22 CRC pairs; filenames contain `heaX_patY`. The directory is searched recursively. |
| Microbial-composition vectors | `res$wStart`, `res$wHat`, `res$wRef` | Named taxon-abundance vectors for the starting, reconstructed and reference communities. |
| Metabolic-potential vectors | `res$dStart`, `res$dHat`, `res$dRef` | Named feature vectors for the corresponding metabolic-potential profiles. |
| Admissible taxa | `res$admissible_bacteria` | IDs of the taxa that the optimisation could use for the pair: taxa present at start plus the added Extra set. Used to define missing reference taxa. |
| Approximation error | `res$predErr` | Scalar reconstruction error produced by the upstream reconstruction workflow. It is read directly, rather than recalculated here. |
| Metabolic matrix | `data/Smat2026.rda`: `Smat2026` | Compound × taxon matrix of metabolic potential. Used for the distance between missing reference taxa and their nearest available taxon. |
| Taxon labels | `data/newNAMS.rda`: `newNAMS` | Named vector mapping taxon IDs to readable labels for loading annotations. |
| Metabolite labels | `data/CHEMnamsKEGGCMPD.rda`: `CHEMnamsKEGGCMPD` | Named vector mapping metabolic-feature IDs to readable labels for loading annotations. |
| PCA plotting function | `src/plot_reconstruction_pca_v4.R`: `plot_reconstruction_pca()` | Shared drawing function for both composition and metabolic-potential PCA plots. |

# Outputs

Shared R objects are saved in `data/`. Chapter tables and session
information are saved in `chapter_dir/results/`; all figures are saved
in `chapter_dir/figures/`.

| Output | Type | Description |
|----|----|----|
| `pairwise_reconstruction_errors_and_distances.rdata` | Shared R data file | `pred_err_matrix`, `Ddist` and `Wdist`: 32 × 22 matrices of approximation errors and initial distances. |
| `pairwise_reconstruction_metabolic_profiles.rdata` | Shared R data file | `D_start`, `D_ref` and `D_hat`: metabolic-potential matrices and the feature × healthy × reference reconstruction array. |
| `pairwise_reconstruction_composition_profiles.rdata` | Shared R data file | `W_start`, `W_ref` and `W_hat`: composition matrices and the taxon × healthy × reference reconstruction array. |
| `pairwise_missing_reference_taxa.rdata` | Shared R data file | `admissible_matrix` (taxon × healthy, logical) and the 32 × 22 matrices `missing_n_matrix`, `missing_pct_matrix` and `missing_abundance_matrix`. |
| `all_pairwise_errors_and_distances.tsv` | Chapter table | Approximation error, both initial distances, and number, percentage and cumulative abundance of missing reference taxa for every healthy–CRC pair. |
| `best_reference_summary.tsv` | Chapter table | Best and worst references, minimum and maximum errors, cumulative error, best-reference distance ranks and initially nearest references for each healthy individual. |
| `table_best_reference_summary.tex` | Manuscript table | `tabular` body of the best-reference table (supplement to the reference-selection figure), generated from `best_reference_summary.tsv`; requires `booktabs`. |
| `table_best_reference_summary.pdf` | Manuscript table | The same table cropped to its own size (standalone page); written only if `pdflatex` is available. |
| `correlation_summary.tsv` | Chapter table | Pooled Spearman coefficients, nominal p-values and the number of pairs. |
| `reference_performance_summary.tsv` | Chapter table | Selection frequency and mean, median, minimum, maximum and cumulative error for each CRC reference. |
| `hea27_reference_errors.tsv` | Chapter table | Errors, initial distances and their ranks across all 22 CRC references for hea27. |
| `reference_availability_summary.tsv` | Chapter table | For each CRC reference: how often it is best and worst, mean error, mean available abundance, its most abundant taxon with share and prevalence in the healthy individuals, carriers of that taxon among the individuals for whom the reference is best and among the others, and the median available abundance where the reference is worst. |
| `attractor_availability_summary.tsv` | Chapter table | Number of healthy individuals for whom the best reference has the largest available abundance, and mean available abundance of the attractors and of the other references. |
| `nearest_substitute_distance_summary.tsv` | Chapter table | Median and range of the normalised metabolic distance between missing reference taxa and their nearest available taxon, and its Spearman correlation with the approximation error. |
| `Figure_pairwise_reconstruction_extended.png` | PNG | Error matrix (A), the two error–distance scatter plots (B, C) and the two error–missing-taxa scatter plots (D, E). |
| `Figure_microbiome_PCA.png` | PNG | Cohort PCA of starting, best-reconstructed and reference microbial compositions. |
| `Figure_metabolic_PCA.png` | PNG | Corresponding cohort PCA of metabolic-potential profiles. |
| `Figure-patY_metabolic_PCA.png` | PNG, one per best reference | The same cohort PCA highlighting triplets associated with one best-performing reference. |
| `Figure_metabolic_PCA_3x3.png` | PNG | Combined reference-specific panels with a shared legend. |
| `Figure_hea27_metabolic_PCA.png` | PNG | Separate PCA of hea27 and its reconstructions towards all CRC references. |
| `Figure_hea27_errors.png` | PNG | Approximation errors for hea27, ordered from largest to smallest. |
| `Figure_reference_performance.png` | PNG | Number of healthy individuals for which each CRC reference is selected as best. |
| `sessionInfo.txt` | Text | R version, platform and loaded package versions. |
| `01_reference_selection_reconstruction.md` | GitHub-flavoured Markdown | Executed analysis with code, tables and relative links to PNG figures. |

# Assumptions

- Upstream reconstruction has completed for all 704 pairs. The result
  directory contains exactly the required pairwise files, with one file
  per pair and no unrelated `.rda` or `.rdata` files.
- Each file contains `res` with all seven required components listed
  under Inputs. `predErr` is finite and uses the same definition across
  pairs.
- Taxon and metabolic-feature IDs are unique and consistent across
  files. Feature order may differ: vectors are aligned by name when
  loaded. The first result defines the feature sets used throughout.
- A starting profile is identical across references for the same healthy
  individual; a reference profile is identical across healthy
  individuals for the same CRC individual. The script assigns these
  repeated profiles without performing consistency checks.
- `res$admissible_bacteria` uses the same taxon IDs as the composition
  vectors and is identical across references for the same healthy
  individual (checked while loading). Reconstructed abundance is zero
  outside this set (checked).
- Composition values are finite, non-negative and expressed in
  consistent units. The upstream processing and reconstruction used a
  common taxon set and abundance convention.
- Metabolic profiles are finite and use the same feature definitions and
  units across starts, reconstructions and references. No alternative
  metabolic matrix is reconstructed here.
- The annotations and plotting function are available at the configured
  paths. R packages `corrplot`, `compositions`, `ggplot2`, `ggrepel`,
  `patchwork` and `knitr`, and Quarto, are installed.
- The document is stored in the configured chapter directory, and the
  export directories are writable. The fixed 3 × 3 layout is intended
  for the nine best-performing references in this dataset.

# Methodological decisions

| Decision | Rationale and implementation |
|----|----|
| Use upstream reconstruction outputs directly | Errors and profiles are read from `res`; this workflow evaluates completed reconstructions and does not rerun the optimisation or recompute profiles from a different metabolic matrix. |
| Full-dimensional metabolic distance | Euclidean distance is calculated from the original `dStart` and `dRef` profiles using all metabolic features. |
| Aitchison distance for composition | A pseudocount of `1e-6` is added to every abundance before CLR transformation. Euclidean distance in CLR space measures compositional separation; explicit renormalisation before CLR is unnecessary. The same pseudocount is used for composition PCA. |
| Select references by minimum error | For each healthy individual, the best reference minimises `predErr`. Initial distance is assessed afterwards, rather than used to select that reference. Ties are resolved by the first reference in `pat1`–`pat22` order. Distance ranks use `ties.method = "min"`. |
| Summarise performance across references | Minimum error describes the best available reconstruction; cumulative error sums errors across all 22 references. Reference selection frequency and error summaries describe performance across healthy starts. |
| Define missing reference taxa per pair | A reference taxon (`wRef > 0`) is missing when it is not in the admissible set, i.e. it is neither present in the individual’s starting composition nor in the added Extra set. Its abundance cannot be reproduced by the optimisation. |
| Count versus abundance of missing taxa | Panel D uses the percentage of reference taxa that are missing; panel E uses their summed abundance as a percentage of the total reference abundance. |
| Available reference abundance | The available abundance of a reference for a healthy individual is 100 minus the cumulative abundance of its missing taxa (panel E), i.e. the share of the reference carried by admissible taxa. |
| Attractors | The four references selected most often as the best reference are called attractors and compared with the remaining references by their mean available abundance. For the most abundant taxon of each reference, carriers are counted separately among the healthy individuals for whom the reference is best and among the others. |
| Nearest available substitute | Euclidean distances between the columns of the metabolic matrix are divided by the largest pairwise distance among all taxa, so that they range from 0 to 1. For every missing reference taxon the distance to the nearest admissible taxon is taken; per pair these distances are averaged with the reference abundance as weights. Taxa without a column in the matrix are left out. |
| Pooled Spearman associations | Spearman correlation describes monotonic associations without assuming linearity. Pairs share individuals, so the returned p-values are nominal and the pooled associations are interpreted descriptively. |
| Cluster the pairwise error matrix for display | Healthy individuals and CRC references are ordered separately by `hclust(dist(...))`, using Euclidean distances between error patterns and the default complete linkage. This changes display order only. Panel A shows references in rows and healthy individuals in columns, with square cells. Circle size and colour (yellow–orange–brown) show error magnitude; red frames mark the best reference for each healthy individual. |
| Layout of the pairwise figure | Panel A spans the full width at the top; B–C (initial distances) and D–E (missing reference taxa) form a 2 × 2 grid of square panels below, with a common error axis, the same three highlighted healthy individuals and one shared legend. The figure is drawn at its final size of 7.2 × 9.85 in. |
| PCA without feature filtering or variance scaling | All features are retained, centered and analysed with `scale. = FALSE`. This preserves the geometry of the corresponding full-dimensional Euclidean or CLR distances before projection. PC1 and PC2 represent only part of that geometry. |
| Include each cohort reference once | Cohort PCA contains 32 starts, 32 best reconstructions and 22 unique references. Shared references are not duplicated according to their selection frequency. |
| Separate hea27 PCA | Figure “hea27 reconstructed towards all references” fits a new PCA to 45 profiles: one start, 22 reconstructions and 22 references. Its axes are not the cohort PCA axes used in Figure “metabolic-potential PCA”. |
| Select loading arrows by angular sector | One largest loading vector is selected per occupied sector: 30 degrees for composition and 20 degrees for metabolic potential. Taxa `411470` and `349741` are additionally requested in Figure “microbial compositions”. This selection changes annotations only; empty sectors contribute no arrows. |
| Scale loading arrows for display | With `loading_scale = NULL`, the longest selected loading vector is scaled to 85% of the largest absolute displayed score. Arrow length is a visual adjustment, not a change to the fitted PCA. |
| Reuse PCA across reference panels | Each panel uses the same fitted cohort PCA and loading selection. Highlighted triplets retain their category colours; all other points and labels become `grey90`, preserving shapes and sizes. Connections are restricted to highlighted triplets. Loading layers are drawn above the grey background and below highlighted profiles. |
| Preserve category symbols and colours | Starts are dark-green circles, reconstructions blue triangles, selected references orange squares and other CRC references gold squares. Reconstructed points are drawn above reference squares. |
| Portable figure output | All plots are exported as PNG at 300 dpi. Markdown links use `figures/...png`, so they remain valid when the chapter is uploaded to GitHub with its figures directory. |

# Main functions

| Function / source | Role |
|----|----|
| `plot_reconstruction_pca()` — `src/plot_reconstruction_pca_v3.R` | Draws an existing PCA, selects and labels loading arrows, applies category styling and optionally highlights one reference’s triplets. PCA fitting is performed in this document. |
| `load()`, `save()` — base R | Load pairwise results and annotations; save reusable matrices and arrays. |
| `compositions::clr()` | Transforms microbial compositions to CLR coordinates for Aitchison distances and PCA. |
| `stats::dist()` | Computes full-dimensional Euclidean distances and distances between error patterns for the ordering of panel A. |
| `stats::cor.test()` | Calculates pooled Spearman coefficients and nominal p-values. |
| `graphics::symbols()`, `par(plt = ...)` | Draw the error matrix of panel A as circles and place the five panels of the pairwise figure. |
| `which.min()`, `which.max()`, `rank()` — base R | Selects best and worst references and determines initial-distance and error ranks. |
| `stats::hclust()` | Orders rows and columns of the pairwise error matrix (panel A) by hierarchical clustering. |
| `stats::prcomp()` | Fits centered, unscaled PCA to cohort composition, cohort metabolic potential and hea27 metabolic potential. |
| `corrplot::COL1()` | Supplies the sequential yellow–orange–brown palette of panel A. |
| `ggplot2::ggsave()`, `grDevices::png()` | Export PCA plots and base-R plots as PNG files. |
| `patchwork::wrap_plots()`, `patchwork::plot_annotation()` | Assemble the 3 × 3 reference-specific figure with panel tags and a shared legend. |
| `knitr::kable()`, `knitr::include_graphics()` | Display summary tables and reference exported PNG files in the rendered document. |
| `write.table()`, `sessionInfo()` — R | Export chapter tables and record the R environment. |

# Analysis

## Packages and settings

``` r
library(corrplot)
```

    corrplot 0.95 loaded

``` r
library(compositions)
```

    Welcome to compositions, a package for compositional data analysis.
    Find an intro with "? compositions"

    Attaching package: 'compositions'

    The following objects are masked from 'package:stats':

        anova, cor, cov, dist, var

    The following object is masked from 'package:graphics':

        segments

    The following objects are masked from 'package:base':

        %*%, norm, scale, scale.default

``` r
library(ggplot2)
library(ggrepel)
library(patchwork)

dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(data_dir, recursive = TRUE, showWarnings = FALSE)


healthy_names <- paste0("hea", 1:32)
reference_names <- paste0("pat", 1:22)

png_dpi <- 300

aitchison_pseudocount <- 1e-6


# Named vectors mapping feature IDs to readable labels.

load(file.path(data_dir, "newNAMS.rda"))
load(file.path(data_dir, "CHEMnamsKEGGCMPD.rda"))

taxon_label_map <- newNAMS
metabolic_label_map <- CHEMnamsKEGGCMPD
```

## Locate and load reconstruction results

``` r
result_files <- list.files(
  results_dir,
  pattern = "\\.(rda|rdata)$",
  full.names = TRUE,
  recursive = TRUE,
  ignore.case = TRUE
)


pair_ids <- sub(
  ".*(hea[0-9]+_pat[0-9]+).*", "\\1",
  basename(result_files)
)

file_index <- data.frame(
  file = result_files,
  healthy = sub("_.*", "", pair_ids),
  reference = sub(".*_", "", pair_ids)
)
```

``` r
# Each file contains res$wStart/wHat/wRef, dStart/dHat/dRef and predErr.
# Start depends only on the healthy individual; ref depends only on the CRC one.
# Named indexing explicitly aligns features when the vectors have different order.

loaded <- new.env()
load(file_index$file[1], envir = loaded)
taxon_names <- names(loaded$res$wStart)
feature_names <- names(loaded$res$dStart)

W_start <- matrix(NA_real_, length(taxon_names), length(healthy_names),
                  dimnames = list(taxon_names, healthy_names))
W_ref <- matrix(NA_real_, length(taxon_names), length(reference_names),
                dimnames = list(taxon_names, reference_names))
W_hat <- array(NA_real_, c(length(taxon_names), length(healthy_names), length(reference_names)),
               dimnames = list(taxon_names, healthy_names, reference_names))
D_start <- matrix(NA_real_, length(feature_names), length(healthy_names),
                  dimnames = list(feature_names, healthy_names))
D_ref <- matrix(NA_real_, length(feature_names), length(reference_names),
                dimnames = list(feature_names, reference_names))
D_hat <- array(NA_real_, c(length(feature_names), length(healthy_names), length(reference_names)),
               dimnames = list(feature_names, healthy_names, reference_names))
pred_err_matrix <- matrix(NA_real_, length(healthy_names), length(reference_names),
                          dimnames = list(healthy_names, reference_names))
# Taxa the optimisation could use; depends only on the healthy individual.
admissible_matrix <- matrix(NA, length(taxon_names), length(healthy_names),
                            dimnames = list(taxon_names, healthy_names))

for (i in seq_len(nrow(file_index))) {
  cat("loading ",i,"\n")
  load(file_index$file[i], envir = loaded)
  res <- loaded$res
  hea <- file_index$healthy[i]
  pat <- file_index$reference[i]
  W_start[, hea] <- res$wStart[taxon_names]
  W_ref[, pat] <- res$wRef[taxon_names]
  W_hat[, hea, pat] <- res$wHat[taxon_names]
  D_start[, hea] <- res$dStart[feature_names]
  D_ref[, pat] <- res$dRef[feature_names]
  D_hat[, hea, pat] <- res$dHat[feature_names]
  pred_err_matrix[hea, pat] <- res$predErr

  if (is.null(res$admissible_bacteria)) stop("res$admissible_bacteria is missing in ", file_index$file[i])
  admissible <- taxon_names %in% res$admissible_bacteria
  if (!anyNA(admissible_matrix[, hea]) && any(admissible_matrix[, hea] != admissible)) {
    stop("Admissible taxa differ between references for ", hea)
  }
  admissible_matrix[, hea] <- admissible
}
rm(loaded, res)
```

## Initial distances and saved profiles

Metabolic-potential distance is the Euclidean distance between the
original profiles. Aitchison distance is the Euclidean distance between
CLR-transformed compositions. The three reusable `.rdata` exports are
written to the repository’s `data` directory for subsequent analyses.

``` r
D_all_dist <- as.matrix(stats::dist(t(cbind(D_start, D_ref))))
Ddist <- D_all_dist[healthy_names, reference_names, drop = FALSE]

# Aitchison distance = Euclidean distance of CLR-transformed compositions.
# Samples are rows; taxa are columns. Renormalising before CLR is unnecessary.
W_all <- t(cbind(W_start, W_ref)) + aitchison_pseudocount
W_all_clr <- compositions::clr(W_all)
W_all_dist <- as.matrix(stats::dist(W_all_clr))
Wdist <- W_all_dist[healthy_names, reference_names, drop = FALSE]



save(
  pred_err_matrix,
  Ddist,
  Wdist,
  file = file.path(data_dir, "pairwise_reconstruction_errors_and_distances.rdata")
)

save(
  D_start,
  D_ref,
  D_hat,
  file = file.path(data_dir, "pairwise_reconstruction_metabolic_profiles.rdata")
)

save(
  W_start,
  W_ref,
  W_hat,
  file = file.path(data_dir, "pairwise_reconstruction_composition_profiles.rdata")
)
```

## Missing reference taxa

A reference taxon is *missing* for a pair when it is present in the
reference but absent from both the individual’s starting composition and
the added Extra set. Two summaries are calculated: the percentage of
reference taxa that are missing, and their cumulative abundance in the
reference.

``` r
empty_pairs <- matrix(NA_real_, length(healthy_names), length(reference_names),
                      dimnames = list(healthy_names, reference_names))
missing_n_matrix <- missing_pct_matrix <- missing_abundance_matrix <- empty_pairs

for (hea in healthy_names) {
  for (pat in reference_names) {
    in_reference <- W_ref[, pat] > 0
    missing <- in_reference & !admissible_matrix[, hea]
    missing_n_matrix[hea, pat] <- sum(missing)
    missing_pct_matrix[hea, pat] <- 100 * sum(missing) / sum(in_reference)
    missing_abundance_matrix[hea, pat] <- 100 * sum(W_ref[missing, pat]) / sum(W_ref[, pat])
  }
}

# Consistency check: the reconstruction cannot assign abundance outside the admissible set.
stopifnot(all(vapply(healthy_names, function(hea) {
  all(W_hat[!admissible_matrix[, hea], hea, ] == 0)
}, logical(1))))

save(
  admissible_matrix,
  missing_n_matrix,
  missing_pct_matrix,
  missing_abundance_matrix,
  file = file.path(data_dir, "pairwise_missing_reference_taxa.rdata")
)
```

## Reference selection and pairwise associations

The pooled correlations are descriptive: pairs share healthy individuals
and CRC references, so the nominal p-values do not assume the dependence
structure of these data.

``` r
expected_pairs <- expand.grid(
  healthy = healthy_names,
  reference = reference_names,
  stringsAsFactors = FALSE
)

df_pairs <- expected_pairs

# expand.grid varies the healthy factor fastest, matching R matrix vectorisation.
df_pairs$approximation_error <- as.vector(pred_err_matrix)
df_pairs$d_distance <- as.vector(Ddist)
df_pairs$w_distance <- as.vector(Wdist)
df_pairs$n_missing_ref_taxa <- as.vector(missing_n_matrix)
df_pairs$missing_ref_taxa_pct <- as.vector(missing_pct_matrix)
df_pairs$missing_ref_abundance_pct <- as.vector(missing_abundance_matrix)
rho_d <- cor.test(df_pairs$approximation_error, df_pairs$d_distance,
                   method = "spearman", exact = FALSE)
rho_w <- cor.test(df_pairs$approximation_error, df_pairs$w_distance,
                   method = "spearman", exact = FALSE)
rho_missing_pct <- cor.test(df_pairs$approximation_error, df_pairs$missing_ref_taxa_pct,
                            method = "spearman", exact = FALSE)
rho_missing_ab <- cor.test(df_pairs$approximation_error, df_pairs$missing_ref_abundance_pct,
                           method = "spearman", exact = FALSE)

cat(
  "Spearman rho: approximation error vs metabolic-potential distance =",
  round(rho_d$estimate, 2), "\n"
)
```

    Spearman rho: approximation error vs metabolic-potential distance = 0.32 

``` r
cat(
  "Spearman rho: approximation error vs Aitchison distance =",
  round(rho_w$estimate, 2), "\n"
)
```

    Spearman rho: approximation error vs Aitchison distance = 0.49 

``` r
cat(
  "Spearman rho: approximation error vs percentage of missing reference taxa =",
  round(rho_missing_pct$estimate, 2), "\n"
)
```

    Spearman rho: approximation error vs percentage of missing reference taxa = 0.35 

``` r
cat(
  "Spearman rho: approximation error vs cumulative abundance of missing reference taxa =",
  round(rho_missing_ab$estimate, 2), "\n"
)
```

    Spearman rho: approximation error vs cumulative abundance of missing reference taxa = 0.96 

``` r
# P-values are nominal: the 704 pairs share individuals, so these are descriptive
# pooled associations, not 704 independent observations.

correlation_summary <- data.frame(
  comparison = c("metabolic_potential", "composition_aitchison",
                 "missing_reference_taxa_pct", "missing_reference_abundance_pct"),
  spearman_rho = unname(c(rho_d$estimate, rho_w$estimate,
                          rho_missing_pct$estimate, rho_missing_ab$estimate)),
  nominal_p_value = c(rho_d$p.value, rho_w$p.value,
                      rho_missing_pct$p.value, rho_missing_ab$p.value),
  n_pairs = nrow(df_pairs))

summary_table <- data.frame(healthy = healthy_names,
  best_reference = NA_character_, rank_by_ddist = NA_real_, rank_by_wdist = NA_real_,
  min_error = NA_real_, worst_reference = NA_character_, max_error = NA_real_,
  cumulative_error = NA_real_, closest_reference_ddist = NA_character_,
  closest_reference_wdist = NA_character_)

for (i in seq_along(healthy_names)) {
  j <- which.min(pred_err_matrix[i, ])  # First reference in pat1..pat22 order wins ties.
  summary_table$best_reference[i] <- reference_names[j]
  summary_table$rank_by_ddist[i] <- rank(Ddist[i, ], ties.method = "min")[j]
  summary_table$rank_by_wdist[i] <- rank(Wdist[i, ], ties.method = "min")[j]
  summary_table$min_error[i] <- pred_err_matrix[i, j]
  summary_table$worst_reference[i] <- reference_names[which.max(pred_err_matrix[i, ])]
  summary_table$max_error[i] <- max(pred_err_matrix[i, ])
  summary_table$cumulative_error[i] <- sum(pred_err_matrix[i, ])
  summary_table$closest_reference_ddist[i] <- reference_names[which.min(Ddist[i, ])]
  summary_table$closest_reference_wdist[i] <- reference_names[which.min(Wdist[i, ])]
}

# Keep the canonical pair selection in healthy order for the PCA inputs below.

best_reference <- summary_table$best_reference
indiStringPairs <- setNames(paste(healthy_names, best_reference, sep = "_"), healthy_names)
cumulative_error <- setNames(summary_table$cumulative_error, healthy_names)
summary_table <- summary_table[order(summary_table$min_error), ]

reference_performance_summary <- data.frame(reference = reference_names,
  n_times_best = as.integer(table(factor(best_reference, levels = reference_names))),
  mean_error = colMeans(pred_err_matrix), median_error = apply(pred_err_matrix, 2, median),
  min_error = apply(pred_err_matrix, 2, min), max_error = apply(pred_err_matrix, 2, max),
  cumulative_error = colSums(pred_err_matrix), row.names = NULL)

hea27_errors <- data.frame(reference = reference_names,
  approximation_error = as.numeric(pred_err_matrix["hea27", ]),
  d_distance = as.numeric(Ddist["hea27", ]), w_distance = as.numeric(Wdist["hea27", ]))

hea27_errors$rank_by_error <- rank(hea27_errors$approximation_error, ties.method = "min")
hea27_errors$rank_by_ddist <- rank(hea27_errors$d_distance, ties.method = "min")
hea27_errors$rank_by_wdist <- rank(hea27_errors$w_distance, ties.method = "min")
hea27_best <- hea27_errors[which.min(hea27_errors$approximation_error), ]
hea27_worst <- hea27_errors[which.max(hea27_errors$approximation_error), ]
hea27_closest_d <- hea27_errors[which.min(hea27_errors$d_distance), ]
```

## Manuscript tables

``` r
write.table(df_pairs, file.path(output_dir, "all_pairwise_errors_and_distances.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
write.table(summary_table, file.path(output_dir, "best_reference_summary.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
write.table(correlation_summary, file.path(output_dir, "correlation_summary.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
write.table(reference_performance_summary, file.path(output_dir, "reference_performance_summary.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
write.table(hea27_errors, file.path(output_dir, "hea27_reference_errors.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
knitr::kable(summary_table, digits = 4, caption = "Table 1. Best-performing references and reconstruction errors by healthy individual.")
```

|  | healthy | best_reference | rank_by_ddist | rank_by_wdist | min_error | worst_reference | max_error | cumulative_error | closest_reference_ddist | closest_reference_wdist |
|:---|:---|:---|---:|---:|---:|:---|---:|---:|:---|:---|
| 29 | hea29 | pat8 | 9 | 15 | 0.0009 | pat15 | 0.1109 | 0.6962 | pat7 | pat11 |
| 31 | hea31 | pat8 | 9 | 4 | 0.0011 | pat6 | 0.2411 | 1.7428 | pat10 | pat7 |
| 4 | hea4 | pat8 | 15 | 13 | 0.0022 | pat6 | 0.2434 | 0.9996 | pat21 | pat20 |
| 14 | hea14 | pat1 | 21 | 6 | 0.0022 | pat15 | 0.1364 | 1.0157 | pat21 | pat12 |
| 10 | hea10 | pat13 | 9 | 1 | 0.0024 | pat1 | 0.1396 | 0.8796 | pat8 | pat13 |
| 1 | hea1 | pat17 | 7 | 2 | 0.0025 | pat6 | 0.2515 | 1.6100 | pat12 | pat18 |
| 9 | hea9 | pat1 | 19 | 18 | 0.0026 | pat6 | 0.1559 | 0.9398 | pat4 | pat17 |
| 22 | hea22 | pat10 | 17 | 1 | 0.0026 | pat6 | 0.2556 | 1.1117 | pat13 | pat10 |
| 21 | hea21 | pat11 | 16 | 2 | 0.0032 | pat6 | 0.2505 | 1.0920 | pat9 | pat10 |
| 25 | hea25 | pat1 | 20 | 19 | 0.0035 | pat6 | 0.2475 | 1.4268 | pat9 | pat13 |
| 3 | hea3 | pat9 | 2 | 4 | 0.0036 | pat6 | 0.1516 | 1.0252 | pat7 | pat7 |
| 12 | hea12 | pat10 | 4 | 2 | 0.0037 | pat6 | 0.2485 | 1.4499 | pat7 | pat18 |
| 30 | hea30 | pat10 | 6 | 1 | 0.0039 | pat19 | 0.1922 | 1.6541 | pat22 | pat10 |
| 2 | hea2 | pat1 | 21 | 9 | 0.0042 | pat14 | 0.1173 | 1.0146 | pat10 | pat10 |
| 28 | hea28 | pat8 | 14 | 14 | 0.0042 | pat15 | 0.1156 | 0.8025 | pat10 | pat10 |
| 8 | hea8 | pat10 | 20 | 2 | 0.0046 | pat6 | 0.2596 | 1.7312 | pat4 | pat7 |
| 13 | hea13 | pat1 | 3 | 19 | 0.0048 | pat15 | 0.1206 | 1.1131 | pat4 | pat20 |
| 20 | hea20 | pat9 | 4 | 4 | 0.0050 | pat15 | 0.1181 | 0.8466 | pat13 | pat17 |
| 15 | hea15 | pat9 | 6 | 11 | 0.0052 | pat14 | 0.1164 | 0.8526 | pat16 | pat7 |
| 6 | hea6 | pat1 | 2 | 21 | 0.0053 | pat15 | 0.1321 | 1.0744 | pat8 | pat13 |
| 26 | hea26 | pat8 | 14 | 3 | 0.0056 | pat19 | 0.2028 | 1.5807 | pat10 | pat10 |
| 17 | hea17 | pat1 | 21 | 17 | 0.0058 | pat14 | 0.1264 | 1.0613 | pat18 | pat13 |
| 18 | hea18 | pat9 | 3 | 1 | 0.0064 | pat19 | 0.1989 | 1.5286 | pat7 | pat9 |
| 24 | hea24 | pat6 | 22 | 21 | 0.0069 | pat19 | 0.1955 | 1.7819 | pat4 | pat22 |
| 11 | hea11 | pat18 | 4 | 1 | 0.0071 | pat6 | 0.2536 | 2.0125 | pat22 | pat18 |
| 19 | hea19 | pat1 | 19 | 21 | 0.0073 | pat6 | 0.2582 | 1.3617 | pat17 | pat7 |
| 32 | hea32 | pat8 | 12 | 2 | 0.0083 | pat1 | 0.1300 | 1.1827 | pat16 | pat13 |
| 7 | hea7 | pat6 | 22 | 10 | 0.0086 | pat19 | 0.2153 | 2.0752 | pat8 | pat10 |
| 5 | hea5 | pat9 | 2 | 10 | 0.0091 | pat1 | 0.1184 | 1.1225 | pat12 | pat7 |
| 16 | hea16 | pat10 | 7 | 9 | 0.0097 | pat6 | 0.2625 | 1.1754 | pat16 | pat22 |
| 23 | hea23 | pat11 | 14 | 2 | 0.0099 | pat6 | 0.2435 | 1.4270 | pat8 | pat13 |
| 27 | hea27 | pat6 | 21 | 17 | 0.0157 | pat19 | 0.2024 | 2.3484 | pat3 | pat19 |

Table 1. Best-performing references and reconstruction errors by healthy
individual.

``` r
knitr::kable(correlation_summary, digits = 4, caption = "Pooled Spearman associations across healthy–CRC pairs.")
```

| comparison                      | spearman_rho | nominal_p_value | n_pairs |
|:--------------------------------|-------------:|----------------:|--------:|
| metabolic_potential             |       0.3180 |               0 |     704 |
| composition_aitchison           |       0.4885 |               0 |     704 |
| missing_reference_taxa_pct      |       0.3480 |               0 |     704 |
| missing_reference_abundance_pct |       0.9599 |               0 |     704 |

Pooled Spearman associations across healthy–CRC pairs.

``` r
cat("Best is initially closest in d-space:",
    sum(summary_table$best_reference == summary_table$closest_reference_ddist), "of 32\n")
```

    Best is initially closest in d-space: 0 of 32

``` r
cat("Best is initially closest in w-space:",
    sum(summary_table$best_reference == summary_table$closest_reference_wdist), "of 32\n")
```

    Best is initially closest in w-space: 5 of 32

``` r
cat("Best-reference rank ranges: d =", range(summary_table$rank_by_ddist),
    "; w =", range(summary_table$rank_by_wdist), "\n")
```

    Best-reference rank ranges: d = 2 22 ; w = 1 21 

The best-performing reference is initially nearest in
metabolic-potential space for 0 of 32 starting individuals, and nearest
in compositional space for 5 (15.6%). Its distance rank ranges from 2 to
22 in metabolic-potential space and from 1 to 21 in compositional space.

### LaTeX and PDF version of the best-reference table

The table below the manuscript figure on reconstruction performance (the
supplement to the reference-selection figure) is generated from
`summary_table`, so that its values always come from this analysis. The
`.tex` file is the table body for the manuscript; the PDF is the same
table cropped to its own size. The PDF needs `pdflatex` with the
`standalone` and `booktabs` packages and is skipped if they are not
available.

``` r
tab <- summary_table[order(summary_table$min_error), ]   # increasing minimum error
bold_individual <- "hea27"                               # individual shown in the main-text example

tex_row <- function(r) {
  cells <- c(r$healthy, r$best_reference, r$rank_by_ddist, r$rank_by_wdist,
             sprintf("%.4f", r$min_error), sprintf("%.2f", r$max_error),
             sprintf("%.2f", r$cumulative_error))
  if (r$healthy == bold_individual) cells <- paste0("\\textbf{", cells, "}")
  paste0(paste(cells, collapse = " & "), " \\\\")
}

tex_lines <- c(
  "% Generated by 01_reference_selection_reconstruction.qmd from results/best_reference_summary.tsv.",
  "% Rows ordered by increasing minimum error. Requires \\usepackage{booktabs}.",
  "\\begin{tabular}{@{}lcccccc@{}}",
  "\\toprule",
  paste0("\\textbf{Starting} & \\textbf{Best} & \\textbf{Rank in} & \\textbf{Rank in} & ",
         "\\textbf{Minimum} & \\textbf{Maximum} & \\textbf{Cumulative} \\\\"),
  paste0("\\textbf{individual} & \\textbf{reference} & \\textbf{d-space} & \\textbf{w-space} & ",
         "\\textbf{error} & \\textbf{error} & \\textbf{error} \\\\"),
  "\\midrule",
  vapply(seq_len(nrow(tab)), function(i) tex_row(tab[i, ]), character(1)),
  "\\bottomrule",
  "\\end{tabular}")
tex_file <- file.path(output_dir, "table_best_reference_summary.tex")
writeLines(tex_lines, tex_file)

# PDF cropped to the table (standalone class, no page margins).
pdf_file <- file.path(output_dir, "table_best_reference_summary.pdf")
if (nzchar(Sys.which("pdflatex"))) {
  build_dir <- tempfile("tabpdf_"); dir.create(build_dir)
  file.copy(tex_file, file.path(build_dir, "table.tex"))
  writeLines(c("\\documentclass[border=6pt]{standalone}",
               "\\usepackage{booktabs}",
               "\\renewcommand{\\arraystretch}{1.15}",
               "\\setlength{\\tabcolsep}{9pt}",
               "\\begin{document}",
               "\\input{table.tex}",
               "\\end{document}"), file.path(build_dir, "wrap.tex"))
  system2("pdflatex", c("-interaction=nonstopmode", "-halt-on-error",
                        paste0("-output-directory=", shQuote(build_dir)),
                        shQuote(file.path(build_dir, "wrap.tex"))),
          stdout = FALSE, stderr = FALSE)
  built <- file.path(build_dir, "wrap.pdf")
  if (file.exists(built)) file.copy(built, pdf_file, overwrite = TRUE)
}
cat("Rows in the LaTeX table:", nrow(tab), "\n")
```

    Rows in the LaTeX table: 32 

``` r
cat("PDF written:", file.exists(pdf_file), "\n")
```

    PDF written: FALSE 

## Figure: initial similarity, missing reference taxa and reconstruction errors

``` r
selected_healthy <- c("hea29", "hea5", "hea27")
highlight_colours <- c(hea29 = "#0072B2", hea5 = "#E69F00", hea27 = "#CC79A7")
highlight_symbols <- c(hea29 = 16, hea5 = 17, hea27 = 15)
row_order <- hclust(dist(pred_err_matrix))$order
column_order <- hclust(dist(t(pred_err_matrix)))$order
# Panel A is shown transposed: CRC references in rows, healthy individuals in columns.
E <- pred_err_matrix[row_order, column_order]
error_palette <- corrplot::COL1("YlOrBr", 200)[50:200]
error_max <- max(E)
panels <- data.frame(
  letter = c("B", "C", "D", "E"),
  variable = c("d_distance", "w_distance", "missing_ref_taxa_pct", "missing_ref_abundance_pct")
)

# Figure size and cell side of panel A (inches); all panel positions are given in inches.
W <- 7.2; H <- 9.85; s <- 0.155                      # s = side of one square cell in A, inches
pos <- function(x0, x1, y0, y1) c(x0 / W, x1 / W, y0 / H, y1 / H)
letter <- function(x, y, l) text(grconvertX(x / W, "ndc", "user"), grconvertY(y / H, "ndc", "user"),
                                 l, font = 2, cex = 1.35, adj = c(0, 0), xpd = NA)
tick <- 0.90                                          # tick labels about 9.5 pt
png(file.path(figure_dir, "Figure_pairwise_reconstruction_extended.png"),
    width = W, height = H, units = "in", res = png_dpi, pointsize = 10.5)
M <- t(E); nr <- nrow(M); nc <- ncol(M)
A <- c(0.95, 0.95 + nc * s, 5.85, 5.85 + nr * s)
par(plt = pos(A[1], A[2], A[3], A[4]), xaxs = "i", yaxs = "i")
plot.new(); plot.window(xlim = c(0.5, nc + 0.5), ylim = c(0.5, nr + 0.5))
abline(v = seq(0.5, nc + 0.5), h = seq(0.5, nr + 0.5), col = "grey80", lwd = 0.5)
cells <- expand.grid(r = seq_len(nr), c = seq_len(nc)); v <- M[cbind(cells$r, cells$c)]
symbols(cells$c, nr - cells$r + 1, circles = 0.475 * sqrt(0.06 + 0.94 * v / error_max), inches = FALSE, add = TRUE,
        fg = NA, bg = error_palette[1 + round((length(error_palette) - 1) * v / error_max)])
for (i in seq_along(healthy_names)) {
  x <- match(healthy_names[i], colnames(M)); y <- nr - match(best_reference[i], rownames(M)) + 1
  rect(x - 0.5, y - 0.5, x + 0.5, y + 0.5, border = "red", lwd = 1.3)
}
axis(3, at = seq_len(nc), labels = colnames(M), las = 2, tick = FALSE, line = -0.8, cex.axis = tick, gap.axis = -1)
axis(2, at = seq_len(nr), labels = rev(rownames(M)), las = 1, tick = FALSE, line = -0.8, cex.axis = tick, gap.axis = -1)
letter(0.30, A[4] + 0.30, "A")
br <- seq(0, error_max, length.out = length(error_palette) + 1)
par(new = TRUE, plt = pos(A[2] + 0.14, A[2] + 0.27, A[3], A[4])); plot.new(); plot.window(xlim = c(0, 1), ylim = c(0, error_max))
rect(0, head(br, -1), 1, tail(br, -1), col = error_palette, border = NA); box(lwd = 0.5)
axis(4, at = seq(0, error_max, 0.05), las = 1, cex.axis = tick, tcl = -0.2, mgp = c(0, 0.35, 0), lwd = 0.5)
mtext("Approximation error", side = 4, line = 2.5)

labels <- c(B = "Initial metabolic-\npotential distance", C = "Initial Aitchison\ndistance",
            D = "Missing reference taxa\n(% of reference taxa)", E = "Cumulative abundance\nof missing reference\ntaxa (%)")
side <- 1.85                                          # B-E are squares of this size, inches
square <- function(x0, y0) c(x0, x0 + side, y0, y0 + side)
P <- list(B = square(1.25, 3.60), C = square(4.65, 3.60), D = square(1.25, 0.95), E = square(4.65, 0.95))
xl <- c(-0.03, 1.04) * max(df_pairs$approximation_error)
for (k in 1:4) {
  l <- panels$letter[k]; p <- P[[l]]; y <- df_pairs[[panels$variable[k]]]
  yl <- if (l %in% c("D", "E")) c(0, 100) else extendrange(y, f = 0.04)
  par(new = TRUE, plt = pos(p[1], p[2], p[3], p[4]), xaxs = "i", yaxs = "i")
  plot(df_pairs$approximation_error, y, pch = 16, cex = 0.5, col = "grey76", xlim = xl, ylim = yl,
       axes = FALSE, xlab = "", ylab = "")
  for (h in selected_healthy) { ii <- df_pairs$healthy == h
    points(df_pairs$approximation_error[ii], y[ii], pch = highlight_symbols[h], col = highlight_colours[h], cex = 0.85) }
  box(bty = "l")
  axis(1, at = c(0, 0.1, 0.2), cex.axis = tick, tcl = -0.25, mgp = c(0, 0.35, 0))
  axis(2, las = 1, cex.axis = tick, tcl = -0.25, mgp = c(0, 0.45, 0))
  mtext("Approximation error", side = 1, line = 1.65)
  mtext(labels[[l]], side = 2, line = if (l %in% c("D", "E")) 2.1 else 2.8)
  mtext(bquote(Spearman~rho == .(sprintf("%.2f", correlation_summary$spearman_rho[k]))),
        side = 3, adj = 1, line = 0.2, cex = 0.95)
  letter(p[1] - 0.95, p[4] + 0.05, l)
}
par(new = TRUE, plt = pos(0.6, 6.8, 0.01, 0.46)); plot.new()
legend("center", horiz = TRUE, bty = "n", title = "Highlighted healthy individual (cumulative error)",
       legend = paste0(selected_healthy, " (", sprintf("%.2f", cumulative_error[selected_healthy]), ")"),
       col = highlight_colours[selected_healthy], pch = highlight_symbols[selected_healthy])
invisible(dev.off())

knitr::include_graphics(
  file.path("figures", "Figure_pairwise_reconstruction_extended.png"),
  rel_path = FALSE
)
```

<img src="figures/Figure_pairwise_reconstruction_extended.png"
style="width:100.0%"
alt="Initial similarity, availability of reference taxa and reconstruction performance across healthy–CRC pairs. (A) Approximation errors for all 704 pairs (rows, CRC references; columns, healthy individuals); red boxes mark each healthy individual’s best-performing reference. (B, C) Approximation error versus initial metabolic-potential distance (B) and initial Aitchison distance (C). (D, E) Approximation error versus the percentage of reference taxa that are missing (D) and their cumulative abundance in the reference (E). Missing reference taxa are present in the reference but absent from both the starting composition and the added Extra set. Three healthy individuals are highlighted (cumulative error in parentheses)." />

Across all 704 pairs, approximation error was associated with initial
metabolic-potential distance (Spearman ρ = 0.32), initial Aitchison
distance (ρ = 0.49), the percentage of missing reference taxa (ρ = 0.35)
and their cumulative abundance (ρ = 0.96).

## Availability of reference abundance and attractors

The share of a reference carried by available (admissible) taxa is 100
minus the cumulative abundance of its missing taxa. It is used to
describe why some references are selected repeatedly. The four
references selected most often as the best reference are called
attractors.

``` r
available_abundance <- 100 - missing_abundance_matrix

best_ref <- setNames(best_reference, healthy_names)
worst_ref <- setNames(reference_names[apply(pred_err_matrix, 1, which.max)], healthy_names)

# Is the best reference the one with the largest available abundance?
best_is_most_available <- vapply(healthy_names, function(i)
  available_abundance[i, best_ref[i]] >= max(available_abundance[i, ]), logical(1))

n_best <- table(factor(best_reference, levels = reference_names))
attractors <- names(sort(n_best, decreasing = TRUE))[1:4]
others <- setdiff(reference_names, attractors)

reference_availability_summary <- do.call(rbind, lapply(reference_names, function(j) {
  top <- which.max(W_ref[, j])
  assigned <- best_ref == j
  worst <- worst_ref == j
  top_id <- rownames(W_ref)[top]
  data.frame(
    reference = j,
    n_best = sum(assigned),
    n_worst = sum(worst),
    mean_error = mean(pred_err_matrix[, j]),
    mean_available_pct = mean(available_abundance[, j]),
    top_taxon = unname(ifelse(top_id %in% names(taxon_label_map), taxon_label_map[top_id], top_id)),
    top_taxon_pct = 100 * W_ref[top, j] / sum(W_ref[, j]),
    top_taxon_carriers_pct = 100 * mean(W_start[top, ] > 0),
    carriers_among_best = sum(W_start[top, assigned] > 0),
    carriers_among_others = sum(W_start[top, !assigned] > 0),
    n_others = sum(!assigned),
    median_start_pct_best = if (any(assigned)) median(W_start[top, assigned]) else NA_real_,
    median_start_pct_others = median(W_start[top, !assigned]),
    median_available_pct_when_worst = if (any(worst)) median(available_abundance[worst, j]) else NA_real_)
}))
reference_availability_summary <- reference_availability_summary[
  order(-reference_availability_summary$n_best, reference_availability_summary$reference), ]

attractor_availability_summary <- data.frame(
  n_best_is_most_available = sum(best_is_most_available),
  n_healthy = length(healthy_names),
  attractors = paste(attractors, collapse = ","),
  mean_available_pct_attractors = mean(available_abundance[, attractors]),
  mean_available_pct_others = mean(available_abundance[, others]))

write.table(reference_availability_summary,
            file.path(output_dir, "reference_availability_summary.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
write.table(attractor_availability_summary,
            file.path(output_dir, "attractor_availability_summary.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

knitr::kable(reference_availability_summary[reference_availability_summary$n_best > 0 |
                                              reference_availability_summary$n_worst > 0, ],
             digits = 2, caption = "Availability of reference abundance for references that were best or worst for at least one healthy individual.")
```

|  | reference | n_best | n_worst | mean_error | mean_available_pct | top_taxon | top_taxon_pct | top_taxon_carriers_pct | carriers_among_best | carriers_among_others | n_others | median_start_pct_best | median_start_pct_others | median_available_pct_when_worst |
|:---|:---|---:|---:|---:|---:|:---|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | pat1 | 8 | 3 | 0.06 | 74.92 | Bacteroides_eggerthii_DSM_20697 | 42.41 | 53.12 | 8 | 9 | 24 | 0.38 | 0.00 | 52.37 |
| 8 | pat8 | 6 | 0 | 0.02 | 88.56 | Bacteroides_uniformis_ATCC_8492 | 20.25 | 100.00 | 6 | 26 | 26 | 2.19 | 2.51 | NA |
| 10 | pat10 | 5 | 0 | 0.02 | 88.51 | Agathobacter_rectalis_M104/1 | 31.18 | 100.00 | 5 | 27 | 27 | 2.44 | 5.55 | NA |
| 9 | pat9 | 5 | 0 | 0.03 | 83.10 | Faecalibacterium_prausnitzii_SL3/3 | 16.11 | 100.00 | 5 | 27 | 27 | 15.98 | 13.14 | NA |
| 6 | pat6 | 3 | 14 | 0.11 | 57.43 | Mediterraneibacter_gnavus_ATCC_29149 | 73.68 | 53.12 | 3 | 14 | 29 | 0.35 | 0.00 | 19.14 |
| 11 | pat11 | 2 | 0 | 0.06 | 75.48 | Akkermansia_muciniphila_ATCC_BAA-835 | 30.28 | 65.62 | 2 | 19 | 30 | 1.14 | 0.02 | NA |
| 13 | pat13 | 1 | 0 | 0.03 | 84.62 | \[Eubacterium\]\_siraeum_DSM_15702 | 24.58 | 84.38 | 1 | 26 | 31 | 1.48 | 0.68 | NA |
| 17 | pat17 | 1 | 0 | 0.05 | 71.43 | Coprococcus_sp.\_ART55/1 | 21.64 | 37.50 | 1 | 11 | 31 | 2.00 | 0.00 | NA |
| 18 | pat18 | 1 | 0 | 0.03 | 80.66 | Faecalibacterium_prausnitzii_SL3/3 | 50.51 | 100.00 | 1 | 31 | 31 | 21.86 | 13.43 | NA |
| 14 | pat14 | 0 | 3 | 0.12 | 55.48 | Porphyromonas_uenonis_DSM_23387 | 21.70 | 0.00 | 0 | 0 | 32 | NA | 0.00 | 51.37 |
| 15 | pat15 | 0 | 6 | 0.11 | 54.17 | Eshraghiella_crossota_DSM_2876 | 21.35 | 15.62 | 0 | 5 | 32 | NA | 0.00 | 52.27 |
| 19 | pat19 | 0 | 6 | 0.10 | 59.86 | Akkermansia_muciniphila_ATCC_BAA-835 | 45.20 | 65.62 | 0 | 21 | 32 | NA | 0.02 | 18.19 |

Availability of reference abundance for references that were best or
worst for at least one healthy individual.

The best reference is the one with the largest available abundance for
27 of 32 healthy individuals. On average, 84% of the abundance of the
four attractors (pat1, pat8, pat9, pat10) is available to the starting
communities, compared with 69% for the other references.

### Metabolic distance to the nearest available substitute

For every missing reference taxon, the distance to the nearest available
taxon is taken from the columns of the metabolic matrix. Distances are
Euclidean and divided by the largest pairwise distance among all taxa,
so that they lie between 0 and 1. For each pair, the distances of the
missing taxa are averaged with the reference abundance as weights.

``` r
load(file.path(data_dir, "Smat2026.rda"))
taxon_distance <- as.matrix(stats::dist(t(Smat2026)))
taxon_distance <- taxon_distance / max(taxon_distance)

substitute_distance <- empty_pairs
for (hea in healthy_names) {
  available_ids <- intersect(rownames(admissible_matrix)[admissible_matrix[, hea]],
                             colnames(Smat2026))
  for (pat in reference_names) {
    missing_ids <- intersect(rownames(W_ref)[W_ref[, pat] > 0 & !admissible_matrix[, hea]],
                             colnames(Smat2026))
    if (length(missing_ids) == 0) next
    nearest <- apply(taxon_distance[missing_ids, available_ids, drop = FALSE], 1, min)
    substitute_distance[hea, pat] <- weighted.mean(nearest, W_ref[missing_ids, pat])
  }
}
rho_substitute <- cor.test(as.vector(substitute_distance), as.vector(pred_err_matrix),
                           method = "spearman", exact = FALSE)

substitute_distance_summary <- data.frame(
  median_weighted_nearest_substitute_distance = median(substitute_distance, na.rm = TRUE),
  min = min(substitute_distance, na.rm = TRUE),
  max = max(substitute_distance, na.rm = TRUE),
  spearman_rho_with_error = unname(rho_substitute$estimate),
  n_pairs = sum(!is.na(substitute_distance)))
write.table(substitute_distance_summary, file.path(output_dir, "nearest_substitute_distance_summary.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
knitr::kable(substitute_distance_summary, digits = 3,
             caption = "Normalised metabolic distance between missing reference taxa and their nearest available taxon (abundance-weighted mean per pair).")
```

| median_weighted_nearest_substitute_distance | min | max | spearman_rho_with_error | n_pairs |
|---:|---:|---:|---:|---:|
| 0.239 | 0.135 | 0.301 | 0.377 | 704 |

Normalised metabolic distance between missing reference taxa and their
nearest available taxon (abundance-weighted mean per pair).

The nearest available substitutes of the missing reference taxa lay at a
similar normalised distance across pairs (median 0.24, range 0.14–0.30).

## Cohort PCA inputs

The cohort PCA includes 32 starting profiles, 32 reconstructions towards
their best-performing references, and 22 unique CRC reference profiles.

``` r
# Only reconstructed profiles vary by selected pair; original references occur once.

source(plot_function)

W_hat_best <- matrix(NA_real_, length(taxon_names), length(healthy_names),
                     dimnames = list(taxon_names, paste0("hat:", indiStringPairs)))
D_hat_best <- matrix(NA_real_, length(feature_names), length(healthy_names),
                     dimnames = list(feature_names, paste0("hat:", indiStringPairs)))

for (i in seq_along(healthy_names)) {
  W_hat_best[, i] <- W_hat[, healthy_names[i], best_reference[i]]
  D_hat_best[, i] <- D_hat[, healthy_names[i], best_reference[i]]
}

cohort_info <- rbind(
  data.frame(id = paste0("start:", healthy_names), category = "start", label = healthy_names),
  data.frame(id = colnames(W_hat_best), category = "hat", label = unname(indiStringPairs)),
  data.frame(id = paste0("ref:", reference_names),
    category = ifelse(reference_names %in% best_reference, "ref", "candidate"), label = reference_names))

cohort_triplets <- data.frame(start = paste0("start:", healthy_names),
  hat = colnames(W_hat_best), ref = paste0("ref:", best_reference))
```

## Figure: microbial compositions

``` r
W_cohort <- cbind(W_start, W_hat_best, W_ref)
colnames(W_cohort) <- cohort_info$id

W_cohort_clr <- compositions::clr(
  t(W_cohort) + aitchison_pseudocount
)

pr_w <- prcomp(W_cohort_clr, center = TRUE, scale. = FALSE)


figure10 <- plot_reconstruction_pca(pr_w, 
                                    cohort_info, 
                                    cohort_triplets,
                                    profile_type = "microbiome", 
                                    feature_labels = taxon_label_map,
                                    loading_selection = "sector", 
                                    top_n = 1, 
                                    manual_features = c("411470", "349741"),
                                    sector_width = 30,
                                    title = "Starting, reconstructed and reference microbial compositions"
                                    )

ggsave(file.path(figure_dir, "Figure_microbiome_PCA.png"), figure10,
       width = 14, height = 14, units = "in", dpi = png_dpi, device = "png")



knitr::include_graphics(
  file.path("figures", "Figure_microbiome_PCA.png"),
  rel_path = FALSE
)
```

<img src="figures/Figure_microbiome_PCA.png" style="width:100.0%"
alt="PCA of CLR-transformed starting, reconstructed and reference microbial compositions, using all taxa. Loading arrows are selected by 30-degree sectors, with the two manually specified taxa added." />

## Figure “metabolic-potential PCA”: metabolic-potential profiles

``` r
# Native dStart/dHat/dRef are used directly; no Smat normalisation or recalculation.

D_cohort <- cbind(D_start, D_hat_best, D_ref)
colnames(D_cohort) <- cohort_info$id

pr_d <- prcomp(t(D_cohort), center = TRUE, scale. = FALSE)

figure11 <- plot_reconstruction_pca(pr_d, 
                                    cohort_info, 
                                    cohort_triplets,
                                    profile_type = "metabolic", 
                                    feature_labels = metabolic_label_map,
                                    loading_selection = "sector", 
                                    top_n = 1, 
                                    loading_scale = NULL,
                                    sector_width = 20,
                                    show_segments = TRUE,
                                    title = "Starting, reconstructed and reference metabolic-potential profiles"
                                    )

ggsave(file.path(figure_dir, "Figure_metabolic_PCA.png"), figure11,
       width = 14, height = 14, units = "in", dpi = png_dpi,  device = grDevices::png)




knitr::include_graphics(
  file.path("figures", "Figure_metabolic_PCA.png"),
  rel_path = FALSE
)
```

<img src="figures/Figure_metabolic_PCA.png" style="width:100.0%"
alt="PCA of starting, reconstructed and reference metabolic-potential profiles, using all features without variance scaling. Grey lines connect starting, reconstructed and best-performing reference profiles; loading arrows are selected by 20-degree sectors." />

## Figure “metabolic-potential PCA”: reference-specific panels

Each panel highlights the triplets sharing one best-performing
reference. Other profiles and their labels remain light grey, with their
original shapes and sizes. Loading arrows appear above the grey profiles
and below highlighted profiles. All panels reuse the same PCA, loading
selection and arrow scaling. Individual panels and the combined 3 × 3
figure are saved as PNG.

``` r
best_references <- unique(sub("^ref:", "", cohort_triplets$ref))
figure11_panels <- list()

for (reference in best_references) {
  figure11_panels[[reference]] <- plot_reconstruction_pca(
    pr_d,
    cohort_info,
    cohort_triplets,
    profile_type = "metabolic",
    feature_labels = metabolic_label_map,
    loading_selection = "sector",
    loadings_above_background = TRUE,
    top_n = 1,
    loading_scale = NULL,
    sector_width = 20,
    show_segments = TRUE,
    highlight_reference = reference,
    background_colour = "grey90",
    title = reference
  )
  ggsave(
    file.path(figure_dir, paste0("Figure-", reference, "_metabolic_PCA.png")),
    figure11_panels[[reference]],
    width = 14,
    height = 14,
    units = "in",
    dpi = png_dpi,
    device = grDevices::png
  )
}

figure11_combined <- wrap_plots(
  figure11_panels,
  ncol = 3,
  nrow = 3,
  guides = "collect"
) +
  plot_annotation(
    title = "Starting, reconstructed and reference metabolic-potential profiles",
    tag_levels = "A"
  )

figure11_combined <- figure11_combined &
  theme(legend.position = "bottom")

ggsave(
  file.path(figure_dir, "Figure_metabolic_PCA_3x3.png"),
  figure11_combined,
  width = 24,
  height = 24,
  units = "in",
  dpi = png_dpi,
  device = grDevices::png
)

knitr::include_graphics(
  file.path("figures", "Figure_metabolic_PCA_3x3.png"),
  rel_path = FALSE
)
```

<img src="figures/Figure_metabolic_PCA_3x3.png" style="width:100.0%"
alt="Metabolic PCA reference-specific view. Nine panels highlighting starting profiles and reconstructions associated with each best-performing CRC reference, in the same cohort PCA space. Connections are shown only for highlighted triplets." />

## Figure: hea27 reconstructed towards all references

This separate PCA includes hea27, its 22 reconstructed profiles, and the
22 CRC references. Its PCA basis is fitted to these 45 profiles.

``` r
# 1 start + 22 estimates + 22 unique references = 45 profiles.
# Only the best reference for hea27 is marked ref; the other 21 are candidate.

D_hea27_hat <- D_hat[, "hea27", reference_names]
colnames(D_hea27_hat) <- paste0("hat:hea27_", reference_names)

hea27_info <- rbind(
  data.frame(id = "start:hea27", category = "start", label = "hea27"),
  data.frame(id = colnames(D_hea27_hat), category = "hat", label = paste0("hea27_", reference_names)),
  data.frame(id = paste0("ref:", reference_names),
    category = ifelse(reference_names == hea27_best$reference, "ref", "candidate"), label = reference_names))

hea27_triplets <- data.frame(start = "start:hea27", hat = colnames(D_hea27_hat),
                             ref = paste0("ref:", reference_names))

D_hea27 <- cbind(D_start[, "hea27", drop = FALSE], D_hea27_hat, D_ref)
colnames(D_hea27) <- hea27_info$id

pr_hea27 <- prcomp(t(D_hea27), center = TRUE, scale. = FALSE)

figure12 <- plot_reconstruction_pca(pr_hea27, 
                                    hea27_info, 
                                    hea27_triplets,
                                    profile_type = "metabolic", 
                                    feature_labels = metabolic_label_map,
                                    loading_selection = "sector", 
                                    top_n = 1, 
                                    loading_scale = NULL,
                                    sector_width = 20,
                                    title = "hea27 reconstructed towards all 22 CRC reference profiles")

ggsave(file.path(figure_dir, "Figure_hea27_metabolic_PCA.png"), figure12,
       width = 12, height = 12, units = "in", dpi = png_dpi, device = "png")

#Set show_segments = TRUE in any of the three calls above to draw triplet links.

knitr::include_graphics(
  file.path("figures", "Figure_hea27_metabolic_PCA.png"),
  rel_path = FALSE
)
```

<img src="figures/Figure_hea27_metabolic_PCA.png" style="width:100.0%"
alt="Metabolic-potential PCA of hea27 and its reconstructions towards all 22 CRC references, using all features without variance scaling. The best-performing reference is distinguished from the other CRC references." />

## Figure: reconstruction errors for hea27

``` r
hea27_plot <- hea27_errors[order(-hea27_errors$approximation_error), ]

png(file.path(figure_dir, "Figure_hea27_errors.png"),
    width = 9, height = 5.5, units = "in", res = png_dpi)
  par(mar = c(6, 4.5, 2, 1))
  plot(seq_len(nrow(hea27_plot)), hea27_plot$approximation_error, type = "o",
     pch = 16, col = "blue3", xaxt = "n", xlab = "CRC reference",
     ylab = "Approximation error", las = 1, bty = "l")
  axis(1, at = seq_len(nrow(hea27_plot)), labels = hea27_plot$reference, las = 2)
  highlight_refs <- c(hea27_best$reference, hea27_worst$reference, hea27_closest_d$reference)
  highlight_ref_colours <- c("#009E73", "#CC79A7", "#0072B2")
  for (i in seq_along(highlight_refs)) {
    j <- match(highlight_refs[i], hea27_plot$reference)
    points(j, hea27_plot$approximation_error[j], pch = 21,
           bg = highlight_ref_colours[i], cex = 1.5)
  }
  legend("topright", legend = c(paste("Best reconstruction (attractor):", hea27_best$reference),
    paste("Worst reconstruction:", hea27_worst$reference),
    paste("Initially nearest in d-space:", hea27_closest_d$reference)),
    pch = 21, pt.bg = highlight_ref_colours, bty = "n", cex = 0.82)
invisible(dev.off())



knitr::include_graphics(
  file.path("figures", "Figure_hea27_errors.png"),
  rel_path = FALSE
)
```

<img src="figures/Figure_hea27_errors.png" style="width:100.0%"
alt="Approximation errors for hea27 across the 22 CRC references, ordered from largest to smallest. The best-performing, worst-performing and initially nearest metabolic-potential references are highlighted." />

For hea27, pairwise errors range from 0.0157 for pat6 to 0.2024 for
pat19. The cumulative error across all references is 2.3484. Its
best-performing reference ranks 21 in initial metabolic-potential
distance and 17 in initial compositional distance.

## Additional reference-performance overview

``` r
png(file.path(figure_dir, "Figure_reference_performance.png"),
    width = 10, height = 5.5, units = "in", res = png_dpi)
  par(mar = c(6, 4.5, 2, 1))
  barplot(reference_performance_summary$n_times_best, names.arg = reference_names,
        col = "#D8A72D", border = NA, las = 2, ylab = "Number of healthy individuals",
        xlab = "CRC reference")
invisible(dev.off())

knitr::include_graphics(
  file.path("figures", "Figure_reference_performance.png"),
  rel_path = FALSE
)
```

<img src="figures/Figure_reference_performance.png" style="width:100.0%"
alt="Reference-performance overview (provisional Figure XA). Number of healthy starting individuals for which each CRC reference yields the lowest approximation error." />

## Numerical summary and session information

``` r
cat("hea27: minimum error =", hea27_best$approximation_error, "for", hea27_best$reference,
    "; maximum individual-pair error =", hea27_worst$approximation_error,
    "for", hea27_worst$reference, "; cumulative error =", cumulative_error["hea27"], "\n")
```

    hea27: minimum error = 0.01574296 for pat6 ; maximum individual-pair error = 0.2023973 for pat19 ; cumulative error = 2.3484 

``` r
cat("Figures saved in:", normalizePath(figure_dir), "\n")
```

    Figures saved in: C:\deconvolve_FULLvignette-main\docs\1_ResultsCRC\1_ReferenceSelectionAndVariabilityInReconstructionPerformance\figures 

``` r
writeLines(capture.output(sessionInfo()), file.path(output_dir, "sessionInfo.txt"))
sessionInfo()
```

    R version 4.6.1 (2026-06-24 ucrt)
    Platform: x86_64-w64-mingw32/x64
    Running under: Windows 11 x64 (build 26200)

    Matrix products: default
      LAPACK version 3.12.1

    locale:
    [1] LC_COLLATE=Czech_Czechia.utf8  LC_CTYPE=Czech_Czechia.utf8   
    [3] LC_MONETARY=Czech_Czechia.utf8 LC_NUMERIC=C                  
    [5] LC_TIME=Czech_Czechia.utf8    

    time zone: Europe/Prague
    tzcode source: internal

    attached base packages:
    [1] stats     graphics  grDevices utils     datasets  methods   base     

    other attached packages:
    [1] patchwork_1.3.2    ggrepel_0.9.8      ggplot2_4.0.3      compositions_2.0-9
    [5] corrplot_0.95     

    loaded via a namespace (and not attached):
     [1] gtable_0.3.6       jsonlite_2.0.0     dplyr_1.2.1        compiler_4.6.1    
     [5] tidyselect_1.2.1   Rcpp_1.1.1-1.1     bayesm_3.1-7       textshaping_1.0.5 
     [9] systemfonts_1.3.2  scales_1.4.0       yaml_2.3.12        fastmap_1.2.0     
    [13] R6_2.6.1           labeling_0.4.3     generics_0.1.4     robustbase_0.99-7 
    [17] knitr_1.51         MASS_7.3-65        tibble_3.3.1       pillar_1.11.1     
    [21] RColorBrewer_1.1-3 rlang_1.3.0        xfun_0.59          S7_0.2.2          
    [25] otel_0.2.0         cli_3.6.6          withr_3.0.2        magrittr_2.0.5    
    [29] digest_0.6.39      grid_4.6.1         rstudioapi_0.19.0  lifecycle_1.0.5   
    [33] DEoptimR_1.2-1     vctrs_0.7.3        evaluate_1.0.5     glue_1.8.1        
    [37] tensorA_0.36.2.1   farver_2.1.2       ragg_1.5.2         rmarkdown_2.31    
    [41] tools_4.6.1        pkgconfig_2.0.3    htmltools_0.5.9   

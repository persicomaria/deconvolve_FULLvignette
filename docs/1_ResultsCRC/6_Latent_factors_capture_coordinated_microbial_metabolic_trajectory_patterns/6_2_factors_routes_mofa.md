# Cohort level: multi-omics factor analysis (2/3) — factors and reconstruction routes


- [Purpose](#purpose)
- [Workflow overview](#workflow-overview)
- [Manuscript map](#manuscript-map)
- [Inputs](#inputs)
- [Outputs](#outputs)
- [Analysis](#analysis)
  - [Setup](#setup)
  - [Helpers and fixed palettes](#helpers-and-fixed-palettes)
  - [The locked model](#the-locked-model)
  - [Name dictionaries](#name-dictionaries)
  - [Metadata](#metadata)
  - [Variance explained](#variance-explained)
  - [Drivers](#drivers)
  - [Routes](#routes)
  - [Discriminant analysis of routes](#discriminant-analysis-of-routes)
  - [Inputs of the driver figures (document
    03)](#inputs-of-the-driver-figures-document-03)
- [Interpretation](#interpretation)
- [Checks for the Methods (VERIFY
  items)](#checks-for-the-methods-verify-items)
- [Session information](#session-information)
- [References](#references)

# Purpose

Interpret the MOFA model locked by document 01 and summarize
cohort-level reconstruction patterns using view-specific loadings,
clustering of the shared factor scores and three-block DIABLO. Generate
the manuscript’s combined factor-summary table and the inputs for the
multipanel figures. This document reads the locked model; it does not
retrain MOFA.

# Workflow overview

``` mermaid
flowchart TD
    A["Locked MOFA bundle"] --> C["Variance explained and loadings"]
    C --> T["Combined manuscript table"]
    A --> E["Clustering of factor scores"]
    B["Individual metadata"] --> H["Three-block DIABLO"]
    E --> H
    A --> H
    C --> F["Figure inputs for document 03"]
    E --> F
    H --> F
```

# Manuscript map

| Manuscript item | Where | Chunk |
|----|----|----|
| Variance explained and bacterial representation among the strongest loadings (`tab:mofa-factor-summary`) | Main text | `drivers-table-latex` |
| Share of absolute loadings associated with the ten highest-ranking bacteria | Main text | `drivers-bacteria` |
| Selected taxon–metabolite loadings | CSV | `drivers` |
| Loading plots per factor, both views (GitHub) | `.md` / HTML | `loadings-plot` |
| Loading plots per factor, both views (5 supplementary figures, PDF + PNG, and `\figsupp` snippet) | Figure supplements | `loadings-overleaf` |
| Reconstruction routes and UMAP | Main figure and figure supplement | `routes`, `umap` |
| DIABLO features and multipanel figure inputs | Main figure and figure supplement | `diablo3-fit`, `diablo3-strip`, `export-figure-inputs` |

# Inputs

All in `data/`: the locked bundle `mofa_lock.rds` written by
`01_mofa_model.qmd`, `wirbel_meta.csv`, and the name dictionaries of
taxa and KEGG compounds.

# Outputs

- `data/mofa_dgrnlr_figure_inputs_k<HC_K>.rds`: the only input of
  `03_draw_multipanel_figure.qmd` (also read by `04_*`);
- next to this document, in `results/csv/` the tables as CSV and in
  `results/tex/` the combined LaTeX manuscript table, ready to include
  in Overleaf without rendering again (file names carry the number of
  routes: `mofa_dgrnlr_k<HC_K>_*`);
- in `figures/overleaf/`: the five loading figures at eLife page size,
  `mofa_loadings_F1.pdf` … `F5.pdf` and the same as PNG (300 dpi), and
  in `results/tex/mofa_loadings_figsupp.tex` the five `\figsupp` entries
  for them;
- the figures shown in this document are written by Quarto to
  `figures/github/` when rendering to GitHub Markdown (`gfm`);
- the last section, *Checks for the Methods*, reports diagnostics for
  the retained analyses.

**Rendering for GitHub.** From the folder of this document run
`quarto render <this document>.qmd` (both formats) or `--to gfm` (GitHub
Markdown only). Commit the `.md` together with `figures/github/`, which
holds the PNGs the `.md` points to (file names start with the name of
this document); check that `.gitignore` does not exclude `figures/`.
Without that folder GitHub shows broken images.

Assumptions and methodological decisions are described in
`01_mofa_model.qmd`.

# Analysis

## Setup

``` r
# ── Figures embedded in the .md / HTML: figures/github/, not <doc>_files/figure-commonmark/ ──
# File names start with the name of this document, so renaming the .qmd renames them
# and documents in the same folder never overwrite each other's figures.
FIG_DOC_STEM <- tools::file_path_sans_ext(basename(knitr::current_input()))
knitr::opts_chunk$set(fig.path = file.path("figures", "github", paste0(FIG_DOC_STEM, "-")))

# ── Paths: found from the location of this document, no path to edit ─────────
# The folder of this document, however it is run: Quarto/knitr render, RStudio,
# source("...R"), Rscript, or the working directory as a last resort. knitr is
# asked first: under `quarto render`, --file= points to Quarto's own R script.
get_script_dir <- function() {
  inp <- tryCatch(knitr::current_input(dir = TRUE), error = function(e) NULL)   # 1. render
  if (!is.null(inp) && nzchar(inp) && file.exists(inp))
    return(dirname(normalizePath(inp, winslash = "/", mustWork = FALSE)))
  for (i in rev(seq_len(sys.nframe()))) {                                       # 2. source("file.R")
    f <- sys.frame(i)$ofile
    if (!is.null(f) && nzchar(f)) return(dirname(normalizePath(f, winslash = "/", mustWork = FALSE)))
  }
  file_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)   # 3. Rscript file.R
  if (length(file_arg) > 0)
    return(dirname(normalizePath(sub("^--file=", "", file_arg[1]), winslash = "/", mustWork = FALSE)))
  if (requireNamespace("rstudioapi", quietly = TRUE) && rstudioapi::isAvailable()) {   # 4. RStudio, line by line
    path <- rstudioapi::getActiveDocumentContext()$path
    if (!is.null(path) && nzchar(path))
      return(dirname(normalizePath(path, winslash = "/", mustWork = FALSE)))
  }
  normalizePath(getwd(), winslash = "/", mustWork = FALSE)                       # 5. fallback
}

# Project root: the first folder, from the document upwards, that contains both
# data/ and src/ (e.g. .../PROJECT/l1_docs/l2_section/l3_chapter -> .../PROJECT).
# Set the environment variable MOFA_PROJECT_ROOT to override.
find_project_root <- function(start, max_up = 6) {
  env <- Sys.getenv("MOFA_PROJECT_ROOT")
  if (nzchar(env)) return(normalizePath(env, winslash = "/", mustWork = TRUE))
  d <- normalizePath(start, winslash = "/", mustWork = FALSE)
  for (i in 0:max_up) {
    if (dir.exists(file.path(d, "data")) && dir.exists(file.path(d, "src"))) return(d)
    up <- dirname(d); if (identical(up, d)) break; d <- up
  }
  stop("No folder with data/ and src/ found above ", start,
       ". Set MOFA_PROJECT_ROOT to the project folder.")
}

SCRIPT_DIR   <- get_script_dir()
PROJECT_ROOT <- find_project_root(SCRIPT_DIR)
SRC_DIR      <- file.path(PROJECT_ROOT, "src")
DATA_DIR     <- file.path(PROJECT_ROOT, "data")
METADATA     <- file.path(DATA_DIR, "wirbel_meta.csv")

# Outputs next to this document (created if missing):
#   figures/           figures for GitHub that are not embedded in the .md
#   figures/overleaf/  journal-size figures (PDF + PNG) to upload to Overleaf
#   results/csv, results/tex
# The figures embedded in the .md for GitHub are written by Quarto itself
# to figures/github/ (commit that folder too).
FIG_DIR          <- file.path(SCRIPT_DIR, "figures")
FIG_OVERLEAF_DIR <- file.path(FIG_DIR, "overleaf")
RESULTS_DIR      <- file.path(SCRIPT_DIR, "results")
CSV_DIR          <- file.path(RESULTS_DIR, "csv")
TEX_DIR          <- file.path(RESULTS_DIR, "tex")
for (d in c(FIG_DIR, FIG_OVERLEAF_DIR, CSV_DIR, TEX_DIR)) dir.create(d, recursive = TRUE, showWarnings = FALSE)
cat("Document:", SCRIPT_DIR, "\nProject root:", PROJECT_ROOT,
    "\nFigures:", FIG_DIR, "\nResults:", RESULTS_DIR, "\n")
```

    Document: C:/deconvolve_FULLvignette-main/docs/ResultsCRC/6_Latent_factors_capture_coordinated_microbial_metabolic_trajectory_patterns 
    Project root: C:/deconvolve_FULLvignette-main 
    Figures: C:/deconvolve_FULLvignette-main/docs/ResultsCRC/6_Latent_factors_capture_coordinated_microbial_metabolic_trajectory_patterns/figures 
    Results: C:/deconvolve_FULLvignette-main/docs/ResultsCRC/6_Latent_factors_capture_coordinated_microbial_metabolic_trajectory_patterns/results 

``` r
# Name dictionaries (id -> name). Adjust the file names to yours.
DICT_TAXA_FILE <- file.path(DATA_DIR, "newNAMS.rda")        # contains newNAMS
DICT_CHEM_FILE <- file.path(DATA_DIR, "CHEMnamsKEGGCMPD.rda")   # contains CHEMnamsKEGGCMPD

# ── Parameters ───────────────────────────────────────────────────────────────
VIEW_TRAJ    <- "hat_minus_start"   # reconstruction contrast view: start -> estimate
VIEW_CNVRGNZ <- "hat_minus_ref"     # residual contrast view: estimate vs reference
HC_K         <- 7                   # routes: 7 for the manuscript; 6 (highest silhouette) for the appendix
N_TOP        <- 55                  # drivers kept per factor and view
N_PLOT       <- 15                  # drivers shown in the loading plots
WEAK_R2      <- 1                   # % variance below which a factor is weak

# Display names of the two views (internal names stay hat_minus_start / hat_minus_ref)
VIEW_LABELS  <- setNames(c("Reconstruction contrast", "Residual contrast"),
                         c(VIEW_TRAJ, VIEW_CNVRGNZ))

# ── Check inputs and packages before starting ────────────────────────────────
needed_files <- c(METADATA, DICT_TAXA_FILE, DICT_CHEM_FILE,
                  file.path(DATA_DIR, "mofa_lock.rds"),
                  file.path(SRC_DIR, "mofa_dGRNLR_build_metadata_optimal.v2.R"))
if (any(!file.exists(needed_files)))
  stop("Missing input files:\n  ", paste(needed_files[!file.exists(needed_files)], collapse = "\n  "))
needed_pkgs <- c("MOFA2", "mixOmics", "ComplexHeatmap", "dplyr", "tidyr", "tibble", "ggplot2",
                 "ggrepel", "RColorBrewer", "circlize", "umap", "knitr", "readr", "cluster")
missing_pkgs <- needed_pkgs[!vapply(needed_pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_pkgs))
  stop("Install these packages first: ", paste(missing_pkgs, collapse = ", "),
       "\n(MOFA2, mixOmics and ComplexHeatmap come from Bioconductor: BiocManager::install(...)).")

library(MOFA2)
library(mixOmics)        # before dplyr: mixOmics attaches MASS, whose select() would mask dplyr's
library(dplyr)
library(tidyr)
library(tibble)
library(ggplot2)
library(ggrepel)
library(RColorBrewer)
library(ComplexHeatmap)
library(circlize)
library(grid)
library(umap)
library(knitr)

source(file.path(SRC_DIR, "mofa_dGRNLR_build_metadata_optimal.v2.R"))

# Outputs carry the number of routes, so the 7- and 6-route renders do not overwrite each other
RUN_STEM   <- paste0("mofa_dgrnlr_k", HC_K)
OUT_PREFIX <- file.path(FIG_DIR, RUN_STEM)   # figures (PDF)
CSV_PREFIX <- file.path(CSV_DIR, RUN_STEM)   # tables as CSV
TEX_PREFIX <- file.path(TEX_DIR, RUN_STEM)   # LaTeX manuscript table, ready for Overleaf
```

## Helpers and fixed palettes

``` r
FIG_W_MM <- 180          # \textwidth of the Overleaf template, in mm
FIG_H_MM <- 250          # A4 page minus margins and room for the caption

# Genus abbreviated only before a species epithet: "Oscillibacter sp." and
# "Lachnospiraceae bacterium" keep their full first word (nomenclature convention)
short_name <- function(x) {
  x <- gsub("_", " ", x)
  ifelse(grepl("^\\S+ (sp|spp|bacterium|str)\\.?( |$)", x), x, sub("^([A-Z])[a-z]+ ", "\\1. ", x))
}
trunc_lab  <- function(x, n = 28) ifelse(nchar(x) > n, paste0(substr(x, 1, n - 1), "\u2026"), x)
name_or_id <- function(ids, dict) {
  nm <- unname(dict[ids])
  ifelse(is.na(nm) | nm == "", ids, nm)
}
fshort <- function(f) sub("^Factor", "F", f)

stage_cols <- c("0" = "#FEE5D9", "i" = "#FCAE91", "ii" = "#FB6A4A",   # one hue, light to dark
                "iii" = "#CB181D", "iv" = "#67000D")

# Roles of a bacterium in a pair (defined in document 1, Step 6)
role_cols <- c(extra_used            = "#D95F02",
               extra_used_in_patient = "#E7298A",
               start_only_kept       = "#7570B3",
               shared_kept           = "#1B9E77",
               shared_dropped        = "#A6DBA0",
               start_only_dropped    = "#CBC9E2",
               patient_only_missed   = "#666666",
               absent                = "#F0F0F0")
role_labels <- c(extra_used            = "Extra, used",
                 extra_used_in_patient = "Extra, used, also in patient",
                 start_only_kept       = "Start only, kept",
                 shared_kept           = "Shared, kept",
                 shared_dropped        = "Shared, dropped",
                 start_only_dropped    = "Start only, dropped",
                 patient_only_missed   = "Patient only, missed",
                 absent                = "Absent")
```

## The locked model

``` r
lock <- readRDS(file.path(DATA_DIR, "mofa_lock.rds"))

mofa_model <- lock$final_model
manifest   <- lock$manifest

# The views used here must be the views of the locked model
stopifnot(all(c(VIEW_TRAJ, VIEW_CNVRGNZ) %in% views_names(mofa_model)))

factors_matrix <- get_factors(mofa_model)[[1]]   # trajectories × factors
samples        <- rownames(factors_matrix)       # the order every panel follows
FACTOR_NAMES   <- colnames(factors_matrix)
N_FACT         <- length(FACTOR_NAMES)

# The bundle must contain the outputs of Step 6 of document 1 (current version)
needed_in_lock <- c("delta_w_traj", "delta_w_conv", "delta_w_base", "taxon_role")
missing_in_lock <- setdiff(needed_in_lock, names(lock))
if (length(missing_in_lock) > 0)
  stop(sprintf(paste0("The bundle mofa_lock.rds was written by an older version of ",
                      "document 1 and lacks: %s. Re-render 01_mofa_model.qmd ",
                      "(cached steps are reloaded: only Step 6 and the lock will run)."),
               paste(missing_in_lock, collapse = ", ")))

stopifnot(identical(samples, manifest$samples),
          all(vapply(lock[needed_in_lock], function(m) identical(rownames(m), samples), logical(1))))

stopifnot(setequal(names(role_cols), manifest$roles))      # roles as defined in document 1

cat(sprintf("Configuration: %s | %d factors | %d trajectories | created %s\n",
            names(manifest$configuration), N_FACT,
            length(samples), format(manifest$created, "%Y-%m-%d")))
```

    Configuration: hat-ref + hat-start | 5 factors | 32 trajectories | created 2026-12-18

## Name dictionaries

``` r
load(DICT_TAXA_FILE)
load(DICT_CHEM_FILE)
newNAMS          <- newNAMS        # taxon id -> species
CHEMnamsKEGGCMPD <- CHEMnamsKEGGCMPD   # KEGG id  -> compound

# Feature names are dGRNLR_<KEGG>_<taxon>. MOFA appends _<view> to features
# present in both views; this suffix is removed before parsing.
SUFFIX_RX  <- "_(hat_minus_start|ref_minus_start|hat_minus_ref)$"
feat_clean <- sub(SUFFIX_RX, "", unlist(features_names(mofa_model)))
kegg_all   <- unique(sub("^dGRNLR_([^_]+)_.*$", "\\1", feat_clean))
taxa_all   <- unique(sub("^dGRNLR_[^_]+_(.+)$", "\\1", feat_clean))

# Share of the model's ids that get a readable name (should be close to 1)
round(c(taxa_named = mean(taxa_all %in% names(newNAMS)),
        kegg_named = mean(kegg_all %in% names(CHEMnamsKEGGCMPD))), 3)
```

    taxa_named kegg_named 
         1.000      0.962 

## Metadata

Each trajectory is described by its **attractor** patient (age, sex,
BMI, tumour stage) and, with the prefix `hea_`, by its healthy origin.

``` r
metadata <- build_mofa_metadata_optimal_trajectories(
  indiStringPairs = samples,
  wirbel_csv_path = METADATA,
  attractor       = "pat",
  pred_err_table  = lock$best_per_hea,
  extra_cols      = NULL
)
```

    Direction: hea -> pat (attractor = pat)
    Pairs: 32   distinct origins: 32   distinct attractors: 9
    Prediction error range: 0.000872 -- 0.015743

    === Metadata summary ===
    Rows (pairs): 32   Columns: 15
    Attractor (pat) columns: age, age_category, gender, BMI

    CRC stage of the patient of each pair:

      i  ii iii  iv 
      2  20   5   5 

    Attractor reuse (trajectories landing on the same attractor):

     pat1  pat8 pat10  pat9  pat6 pat11 pat13 pat17 pat18 
        8     6     5     5     3     2     1     1     1 

    Prediction error summary:
         Min.   1st Qu.    Median      Mean   3rd Qu.      Max. 
    0.0008724 0.0030581 0.0046795 0.0052544 0.0069535 0.0157430 

    No NAs detected.

``` r
# Characteristics of the healthy origin of each trajectory
wb <- readr::read_csv(METADATA, col_types = readr::cols(.default = "c"),
                      show_col_types = FALSE, name_repair = "minimal")
names(wb)[1] <- "healthy_id"
wb_hea <- wb %>%
  filter(grepl("^hea", healthy_id)) %>%
  mutate(age = as.numeric(age), BMI = as.numeric(BMI)) %>%
  select(healthy_id, hea_age = age, hea_gender = gender, hea_BMI = BMI)

metadata <- left_join(metadata, wb_hea, by = "healthy_id")
stopifnot(identical(metadata$sample, samples))

kable(head(metadata[, c("sample", "attractor_id", "pred_err", "CRC_stage",
                        "age", "gender", "BMI", "hea_age", "hea_gender", "hea_BMI")]),
      digits = 4)
```

| sample | attractor_id | pred_err | CRC_stage | age | gender | BMI | hea_age | hea_gender | hea_BMI |
|:---|:---|---:|:---|---:|:---|---:|---:|:---|---:|
| hea29_pat8 | pat8 | 0.0009 | ii | 79 | male | 22.4 | 28 | male | 24.6 |
| hea31_pat8 | pat8 | 0.0011 | ii | 79 | male | 22.4 | 37 | male | 24.5 |
| hea4_pat8 | pat8 | 0.0022 | ii | 79 | male | 22.4 | 50 | female | 23.4 |
| hea14_pat1 | pat1 | 0.0022 | ii | 63 | female | 25.8 | 41 | male | 23.8 |
| hea10_pat13 | pat13 | 0.0024 | i | 56 | female | 30.0 | 57 | female | 22.2 |
| hea1_pat17 | pat17 | 0.0025 | i | 60 | female | 21.9 | 74 | male | 22.9 |

## Variance explained

Per factor and per view, in percent. A factor is reconstruction-driven
or residual-driven according to the ratio of the two view-specific R²
values (reconstruction contrast share \> 0.65 or \< 0.35, respectively);
mixed otherwise. Factors with less than 1 % variance explained in both
views are weak.

``` r
ve        <- get_variance_explained(mofa_model)
var_exp   <- ve$r2_per_factor[[1]][FACTOR_NAMES, , drop = FALSE]   # factors × views, %
total_var <- ve$r2_total[[1]]                                      # per view, %

classify_factor <- function(r2_row) {
  traj <- r2_row[[VIEW_TRAJ]]; conv <- r2_row[[VIEW_CNVRGNZ]]
  if (max(traj, conv) < WEAK_R2) return("weak")
  ratio <- traj / (traj + conv)
  if (ratio > 0.65) return("reconstruction_driven")
  if (ratio < 0.35) return("residual_driven")
  "mixed"
}
factor_classes      <- apply(var_exp, 1, classify_factor)
total_r2_per_factor <- rowSums(var_exp)

cat(sprintf("Total variance explained: reconstruction contrast %.1f %%, residual contrast %.1f %%\n",
            total_var[[VIEW_TRAJ]], total_var[[VIEW_CNVRGNZ]]))
```

    Total variance explained: reconstruction contrast 22.2 %, residual contrast 23.6 %

``` r
plot_variance_explained(mofa_model, x = "view", y = "factor") +
  scale_x_discrete(labels = VIEW_LABELS)
```

![](figures/github/6_2_factors_routes_mofa-variance-explained-1.png)

## Drivers

Each feature is one metabolite–bacterium combination; its weight says
how strongly, and in which direction, it follows a factor. Because the
compound features of one bacterium move together (C = S·w), the
bacterium is the natural unit of a driver.

``` r
weights_df <- get_weights(mofa_model, as.data.frame = TRUE) %>%
  as_tibble() %>%
  transmute(feature = sub(SUFFIX_RX, "", as.character(feature)),
            factor  = as.character(factor),
            view    = as.character(view),
            weight  = value) %>%
  mutate(kegg_id  = sub("^dGRNLR_([^_]+)_.*$", "\\1", feature),
         taxon_id = sub("^dGRNLR_[^_]+_(.+)$", "\\1", feature),
         compound = unname(CHEMnamsKEGGCMPD[kegg_id]),
         species  = unname(newNAMS[taxon_id]),
         label    = paste0(coalesce(species, taxon_id), " | ", coalesce(compound, kegg_id)))

# Parsing check: KEGG compound (C#####) or glycan (G#####) ids expected
stopifnot(all(grepl("^[CG][0-9]{5}$", weights_df$kegg_id)))

drivers <- weights_df %>%
  group_by(factor, view) %>%
  slice_max(abs(weight), n = N_TOP, with_ties = FALSE) %>%
  mutate(rank = row_number(), direction = ifelse(weight > 0, "+", "−")) %>%
  ungroup()

write.csv(drivers, paste0(CSV_PREFIX, "_drivers_features.csv"), row.names = FALSE)
```

``` r
drivers_bact <- drivers %>%
  group_by(factor, view, taxon_id) %>%
  summarise(species        = coalesce(first(species), first(taxon_id)),
            n_features     = n(),
            max_abs_weight = max(abs(weight)),
            best_rank      = min(rank),
            compounds      = paste(head(coalesce(compound, kegg_id), 6), collapse = "; "),
            .groups = "drop") %>%
  arrange(factor, view, best_rank)

write.csv(drivers_bact, paste0(CSV_PREFIX, "_drivers_bacteria.csv"), row.names = FALSE)

# Share of each factor's absolute weight (reconstruction contrast view) carried by its ten strongest bacteria
top10_share <- weights_df %>%
  filter(view == VIEW_TRAJ) %>%
  group_by(factor, taxon_id) %>%
  summarise(w = sum(abs(weight)), .groups = "drop") %>%
  group_by(factor) %>%
  summarise(n_bacteria  = n(),
            top10_share = 100 * sum(sort(w, decreasing = TRUE)[1:10]) / sum(w),
            .groups = "drop")
kable(top10_share, digits = 1, row.names = FALSE,
      caption = "Share (%) of each factor's absolute weight (reconstruction contrast view) carried by its ten strongest bacteria")
```

| factor  | n_bacteria | top10_share |
|:--------|-----------:|------------:|
| Factor1 |         76 |        92.0 |
| Factor2 |         76 |        84.2 |
| Factor3 |         76 |        83.2 |
| Factor4 |         76 |        82.3 |
| Factor5 |         76 |        89.8 |

Share (%) of each factor’s absolute weight (reconstruction contrast
view) carried by its ten strongest bacteria

### Bacterial representation among the strongest factor loadings

``` r
# Combined main-text table: variance explained and top N_TOP features.
# Run after the drivers-bacteria chunk; no new model fitting is required.
# n_features counts selected taxon--metabolite pairs, not all metabolites.
# max_abs_weight is the largest absolute MOFA loading for that taxon.

stopifnot(all(is.finite(drivers_bact$max_abs_weight)),
          all(drivers_bact$n_features > 0),
          !anyDuplicated(drivers_bact[c("factor", "view", "taxon_id")]))
counts <- drivers_bact %>%
  group_by(factor, view) %>%
  summarise(n = sum(n_features), .groups = "drop")
stopifnot(nrow(counts) == length(FACTOR_NAMES) * 2L,
          all(counts$n == N_TOP),
          setequal(counts$factor, FACTOR_NAMES),
          setequal(counts$view, c(VIEW_TRAJ, VIEW_CNVRGNZ)),
          !anyDuplicated(counts[c("factor", "view")]),
          all(is.finite(var_exp[FACTOR_NAMES, c(VIEW_TRAJ, VIEW_CNVRGNZ)])))

# Compact species labels (strain-level identifiers remain in the CSV).
# If different taxon IDs share a short name, keep their full strain labels.
driver_name <- function(x) {
  parts <- strsplit(gsub("_", " ", x), " +")[[1]]
  if (length(parts) < 2L) return(x)
  genus <- parts[1]
  if (parts[2] == "sp.") return(paste(genus, parts[2]))
  abbrev <- if (startsWith(genus, "[")) {
    paste0("[", substr(genus, 2, 2), ".]")
  } else paste0(substr(genus, 1, 1), ".")
  paste(abbrev, parts[2])
}

driver_table <- drivers_bact %>%
  mutate(display = vapply(species, driver_name, character(1)))
ambiguous <- driver_table %>%
  distinct(taxon_id, display) %>% count(display) %>%
  filter(n > 1L) %>% pull(display)
driver_table <- driver_table %>%
  mutate(display = ifelse(display %in% ambiguous,
                          gsub("_", " ", species), display)) %>%
  arrange(match(factor, FACTOR_NAMES),
          match(view, c(VIEW_TRAJ, VIEW_CNVRGNZ)),
          desc(n_features), desc(max_abs_weight), taxon_id)

# One row per factor; each cell lists taxon (n; maximum absolute loading).
driver_summary <- driver_table %>%
  mutate(entry = sprintf("%s (%d; %.3f)", display, n_features, max_abs_weight),
         View = ifelse(view == VIEW_TRAJ, "Reconstruction contrast view", "Residual contrast view")) %>%
  group_by(factor, View) %>%
  summarise(entries = paste(entry, collapse = ", "), .groups = "drop") %>%
  tidyr::pivot_wider(names_from = View, values_from = entries) %>%
  arrange(match(factor, FACTOR_NAMES)) %>%
  mutate(Factor = fshort(factor)) %>%
  select(Factor, `Reconstruction contrast view`, `Residual contrast view`) %>%
  mutate(Class = gsub("_", "-", unname(factor_classes[FACTOR_NAMES])),
         `Reconstruction contrast R2 (%)` = round(var_exp[FACTOR_NAMES, VIEW_TRAJ], 1),
         `Residual contrast R2 (%)` = round(var_exp[FACTOR_NAMES, VIEW_CNVRGNZ], 1)) %>%
  select(Factor, Class, `Reconstruction contrast R2 (%)`, `Reconstruction contrast view`,
         `Residual contrast R2 (%)`, `Residual contrast view`)
write.csv(driver_summary, paste0(CSV_PREFIX, "_mofa_factor_summary.csv"), row.names = FALSE)
knitr::kable(driver_summary, row.names = FALSE,
  caption = sprintf("Variance explained and bacterial representation among the %d strongest absolute loadings per factor and view. Values in parentheses: number of selected pairs; maximum absolute loading.", N_TOP))
```

| Factor | Class | Reconstruction contrast R2 (%) | Reconstruction contrast view | Residual contrast R2 (%) | Residual contrast view |
|:---|:---|---:|:---|---:|:---|
| F1 | mixed | 10.2 | M. gnavus (55; 1.440) | 14.3 | S. salivarius (22; 0.872), \[C.\] nexile (21; 1.661), B. cellulosilyticus (8; 0.770), \[C.\] clostridioforme (3; 0.734), L. helveticus (1; 0.669) |
| F2 | reconstruction-driven | 6.5 | B. eggerthii (55; 1.834) | 1.2 | S. gordonii (23; 0.413), Oscillibacter sp. (16; 0.288), P. dorei (14; 0.301), F. sanfranciscensis (1; 0.298), \[C.\] nexile (1; 0.267) |
| F3 | mixed | 2.0 | B. eggerthii (37; 1.055), A. rectalis (18; 0.788) | 3.7 | P. dorei (55; 1.581) |
| F4 | mixed | 1.6 | A. rectalis (55; 1.336) | 2.6 | P. dorei (55; 1.410) |
| F5 | mixed | 2.1 | P. merdae (28; 2.160), M. gnavus (23; 1.312), B. ovatus (4; 1.195) | 1.8 | \[C.\] nexile (14; 1.499), F. vincentii (13; 1.924), \[C.\] clostridioforme (9; 0.938), P. merdae (6; 0.750), G. morbillorum (4; 0.877), H. hathewayi (4; 0.757), T. ramosa (3; 0.952), F. necrophorum (2; 1.017) |

Variance explained and bacterial representation among the 55 strongest
absolute loadings per factor and view. Values in parentheses: number of
selected pairs; maximum absolute loading.

``` r
# Compact LaTeX table; booktabs required.
driver_tex_escape <- function(x) {
  gsub("([_&%#$])", "\\\\\\1", x)
}
driver_cells <- function(d) {
  labels <- vapply(d$display, function(x) {
    if (endsWith(x, " sp.")) {
      paste0("\\textit{", driver_tex_escape(sub(" sp\\.$", "", x)), "} sp.")
    } else sprintf("\\textit{%s}", driver_tex_escape(x))
  }, character(1))
  paste(sprintf("%s (%d; %.3f)", labels, d$n_features, d$max_abs_weight), collapse = ", ")
}
driver_rows <- unlist(lapply(seq_along(FACTOR_NAMES), function(k) {
  fc <- FACTOR_NAMES[k]
  tr <- filter(driver_table, factor == fc, view == VIEW_TRAJ)
  co <- filter(driver_table, factor == fc, view == VIEW_CNVRGNZ)
  row <- paste0(paste(c(fshort(fc), gsub("_", "-", factor_classes[[fc]]), sprintf("%.1f", var_exp[fc, VIEW_TRAJ]), driver_cells(tr), sprintf("%.1f", var_exp[fc, VIEW_CNVRGNZ]), driver_cells(co)), collapse = " & "), " \\\\")
  if (k < length(FACTOR_NAMES)) c(row, "\\addlinespace") else row
}), use.names = FALSE)
tex_driver_table <- c(
  "\\begin{table}[htbp]",
  "\\centering",
  "\\small",
  "\\setlength{\\tabcolsep}{3pt}",
  sub("N_TOP_PLACEHOLDER", as.character(N_TOP), "\\caption{\\textbf{Variance explained and bacterial representation among the strongest MOFA loadings.} For each factor and view, $R^2$ is the percentage of variance explained and the listed taxa represent the N_TOP_PLACEHOLDER taxon--metabolite pairs with the largest absolute loadings. Values in parentheses indicate the number of selected pairs and their maximum absolute loading ($n; |\\lambda|_{\\max}$), respectively. Taxa are ordered by decreasing $n$, with ties resolved by decreasing maximum absolute loading. Factors are classified (Methods) using $s_k=R^2_{k,\\mathrm{rec}}/(R^2_{k,\\mathrm{rec}}+R^2_{k,\\mathrm{res}})$: reconstruction-driven if $s_k>0.65$, residual-driven if $s_k<0.35$, and mixed otherwise; factors with less than 1\\% variance explained in both views are classified as weak.}", fixed = TRUE),
  "\\label{tab:mofa-factor-summary}",
  "\\begin{tabular}{@{}l p{0.13\\linewidth} r p{0.25\\linewidth} r p{0.37\\linewidth}@{}}",
  "\\toprule",
  " & & \\multicolumn{2}{c}{Reconstruction contrast view} & \\multicolumn{2}{c}{Residual contrast view} \\\\",
  "\\cmidrule(lr){3-4}\\cmidrule(lr){5-6}",
  "Factor & Class & $R^2$ (\\%) & Taxa ($n; |\\lambda|_{\\max}$) & $R^2$ (\\%) & Taxa ($n; |\\lambda|_{\\max}$) \\\\",
  "\\midrule",
  driver_rows,
  "\\bottomrule", "\\end{tabular}", "\\end{table}"
)
writeLines(tex_driver_table, paste0(TEX_PREFIX, "_table_mofa_factor_summary.tex"))
# Stable filename for the manuscript: \input{mofa_factor_summary.tex}.
# The copy named after the number of routes (above) is kept for both versions.
if (HC_K == 7L) {
  writeLines(tex_driver_table, file.path(TEX_DIR, "mofa_factor_summary.tex"))
}
cat(tex_driver_table, sep = "\n")
```

    \begin{table}[htbp]
    \centering
    \small
    \setlength{\tabcolsep}{3pt}
    \caption{\textbf{Variance explained and bacterial representation among the strongest MOFA loadings.} For each factor and view, $R^2$ is the percentage of variance explained and the listed taxa represent the 55 taxon--metabolite pairs with the largest absolute loadings. Values in parentheses indicate the number of selected pairs and their maximum absolute loading ($n; |\lambda|_{\max}$), respectively. Taxa are ordered by decreasing $n$, with ties resolved by decreasing maximum absolute loading. Factors are classified (Methods) using $s_k=R^2_{k,\mathrm{rec}}/(R^2_{k,\mathrm{rec}}+R^2_{k,\mathrm{res}})$: reconstruction-driven if $s_k>0.65$, residual-driven if $s_k<0.35$, and mixed otherwise; factors with less than 1\% variance explained in both views are classified as weak.}
    \label{tab:mofa-factor-summary}
    \begin{tabular}{@{}l p{0.13\linewidth} r p{0.25\linewidth} r p{0.37\linewidth}@{}}
    \toprule
     & & \multicolumn{2}{c}{Reconstruction contrast view} & \multicolumn{2}{c}{Residual contrast view} \\
    \cmidrule(lr){3-4}\cmidrule(lr){5-6}
    Factor & Class & $R^2$ (\%) & Taxa ($n; |\lambda|_{\max}$) & $R^2$ (\%) & Taxa ($n; |\lambda|_{\max}$) \\
    \midrule
    F1 & mixed & 10.2 & \textit{M. gnavus} (55; 1.440) & 14.3 & \textit{S. salivarius} (22; 0.872), \textit{[C.] nexile} (21; 1.661), \textit{B. cellulosilyticus} (8; 0.770), \textit{[C.] clostridioforme} (3; 0.734), \textit{L. helveticus} (1; 0.669) \\
    \addlinespace
    F2 & reconstruction-driven & 6.5 & \textit{B. eggerthii} (55; 1.834) & 1.2 & \textit{S. gordonii} (23; 0.413), \textit{Oscillibacter} sp. (16; 0.288), \textit{P. dorei} (14; 0.301), \textit{F. sanfranciscensis} (1; 0.298), \textit{[C.] nexile} (1; 0.267) \\
    \addlinespace
    F3 & mixed & 2.0 & \textit{B. eggerthii} (37; 1.055), \textit{A. rectalis} (18; 0.788) & 3.7 & \textit{P. dorei} (55; 1.581) \\
    \addlinespace
    F4 & mixed & 1.6 & \textit{A. rectalis} (55; 1.336) & 2.6 & \textit{P. dorei} (55; 1.410) \\
    \addlinespace
    F5 & mixed & 2.1 & \textit{P. merdae} (28; 2.160), \textit{M. gnavus} (23; 1.312), \textit{B. ovatus} (4; 1.195) & 1.8 & \textit{[C.] nexile} (14; 1.499), \textit{F. vincentii} (13; 1.924), \textit{[C.] clostridioforme} (9; 0.938), \textit{P. merdae} (6; 0.750), \textit{G. morbillorum} (4; 0.877), \textit{H. hathewayi} (4; 0.757), \textit{T. ramosa} (3; 0.952), \textit{F. necrophorum} (2; 1.017) \\
    \bottomrule
    \end{tabular}
    \end{table}

### Loading plots

One figure per factor. Each figure shows, side by side for the two
views, the taxon–metabolite pairs among the `N_PLOT` largest absolute
loadings of that factor in either view; bars faded in one view are pairs
selected in the other view. Taxon names follow the nomenclature
convention: genus, species and subspecies in italics; “sp.”, “subsp.”,
“bacterium”, brackets of reclassified genera (e.g. \[*Clostridium*\])
and strain designations upright.

The same plotting function is drawn with two graphical settings:

- **GitHub** (chunk `loadings-plot`): screen size, full genus names,
  with title; embedded in this document (and in the `.md` for GitHub,
  under `figures/github/`).
- **Overleaf** (chunk `loadings-overleaf`): eLife page width (180 mm),
  fonts at their printed size (≈7 pt), abbreviated genus names, no title
  (the caption is in LaTeX); written to `figures/overleaf/` as
  `mofa_loadings_F<k>.pdf` and `.png`, with a LaTeX snippet of figure
  supplements in `results/tex/`.

``` r
# ── Labels: italic taxon names, upright strain designations ─────────────────
# Splits "Genus_species_STRAIN" into pieces in italics (genus, species,
# subspecies) and upright pieces ("sp.", "subsp.", "bacterium", strain
# designations, brackets of reclassified genera such as [Clostridium]).
taxon_segments <- function(x, abbreviate_genus = FALSE) {
  tok <- strsplit(trimws(gsub("_", " ", x)), " +")[[1]]
  txt <- character(0); it <- logical(0)
  add <- function(t, i) { txt <<- c(txt, t); it <<- c(it, i) }
  if (length(tok) == 0) return(list(text = x, italic = FALSE))
  if (tok[1] %in% c("Candidatus", "Ca.")) {            # Candidatus italic, name upright
    add(paste0(tok[1], " "), TRUE)
    add(paste(tok[-1], collapse = " "), FALSE)
    return(list(text = txt, italic = it))
  }
  genus    <- tok[1]
  rest     <- tok[-1]
  has_epi  <- length(rest) > 0 && grepl("^[a-z][a-z-]+$", rest[1]) &&
              !rest[1] %in% c("sp", "spp", "bacterium", "str", "strain")
  bracket  <- grepl("^\\[.+\\]$", genus)
  g        <- gsub("^\\[|\\]$", "", genus)
  if (abbreviate_genus && has_epi) g <- paste0(substr(g, 1, 1), ".")
  if (bracket) { add("[", FALSE); add(g, TRUE); add("]", FALSE) } else add(g, TRUE)
  if (has_epi) {
    add(" ", FALSE); add(rest[1], TRUE); rest <- rest[-1]
    if (length(rest) >= 2 && rest[1] %in% c("subsp.", "subsp")) {
      add(" subsp. ", FALSE); add(rest[2], TRUE); rest <- rest[-(1:2)]
    }
  }
  if (length(rest)) add(paste0(" ", paste(rest, collapse = " ")), FALSE)   # sp., strain: upright
  list(text = txt, italic = it)
}

# One plotmath call: taxon (mixed italic/upright) + " | " + compound (upright)
feature_label_call <- function(species, compound, abbreviate_genus = FALSE, max_chars = 40) {
  s <- taxon_segments(species, abbreviate_genus)
  comp <- if (nchar(compound) > max_chars) paste0(substr(compound, 1, max_chars - 1), "\u2026") else compound
  parts <- c(Map(function(t, i) if (i) call("italic", t) else t, s$text, s$italic),
             list(paste0("  |  ", comp)))
  Reduce(function(a, b) call("*", a, b), unname(parts))
}

# Plain-text version of the same label (CSV, checks)
feature_label_text <- function(species, compound, abbreviate_genus = FALSE, max_chars = 40) {
  s <- taxon_segments(species, abbreviate_genus)
  comp <- if (nchar(compound) > max_chars) paste0(substr(compound, 1, max_chars - 1), "\u2026") else compound
  paste0(paste(s$text, collapse = ""), "  |  ", comp)
}

# ── Two graphical settings: journal page (Overleaf) and screen (GitHub) ─────
LOADING_STYLE <- list(
  overleaf = list(base_size = 7, label_size = 6.8, abbreviate_genus = TRUE,  max_chars = 38,
                  bar_width = 0.55, title = FALSE, subtitle = FALSE,
                  width_mm = 180, row_mm = 4.2, extra_mm = 24),
  github   = list(base_size = 11, label_size = 10, abbreviate_genus = FALSE, max_chars = 45,
                  bar_width = 0.55, title = TRUE,  subtitle = TRUE,
                  width_in = 13, row_in = 0.3, extra_in = 2.2, dpi = 110)
)

plot_loadings_factor <- function(fc, style, n = N_PLOT) {
  top <- drivers %>% filter(factor == fc, rank <= n)          # top n in each view
  top_feats <- unique(top$feature)

  strip_lab <- setNames(c(
    sprintf('atop(bold("Reconstruction contrast") ~ (hat(C) - C[start]), R^2 == "%.1f %%")', var_exp[fc, VIEW_TRAJ]),
    sprintf('atop(bold("Residual contrast") ~ (hat(C) - C[ref]), R^2 == "%.1f %%")', var_exp[fc, VIEW_CNVRGNZ])),
    c(VIEW_TRAJ, VIEW_CNVRGNZ))

  d <- tidyr::expand_grid(feature = top_feats, view = c(VIEW_TRAJ, VIEW_CNVRGNZ)) %>%
    left_join(weights_df %>% filter(factor == fc) %>% select(feature, view, weight),
              by = c("feature", "view")) %>%
    mutate(is_top = paste(feature, view) %in% paste(top$feature, top$view))

  # Row order, from bottom to top:
  #   1. top reconstruction-contrast features with a negative loading there
  #   2. features top only in the residual contrast view, ordered by that loading
  #   3. top reconstruction-contrast features with a positive loading there
  w_wide <- d %>%
    mutate(view = ifelse(view == VIEW_TRAJ, "rec", "res")) %>%
    tidyr::pivot_wider(names_from = view, values_from = c(weight, is_top))
  ord <- w_wide %>%
    mutate(block = case_when(is_top_rec & coalesce(weight_rec, 0) < 0 ~ 1L,
                             !is_top_rec                              ~ 2L,
                             TRUE                                     ~ 3L),
           key   = ifelse(block == 2L, coalesce(weight_res, 0), coalesce(weight_rec, 0))) %>%
    arrange(block, key) %>%
    pull(feature)

  lab_info <- weights_df %>% distinct(feature, taxon_id, kegg_id, species, compound) %>%
    filter(feature %in% ord)
  lab_info <- lab_info[match(ord, lab_info$feature), ]
  labs_y <- as.expression(Map(feature_label_call,
                              coalesce(lab_info$species, lab_info$taxon_id),
                              coalesce(lab_info$compound, lab_info$kegg_id),
                              style$abbreviate_genus, style$max_chars))
  names(labs_y) <- ord

  d <- d %>% mutate(feature = factor(feature, levels = ord),
                    view    = factor(strip_lab[view], levels = strip_lab))

  p <- ggplot(d, aes(weight, feature)) +
    geom_vline(xintercept = 0, colour = "grey60", linewidth = 0.3) +
    geom_col(aes(fill = weight > 0, alpha = is_top), width = style$bar_width, na.rm = TRUE) +
    geom_point(data = filter(d, is.na(weight)), aes(x = 0), shape = 4,
               size = style$base_size / 5, colour = "grey40") +
    facet_grid(. ~ view, labeller = label_parsed) +
    scale_y_discrete(labels = function(b) labs_y[b]) +
    scale_fill_manual(values = c(`TRUE` = "#B2182B", `FALSE` = "#2166AC"), guide = "none") +
    scale_alpha_manual(values = c(`TRUE` = 1, `FALSE` = 0.35), breaks = c(TRUE, FALSE),
                       labels = c(`TRUE` = sprintf("Among the %d largest |loadings| in this view", n),
                                  `FALSE` = "Outside them in this view"),
                       name = NULL) +
    guides(alpha = guide_legend(override.aes = list(fill = "grey35"))) +
    labs(x = "Loading (views scaled to unit variance)", y = NULL) +
    theme_bw(base_size = style$base_size) +
    theme(legend.position = "bottom",
          legend.margin = margin(0, 0, 0, 0),
          legend.key.size = unit(style$base_size * 0.45, "mm"),
          axis.text.y = element_text(size = style$label_size, colour = "black"),
          axis.text.x = element_text(size = style$base_size, colour = "black"),
          strip.text = element_text(size = style$base_size + 0.5),
          strip.background = element_rect(fill = "grey95", colour = "grey60"),
          panel.grid.major.y = element_blank(),
          panel.grid.minor = element_blank(),
          plot.margin = margin(2, 4, 2, 2))
  if (style$title)
    p <- p + labs(title = sprintf("%s (%s)", sub("^Factor", "Factor ", fc), gsub("_", "-", factor_classes[[fc]])))
  if (style$subtitle)
    p <- p + labs(subtitle = "\u00d7 = pair not among the 10,000 retained in that view")
  attr(p, "n_rows") <- length(ord)
  p
}

# One figure per factor, both settings
loading_plots_github   <- setNames(lapply(FACTOR_NAMES, plot_loadings_factor,
                                          style = LOADING_STYLE$github),   FACTOR_NAMES)
loading_plots_overleaf <- setNames(lapply(FACTOR_NAMES, plot_loadings_factor,
                                          style = LOADING_STYLE$overleaf), FACTOR_NAMES)

# GitHub: one height for all figures (the tallest), so the chunk below can set it
GH <- LOADING_STYLE$github
GH_FIG_HEIGHT <- GH$extra_in + GH$row_in * max(sapply(loading_plots_github, attr, "n_rows"))
```

#### For GitHub

``` r
for (p in loading_plots_github) print(p)
```

![](figures/github/6_2_factors_routes_mofa-loadings-plot-1.png)

![](figures/github/6_2_factors_routes_mofa-loadings-plot-2.png)

![](figures/github/6_2_factors_routes_mofa-loadings-plot-3.png)

![](figures/github/6_2_factors_routes_mofa-loadings-plot-4.png)

![](figures/github/6_2_factors_routes_mofa-loadings-plot-5.png)

#### For Overleaf (supplementary figures)

``` r
OL <- LOADING_STYLE$overleaf
pdf_device <- if (capabilities("cairo")) cairo_pdf else "pdf"   # cairo embeds fonts and Greek letters

overleaf_files <- bind_rows(lapply(FACTOR_NAMES, function(fc) {
  p      <- loading_plots_overleaf[[fc]]
  h_mm   <- min(OL$extra_mm + OL$row_mm * attr(p, "n_rows"), FIG_H_MM)
  stem   <- file.path(FIG_OVERLEAF_DIR, sprintf("mofa_loadings_%s", fshort(fc)))
  ggsave(paste0(stem, ".pdf"), p, width = OL$width_mm, height = h_mm, units = "mm",
         device = pdf_device)
  ggsave(paste0(stem, ".png"), p, width = OL$width_mm, height = h_mm, units = "mm",
         dpi = 300, bg = "white")
  data.frame(factor = fc, pairs_shown = attr(p, "n_rows"),
             width_mm = OL$width_mm, height_mm = round(h_mm, 1),
             pdf = basename(paste0(stem, ".pdf")), png = basename(paste0(stem, ".png")))
}))
kable(overleaf_files, row.names = FALSE,
      caption = sprintf("Files written to %s", FIG_OVERLEAF_DIR))
```

| factor | pairs_shown | width_mm | height_mm | pdf | png |
|:---|---:|---:|---:|:---|:---|
| Factor1 | 30 | 180 | 150 | mofa_loadings_F1.pdf | mofa_loadings_F1.png |
| Factor2 | 30 | 180 | 150 | mofa_loadings_F2.pdf | mofa_loadings_F2.png |
| Factor3 | 30 | 180 | 150 | mofa_loadings_F3.pdf | mofa_loadings_F3.png |
| Factor4 | 30 | 180 | 150 | mofa_loadings_F4.pdf | mofa_loadings_F4.png |
| Factor5 | 30 | 180 | 150 | mofa_loadings_F5.pdf | mofa_loadings_F5.png |

Files written to
C:/deconvolve_FULLvignette-main/docs/ResultsCRC/6_Latent_factors_capture_coordinated_microbial_metabolic_trajectory_patterns/figures/overleaf

``` r
# LaTeX: one figure supplement per factor, to \input inside the figure environment
# of the main figure (eLife template, \figsupp as in fig:mofadiabloViewtrajRR).
figsupp_tex <- unlist(lapply(FACTOR_NAMES, function(fc) {
  k <- sub("^Factor", "", fc)
  short <- sprintf("\\textbf{Loadings of factor~%s in the two views.}", k)
  long  <- paste0(short,
    sprintf(" Taxon--metabolite pairs among the %d largest absolute loadings of factor~%s ", N_PLOT, k),
    "in either view, shown in both views (left: reconstruction contrast, $\\hat{C}-C_{\\mathrm{start}}$; ",
    "right: residual contrast, $\\hat{C}-C_{\\mathrm{ref}}$). ",
    "Faded bars: pairs selected in the other view only; $\\times$: pair not retained in that view. ",
    "Red, positive loading; blue, negative loading. $R^2$: variance explained by the factor in each view.")
  sprintf("\\figsupp[%s]{%s}{\\includegraphics[width=\\linewidth]{mofa_loadings_%s.pdf}}\\label{figsupp:mofa-loadings-%s}",
          short, long, fshort(fc), fshort(fc))
}))
writeLines(figsupp_tex, file.path(TEX_DIR, "mofa_loadings_figsupp.tex"))
cat(figsupp_tex, sep = "\n")
```

    \figsupp[\textbf{Loadings of factor~1 in the two views.}]{\textbf{Loadings of factor~1 in the two views.} Taxon--metabolite pairs among the 15 largest absolute loadings of factor~1 in either view, shown in both views (left: reconstruction contrast, $\hat{C}-C_{\mathrm{start}}$; right: residual contrast, $\hat{C}-C_{\mathrm{ref}}$). Faded bars: pairs selected in the other view only; $\times$: pair not retained in that view. Red, positive loading; blue, negative loading. $R^2$: variance explained by the factor in each view.}{\includegraphics[width=\linewidth]{mofa_loadings_F1.pdf}}\label{figsupp:mofa-loadings-F1}
    \figsupp[\textbf{Loadings of factor~2 in the two views.}]{\textbf{Loadings of factor~2 in the two views.} Taxon--metabolite pairs among the 15 largest absolute loadings of factor~2 in either view, shown in both views (left: reconstruction contrast, $\hat{C}-C_{\mathrm{start}}$; right: residual contrast, $\hat{C}-C_{\mathrm{ref}}$). Faded bars: pairs selected in the other view only; $\times$: pair not retained in that view. Red, positive loading; blue, negative loading. $R^2$: variance explained by the factor in each view.}{\includegraphics[width=\linewidth]{mofa_loadings_F2.pdf}}\label{figsupp:mofa-loadings-F2}
    \figsupp[\textbf{Loadings of factor~3 in the two views.}]{\textbf{Loadings of factor~3 in the two views.} Taxon--metabolite pairs among the 15 largest absolute loadings of factor~3 in either view, shown in both views (left: reconstruction contrast, $\hat{C}-C_{\mathrm{start}}$; right: residual contrast, $\hat{C}-C_{\mathrm{ref}}$). Faded bars: pairs selected in the other view only; $\times$: pair not retained in that view. Red, positive loading; blue, negative loading. $R^2$: variance explained by the factor in each view.}{\includegraphics[width=\linewidth]{mofa_loadings_F3.pdf}}\label{figsupp:mofa-loadings-F3}
    \figsupp[\textbf{Loadings of factor~4 in the two views.}]{\textbf{Loadings of factor~4 in the two views.} Taxon--metabolite pairs among the 15 largest absolute loadings of factor~4 in either view, shown in both views (left: reconstruction contrast, $\hat{C}-C_{\mathrm{start}}$; right: residual contrast, $\hat{C}-C_{\mathrm{ref}}$). Faded bars: pairs selected in the other view only; $\times$: pair not retained in that view. Red, positive loading; blue, negative loading. $R^2$: variance explained by the factor in each view.}{\includegraphics[width=\linewidth]{mofa_loadings_F4.pdf}}\label{figsupp:mofa-loadings-F4}
    \figsupp[\textbf{Loadings of factor~5 in the two views.}]{\textbf{Loadings of factor~5 in the two views.} Taxon--metabolite pairs among the 15 largest absolute loadings of factor~5 in either view, shown in both views (left: reconstruction contrast, $\hat{C}-C_{\mathrm{start}}$; right: residual contrast, $\hat{C}-C_{\mathrm{ref}}$). Faded bars: pairs selected in the other view only; $\times$: pair not retained in that view. Red, positive loading; blue, negative loading. $R^2$: variance explained by the factor in each view.}{\includegraphics[width=\linewidth]{mofa_loadings_F5.pdf}}\label{figsupp:mofa-loadings-F5}

## Routes

Trajectories are clustered on their factor scores (Ward linkage on
correlation distance). The manuscript reports seven routes
(`HC_K <- 7`); six routes give the highest average silhouette and are
reported in the appendix (this document rendered with `HC_K <- 6`).

``` r
d_corr      <- as.dist(1 - cor(t(factors_matrix), method = "pearson"))
hc_final    <- hclust(d_corr, method = "ward.D2")
hc_clusters <- cutree(hc_final, k = HC_K)          # named by trajectory

# Routes are assigned by trajectory name, never by position
metadata$route <- factor(paste0("Route_", hc_clusters[metadata$sample]),
                         levels = paste0("Route_", seq_len(HC_K)))

kable(table(Route = metadata$route, Attractor = metadata$attractor_id),
      caption = "Trajectories per route and attractor")
```

|         | pat1 | pat10 | pat11 | pat13 | pat17 | pat18 | pat6 | pat8 | pat9 |
|:--------|-----:|------:|------:|------:|------:|------:|-----:|-----:|-----:|
| Route_1 |    0 |     0 |     2 |     0 |     0 |     0 |    0 |    2 |    2 |
| Route_2 |    0 |     0 |     0 |     0 |     0 |     0 |    0 |    1 |    0 |
| Route_3 |    0 |     5 |     0 |     1 |     0 |     1 |    0 |    1 |    2 |
| Route_4 |    8 |     0 |     0 |     0 |     1 |     0 |    0 |    0 |    0 |
| Route_5 |    0 |     0 |     0 |     0 |     0 |     0 |    0 |    2 |    0 |
| Route_6 |    0 |     0 |     0 |     0 |     0 |     0 |    3 |    0 |    0 |
| Route_7 |    0 |     0 |     0 |     0 |     0 |     0 |    0 |    0 |    1 |

Trajectories per route and attractor

``` r
scores_out <- data.frame(sample = samples, factors_matrix) %>%
  left_join(metadata, by = "sample")
write.csv(scores_out, paste0(CSV_PREFIX, "_factor_scores.csv"), row.names = FALSE)

# Metadata in the row order of every panel
meta_aligned <- metadata[match(samples, metadata$sample), ]
stopifnot(identical(meta_aligned$sample, samples))

# Route colours. Routes are nested in the dendrogram, so each route of the
# current cut is a union of routes of the previous cut (HC_K_PREVIOUS). Each
# route keeps the colour of the previous route it shares most trajectories
# with, so routes that did not change keep their colour across versions.
ROUTE_PALETTE <- c("#E41A1C", "#377EB8", "gold3", "#4DAF4A", "#6666CC", "magenta", "brown")
HC_K_PREVIOUS <- 7

routes_prev <- cutree(hc_final, k = HC_K_PREVIOUS)
routes_now  <- cutree(hc_final, k = HC_K)
carry <- table(now = routes_now, previous = routes_prev[names(routes_now)])
colour_from <- apply(carry, 1, function(r) as.integer(names(r)[which.max(r)]))
route_cols  <- setNames(ROUTE_PALETTE[colour_from], paste0("Route_", seq_len(HC_K)))
stopifnot(!anyDuplicated(route_cols))
```

### Factor space (UMAP)

For visualization only (panel B of the driver figures).

``` r
umap_config <- umap.defaults
umap_config$n_neighbors  <- min(10, length(samples) - 1)
umap_config$random_state <- 42
umap_res <- umap(factors_matrix, config = umap_config)

umap_df <- data.frame(sample = samples,
                      UMAP1  = umap_res$layout[samples, 1],
                      UMAP2  = umap_res$layout[samples, 2]) %>%
  left_join(metadata, by = "sample")

ggplot(umap_df, aes(UMAP1, UMAP2, colour = route, shape = CRC_stage)) +
  geom_point(size = 2) +
  geom_text_repel(aes(label = sample), size = 2.5, max.overlaps = 20, show.legend = FALSE) +
  scale_colour_manual(values = route_cols) +
  labs(colour = "Route", shape = "Attractor stage") +
  theme_classic(base_size = 9)
```

![](figures/github/6_2_factors_routes_mofa-umap-1.png)

### Choice of the number of routes

``` r
library(cluster)
k_range <- 2:10
k_check <- data.frame(
  k               = k_range,
  mean_silhouette = sapply(k_range, function(k)
                      mean(silhouette(cutree(hc_final, k), d_corr)[, "sil_width"])),
  smallest_route  = sapply(k_range, function(k) min(table(cutree(hc_final, k)))),
  single_routes   = sapply(k_range, function(k) sum(table(cutree(hc_final, k)) == 1)),
  merge_height    = rev(hc_final$height)[k_range - 1]
)
kable(k_check, digits = 3, row.names = FALSE,
      caption = "Number of routes: average silhouette, smallest route and dendrogram merge heights")
```

|   k | mean_silhouette | smallest_route | single_routes | merge_height |
|----:|----------------:|---------------:|--------------:|-------------:|
|   2 |           0.547 |             11 |             0 |        4.220 |
|   3 |           0.630 |              3 |             0 |        2.667 |
|   4 |           0.650 |              3 |             0 |        2.265 |
|   5 |           0.720 |              2 |             0 |        1.590 |
|   6 |           0.735 |              2 |             0 |        1.064 |
|   7 |           0.710 |              1 |             2 |        0.574 |
|   8 |           0.663 |              1 |             3 |        0.539 |
|   9 |           0.619 |              1 |             3 |        0.310 |
|  10 |           0.661 |              1 |             3 |        0.299 |

Number of routes: average silhouette, smallest route and dendrogram
merge heights

## Discriminant analysis of routes

Three-block sparse multiblock discriminant analysis (DIABLO,
`mixOmics::block.splsda()`) uses reconstruction routes as the outcome,
with reconstruction contrast, residual contrast and clinical/individual
metadata blocks. Routes containing only one reconstruction are excluded.
The analysis is descriptive and provides panel C of the driver figures.

``` r
LOAD_NCOMP  <- 2          # components per model
LOAD_KEEPX  <- 20         # features selected per view and component
MIN_GROUP_N <- 2          # groups with fewer trajectories are removed

views_scaled <- lock$views_scaled                     # features × trajectories, per view

# Readable, unique feature names: "B. ovatus | S-Adenosyl-L-methionine"
lab_map  <- weights_df %>% distinct(feature, species, compound, taxon_id, kegg_id)
readable <- function(f) {
  i <- match(f, lab_map$feature)
  paste0(short_name(coalesce(lab_map$species[i], lab_map$taxon_id[i])), " | ",
         trunc_lab(coalesce(lab_map$compound[i], lab_map$kegg_id[i]), 30))
}

# Blocks: trajectories × features, one per view. The block keys stay
# "trajectory" and "convergence" because document 03 reads them in strip_df;
# BLOCK_LABELS gives their display names in tables and CSV files.
BLOCK_LABELS <- c(trajectory  = "Reconstruction contrast",
                  convergence = "Residual contrast",
                  clinical    = "Clinical")
X_all <- list(trajectory  = t(views_scaled[[VIEW_TRAJ]])[samples, ],
              convergence = t(views_scaled[[VIEW_CNVRGNZ]])[samples, ])
X_all <- lapply(X_all, function(m) { colnames(m) <- make.unique(readable(colnames(m))); m })
```

``` r
KEEP_CLIN     <- 10   # clinical variables selected per component (at most)

# Clinical block: trajectories × variables
clin <- data.frame(
  `Attractor stage`  = meta_aligned$stage_num,
  `Attractor age`    = meta_aligned$age,
  `Attractor male`   = as.integer(meta_aligned$gender == "male"),
  `Attractor BMI`    = meta_aligned$BMI,
  `Healthy age`      = meta_aligned$hea_age,
  `Healthy male`     = as.integer(meta_aligned$hea_gender == "male"),
  `Healthy BMI`      = meta_aligned$hea_BMI,
  `Approximation error` = meta_aligned$pred_err,
  check.names = FALSE
)
attr_dummies <- model.matrix(~ 0 + attractor_id, data = meta_aligned)
colnames(attr_dummies) <- sub("^attractor_id", "Attractor ", colnames(attr_dummies))
X_clin <- cbind(as.matrix(clin), attr_dummies)
rownames(X_clin) <- samples
stopifnot(!anyNA(X_clin))

# Outcome: routes, without single-trajectory routes
y_all <- factor(meta_aligned$route)
n_rt  <- table(y_all)
keep3 <- y_all %in% names(n_rt)[n_rt >= MIN_GROUP_N]
y3    <- droplevels(y_all[keep3])

X3 <- list(trajectory  = X_all$trajectory[keep3, , drop = FALSE],
           convergence = X_all$convergence[keep3, , drop = FALSE],
           clinical    = X_clin[keep3, , drop = FALSE])
X3 <- lapply(X3, function(m) m[, apply(m, 2, sd) > 0, drop = FALSE])   # drop constant columns

design3 <- matrix(0.1, 3, 3, dimnames = list(names(X3), names(X3))); diag(design3) <- 0
fit3 <- block.splsda(X3, y3, ncomp = LOAD_NCOMP, design = design3, max.iter = 1000,
                     keepX = list(trajectory  = rep(LOAD_KEEPX, LOAD_NCOMP),
                                  convergence = rep(LOAD_KEEPX, LOAD_NCOMP),
                                  clinical    = rep(min(KEEP_CLIN, ncol(X3$clinical)), LOAD_NCOMP)))

# Selected variables, loadings and the route in which each is highest
diablo3_tab <- bind_rows(lapply(names(X3), function(block) bind_rows(lapply(seq_len(LOAD_NCOMP), function(comp) {
  sv  <- selectVar(fit3, comp = comp)[[block]]$value
  Xb  <- X3[[block]][, rownames(sv), drop = FALSE]
  fun <- if (block == "clinical") mean else median
  smr <- apply(Xb, 2, function(x) tapply(x, y3, fun))
  smr <- matrix(smr, nrow = nlevels(y3), dimnames = list(levels(y3), colnames(Xb)))
  data.frame(block = block, component = comp, feature = rownames(sv),
             loading = sv$value.var, top_group = rownames(smr)[apply(smr, 2, which.max)])
}))))
write.csv(diablo3_tab %>% mutate(block = unname(BLOCK_LABELS[block])),
          paste0(CSV_PREFIX, "_diablo3_routes_selected.csv"), row.names = FALSE)

cat(sprintf("Routes used: %s (removed: %s); clinical variables: %d\n",
            paste(levels(y3), collapse = ", "),
            paste(names(n_rt)[n_rt < MIN_GROUP_N], collapse = ", "), ncol(X3$clinical)))
```

    Routes used: Route_1, Route_3, Route_4, Route_5, Route_6 (removed: Route_2, Route_7); clinical variables: 17

``` r
kable(diablo3_tab %>% filter(block == "clinical") %>% arrange(component, desc(abs(loading))),
      digits = 3, row.names = FALSE,
      caption = "Clinical variables selected by the three-block DIABLO, with the route in which each is highest")
```

| block    | component | feature             | loading | top_group |
|:---------|----------:|:--------------------|--------:|:----------|
| clinical |         1 | Attractor pat6      |   0.787 | Route_6   |
| clinical |         1 | Attractor BMI       |   0.420 | Route_6   |
| clinical |         1 | Approximation error |   0.410 | Route_6   |
| clinical |         1 | Healthy BMI         |   0.111 | Route_5   |
| clinical |         1 | Attractor male      |  -0.105 | Route_5   |
| clinical |         1 | Attractor pat1      |  -0.080 | Route_4   |
| clinical |         1 | Attractor stage     |  -0.049 | Route_3   |
| clinical |         1 | Attractor pat10     |  -0.042 | Route_3   |
| clinical |         1 | Attractor pat8      |  -0.026 | Route_5   |
| clinical |         1 | Attractor pat9      |  -0.017 | Route_1   |
| clinical |         2 | Attractor pat1      |   0.808 | Route_4   |
| clinical |         2 | Attractor male      |  -0.361 | Route_5   |
| clinical |         2 | Attractor stage     |  -0.266 | Route_3   |
| clinical |         2 | Attractor age       |  -0.205 | Route_5   |
| clinical |         2 | Attractor pat10     |  -0.195 | Route_3   |
| clinical |         2 | Attractor pat8      |  -0.169 | Route_5   |
| clinical |         2 | Attractor pat9      |  -0.144 | Route_1   |
| clinical |         2 | Healthy age         |   0.114 | Route_4   |
| clinical |         2 | Attractor pat11     |  -0.048 | Route_1   |
| clinical |         2 | Healthy BMI         |  -0.024 | Route_5   |

Clinical variables selected by the three-block DIABLO, with the route in
which each is highest

### Data of the DIABLO strips (panel C of the driver figures)

Each variable is shown by its correlation with the consensus DIABLO
component, on the same −1 to 1 scale for every block.

``` r
N_STRIP           <- 10     # variables per block and component

# ── Data: correlation of each variable with the consensus DIABLO component ──────
block_variates <- lapply(fit3$variates[names(X3)], function(v) scale(v[, seq_len(LOAD_NCOMP), drop = FALSE]))
consensus <- Reduce(`+`, block_variates) / length(block_variates)

sel_strip <- diablo3_tab %>%
  group_by(block, component) %>%
  slice_max(abs(loading), n = N_STRIP, with_ties = FALSE) %>%
  ungroup()
vars_strip <- sel_strip %>% distinct(block, feature)

strip_df <- bind_rows(lapply(seq_len(nrow(vars_strip)), function(i) {
  b <- vars_strip$block[i]; f <- vars_strip$feature[i]
  data.frame(block = b, feature = f, component = seq_len(LOAD_NCOMP),
             r = as.vector(cor(X3[[b]][, f], consensus)))
})) %>%
  left_join(sel_strip %>% transmute(block, feature, component, selected = TRUE),
            by = c("block", "feature", "component")) %>%
  mutate(selected = coalesce(selected, FALSE)) %>%
  left_join(diablo3_tab %>% distinct(block, feature, top_group), by = c("block", "feature"))

ord <- strip_df %>% filter(component == 1) %>%
  arrange(match(block, names(X3)), r) %>%
  transmute(key = paste(block, feature, sep = "___"))
strip_df <- strip_df %>%
  mutate(key   = factor(paste(block, feature, sep = "___"), levels = ord$key),
         block = factor(block, levels = names(X3)))

kable(strip_df %>% count(block, component, selected) %>%
        mutate(block = unname(BLOCK_LABELS[as.character(block)])),
      caption = "Variables in the DIABLO strips, per block and component")
```

| block                   | component | selected |   n |
|:------------------------|----------:|:---------|----:|
| Reconstruction contrast |         1 | FALSE    |  10 |
| Reconstruction contrast |         1 | TRUE     |  10 |
| Reconstruction contrast |         2 | FALSE    |  10 |
| Reconstruction contrast |         2 | TRUE     |  10 |
| Residual contrast       |         1 | FALSE    |  10 |
| Residual contrast       |         1 | TRUE     |  10 |
| Residual contrast       |         2 | FALSE    |  10 |
| Residual contrast       |         2 | TRUE     |  10 |
| Clinical                |         1 | FALSE    |   3 |
| Clinical                |         1 | TRUE     |  10 |
| Clinical                |         2 | FALSE    |   3 |
| Clinical                |         2 | TRUE     |  10 |

Variables in the DIABLO strips, per block and component

## Inputs of the driver figures (document 03)

``` r
fig_inputs <- list(
  HC_K = HC_K, samples = samples, metadata = metadata,
  factors_matrix = factors_matrix, FACTOR_NAMES = FACTOR_NAMES,
  VIEW_TRAJ = VIEW_TRAJ, VIEW_CNVRGNZ = VIEW_CNVRGNZ,
  var_exp = var_exp, total_var = total_var, factor_classes = factor_classes,
  total_r2_per_factor = total_r2_per_factor, hc_final = hc_final,
  route_cols = route_cols, role_cols = role_cols, role_labels = role_labels,
  delta_w_traj = lock$delta_w_traj, delta_w_conv = lock$delta_w_conv,
  taxon_role = lock$taxon_role, umap_df = umap_df,
  weights_df = weights_df %>% select(view, factor, taxon_id, kegg_id, weight),
  strip_df = strip_df,                            # DIABLO correlations, all three blocks
  newNAMS = newNAMS, CHEMnamsKEGGCMPD = CHEMnamsKEGGCMPD)
f_inputs <- file.path(DATA_DIR, sprintf("mofa_dgrnlr_figure_inputs_k%d.rds", HC_K))
saveRDS(fig_inputs, f_inputs)
cat("Figure inputs saved to", f_inputs, "\n")
```

    Figure inputs saved to C:/deconvolve_FULLvignette-main/data/mofa_dgrnlr_figure_inputs_k7.rds 

# Interpretation

The shared latent space summarizes reconstruction patterns across both
views. The combined manuscript table reports variance explained and the
bacterial representation among the strongest taxon–metabolite loadings.
Hierarchical clustering groups similar factor profiles into routes, and
the three-block DIABLO model characterizes these routes using the two
contribution views and additional individual and reconstruction
variables.

# Checks for the Methods (VERIFY items)

Diagnostics for the retained analyses, from the objects of this document
and the locked bundle written by document 01.

``` r
slot_or <- function(obj, s) tryCatch(methods::slot(obj, s), error = function(e) NULL)
show_list <- function(x, keys) {
  x0 <- x
  x <- x[intersect(keys, names(x))]
  if (!length(x)) return(invisible(cat("  (none of these keys stored; stored keys:",
                                         paste(names(x0), collapse = ", "), ")\n")))
  for (k in names(x)) cat(sprintf("  %-24s %s\n", k, paste(format(unlist(x[[k]])), collapse = ", ")))
}
latest_csv <- function(pattern) {
  f <- list.files(DATA_DIR, pattern = pattern, full.names = TRUE)
  if (length(f)) f[which.max(file.mtime(f))] else NA_character_
}
sess <- manifest$session
pkg_version <- function(s, p) {
  v <- s$otherPkgs[[p]]$Version
  if (is.null(v)) v <- s$loadedOnly[[p]]$Version
  if (is.null(v)) "not recorded" else v
}

cat("\n== VERIFY 1: zeros/missing values, scaling and centring, versions, likelihood, training ==\n")
```

    == VERIFY 1: zeros/missing values, scaling and centring, versions, likelihood, training ==

``` r
cat(sprintf("Missing values in the scaled views: %s\n",
            paste(sprintf("%s %d", names(views_scaled), sapply(views_scaled, function(m) sum(is.na(m)))), collapse = "; ")))
```

    Missing values in the scaled views: hat_minus_start 0; ref_minus_start 0; hat_minus_ref 0

``` r
cat(sprintf("Share of zeros (absent features, coded 0): %s\n",
            paste(sprintf("%s %.2f", names(views_scaled), sapply(views_scaled, function(m) mean(m == 0))), collapse = "; ")))
```

    Share of zeros (absent features, coded 0): hat_minus_start 0.28; ref_minus_start 0.19; hat_minus_ref 0.35

``` r
cat(sprintf("Overall SD of each scaled view (should be 1): %s\n",
            paste(sprintf("%s %.3f", names(views_scaled), sapply(views_scaled, sd)), collapse = "; ")))
```

    Overall SD of each scaled view (should be 1): hat_minus_start 1.000; ref_minus_start 1.000; hat_minus_ref 1.000

``` r
if (!is.null(manifest$scaling)) cat("Scaling recorded in the bundle:", manifest$scaling, "\n")
```

    Scaling recorded in the bundle: each view divided by its overall standard deviation 

``` r
cat("MOFA2 data options:\n");     show_list(slot_or(mofa_model, "data_options"),     c("scale_views", "scale_groups", "center_groups"))
```

    MOFA2 data options:

      (none of these keys stored; stored keys: loaded, views, groups )

``` r
cat("MOFA2 model options:\n");    show_list(slot_or(mofa_model, "model_options"),    c("likelihoods", "num_factors", "spikeslab_weights", "ard_weights", "ard_factors"))
```

    MOFA2 model options:

      likelihoods              gaussian, gaussian
      spikeslab_weights        FALSE
      ard_weights              TRUE
      ard_factors              FALSE

``` r
cat("MOFA2 training options:\n"); show_list(slot_or(mofa_model, "training_options"), c("maxiter", "convergence_mode", "drop_factor_threshold", "startELBO", "freqELBO", "stochastic", "seed"))
```

    MOFA2 training options:

      maxiter                  1000
      freqELBO                 5
      stochastic               0
      seed                     42

``` r
elbo <- tryCatch(as.numeric(slot_or(mofa_model, "training_stats")$elbo), error = function(e) NULL)
elbo <- elbo[is.finite(elbo)]
if (length(elbo)) cat(sprintf("ELBO: final %.1f (%d values recorded, one every freqELBO iterations)\n",
                              tail(elbo, 1), length(elbo)))
```

    ELBO: final -124786.0 (45 values recorded, one every freqELBO iterations)

``` r
if (!is.null(sess)) cat(sprintf("Training session (document 01): %s; MOFA2 %s; reticulate %s\n",
                                sess$R.version$version.string, pkg_version(sess, "MOFA2"), pkg_version(sess, "reticulate")))
```

    Training session (document 01): R version 4.6.1 (2026-06-24 ucrt); MOFA2 1.22.1; reticulate 1.46.0

``` r
# mofapy2 (Python backend used by document 01 for training). Read without loading Python:
# 1. from the bundle, if document 01 recorded it; 2. `pip show` in the Python of RETICULATE_PYTHON
# or of any conda environment called mofa_env under the home folder.
mofapy2_version <- manifest$mofapy2_version
if (is.null(mofapy2_version) || is.na(mofapy2_version)) {
  py_candidates <- unique(c(Sys.getenv("RETICULATE_PYTHON"),
                            Sys.glob(path.expand("~/*conda*/envs/mofa_env/bin/python"))))
  py_candidates <- py_candidates[nzchar(py_candidates) & file.exists(py_candidates)]
  for (py in py_candidates) {
    out <- tryCatch(system2(py, c("-m", "pip", "show", "mofapy2"), stdout = TRUE, stderr = FALSE),
                    error = function(e) character(0), warning = function(w) character(0))
    v <- sub("^Version:\\s*", "", grep("^Version:", out, value = TRUE))
    cat(sprintf("mofapy2 in %s: %s\n", py, if (length(v)) v else "not installed"))
  }
  if (!length(py_candidates))
    cat("mofapy2 version: no mofa_env Python found on this computer; run `pip show mofapy2` where the model was trained.\n")
} else cat("mofapy2 version (recorded by document 01):", mofapy2_version, "\n")
```

    mofapy2 in C:/Users/40822/AppData/Local/miniconda3/envs/mofa_env/python.exe: 0.7.5

``` r
cat("\n== VERIFY 2: excluded pair of views, factor matching, seeds (document 01) ==\n")
```

    == VERIFY 2: excluded pair of views, factor matching, seeds (document 01) ==

``` r
f_screen <- latest_csv("^mofa_config_screen\\.csv$")
if (!is.na(f_screen)) {
  print(kable(read.csv(f_screen), digits = 3, caption = basename(f_screen)))
} else cat("mofa_config_screen.csv not found in data/: see document 01, Step 4.\n")
```

    Table: mofa_config_screen.csv

    |run               |option                | total_r2| view_redundancy_cor| max_factor_cor| mean_factor_cor| silhouette| weak_frac| n_factors_requested| n_factors_retained| n_factors_dropped|had_warnings |warnings_text |
    |:-----------------|:---------------------|--------:|-------------------:|--------------:|---------------:|----------:|---------:|-------------------:|------------------:|-----------------:|:------------|:-------------|
    |screen_nf5_seed42 |hat-start + ref-start |   51.770|               1.000|          0.046|           0.018|      0.655|         0|                   5|                  5|                 0|FALSE        |NA            |
    |screen_nf5_seed42 |hat-start + hat-ref   |   45.841|               0.770|          0.045|           0.016|      0.710|         0|                   5|                  5|                 0|FALSE        |NA            |
    |screen_nf5_seed42 |hat-ref + ref-start   |   45.962|               0.766|          0.045|           0.016|      0.675|         0|                   5|                  5|                 0|FALSE        |NA            |

``` r
f_grid <- latest_csv("^mofa_nf_seed_grid\\.csv$")
if (!is.na(f_grid)) {
  print(kable(read.csv(f_grid), digits = 3, caption = basename(f_grid)))
} else cat("mofa_nf_seed_grid.csv not found in data/: see document 01, Step 5.\n")
```

    Table: mofa_nf_seed_grid.csv

    | nf| total_r2_sd| total_r2_mean| max_factor_cor| dropped| r2_gain| seed_stability|
    |--:|-----------:|-------------:|--------------:|-------:|-------:|--------------:|
    |  3|       0.008|        35.166|          0.039|       0|      NA|              1|
    |  4|       0.000|        38.236|          0.035|       0|   3.070|              1|
    |  5|       0.000|        45.841|          0.045|       0|   7.605|              1|
    |  6|       0.000|        48.218|          0.042|       0|   2.378|              1|

``` r
cat(sprintf("Bundle: configuration %s; factors tested %s; seeds %s\n",
            paste(names(manifest$configuration), collapse = ", "),
            paste(manifest$nf_grid, collapse = ", "), paste(manifest$seeds, collapse = ", ")))
```

    Bundle: configuration hat-ref + hat-start; factors tested 3, 4, 5, 6; seeds 1, 7, 42, 123, 2024

``` r
cat("Factor matching: best_factor_match() in document 01 pairs each factor with the factor of the\n",
    "other model of highest |Pearson r| between scores; the r >= [0.999] value is the smallest\n",
    "diagonal value of the matrix printed in document 01, Step 4 (not saved to a file).\n")
```

    Factor matching: best_factor_match() in document 01 pairs each factor with the factor of the
     other model of highest |Pearson r| between scores; the r >= [0.999] value is the smallest
     diagonal value of the matrix printed in document 01, Step 4 (not saved to a file).

``` r
cat("\n== VERIFY 3: silhouette, UMAP, plotted contrast ==\n")
```

    == VERIFY 3: silhouette, UMAP, plotted contrast ==

``` r
cat(sprintf("Routes: hclust(Ward.D2) on 1 - Pearson correlation of the factor scores; k = %d\n", HC_K))
```

    Routes: hclust(Ward.D2) on 1 - Pearson correlation of the factor scores; k = 7

``` r
cat("Silhouette: cluster::silhouette() on the same distance, mean width per k:\n")
```

    Silhouette: cluster::silhouette() on the same distance, mean width per k:

``` r
print(kable(k_check, digits = 3, row.names = FALSE))
```

    |  k| mean_silhouette| smallest_route| single_routes| merge_height|
    |--:|---------------:|--------------:|-------------:|------------:|
    |  2|           0.547|             11|             0|        4.220|
    |  3|           0.630|              3|             0|        2.667|
    |  4|           0.650|              3|             0|        2.265|
    |  5|           0.720|              2|             0|        1.590|
    |  6|           0.735|              2|             0|        1.064|
    |  7|           0.710|              1|             2|        0.574|
    |  8|           0.663|              1|             3|        0.539|
    |  9|           0.619|              1|             3|        0.310|
    | 10|           0.661|              1|             3|        0.299|

``` r
cat("UMAP (umap package):\n")
```

    UMAP (umap package):

``` r
show_list(unclass(umap_config), c("n_neighbors", "n_components", "metric", "min_dist", "n_epochs", "random_state"))
```

      n_neighbors              10
      n_components             2
      metric                   euclidean
      min_dist                 0.1
      n_epochs                 200
      random_state             42

``` r
dbase <- lock$delta_w_traj - lock$delta_w_conv
cat(sprintf("Plotted contrast in the figure: delta_w_traj = estimate - start (w_hat - w_start).\n  Check: (hat - start) - (hat - ref) equals the stored ref - start: %s\n",
            isTRUE(all.equal(dbase, lock$delta_w_base, check.attributes = FALSE))))
```

    Plotted contrast in the figure: delta_w_traj = estimate - start (w_hat - w_start).
      Check: (hat - start) - (hat - ref) equals the stored ref - start: TRUE

``` r
cat("\n== VERIFY 4: DIABLO ==\n")
```

    == VERIFY 4: DIABLO ==

``` r
cat(sprintf("mixOmics %s, block.splsda(); outcome: routes with >= %d trajectories (%d routes, %d trajectories)\n",
            as.character(packageVersion("mixOmics")), MIN_GROUP_N, nlevels(y3), length(y3)))
```

    mixOmics 6.36.0, block.splsda(); outcome: routes with >= 2 trajectories (5 routes, 30 trajectories)

``` r
cat(sprintf("Blocks: %s (variables: %s)\n", paste(BLOCK_LABELS[names(X3)], collapse = ", "),
            paste(sapply(X3, ncol), collapse = ", ")))
```

    Blocks: Reconstruction contrast, Residual contrast, Clinical (variables: 10000, 10000, 17)

``` r
cat("Design matrix:\n"); print(`dimnames<-`(design3, list(BLOCK_LABELS[rownames(design3)], BLOCK_LABELS[colnames(design3)])))
```

    Design matrix:

                            Reconstruction contrast Residual contrast Clinical
    Reconstruction contrast                     0.0               0.1      0.1
    Residual contrast                           0.1               0.0      0.1
    Clinical                                    0.1               0.1      0.0

``` r
cat(sprintf("Components: %d; keepX per component: reconstruction contrast %d, residual contrast %d, clinical %d; max.iter 1000\n",
            LOAD_NCOMP, LOAD_KEEPX, LOAD_KEEPX, min(KEEP_CLIN, ncol(X3$clinical))))
```

    Components: 2; keepX per component: reconstruction contrast 20, residual contrast 20, clinical 10; max.iter 1000

``` r
cat("No tuning (keepX fixed) and no resampling (no tune()/perf()): the analysis is descriptive.\n")
```

    No tuning (keepX fixed) and no resampling (no tune()/perf()): the analysis is descriptive.

# Session information

``` r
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
    [1] grid      stats     graphics  grDevices utils     datasets  methods  
    [8] base     

    other attached packages:
     [1] cluster_2.1.8.2       readr_2.2.0           knitr_1.51           
     [4] umap_0.2.10.0         circlize_0.4.18       ComplexHeatmap_2.28.0
     [7] RColorBrewer_1.1-3    ggrepel_0.9.8         tibble_3.3.1         
    [10] tidyr_1.3.2           dplyr_1.2.1           mixOmics_6.36.0      
    [13] ggplot2_4.0.3         lattice_0.22-9        MASS_7.3-65          
    [16] MOFA2_1.22.1         

    loaded via a namespace (and not attached):
     [1] gridExtra_2.3         rlang_1.3.0           magrittr_2.0.5       
     [4] clue_0.3-68           GetoptLong_1.1.1      otel_0.2.0           
     [7] matrixStats_1.5.0     compiler_4.6.1        dir.expiry_1.20.0    
    [10] png_0.1-9             systemfonts_1.3.2     vctrs_0.7.3          
    [13] reshape2_1.4.5        stringr_1.6.0         pkgconfig_2.0.3      
    [16] shape_1.4.6.1         crayon_1.5.3          fastmap_1.2.0        
    [19] XVector_0.52.0        labeling_0.4.3        rmarkdown_2.31       
    [22] tzdb_0.5.0            ragg_1.5.2            purrr_1.2.2          
    [25] bit_4.6.0             xfun_0.59             jsonlite_2.0.0       
    [28] rhdf5filters_1.24.1   DelayedArray_0.38.2   Rhdf5lib_2.0.0       
    [31] BiocParallel_1.46.0   parallel_4.6.1        R6_2.6.1             
    [34] stringi_1.8.7         reticulate_1.46.0     Rcpp_1.1.1-1.1       
    [37] iterators_1.0.14      IRanges_2.46.0        Matrix_1.7-5         
    [40] igraph_2.3.2          tidyselect_1.2.1      rstudioapi_0.19.0    
    [43] abind_1.4-8           yaml_2.3.12           doParallel_1.0.17    
    [46] codetools_0.2-20      plyr_1.8.9            withr_3.0.2          
    [49] rARPACK_0.11-0        S7_0.2.2              askpass_1.2.1        
    [52] evaluate_1.0.5        Rtsne_0.17            pillar_1.11.1        
    [55] filelock_1.0.3        MatrixGenerics_1.24.0 corrplot_0.95        
    [58] foreach_1.5.2         stats4_4.6.1          ellipse_0.5.0        
    [61] generics_0.1.4        vroom_1.7.1           S4Vectors_0.50.2     
    [64] hms_1.1.4             scales_1.4.0          glue_1.8.1           
    [67] pheatmap_1.0.13       tools_4.6.1           RSpectra_0.16-2      
    [70] forcats_1.0.1         cowplot_1.2.0         rhdf5_2.56.1         
    [73] colorspace_2.1-2      basilisk_1.24.0       HDF5Array_1.40.0     
    [76] cli_3.6.6             textshaping_1.0.5     S4Arrays_1.12.1      
    [79] corpcor_1.6.10        uwot_0.2.5            gtable_0.3.6         
    [82] digest_0.6.39         BiocGenerics_0.58.1   SparseArray_1.12.3   
    [85] rjson_0.2.23          farver_2.1.2          htmltools_0.5.9      
    [88] lifecycle_1.0.5       h5mread_1.4.1         GlobalOptions_0.1.4  
    [91] openssl_2.4.1         bit64_4.8.2          

# References

<div id="refs" class="references csl-bib-body hanging-indent">

<div id="ref-mofa2" class="csl-entry">

Argelaguet, Ricard, Damien Arnol, Danila Bredikhin, et al. 2020. “MOFA+:
A Statistical Framework for Comprehensive Integration of Multi-Modal
Single-Cell Data.” *Genome Biology* 21 (1): 111.
<https://doi.org/10.1186/s13059-020-02015-1>.

</div>

</div>

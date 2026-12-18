# Cohort level: multi-omics factor analysis (1/3) — deriving the model


- [Purpose](#purpose)
- [Workflow overview](#workflow-overview)
- [Inputs](#inputs)
- [Outputs](#outputs)
- [Assumptions](#assumptions)
- [Methodological decisions](#methodological-decisions)
- [Main functions](#main-functions)
- [Analysis](#analysis)
  - [Setup](#setup)
  - [Step 1 — Best attractor for each healthy
    individual](#step-1--best-attractor-for-each-healthy-individual)
  - [Step 2 — Difference vectors per
    pair](#step-2--difference-vectors-per-pair)
  - [Step 3 — View matrices: filtering and
    scaling](#step-3--view-matrices-filtering-and-scaling)
  - [Step 4 — Choice of the two views](#step-4--choice-of-the-two-views)
  - [Step 5 — Number of factors and robustness to the
    seed](#step-5--number-of-factors-and-robustness-to-the-seed)
  - [Step 6 — Bacterial weights and roles per
    pair](#step-6--bacterial-weights-and-roles-per-pair)
  - [Step 7 — Final model and lock](#step-7--final-model-and-lock)
- [Interpretation](#interpretation)
- [Session information](#session-information)
- [References](#references)

# Purpose

> **Objective.** Each healthy individual of the cohort is deconvolved
> towards every CRC patient, producing a trajectory from a starting
> state (*start*) through an estimate (*hat*) towards a reference
> (*ref*). For each healthy individual, we keep the trajectory to its
> best-matching patient (the *attractor*) and ask: **which
> metabolite–bacterium combinations vary together across these
> trajectories?** MOFA (Argelaguet et al. 2020) is used to find a small
> number of latent factors that summarise this variation.
>
> This document derives and **locks** the MOFA model. The companion
> document `02_mofa_results.qmd` loads the locked model and produces the
> figures.

# Workflow overview

``` mermaid
flowchart TD
    A["Approximation errors, all pairs<br>pred_err_matrix (shared with<br>the other chapters)"]
    A2["Deconvolution results of the<br>best pairs<br>dcvltn_reverseB_hea#42;_pat#42;.rda"]
    B["Best attractor per healthy individual<br>(lowest prediction error)"]
    C["Difference vectors per pair<br>hat − start, ref − start, hat − ref"]
    D["View matrices<br>filtering + scaling"]
    E["Configuration screen<br>(which two views)"]
    F["Number of factors × seeds grid"]
    G["Locked model bundle<br>mofa_lock.rds"]
    H["02_mofa_results.qmd<br>figures and interpretation"]

    A --> B --> C --> D --> E --> F --> G --> H
    A2 --> C
```

# Inputs

| Input | File / object | Description |
|----|----|----|
| Approximation errors | `data/pairwise_reconstruction_errors_and_distances.rdata`: `pred_err_matrix` | 32 healthy × 22 CRC matrix of `predErr`, the same object that the other chapters read; the best pair of each healthy individual is selected from it |
| Deconvolution results | `data/optimal_traj_dcvltn_res/dcvltn_reverseB_hea*_pat*.rda` (the 32 best pairs) | One object `res` per healthy–patient pair, with `C_Hat`, `C_Start`, `C_Ref` (compounds × bacteria) and `wRef`, `wStart` |
| Check of the selection | `data/optimal_traj_dcvltn_res/optimal_pairs_manifest.csv` | `hea`, `pat`, `predErr` of each best pair; Step 1 stops if the selection differs from it |
| Vectorisation | `src/vectorise_smat.R` | Turns a compounds × bacteria matrix into named features `dGRNLR_<KEGG>_<taxon>` |
| View construction and MOFA training | `src/mofa_dGRNLR_view_selection_v14.R` | Filtering, training and evaluation of view configurations |

# Outputs

| Output | Type | Description |
|----|----|----|
| `mofa_runs/*.rds` | cache | Results of every expensive step (reloaded on later renders) |
| `mofa_runs/*.hdf5` | MOFA models | One file per trained model |
| `mofa_config_screen.csv` | table | Comparison of the view configurations |
| `mofa_nf_seed_grid.csv` | table | Number-of-factors × seeds summary |
| `mofa_lock.rds` | bundle | Final model + training data + pairs + weight differences (reconstruction contrast, residual contrast, baseline) + bacterium roles + manifest, read by document 2 |

# Assumptions

> [!NOTE]
>
> - `pairwise_reconstruction_errors_and_distances.rdata` is written by
>   the first document of the series (reference selection and
>   reconstruction performance) and must exist in `data/`. The results
>   of the 32 best pairs are in `data/optimal_traj_dcvltn_res/`. Both
>   are stored with Git LFS: after cloning, run `git lfs pull`. The
>   results of all 704 healthy–CRC pairs are not read by this document.
> - A Python environment with `mofapy2` is available (path set in the
>   setup chunk) — needed only when models are (re)trained.
> - Expensive steps are cached in `run_dir`. Deleting a cache file (or
>   the whole folder `data/mofa_runs/`) makes the corresponding step run
>   again.

# Methodological decisions

- **One trajectory per healthy individual.** Each healthy individual is
  paired with the patient giving the lowest prediction error
  (`predErr`).
- **Views.** Each pair yields three difference vectors: hat − start (the
  *reconstruction contrast*), ref − start (the *shift* to the reference)
  and hat − ref (the *residual contrast*). Since hat − ref = (hat −
  start) − (ref − start), any two of them determine the third; MOFA is
  trained on two.
- **Filtering.** In each view, features non-zero in at least 3 pairs are
  kept, then the 10,000 most variable.
- **Scaling.** The views differ by about 20-fold in scale. With Gaussian
  likelihoods the larger view would dominate the factors, so each view
  is scaled to unit overall standard deviation.
- **Configuration.** hat − ref + hat − start, chosen for its direct
  reading (reconstruction contrast + residual contrast); it gives the
  same factors as hat − ref + ref − start (see the configuration
  screen).
- **Number of factors.** Chosen from the gain in variance explained per
  added factor, keeping factors close to independent, and checked for
  stability across five random seeds.

# Main functions

| Function / source | Role |
|----|----|
| `run_or_load()` (setup chunk) | Runs a step once and caches its result on disk |
| `vectorise_smat()` (`src/vectorise_smat.R`) | Matrix → named feature vector |
| `select_best_mofa_views()` (`src/mofa_dGRNLR_view_selection_v14.R`) | Builds/filters the views (`prepare_only = TRUE`) or trains and evaluates MOFA models |
| `best_factor_match()` (setup chunk) | Matches factors between two models by absolute correlation |

# Analysis

## Setup

All paths, run parameters and helper functions are defined here, so
every later chunk can rely on them.

``` r
# ── Paths: found from the location of this document, no path to edit ─────────
# Same method as document 02: the project root is the first folder, from this
# document upwards, that contains both data/ and src/. It therefore works in any
# clone of the repository (e.g. ~/fresh_clone). Set the environment variable
# MOFA_PROJECT_ROOT to override.
get_script_dir <- function() {
  inp <- tryCatch(knitr::current_input(dir = TRUE), error = function(e) NULL)   # 1. render
  if (!is.null(inp) && nzchar(inp) && file.exists(inp))
    return(dirname(normalizePath(inp, winslash = "/", mustWork = FALSE)))
  for (i in rev(seq_len(sys.nframe()))) {                                       # 2. source("file.R")
    f <- sys.frame(i)$ofile
    if (!is.null(f) && nzchar(f)) return(dirname(normalizePath(f, winslash = "/", mustWork = FALSE)))
  }
  if (requireNamespace("rstudioapi", quietly = TRUE) && rstudioapi::isAvailable()) {   # 3. RStudio
    path <- rstudioapi::getActiveDocumentContext()$path
    if (!is.null(path) && nzchar(path))
      return(dirname(normalizePath(path, winslash = "/", mustWork = FALSE)))
  }
  normalizePath(getwd(), winslash = "/", mustWork = FALSE)                       # 4. fallback
}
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
PROJECT_ROOT <- find_project_root(get_script_dir())
cat("Project root:", PROJECT_ROOT, "\n")
```

    Project root: C:/deconvolve_FULLvignette-main 

``` r
SRC_DIR      <- file.path(PROJECT_ROOT, "src")
DATA_DIR     <- file.path(PROJECT_ROOT, "data")
# Approximation errors of all pairs: the object read by every chapter of the series
PRED_ERR_FILE <- file.path(DATA_DIR, "pairwise_reconstruction_errors_and_distances.rdata")
# Deconvolution results of the 32 best pairs (the only ones read below)
RES_DIR      <- file.path(DATA_DIR, "optimal_traj_dcvltn_res")
MANIFEST     <- file.path(RES_DIR, "optimal_pairs_manifest.csv")
FIG_DIR      <- file.path(PROJECT_ROOT, "figures")

# ── Run identity ─────────────────────────────────────────────────────────────
# Caches of the expensive steps; delete this folder (or one file in it) to start a fresh run
run_dir <- file.path(DATA_DIR, "mofa_runs")
dir.create(run_dir, showWarnings = FALSE, recursive = TRUE)

# ── Analysis parameters ──────────────────────────────────────────────────────
HC_K       <- 7                                   # clusters for the silhouette metric
CFG_CHOSEN <- list("hat-ref + hat-start" = c("hat_minus_ref", "hat_minus_start"))
NF_GRID    <- 3:6                                 # numbers of factors tested
SEEDS      <- c(1, 7, 42, 123, 2024)              # random seeds tested

# ── Python environment for MOFA training (must be set before MOFA2 loads) ───
# Needed only when models are (re)trained, i.e. when the caches are absent.
# An existing RETICULATE_PYTHON (e.g. set in ~/.Renviron) is respected; otherwise
# a conda environment called mofa_env is used if it exists.
if (!nzchar(Sys.getenv("RETICULATE_PYTHON"))) {
  py_default <- Sys.glob(path.expand("~/*conda*/envs/mofa_env/bin/python"))
  if (length(py_default)) Sys.setenv(RETICULATE_PYTHON = py_default[1])
}

library(MOFA2)
library(dplyr)

source(file.path(SRC_DIR, "vectorise_smat.R"))
source(file.path(SRC_DIR, "mofa_dGRNLR_view_selection_v14.R"))

# ── Helpers ──────────────────────────────────────────────────────────────────

# Run a step once, then reload its result from disk on every later render
run_or_load <- function(name, compute, force = FALSE) {
  f <- file.path(run_dir, paste0(name, ".rds"))
  if (!force && file.exists(f)) {
    message(sprintf("[%s] loading cached result from %s", name, f))
    return(readRDS(f))
  }
  message(sprintf("[%s] no cache found, computing now", name))
  out <- compute()
  saveRDS(out, f)
  out
}

# Is a step already cached? (used to skip loading raw files when not needed)
is_cached <- function(name) file.exists(file.path(run_dir, paste0(name, ".rds")))

# Load the result object of one pair, whatever name it was saved under
load_pair_result <- function(pair, dir = RES_DIR) {
  f <- file.path(dir, paste0("dcvltn_reverseB_", pair, ".rda"))
  if (!file.exists(f)) stop("Result file not found: ", f, call. = FALSE)
  # A Git LFS pointer (a ~130-byte text file) is what a clone without
  # `git lfs pull`, or a ZIP download from GitHub, contains instead of the data
  if (file.size(f) < 1024 && any(grepl("git-lfs", readLines(f, n = 1, warn = FALSE))))
    stop(f, " is a Git LFS pointer, not the data. Run `git lfs pull` in the repository.",
         call. = FALSE)
  e  <- new.env(parent = emptyenv())
  nm <- load(f, envir = e)
  e[[if ("res" %in% nm) "res" else nm[1]]]
}

# For each factor of Z_ref, the best |correlation| with any factor of Z_other.
# Factor order and sign are arbitrary in MOFA, hence abs() and max().
best_factor_match <- function(Z_ref, Z_other) {
  stopifnot(identical(rownames(Z_ref), rownames(Z_other)))
  apply(abs(cor(Z_ref, Z_other)), 1, max)
}
```

## Step 1 — Best attractor for each healthy individual

The prediction error of every healthy–patient deconvolution is read from
`pred_err_matrix`, the same object used by the other chapters, and each
healthy individual is paired with the patient that reproduces it best.
The selection is then checked against the manifest of the best pairs.

``` r
# Healthy x CRC matrix of approximation errors, as saved by the first document of
# the series. Quick to read, so it is not cached.
stopifnot("pairwise_reconstruction_errors_and_distances.rdata not found in data/: render the first document of the series" =
            file.exists(PRED_ERR_FILE))
if (file.size(PRED_ERR_FILE) < 1024 && any(grepl("git-lfs", readLines(PRED_ERR_FILE, n = 1, warn = FALSE))))
  stop(PRED_ERR_FILE, " is a Git LFS pointer, not the data. Run `git lfs pull` in the repository.",
       call. = FALSE)
e_err <- new.env(parent = emptyenv())
load(PRED_ERR_FILE, envir = e_err)
pred_err_matrix <- e_err$pred_err_matrix
stopifnot(is.matrix(pred_err_matrix), !anyNA(pred_err_matrix), nrow(pred_err_matrix) > 0)

# Long table, one row per healthy-patient pair (columns of the matrix run in
# order pat1, pat2, ..., so a tie is resolved by the first patient, as in the
# other chapters)
pairs <- data.frame(
  hea     = rep(rownames(pred_err_matrix), times = ncol(pred_err_matrix)),
  pat     = rep(colnames(pred_err_matrix), each  = nrow(pred_err_matrix)),
  predErr = as.vector(pred_err_matrix),
  row.names = NULL
)

# One attractor per healthy individual (lowest predErr; ties broken by order)
best_per_hea <- pairs %>%
  group_by(hea) %>%
  slice_min(predErr, n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  arrange(predErr)

indiStringPairs <- paste0(best_per_hea$hea, "_", best_per_hea$pat)

cat(sprintf("%d deconvolutions read; %d trajectories kept, landing on %d attractors\n",
            nrow(pairs), length(indiStringPairs), length(unique(best_per_hea$pat))))
```

    704 deconvolutions read; 32 trajectories kept, landing on 9 attractors

``` r
# Check against the manifest that accompanies the result files of the best pairs:
# same pairs, same prediction errors
manifest <- read.csv(MANIFEST)
chk <- merge(best_per_hea, manifest, by = "hea", suffixes = c("", "_manifest"))
stopifnot("selection differs from optimal_pairs_manifest.csv" =
            nrow(chk) == nrow(manifest) && nrow(chk) == nrow(best_per_hea) &&
            all(chk$pat == chk$pat_manifest) &&
            isTRUE(all.equal(chk$predErr, chk$predErr_manifest, tolerance = 1e-10)))
# Every kept pair must have its result file
stopifnot(all(file.exists(file.path(RES_DIR, paste0("dcvltn_reverseB_", indiStringPairs, ".rda")))))
head(best_per_hea)
```

    # A tibble: 6 × 3
      hea   pat    predErr
      <chr> <chr>    <dbl>
    1 hea29 pat8  0.000872
    2 hea31 pat8  0.00111 
    3 hea4  pat8  0.00216 
    4 hea14 pat1  0.00222 
    5 hea10 pat13 0.00242 
    6 hea1  pat17 0.00247 

## Step 2 — Difference vectors per pair

For each kept pair, the three contribution matrices `C_Hat`, `C_Start`
and `C_Ref` (compounds × bacteria) are combined into three difference
vectors. This is the most memory-intensive step, so it only runs when
the view matrices of Step 3 are not cached yet.

``` r
if (!is_cached("view_matrices")) {

  diff_all <- setNames(lapply(indiStringPairs, function(p) {
    r <- load_pair_result(p)
    stopifnot(identical(dimnames(r$C_Hat), dimnames(r$C_Start)),
              identical(dimnames(r$C_Hat), dimnames(r$C_Ref)))

    # Vectorise and remove the label vectorise_smat() inserts in the names,
    # so all three views share the same feature names dGRNLR_<KEGG>_<taxon>
    vec <- function(M, lab) {
      v <- vectorise_smat(M, lab, p)
      names(v) <- sub(paste0("^dGRNLR_", lab, "_"), "dGRNLR_", names(v))
      v
    }
    out <- list(
      hat_minus_start = vec(r$C_Hat - r$C_Start, "hat"),
      ref_minus_start = vec(r$C_Ref - r$C_Start, "ref"),
      hat_minus_ref   = vec(r$C_Hat - r$C_Ref,   "hat")
    )
    rm(r); gc(verbose = FALSE)
    out
  }), indiStringPairs)

  cat(sprintf("Difference vectors built for %d pairs (%d features each)\n",
              length(diff_all), length(diff_all[[1]]$hat_minus_start)))
} else {
  message("View matrices already cached: difference vectors not needed, skipping.")
}
```

## Step 3 — View matrices: filtering and scaling

Each view becomes a features × pairs matrix, filtered to features
non-zero in at least 3 pairs and to the 10,000 most variable. No model
is trained here (`prepare_only = TRUE`).

``` r
views <- run_or_load("view_matrices", function() {
  stopifnot(exists("diff_all"))
  select_best_mofa_views(vec_store = NULL, diff_all = diff_all,
                         prepare_only = TRUE)$mat_lookup
})
if (exists("diff_all")) { rm(diff_all); invisible(gc()) }   # no longer needed

# Scale of each view
round(sapply(views, function(m) c(sd = sd(m), median_abs = median(abs(m)))), 3)
```

               hat_minus_start ref_minus_start hat_minus_ref
    sd                  58.149          58.249         2.853
    median_abs           2.067           2.311         0.120

``` r
# Each view scaled to unit overall standard deviation (= MOFA scale_views)
views_scaled <- lapply(views, function(m) m / sd(m))
```

The views differ by about an order of magnitude in scale: hat − ref is a
small residual (the deconvolution fits well, so hat ≈ ref), while the
two shifts from *start* are large. Without scaling, the larger views
would dominate the factors, and the residual view would barely
contribute.

## Step 4 — Choice of the two views

All three two-view configurations are trained once (5 factors, one seed)
on the scaled views.

``` r
# Training only: results = "hide" keeps the per-iteration ELBO log of mofapy2
# out of the rendered document (nothing is printed when the cache is used)
screen <- run_or_load("screen_configs_scaled_nf5", function() {
  select_best_mofa_views(vec_store = NULL, mat_lookup = views_scaled,
                         N_FACTORS = 5, HC_K = HC_K, SEED = 42,
                         outfile_dir = run_dir, run_label = "screen_nf5_seed42")
})
```

``` r
screen$comparison[, c("option", "total_r2", "view_redundancy_cor", "max_factor_cor")]
```

                     option total_r2 view_redundancy_cor max_factor_cor
    1 hat-start + ref-start 51.77008           0.9999771     0.04556335
    2   hat-start + hat-ref 45.84063           0.7699475     0.04547704
    3   hat-ref + ref-start 45.96238           0.7662098     0.04532238

``` r
write.csv(screen$comparison,
          file.path(DATA_DIR, "mofa_config_screen.csv"),
          row.names = FALSE)

# Factor agreement between the two configurations containing hat - ref
round(abs(cor(get_factors(screen$models[["hat-start + hat-ref"]])[[1]],
              get_factors(screen$models[["hat-ref + ref-start"]])[[1]])), 3)
```

            Factor1 Factor2 Factor3 Factor4 Factor5
    Factor1   1.000   0.018   0.023   0.013   0.006
    Factor2   0.001   1.000   0.002   0.002   0.011
    Factor3   0.011   0.038   1.000   0.024   0.008
    Factor4   0.017   0.003   0.043   1.000   0.037
    Factor5   0.003   0.023   0.003   0.054   1.000

**Reading the results.**

- *hat − start + ref − start* is excluded: its view redundancy is close
  to 1, so its two views carry essentially the same signal and its total
  variance explained counts the same variation twice.
- The two configurations containing *hat − ref* give the same factors
  (correlations close to 1 on the diagonal). This follows from the small
  deconvolution error: hat − start = (hat − ref) + (ref − start) ≈ ref −
  start.
- Between these equivalent configurations, **hat − ref + hat − start**
  is retained because its views read directly as the **residual
  contrast** (estimate vs reference) and the **reconstruction contrast**
  (start to estimate).

## Step 5 — Number of factors and robustness to the seed

The chosen configuration is trained for 3 to 6 factors with five seeds
each (20 models).

``` r
# Training only (20 models): output hidden, see Step 4
grid <- run_or_load("grid_nf_seeds_chosen", function() {
  out <- list()
  for (nf in NF_GRID) for (s in SEEDS) {
    key <- sprintf("nf%d_seed%d", nf, s)
    r <- select_best_mofa_views(vec_store = NULL, mat_lookup = views_scaled,
                                view_configs = CFG_CHOSEN, N_FACTORS = nf,
                                HC_K = HC_K, SEED = s,
                                outfile_dir = run_dir, run_label = key)
    out[[key]] <- list(comparison = r$comparison, model = r$models[[1]])
  }
  out
})
```

``` r
# Seed stability: worst factor match against the seed-42 model (1 = identical)
seed_stability <- sapply(NF_GRID, function(nf) {
  runs <- grid[grep(sprintf("^nf%d_", nf), names(grid))]
  Z    <- lapply(runs, function(g) get_factors(g$model)[[1]])
  ref  <- Z[[sprintf("nf%d_seed42", nf)]]
  min(sapply(Z, function(z) min(best_factor_match(ref, z))))
})

nf_summary <- do.call(rbind, lapply(grid, `[[`, "comparison")) %>%
  group_by(nf = n_factors_requested) %>%
  # summarise() evaluates its arguments in order, and a new column replaces the
  # original one of the same name: the SD is therefore computed first, and the
  # mean gets its own name, so that sd() sees the five per-seed values.
  summarise(total_r2_sd    = sd(total_r2),
            total_r2_mean  = mean(total_r2),
            max_factor_cor = mean(max_factor_cor),
            dropped        = max(n_factors_dropped), .groups = "drop") %>%
  mutate(r2_gain = c(NA, diff(total_r2_mean)),
         seed_stability = seed_stability)
nf_summary
```

    # A tibble: 4 × 7
         nf total_r2_sd total_r2_mean max_factor_cor dropped r2_gain seed_stability
      <int>       <dbl>         <dbl>          <dbl>   <int>   <dbl>          <dbl>
    1     3  0.00757             35.2         0.0385       0   NA             1.000
    2     4  0.0000622           38.2         0.0346       0    3.07          1.000
    3     5  0.00000942          45.8         0.0455       0    7.60          1.000
    4     6  0.0000862           48.2         0.0417       0    2.38          1.000

``` r
write.csv(nf_summary, file.path(DATA_DIR, "mofa_nf_seed_grid.csv"),
          row.names = FALSE)
```

**Reading the table.** `total_r2_mean` and `total_r2_sd` are the mean
and standard deviation, over the five seeds, of the total variance
explained. `r2_gain` is the variance explained added by each extra
factor: the number of factors is chosen at the point where it drops (the
elbow). `max_factor_cor` should stay low (factors close to independent).
A `seed_stability` close to 1 and a `total_r2_sd` close to 0 mean every
seed converges to the same solution.

## Step 6 — Bacterial weights and roles per pair

The figures of document 2 show, for each trajectory, how the bacterial
weights change. Each MOFA feature is a bacterium’s stoichiometric
profile multiplied by a weight difference, so each view has a matching
weight difference:

| Quantity                     | Formula       | Matches                      |
|------------------------------|---------------|------------------------------|
| Move made by the algorithm   | wHat − wStart | reconstruction contrast view |
| Gap to the attractor         | wHat − wRef   | residual contrast view       |
| Distance to cover (baseline) | wRef − wStart | — (supplementary)            |

They are related by wRef − wStart = (wHat − wStart) − (wHat − wRef).

Each bacterium also has a **role** in each pair, defined from the three
weight vectors and from the effective extras (`xtrs_effective`: extras
proposed by the algorithm that are absent from the healthy start):

| Role                    | Start | Patient |        Estimate        |
|-------------------------|:-----:|:-------:|:----------------------:|
| `extra_used`            |   0   |    0    | \> 0 (effective extra) |
| `extra_used_in_patient` |   0   |  \> 0   | \> 0 (effective extra) |
| `shared_kept`           | \> 0  |  \> 0   |          \> 0          |
| `shared_dropped`        | \> 0  |  \> 0   |           0            |
| `start_only_kept`       | \> 0  |    0    |          \> 0          |
| `start_only_dropped`    | \> 0  |    0    |           0            |
| `patient_only_missed`   |   0   |  \> 0   |           0            |
| `absent`                |   0   |    0    |           0            |

The weights are read from the result files once and cached.

``` r
pair_weights <- run_or_load("pair_weights", function() {
  lapply(setNames(indiStringPairs, indiStringPairs), function(p) {
    r <- load_pair_result(p)
    list(wStart = r$wStart, wRef = r$wRef, wHat = r$wHat,
         xtrs_effective = r$xtrs_effective)
  })
})

taxa <- names(pair_weights[[1]]$wHat)
stopifnot(all(vapply(pair_weights, function(x)
  identical(names(x$wStart), taxa) && identical(names(x$wRef), taxa) &&
  identical(names(x$wHat), taxa), logical(1))))

# Pairs × taxa matrices of the three weight vectors
weight_matrix <- function(slot) {
  m <- do.call(rbind, lapply(pair_weights, `[[`, slot))
  dimnames(m) <- list(names(pair_weights), taxa)
  m
}
W_start <- weight_matrix("wStart")
W_ref   <- weight_matrix("wRef")
W_hat   <- weight_matrix("wHat")

delta_w_traj <- W_hat - W_start      # move made        (reconstruction contrast view)
delta_w_conv <- W_hat - W_ref        # gap to attractor (residual contrast view)
delta_w_base <- W_ref - W_start      # distance to cover (baseline)

# Role of each bacterium in each pair
ROLES <- c("extra_used", "extra_used_in_patient", "shared_kept", "shared_dropped",
           "start_only_kept", "start_only_dropped", "patient_only_missed", "absent")

classify_roles <- function(pw) {
  S <- pw$wStart > 0; R <- pw$wRef > 0; H <- pw$wHat > 0
  X <- taxa %in% pw$xtrs_effective
  role <- rep("absent", length(taxa))
  role[ S &  R &  H] <- "shared_kept"
  role[ S &  R & !H] <- "shared_dropped"
  role[ S & !R &  H] <- "start_only_kept"
  role[ S & !R & !H] <- "start_only_dropped"
  role[!S &  R & !H] <- "patient_only_missed"
  role[ X & !R &  H] <- "extra_used"
  role[ X &  R &  H] <- "extra_used_in_patient"
  role[!S & !X &  H] <- "unexpected"          # used by the estimate without being an extra
  role
}
taxon_role <- do.call(rbind, lapply(pair_weights, classify_roles))
dimnames(taxon_role) <- list(names(pair_weights), taxa)

# Checks: no unexpected role, effective extras always absent from the start
stopifnot(!any(taxon_role == "unexpected"),
          all(W_start[taxon_role %in% c("extra_used", "extra_used_in_patient")] == 0))

# Roles per pair, summed over bacteria (one row per pair)
role_counts <- t(apply(taxon_role, 1, function(r) table(factor(r, levels = ROLES))))
summary(role_counts[, c("extra_used", "extra_used_in_patient", "patient_only_missed")])
```

       extra_used     extra_used_in_patient patient_only_missed
     Min.   : 2.000   Min.   :0.0000        Min.   :15.00      
     1st Qu.: 4.000   1st Qu.:0.0000        1st Qu.:23.75      
     Median : 6.000   Median :0.0000        Median :32.50      
     Mean   : 5.719   Mean   :0.4062        Mean   :31.22      
     3rd Qu.: 7.000   3rd Qu.:0.2500        3rd Qu.:37.25      
     Max.   :11.000   Max.   :3.0000        Max.   :54.00      

``` r
dim(delta_w_traj)
```

    [1]  32 320

## Step 7 — Final model and lock

The final number of factors is set from the table of Step 5. Among the
seeds, the model with the best ELBO is kept. Everything document 2 needs
is saved in one bundle, together with a manifest describing how it was
produced.

``` r
FINAL_NF <- 5   # elbow of r2_gain in nf_summary

final_model <- select_model(
  lapply(grid[grep(sprintf("^nf%d_", FINAL_NF), names(grid))], `[[`, "model"),
  plot = FALSE
)
final_model
```

    Trained MOFA with the following characteristics: 
     Number of views: 2 
     Views names: hat_minus_ref hat_minus_start 
     Number of features (per view): 10000 10000 
     Number of groups: 1 
     Groups names: group1 
     Number of samples (per group): 32 
     Number of factors: 5 

``` r
model_samples <- rownames(get_factors(final_model)[[1]])
stopifnot(all(model_samples %in% indiStringPairs))

lock <- list(
  final_model  = final_model,
  views_scaled = views_scaled,
  best_per_hea = best_per_hea,
  delta_w_traj = delta_w_traj[model_samples, , drop = FALSE],   # wHat - wStart, model order
  delta_w_conv = delta_w_conv[model_samples, , drop = FALSE],   # wHat - wRef
  delta_w_base = delta_w_base[model_samples, , drop = FALSE],   # wRef - wStart
  taxon_role   = taxon_role[model_samples, , drop = FALSE],     # role of each bacterium per pair
  manifest     = list(
    configuration  = CFG_CHOSEN,
    views          = views_names(final_model),
    n_factors      = FINAL_NF,
    nf_grid        = NF_GRID,
    seeds          = SEEDS,
    scaling        = "each view divided by its overall standard deviation",
    roles          = ROLES,
    samples        = model_samples,
    results_dir    = RES_DIR,
    created        = Sys.time(),
    session        = sessionInfo()
  )
)
lock_file <- file.path(DATA_DIR, "mofa_lock.rds")
saveRDS(lock, lock_file)
cat("Locked model bundle written to", lock_file, "\n")
```

    Locked model bundle written to C:/deconvolve_FULLvignette-main/data/mofa_lock.rds 

# Interpretation

- **Computationally.** The locked model summarises the variation of the
  trajectories in 5 factors. Each factor has a score per pair (where the
  trajectory sits on that axis) and a weight per metabolite–bacterium
  feature in each view (how strongly that feature follows the axis).
  Variance explained is reported per view: a factor can describe the
  reconstruction contrast, the residual contrast, or both.
- **Biologically.** Features with large weights in the reconstruction
  contrast view are candidate metabolite–bacterium combinations
  associated with the move from the healthy starting state towards the
  attractor patient. These are associations across trajectories, not
  causal effects; their interpretation, and their relation to the
  attractors’ clinical characteristics, is the subject of
  `02_mofa_results.qmd`.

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
    [1] stats     graphics  grDevices utils     datasets  methods   base     

    other attached packages:
    [1] cluster_2.1.8.2 dplyr_1.2.1     MOFA2_1.22.1   

    loaded via a namespace (and not attached):
     [1] gtable_0.3.6          dir.expiry_1.20.0     xfun_0.59            
     [4] ggplot2_4.0.3         corrplot_0.95         ggrepel_0.9.8        
     [7] rhdf5_2.56.1          lattice_0.22-9        rhdf5filters_1.24.1  
    [10] vctrs_0.7.3           tools_4.6.1           generics_0.1.4       
    [13] stats4_4.6.1          parallel_4.6.1        tibble_3.3.1         
    [16] pkgconfig_2.0.3       pheatmap_1.0.13       Matrix_1.7-5         
    [19] RColorBrewer_1.1-3    S7_0.2.2              S4Vectors_0.50.2     
    [22] lifecycle_1.0.5       compiler_4.6.1        farver_2.1.2         
    [25] stringr_1.6.0         htmltools_0.5.9       yaml_2.3.12          
    [28] pillar_1.11.1         tidyr_1.3.2           uwot_0.2.5           
    [31] DelayedArray_0.38.2   abind_1.4-8           basilisk_1.24.0      
    [34] tidyselect_1.2.1      digest_0.6.39         Rtsne_0.17           
    [37] stringi_1.8.7         reshape2_1.4.5        purrr_1.2.2          
    [40] forcats_1.0.1         cowplot_1.2.0         fastmap_1.2.0        
    [43] grid_4.6.1            cli_3.6.6             SparseArray_1.12.3   
    [46] magrittr_2.0.5        S4Arrays_1.12.1       utf8_1.2.6           
    [49] h5mread_1.4.1         filelock_1.0.3        scales_1.4.0         
    [52] rmarkdown_2.31        XVector_0.52.0        matrixStats_1.5.0    
    [55] otel_0.2.0            reticulate_1.46.0     png_0.1-9            
    [58] HDF5Array_1.40.0      evaluate_1.0.5        knitr_1.51           
    [61] IRanges_2.46.0        rlang_1.3.0           Rcpp_1.1.1-1.1       
    [64] glue_1.8.1            BiocGenerics_0.58.1   rstudioapi_0.19.0    
    [67] jsonlite_2.0.0        R6_2.6.1              Rhdf5lib_2.0.0       
    [70] plyr_1.8.9            MatrixGenerics_1.24.0

# References

<div id="refs" class="references csl-bib-body hanging-indent">

<div id="ref-mofa2" class="csl-entry">

Argelaguet, Ricard, Damien Arnol, Danila Bredikhin, et al. 2020. “MOFA+:
A Statistical Framework for Comprehensive Integration of Multi-Modal
Single-Cell Data.” *Genome Biology* 21 (1): 111.
<https://doi.org/10.1186/s13059-020-02015-1>.

</div>

</div>

# Simulation study: tidy tables of the deconvolution results


- [Purpose](#purpose)
- [Workflow overview](#workflow-overview)
- [Inputs](#inputs)
- [Outputs](#outputs)
- [Methodological decisions](#methodological-decisions)
- [Analysis](#analysis)
  - [Packages and settings](#packages-and-settings)
  - [Step 1 — Find the results](#step-1--find-the-results)
  - [Step 2 — One record per community and
    scenario](#step-2--one-record-per-community-and-scenario)
  - [Step 3 — Checks](#step-3--checks)
  - [Step 4 — Save the tables](#step-4--save-the-tables)
  - [Step 5 — Archive the raw results](#step-5--archive-the-raw-results)
- [Output files](#output-files)
- [Session information](#session-information)

# Purpose

This document turns the deconvolution results of `01_Simulations.qmd`
into two tidy tables that the figures of `03_Figures_and_abundance.qmd`
use. It compares each estimated community $\hat{\mathbf w}$ with the
true community $\mathbf w_{\mathrm{ref}}$ of the ground truth and checks
that the results are complete and consistent.

# Workflow overview

```mermaid
flowchart TD
    A["results/deconvolution_DISTRIBUTION_kK.rds<br>(12 files, 01_Simulations.qmd)<br>or results/deconvolution_results.tar"] --> C["One record per community<br>and scenario"]
    B["results/ground_truth_communities.csv<br>(00_Ground_truth.qmd)"] --> C
    C --> D["Completeness and<br>consistency checks"]
    D --> E["results/simulation_summary.csv"]
    D --> F["results/solution_abundance_summary.csv"]
    D --> G["results/deconvolution_results.tar<br>(raw results, compressed)"]
```

# Inputs

| Input | File / object | Description |
|----|----|----|
| Deconvolution results | `results/deconvolution_<distribution>_k<k>.rds` | 12 files from `01_Simulations.qmd`: estimates, errors and difficulty descriptors of every community and dictionary scenario. The repository keeps them only inside `results/deconvolution_results.tar` (see below); **unpack the archive before running this document** |
| Ground-truth communities | `results/ground_truth_communities.csv` | True abundances of every community (`00_Ground_truth.qmd`) |
| Helper functions | `src/simulationUtils.R` | Taxon recovery, number of taxa carrying a fraction of the abundance, scenario class |
| Parameter | header of this document | `allow_partial`: when `false` (default), all 12 result files must be present |

# Outputs

| Output | Type | Description |
|----|----|----|
| `results/simulation_summary.csv` | table | One row per community and dictionary scenario: errors, richness, taxon recovery, dictionary size and difficulty (columns below) |
| `results/solution_abundance_summary.csv` | table | One row per successful solution: how the estimated abundance is spread over taxa (counts above abundance cut-offs, taxa carrying 50–99 % of the abundance) |
| `results/deconvolution_results.tar` | archive | The 12 raw result files, recompressed (xz) and packed into one file for the repository. Made by this document; see “Raw results and their archive” |
| `results/sessionInfo_02_Tidy_results.txt`, `results/readme_02_Tidy_results.txt` | text | R environment and description of the files |

# Methodological decisions

- **Unit of analysis.** A *solution* is the deconvolution of one
  ground-truth community under one dictionary scenario (see
  `01_Simulations.qmd`). Each combination of distribution, richness $k$,
  community (`iteration`) and scenario is one row.
- **Metrics.** Columns of `simulation_summary.csv`:

| Column | Meaning |
|----|----|
| `predErr` | Relative error of the reconstructed metabolic profile, $\lVert \mathbf d_{\mathrm{ref}} - \hat{\mathbf d}\rVert / \lVert \mathbf d_{\mathrm{ref}}\rVert$, from `deconvoluteCORE()` |
| `estErr` | Relative error of the estimated composition, $\lVert \mathbf w_{\mathrm{ref}} - \hat{\mathbf w}\rVert / \lVert \mathbf w_{\mathrm{ref}}\rVert$ |
| `kHat` | Number of taxa with non-zero estimated abundance |
| `taxon_recall`, `taxon_precision` | Share of the true taxa that are estimated, and share of the estimated taxa that are true |
| `n_admissible`, `fractionDeleted` | Size of the dictionary available to the algorithm, and the share of the 6,252 bacteria that the scenario deleted |
| `SCORE`, `MINS_min`, `MINS_mean`, `MINS_median`, `MINS_max` | Distance from the true taxa to the nearest bacterium left in the dictionary: abundance-weighted mean (`SCORE`) and summary of the per-taxon distances (`MINS`). 0 means that an identical profile is available. |

- **Successful solutions.** Only solutions with status `ok` have errors
  and estimates. Solutions with status `empty_dictionary` (every
  bacterium deleted) or `error` stay in the table with missing metrics,
  so that the figures can state how many solutions each scenario has.
  The solver status (`optimal` or other) is kept.

- **Abundance cut-offs.** Abundances sum to 100, so a cut-off of 0.01
  means 0.01 % of the community.

- **Raw results and their archive.** The 12 `.rds` files are large and
  are intermediate results, so the repository stores them in one
  archive, `results/deconvolution_results.tar`, and the `.rds` files
  themselves are not committed (add
  `docs/0_ResultsSimulation/results/deconvolution_*.rds` to
  `.gitignore`). **To run this document from a fresh copy of the
  repository, unpack the archive first**, from the folder
  `docs/0_ResultsSimulation/results/`:

  ``` bash
  tar -xf deconvolution_results.tar
  ```

  or, in R, `untar("deconvolution_results.tar", exdir = ".")` in the
  same folder. The document stops with this instruction if the `.rds`
  files are missing. After a new run of `01_Simulations.qmd`, this
  document makes a new archive.

# Analysis

## Packages and settings

``` r
library(dplyr)
```

    Attaching package: 'dplyr'

    The following objects are masked from 'package:stats':

        filter, lag

    The following objects are masked from 'package:base':

        intersect, setdiff, setequal, union

``` r
source(file.path(src_dir, "simulationUtils.R"))

allow_partial <- isTRUE(params$allow_partial)

abundance_cutoffs <- c("0" = 0, "1e-8" = 1e-8, "1e-6" = 1e-6, "1e-4" = 1e-4,
                       "0.01" = 0.01, "0.1" = 0.1, "1" = 1)
cumulative_fractions <- c("50pct" = 0.50, "90pct" = 0.90, "95pct" = 0.95, "99pct" = 0.99)
```

## Step 1 — Find the results

``` r
gt_file <- file.path(output_dir, "ground_truth_communities.csv")
stopifnot(file.exists(gt_file))

gt_table <- read.csv(gt_file, stringsAsFactors = FALSE)
gt_md5 <- unname(tools::md5sum(gt_file))

# One named vector (non-zero abundances) per community
gt_key <- paste(gt_table$distribution, gt_table$k, gt_table$iteration, sep = "|")
gt_by_key <- split(setNames(gt_table$abundance, gt_table$taxon), gt_key)

expected_files <- unique(sprintf("deconvolution_%s_k%03d.rds", gt_table$distribution, gt_table$k))
found_files <- intersect(expected_files, list.files(output_dir))

missing_files <- setdiff(expected_files, found_files)
archive_file <- file.path(output_dir, "deconvolution_results.tar")
if (length(missing_files) > 0) {
  msg <- paste("Missing result files:", paste(missing_files, collapse = ", "))
  if (file.exists(archive_file)) {
    msg <- paste0(msg, "\nThe raw results are in the archive ", archive_file,
                  ". Unpack it first, in the folder ", output_dir, ":\n",
                  "  tar -xf deconvolution_results.tar\n",
                  "or in R: untar(\"deconvolution_results.tar\", exdir = \".\")")
  }
  if (allow_partial) warning(msg) else stop(msg)
}

data.frame(expected = length(expected_files), found = length(found_files))
```

      expected found
    1       12    12

## Step 2 — One record per community and scenario

``` r
summary_rows <- list()
solution_rows <- list()

for (file in found_files) {

  cell <- readRDS(file.path(output_dir, file))

  # The results must come from the ground truth in results/
  stopifnot(identical(cell$ground_truth_md5, gt_md5))

  for (it in names(cell$records)) {

    wRef <- gt_by_key[[paste(cell$distribution, cell$k, it, sep = "|")]]
    stopifnot(!is.null(wRef), length(wRef) == cell$k)

    for (sc in names(cell$records[[it]])) {

      r <- cell$records[[it]][[sc]]
      ok <- identical(r$status, "ok")

      tax <- if (ok) calculate_taxonomic_metrics(wRef, r$wHat) else
        list(n_true = cell$k, n_hat = NA_integer_, n_shared_hat_true = NA_integer_,
             taxon_recall = NA_real_, taxon_precision = NA_real_)

      mins <- as.numeric(r$MINS)
      mins <- mins[is.finite(mins)]
      has_mins <- length(mins) > 0

      summary_rows[[length(summary_rows) + 1]] <- data.frame(
        distribution        = cell$distribution,
        k_true              = cell$k,
        iteration           = as.integer(it),
        scenario            = sc,
        scenario_class      = classify_scenario(sc),
        distanceThreshold   = r$distanceThreshold,
        status              = r$status,
        solver_status       = if (is.null(r$solver_status)) NA_character_ else r$solver_status,
        predErr             = if (ok) r$predErr else NA_real_,
        estErr              = if (ok) r$estErr else NA_real_,
        kHat                = if (ok) r$kHat else NA_integer_,
        n_hat               = tax$n_hat,
        n_shared_hat_true   = tax$n_shared_hat_true,
        taxon_recall        = tax$taxon_recall,
        taxon_precision     = tax$taxon_precision,
        n_admissible        = r$numOfSmatReducedCol,
        fractionDeleted     = r$fractionDeleted,
        SCORE               = r$SCORE,
        MINS_min            = if (has_mins) min(mins) else NA_real_,
        MINS_mean           = if (has_mins) mean(mins) else NA_real_,
        MINS_median         = if (has_mins) median(mins) else NA_real_,
        MINS_max            = if (has_mins) max(mins) else NA_real_,
        total_wHat          = if (ok) sum(r$wHat) else NA_real_,
        stringsAsFactors = FALSE
      )

      if (ok) {
        hat <- sort(r$wHat[r$wHat > 0], decreasing = TRUE)
        ref <- sort(wRef[wRef > 0], decreasing = TRUE)

        counts <- sapply(abundance_cutoffs, function(cut) sum(hat > cut))
        names(counts) <- paste0("n_wHat_gt_", names(abundance_cutoffs))

        frac_hat <- sapply(cumulative_fractions, function(f) get_n_for_fraction(hat, f))
        names(frac_hat) <- paste0("n_wHat_for_", names(cumulative_fractions))

        frac_ref <- sapply(cumulative_fractions, function(f) get_n_for_fraction(ref, f))
        names(frac_ref) <- paste0("n_wRef_for_", names(cumulative_fractions))

        solution_rows[[length(solution_rows) + 1]] <- data.frame(
          distribution = cell$distribution, k_true = cell$k, iteration = as.integer(it),
          scenario = sc, scenario_class = classify_scenario(sc),
          distanceThreshold = r$distanceThreshold, predErr = r$predErr,
          as.list(counts), as.list(frac_hat), as.list(frac_ref),
          max_wHat = max(hat), median_positive_wHat = median(hat),
          stringsAsFactors = FALSE, check.names = FALSE
        )
      }
    }
  }

  rm(cell)
}

simulation_summary <- bind_rows(summary_rows)
solution_abundance_summary <- bind_rows(solution_rows)
rm(summary_rows, solution_rows)

c(solutions = nrow(simulation_summary), successful = nrow(solution_abundance_summary))
```

     solutions successful 
         14400      10756 

## Step 3 — Checks

``` r
# Every community of the ground truth has a record for every scenario
n_scenarios <- length(unique(simulation_summary$scenario))
cells_found <- gt_table[
  paste0("deconvolution_", gt_table$distribution, "_k", sprintf("%03d", gt_table$k), ".rds") %in% found_files,
  c("distribution", "k", "iteration")]
expected_rows <- nrow(unique(cells_found)) * n_scenarios
stopifnot(nrow(simulation_summary) == expected_rows,
          !anyDuplicated(simulation_summary[c("distribution", "k_true", "iteration", "scenario")]))

ok_rows <- simulation_summary$status == "ok"

# Successful solutions have finite errors and the right number of true taxa
stopifnot(all(is.finite(simulation_summary$predErr[ok_rows])),
          all(is.finite(simulation_summary$estErr[ok_rows])))

# The estimated abundances sum to (almost) 100: the solver constrains the sum
# to 100 and weights below 1e-5 are then set to zero
sum_deviation <- max(abs(simulation_summary$total_wHat[ok_rows] - 100))

# Scenario sizes: the dictionary of `potentialIsEqActive` has exactly k bacteria
stopifnot(all(with(simulation_summary[simulation_summary$scenario == "potentialIsEqActive", ],
                   n_admissible == k_true)))

knitr::kable(as.data.frame(table(
  scenario = simulation_summary$scenario,
  status = simulation_summary$status
)) |> tidyr::pivot_wider(names_from = status, values_from = Freq))
```

| scenario            | empty_dictionary |   ok |
|:--------------------|-----------------:|-----:|
| delSetIsEqActive    |                0 | 1200 |
| distbasedDelSet010  |                0 | 1200 |
| distbasedDelSet020  |                0 | 1200 |
| distbasedDelSet030  |                0 | 1200 |
| distbasedDelSet040  |                0 | 1200 |
| distbasedDelSet050  |               44 | 1156 |
| distbasedDelSet060  |              473 |  727 |
| distbasedDelSet070  |              808 |  392 |
| distbasedDelSet080  |             1119 |   81 |
| distbasedDelSet090  |             1200 |    0 |
| potentialIsEqActive |                0 | 1200 |
| zero                |                0 | 1200 |

``` r
knitr::kable(as.data.frame(table(status = simulation_summary$status,
                                 solver_status = simulation_summary$solver_status,
                                 useNA = "ifany")) |> filter(Freq > 0), row.names = FALSE)
```

| status           | solver_status      |  Freq |
|:-----------------|:-------------------|------:|
| ok               | optimal            | 10575 |
| ok               | optimal_inaccurate |    47 |
| ok               | user_limit         |   134 |
| empty_dictionary | NA                 |  3644 |

All 14400 expected solutions are present, 10756 of them successful. The
estimated abundances of the successful solutions sum to 100 within 0.016
(weights below `1e-5` were set to zero by the solver step). Solutions
that are not `ok` are listed above by status; they have missing metrics
and are left out of the summaries of `03_Figures_and_abundance.qmd`.

## Step 4 — Save the tables

``` r
write.csv(simulation_summary, file.path(output_dir, "simulation_summary.csv"),
          row.names = FALSE)
write.csv(solution_abundance_summary,
          file.path(output_dir, "solution_abundance_summary.csv"), row.names = FALSE)

file.info(file.path(output_dir, c("simulation_summary.csv",
                                  "solution_abundance_summary.csv")))["size"]
```

                                                                                                       size
    C:/deconvolve_FULLvignette-main/docs/0_ResultsSimulation/results/simulation_summary.csv         2943056
    C:/deconvolve_FULLvignette-main/docs/0_ResultsSimulation/results/solution_abundance_summary.csv 1653118

## Step 5 — Archive the raw results

The 12 `.rds` files are recompressed with `xz` and packed into one tar
file, which is what the repository keeps. The `.rds` files stay in
`results/`; they are not deleted. The archive is made only when all 12
files are present.

``` r
if (!allow_partial) {
  staging <- file.path(tempdir(), "deconvolution_archive")
  unlink(staging, recursive = TRUE)
  dir.create(staging)

  for (f in found_files) {
    saveRDS(readRDS(file.path(output_dir, f)), file.path(staging, f), compress = "xz")
  }

  old_wd <- setwd(staging)
  utils::tar(archive_file, files = found_files, compression = "none", tar = "internal")
  setwd(old_wd)

  # The archive must give back the same objects
  check_dir <- file.path(tempdir(), "deconvolution_archive_check")
  unlink(check_dir, recursive = TRUE)
  untar(archive_file, exdir = check_dir)
  stopifnot(setequal(list.files(check_dir), found_files),
            all(sapply(found_files, function(f)
              identical(readRDS(file.path(check_dir, f)), readRDS(file.path(output_dir, f))))))

  sizes_mb <- c(rds = sum(file.size(file.path(output_dir, found_files))),
                archive = file.size(archive_file)) / 1024^2
  round(sizes_mb, 1)
}
```

        rds archive 
       15.1    11.8 

The sizes above are in MB: the 12 `.rds` files as written by
`01_Simulations.qmd`, and the archive.

# Output files

``` r
if (!allow_partial) {
  writeLines(c(
    "Chapter 0_ResultsSimulation, document 02_Tidy_results.qmd",
    "",
    "simulation_summary.csv             one row per community and dictionary scenario: status, errors (predErr, estErr), kHat, taxon recall and precision, dictionary size, fraction deleted, SCORE and MINS summaries",
    "solution_abundance_summary.csv     one row per successful solution: number of estimated taxa above abundance cut-offs and number of taxa carrying 50, 90, 95 and 99 % of the abundance",
    "deconvolution_results.tar          the 12 raw deconvolution_<distribution>_k<k>.rds files (xz-compressed) from 01_Simulations.qmd. The repository keeps this archive instead of the .rds files. Unpack it before running 02_Tidy_results.qmd from a fresh copy: in this folder run  tar -xf deconvolution_results.tar",
    "sessionInfo_02_Tidy_results.txt    R environment of the last run of 02_Tidy_results.qmd"
  ), file.path(output_dir, "readme_02_Tidy_results.txt"))
}
```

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
    [1] dplyr_1.2.1

    loaded via a namespace (and not attached):
     [1] digest_0.6.39     tidyr_1.3.2       R6_2.6.1          fastmap_1.2.0    
     [5] tidyselect_1.2.1  xfun_0.59         magrittr_2.0.5    glue_1.8.1       
     [9] tibble_3.3.1      knitr_1.51        pkgconfig_2.0.3   htmltools_0.5.9  
    [13] generics_0.1.4    rmarkdown_2.31    lifecycle_1.0.5   cli_3.6.6        
    [17] vctrs_0.7.3       withr_3.0.2       compiler_4.6.1    purrr_1.2.2      
    [21] rstudioapi_0.19.0 tools_4.6.1       pillar_1.11.1     evaluate_1.0.5   
    [25] yaml_2.3.12       otel_0.2.0        rlang_1.3.0       jsonlite_2.0.0   

``` r
if (!allow_partial) {
  writeLines(capture.output(sessionInfo()),
             file.path(output_dir, "sessionInfo_02_Tidy_results.txt"))
}
```

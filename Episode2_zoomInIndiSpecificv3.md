# Zoom In in individual specific trajectory
Maria Persico
2026-05-14

- [<span class="toc-section-number">1</span> Why this (patient’s
  embedding) and not that other is the best `attractor` for the
  trajectory toward the
  disease?](#why-this-patients-embedding-and-not-that-other-is-the-best-attractor-for-the-trajectory-toward-the-disease)
  - [<span class="toc-section-number">1.1</span> Set up](#set-up)
- [<span class="toc-section-number">2</span> Inspect deconvolution
  results structure and post process results
  structures](#inspect-deconvolution-results-structure-and-post-process-results-structures)
- [<span class="toc-section-number">3</span> Analysis of bacterial
  driver attribution for KEGG modules shift in coverage as a way to
  understand the algorithmic logic in choosing the best patient
  attractor.](#analysis-of-bacterial-driver-attribution-for-kegg-modules-shift-in-coverage-as-a-way-to-understand-the-algorithmic-logic-in-choosing-the-best-patient-attractor)
  - [<span class="toc-section-number">3.1</span> the attribution
    analysis, exploring KOs
    shifts](#the-attribution-analysis-exploring-kos-shifts)
  - [<span class="toc-section-number">3.2</span> the biological
    narrative:](#the-biological-narrative)
  - [<span class="toc-section-number">3.3</span> Plots for attribution
    ananlysis](#sec-attribAnalysis)
- [<span class="toc-section-number">4</span> Inspect deconvolution
  results by the visualization functions: heatmaps and
  lollipops](#inspect-deconvolution-results-by-the-visualization-functions-heatmaps-and-lollipops)
  - [<span class="toc-section-number">4.1</span> The lasagna plot to
    explore the trajectories `hea23_pat11` and `hea23_pat8`: connecting
    plausible recontructed metabolic potentials with bacteria drivers
    and their contributed metabolites in the context of
    `PRMT model`.](#the-lasagna-plot-to-explore-the-trajectories-hea23_pat11-and-hea23_pat8-connecting-plausible-recontructed-metabolic-potentials-with-bacteria-drivers-and-their-contributed-metabolites-in-the-context-of-prmt-model)

# Why this (patient’s embedding) and not that other is the best `attractor` for the trajectory toward the disease?

Are there reasons or hypothesis able to suggest why patient 11 is the
attractor for individual 23 whereas patient 8 (although closest in the
PCs space has been penalized by our deconvolution procedure ending up
with a worse prediction error? The last analysis shown in EpisodeOne
markdown document suggests a direction to try to address such
fundamental question: in fact, based on the selection performed by the
algorithm (i.e. inclusion of new taxa not present in the original taxa
selection of a specific individual or depletion of taxa originally
present in the start community) we can observe shifts in KOs based
coverage of KEGG modules. To come back and read again `EpisodeOne` see
<https://github.com/persicomaria/deconvolve_FULLvignette/blob/main/Episode1_overview_hexbin_pcaBiplot_tableKeggModGainLostv4.md>.

## Set up

When you click the **Render** button a document will be generated that
includes both content and the output of embedded code. You can embed
code like this:

``` r
options(repr.plot.width = 20, repr.plot.height = 20)

## ----setup, include=FALSE---------------------------------------------------------------------------------------
knitr::opts_chunk$set(echo = TRUE)
PROJECT_ROOT <- "/home/maria/deconvolve_github_persicomaria/FULL/codechuncks"
PROJECT_ROOT2 <- "/home/maria/deconvolve_github_persicomaria/FULL/codechuncks/"
#setwd(PROJECT_ROOT)


knitr::opts_knit$set(root.dir = PROJECT_ROOT2)
#"/home/maria/deconvolve_github_persicomaria/FULL/codechuncks/"
library(ggplot2)
library(ggrepel)
library(dplyr)
library(tibble)
library(cowplot)   # for plot_grid (optional annotation table)
```

# Inspect deconvolution results structure and post process results structures

You can add options to executable code like this

``` r
# =============================================================================
# lasagnaPlot_usage_examples.R
#
# Usage examples for the Lasagna Plot visualisation pipeline.
# Source lasagnaPlot_sources.R before running any section.
#
# Sections
#   1. Library loading and project paths
#   2. Load deconvolution results for a specific pair
#   3. Prepare wSmat and metadata
#   4. Define zoom sets
#   5. Full-resolution run  (sample_size = NULL)
#   6. Readable sub-sampled run  (sample_size controls rows and columns)
#   7. drawLasagna (four-panel horizontal layout)
#   8. drawLasagnaByFactorSubgroups (single heatmap split by factor)
#   9. compareMetabolicContributions (downstream analysis)
#
# Authors: Maria Persico and Eva Budinska.
# Last modified: 2026-05
# =============================================================================


# =============================================================================
# SECTION 1 — Libraries and paths
# =============================================================================

library(ComplexHeatmap)
library(circlize)
library(RColorBrewer)
library(grid)
library(stringr)
library(lsa)
library(dendextend)

# ---- project root -----------------------------------------------------------
PROJECT_ROOT <- "/home/maria/deconvolve_github_persicomaria/FULL/codechuncks"
setwd(PROJECT_ROOT)

# ---- source the function definitions ----------------------------------------
source(file.path(PROJECT_ROOT, "src", "lasagnaPlot_sources.v2.R"))


# =============================================================================
# SECTION 2 — Load look-up tables (taxon names, chemical names)
# =============================================================================

load(file.path(PROJECT_ROOT, "DataRR", "newNAMSnewNAMSinv.rda"))
# → newNAMS : named character vector  taxon_id → display name
# → newNAMSinv : inverse mapping

load(file.path(PROJECT_ROOT, "Data", "CHEMnamsKEGGCMPDwithGlycansWithInv.rda"))
# → CHEMnamsKEGGCMPD : named character vector  KEGG_id → chemical name


# =============================================================================
# SECTION 3 — Identify the pair of interest and load deconvolution results
# =============================================================================

# ---- prediction-error matrix for healthy subjects vs patients ---------------
load(file.path(PROJECT_ROOT, "DataRR", "pred_err_matrix.rda"))
PEMB <- pred_err_matrix[paste0("hea", 1:32), paste0("pat", 1:22)]

# Closest patient for each healthy subject
closestB        <- apply(PEMB, 1, function(x) names(sort(x))[1])
closestB.values <- apply(PEMB, 1, function(x) sort(x)[1])
closestB.df     <- data.frame(
  source = names(closestB),
  target = as.vector(closestB),
  values = as.vector(closestB.values)
)

indiStringPairs <- paste(names(closestB), as.vector(closestB), sep = "_")

# ---- file-name lists --------------------------------------------------------
rda_dir <- file.path(PROJECT_ROOT, "ReverseB_Smat_18Sept2025")

fileNameList_result <- setNames(
  file.path(rda_dir,
            paste0("dcvltn_WvecRescaled_Smat18Sept2025_", indiStringPairs, ".rda")),
  indiStringPairs
)

fileNameList_result2 <- setNames(
  file.path(rda_dir,
            paste0("proc_res_WvecRescaled_ReverseB_smat18Sept2025_",
                   indiStringPairs, ".rda")),
  indiStringPairs
)

# ---- select a pair and load -------------------------------------------------
indiStringPairOfInterest <- "hea23_pat11"

load(fileNameList_result[indiStringPairOfInterest])
deconvoluteRes <- result   # list element produced by OMP deconvolution

load(fileNameList_result2[indiStringPairOfInterest])
# result2 contains: wSmatHat, wSmatStart, wSmatRef, wHat, wStart, wRef,
#                   subgroups, finalSelectionOfBacteria, pcatoolsRes,
#                   final_variables_cmpds


colnames(result2$wSmatHat)   <- paste0(colnames(result2$wSmatHat),   "_hat")
colnames(result2$wSmatStart) <- paste0(colnames(result2$wSmatStart), "_start")
colnames(result2$wSmatRef)   <- paste0(colnames(result2$wSmatRef),   "_ref")

wSmat <- cbind(result2$wSmatHat, result2$wSmatStart, result2$wSmatRef)
cmpds <- result2$final_variables_cmpds
```

The `echo: false` option disables the printing of code (only output is
displayed).

# Analysis of bacterial driver attribution for KEGG modules shift in coverage as a way to understand the algorithmic logic in choosing the best patient attractor.

If you have already reproduced the code provided in `EpisodeOne` you
have everything you need already in memory: In fact, the three w-vectors
and kosByspe give you the full causal chain from abundance change → KO
bag change → module activity change. Let imagine that we want to compare
the KEGG modules shift in coverage in the trajectories derived for \*
the individual `hea23` computationally paired with patient `pat11` (best
attractor according to the `prediction error` metric). \* the individual
`hea23` computationally paired with patient `pat8` (worse attractor
according to the `prediction error` metric).

``` r
# =============================================================================
# whyThisAndNotThat.R
#
# PURPOSE: Compare two competing trajectories for the same source individual
#          (hea23_pat8  vs  hea23_pat11) and build hypotheses explaining why
#          the deconvolution algorithm preferred one over the other, using
#          KEGG-module step-level and taxon-level evidence.
#
# STRUCTURE:
#   PART 1 – Preamble  : run attribution for both pairs, save two CSV pairs
#   PART 2 – Analysis  : load CSVs, run 4-stage comparative analysis
#
# DEPENDENCIES: tidyverse, ggplot2, patchwork
#               kegg_driver_attribution_source.R (sourced below)
# =============================================================================

setwd("~/deconvolve_github_persicomaria/FULL/clean_codechuncks")
source("src/kegg_driver_attribution_source.R")

library(tidyverse)
library(ggplot2)
library(patchwork)

# ── Shared constants ──────────────────────────────────────────────────────────
COVERAGE_THRESHOLD <- 0.8
BASE_DIR <- "/home/maria/deconvolve_github_persicomaria/FULL/codechuncks/ReverseB_Smat_18Sept2025"
OUT_DIR  <- "output/attribution"
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

# The two pairs we are comparing
PAIR_BETTER <- "hea23_pat11"   # lower  prediction error
PAIR_WORSE  <- "hea23_pat8"    # higher prediction error

PAIRS <- c(PAIR_WORSE, PAIR_BETTER)

# ── Build error_df from pred_err_matrix + meta_df ────────────────────────────
# pred_err_matrix : rows = source (hea*), columns = target (pat* or hea*)
#                   access as pred_err_matrix["hea23", "pat8"]
# meta_df         : one row per best pair, columns include pred_err, CRC_stage
#                   rownames are pair_ids (e.g. "hea23_pat11")

stopifnot(exists("pred_err_matrix"),
          exists("meta_df"),
          all(c("pred_err", "CRC_stage") %in% names(meta_df)))

# Helper: parse "hea23_pat8" → source = "hea23", target = "pat8"
parse_pair <- function(pair_id) {
  parts <- str_match(pair_id, "^(hea\\d+)_(pat\\d+)$")
  list(source = parts[, 2], target = parts[, 3])
}

# Extract prediction errors for the two competing trajectories from the matrix
error_df <- map_dfr(PAIRS, function(pid) {
  p      <- parse_pair(pid)
  src    <- p$source   # e.g. "hea23"
  tgt    <- p$target   # e.g. "pat8"

  stopifnot(src %in% rownames(pred_err_matrix),
            tgt %in% colnames(pred_err_matrix))

  err <- pred_err_matrix[src, tgt]

  # Pull CRC_stage from meta_df if this pair appears there, else NA
  crc_stage <- if (pid %in% rownames(meta_df)) {
    meta_df[pid, "CRC_stage"]
  } else {
    # The worse pair may not be in meta_df; look up by patient column instead
    stage_row <- meta_df |> filter(patient == tgt)
    if (nrow(stage_row) > 0) stage_row$CRC_stage[1] else NA_character_
  }

  tibble(pair_id    = pid,
         source     = src,
         target     = tgt,
         pred_error = as.numeric(err),
         CRC_stage  = crc_stage)
})

cat("\n── Prediction errors for the two competing trajectories ─────\n")
```


    ── Prediction errors for the two competing trajectories ─────

``` r
print(error_df, width = 80)
```

    # A tibble: 2 × 5
      pair_id     source target pred_error CRC_stage
      <chr>       <chr>  <chr>       <dbl> <ord>    
    1 hea23_pat8  hea23  pat8      0.0216  ii       
    2 hea23_pat11 hea23  pat11     0.00989 ii       

``` r
cat(sprintf("\n  Δ pred_error (%s − %s) = %.6f\n\n",
            PAIR_WORSE, PAIR_BETTER,
            diff(error_df$pred_error[match(PAIRS, error_df$pair_id)])))
```


      Δ pred_error (hea23_pat8 − hea23_pat11) = -0.011661

## the attribution analysis, exploring KOs shifts

``` r
# =============================================================================
# ── PART 1 : PREAMBLE – attribution for both pairs ───────────────────────────
# =============================================================================

# Helper: load a single variable from a per-pair .rda result file
load_vector_single <- function(var_name, pair_id) {
  fpath <- file.path(BASE_DIR,
                     paste0("dcvltn_WvecRescaled_Smat18Sept2025_", pair_id, ".rda"))
  if (!file.exists(fpath)) stop("File not found: ", fpath)
  tmp_env <- new.env(parent = emptyenv())
  load(fpath, envir = tmp_env)
  if (!exists("result", envir = tmp_env)) stop("No 'result' object in: ", fpath)
  tmp_env$result[[var_name]]
}

# Ensure w-vectors are present for every pair we need
for (pid in PAIRS) {

  # wStart
  if (is.null(wstart_list[[pid]])) {
    message("Loading wStart for ", pid, " from disk …")
    loaded <- load_vector_single("wStart", pid)
    if (is.null(loaded)) stop("wStart could not be loaded for pair: ", pid)
    wstart_list[[pid]] <- loaded
  }

  # wHat
  if (is.null(what_list[[pid]])) {
    message("Loading wHat for ", pid, " from disk …")
    loaded <- load_vector_single("wHat", pid)
    if (is.null(loaded)) stop("wHat could not be loaded for pair: ", pid)
    what_list[[pid]] <- loaded
  }

  cat(sprintf("  [%s]  w_start entries: %d  |  w_est entries: %d\n",
              pid,
              sum(wstart_list[[pid]] != 0),
              sum(what_list[[pid]]   != 0)))
}
```

      [hea23_pat8]  w_start entries: 63  |  w_est entries: 46
      [hea23_pat11]  w_start entries: 63  |  w_est entries: 48

``` r
# ── Run triplet + attribution for each pair ───────────────────────────────────

run_attribution <- function(pid) {

  triplet_name <- paste0("triplet_", gsub("-", "_", pid))

  if (!exists(triplet_name)) {
    assign(triplet_name,
           triplet_module_analysis(
             pair_id            = pid,
             wstart_list        = wstart_list,
             what_list          = what_list,
             wref_list          = wref_list,
             kosByspe           = kosbyspe,
             detailed_flat      = detailed_flat,
             coverage_threshold = COVERAGE_THRESHOLD
           ),
           envir = .GlobalEnv)
  }

  triplet_df <- get(triplet_name)

  # attribute_pair() resolves w_start and w_est from the calling environment,
  # so we assign them explicitly in the global environment before each call.
  assign("w_start", wstart_list[[pid]], envir = .GlobalEnv)
  assign("w_est",   what_list[[pid]],   envir = .GlobalEnv)

  message(sprintf("  w_start non-zero: %d  |  w_est non-zero: %d",
                  sum(w_start != 0), sum(w_est != 0)))

  attr_out <- attribute_pair(
    pair_id                  = pid,
    triplet_df               = triplet_df,
    wstart_list              = wstart_list,
    what_list                = what_list,
    kosByspe                 = kosbyspe,
    detailed_flat            = detailed_flat,
    coverage_threshold       = COVERAGE_THRESHOLD,
    traj_classes_of_interest = c("gained_toward_ref",
                                 "gained_only_in_estimated",
                                 "lost_in_trajectory",
                                 "lost_by_deconvolution_but_in_ref")
  )

  # ── taxon changes ──────────────────────────────────────────────────────────
  taxon_chg <- get_taxon_changes(wstart_list[[pid]], what_list[[pid]])

  message("\n══ Taxon changes: ", pid, " ══")
  message(sprintf("  gained    : %d", sum(taxon_chg$change_type == "gained")))
  message(sprintf("  lost      : %d", sum(taxon_chg$change_type == "lost")))
  message(sprintf("  increased : %d", sum(taxon_chg$change_type == "increased")))
  message(sprintf("  decreased : %d", sum(taxon_chg$change_type == "decreased")))
  message(strrep("─", 48))

  write_csv(
    taxon_chg |> mutate(across(where(is.numeric), ~ round(.x, 6))),
    file.path(OUT_DIR, paste0(pid, "_taxon_changes.csv"))
  )

  # ── flatten list-columns before saving ────────────────────────────────────
  step_flat <- attr_out$step_detail |>
    mutate(
      pair_id         = pid,
      step_kos        = map_chr(step_kos,        ~ paste(.x, collapse = "|")),
      kos_gained_here = map_chr(kos_gained_here,  ~ paste(.x, collapse = "|")),
      kos_lost_here   = map_chr(kos_lost_here,    ~ paste(.x, collapse = "|")),
      marginal_kos    = map_chr(marginal_kos,     ~ paste(.x, collapse = "|")),
      marginal_taxa   = map_chr(marginal_taxa,    ~ paste(.x, collapse = "|"))
    )

  mod_flat <- attr_out$module_summary |>
    mutate(
      pair_id          = pid,
      all_marginal_taxa = map_chr(all_marginal_taxa, ~ paste(.x, collapse = "|")),
      all_marginal_kos  = map_chr(all_marginal_kos,  ~ paste(.x, collapse = "|"))
    )

  write_csv(step_flat, file.path(OUT_DIR, paste0(pid, "_step_detail.csv")))
  write_csv(mod_flat,  file.path(OUT_DIR, paste0(pid, "_module_summary.csv")))

  message("Saved CSVs for ", pid)

  list(step_detail    = step_flat,
       module_summary = mod_flat,
       taxon_changes  = taxon_chg)
}

attr_list <- setNames(lapply(PAIRS, run_attribution), PAIRS)

# =============================================================================
# ── PART 2 : ANALYSIS – 4-stage comparative workflow ─────────────────────────
# =============================================================================
# From here the code works purely from the flat CSV data frames produced above.
# Each stage adds columns to a growing comparison table and prints findings.

# ── Convenience: bind step_detail for both pairs ──────────────────────────────
steps_all <- bind_rows(
  attr_list[[PAIR_WORSE]]$step_detail,
  attr_list[[PAIR_BETTER]]$step_detail
) |>
  mutate(pair_id = factor(pair_id, levels = c(PAIR_WORSE, PAIR_BETTER)))

mods_all <- bind_rows(
  attr_list[[PAIR_WORSE]]$module_summary,
  attr_list[[PAIR_BETTER]]$module_summary
) |>
  mutate(pair_id = factor(pair_id, levels = c(PAIR_WORSE, PAIR_BETTER)))

# ── Attach prediction error ───────────────────────────────────────────────────
steps_all <- steps_all |>
  left_join(error_df, by = "pair_id")

mods_all <- mods_all |>
  left_join(error_df, by = "pair_id")

# =============================================================================
# STAGE 1 – Trajectory-level summary feature table
# =============================================================================
cat("\n\n══════════════════════════════════════════════════════════════\n")
```



    ══════════════════════════════════════════════════════════════

``` r
cat("STAGE 1 : Trajectory-level summary features\n")
```

    STAGE 1 : Trajectory-level summary features

``` r
cat("══════════════════════════════════════════════════════════════\n\n")
```

    ══════════════════════════════════════════════════════════════

``` r
# For each pair, summarise across ALL flip_direction categories
traj_summary <- steps_all |>
  group_by(pair_id, pred_error) |>
  summarise(
    n_steps_total   = n(),
    n_gained        = sum(flip_direction == "gained"),
    n_lost          = sum(flip_direction == "lost"),
    n_stable        = sum(flip_direction == "stable"),
    pct_gained      = round(100 * n_gained / n_steps_total, 1),
    pct_lost        = round(100 * n_lost   / n_steps_total, 1),
    directionality  = round((n_gained - n_lost) / n_steps_total, 3),  # +1 = all gained, -1 = all lost
    n_modules_touched = n_distinct(module_id),
    .groups = "drop"
  )

print(traj_summary, width = 120)
```

    # A tibble: 2 × 10
      pair_id     pred_error n_steps_total n_gained n_lost n_stable pct_gained
      <chr>            <dbl>         <int>    <int>  <int>    <int>      <dbl>
    1 hea23_pat11    0.00989           131       13     29       89        9.9
    2 hea23_pat8     0.0216            135       35     13       87       25.9
      pct_lost directionality n_modules_touched
         <dbl>          <dbl>             <int>
    1     22.1         -0.122                34
    2      9.6          0.163                36

``` r
cat("\n► Interpretation guideline:\n")
```


    ► Interpretation guideline:

``` r
cat("  A trajectory with lower pred_error and lower n_gained may indicate\n")
```

      A trajectory with lower pred_error and lower n_gained may indicate

``` r
cat("  a more parsimonious deconvolution solution.\n")
```

      a more parsimonious deconvolution solution.

``` r
# =============================================================================
# STAGE 2 – Module-level comparison: which modules drive each trajectory?
# =============================================================================
cat("\n\n══════════════════════════════════════════════════════════════\n")
```



    ══════════════════════════════════════════════════════════════

``` r
cat("STAGE 2 : Module-level comparison\n")
```

    STAGE 2 : Module-level comparison

``` r
cat("══════════════════════════════════════════════════════════════\n\n")
```

    ══════════════════════════════════════════════════════════════

``` r
# 2a. Modules gained in WORSE but not BETTER (and vice versa)
gained_worse  <- steps_all |>
  filter(pair_id == PAIR_WORSE,  flip_direction == "gained") |>
  pull(module_id) |> unique()

gained_better <- steps_all |>
  filter(pair_id == PAIR_BETTER, flip_direction == "gained") |>
  pull(module_id) |> unique()

exclusive_worse  <- setdiff(gained_worse,  gained_better)
exclusive_better <- setdiff(gained_better, gained_worse)
shared_gained    <- intersect(gained_worse, gained_better)

cat(sprintf("Modules gained exclusively in %s (worse) : %d\n",  PAIR_WORSE,  length(exclusive_worse)))
```

    Modules gained exclusively in hea23_pat8 (worse) : 18

``` r
cat(sprintf("Modules gained exclusively in %s (better): %d\n",  PAIR_BETTER, length(exclusive_better)))
```

    Modules gained exclusively in hea23_pat11 (better): 6

``` r
cat(sprintf("Modules gained in BOTH                    : %d\n\n", length(shared_gained)))
```

    Modules gained in BOTH                    : 7

``` r
cat("── Exclusive to WORSE (", PAIR_WORSE, ") ─────────────────────────────\n")
```

    ── Exclusive to WORSE ( hea23_pat8 ) ─────────────────────────────

``` r
mods_all |>
  filter(pair_id == PAIR_WORSE, module_id %in% exclusive_worse) |>
  select(module_id, name, trajectory, n_steps_gained, delta_coverage,
         n_unique_marginal_taxa, n_unique_marginal_kos) |>
  arrange(desc(abs(delta_coverage))) |>
  print(n = Inf, width = 120)
```

    # A tibble: 18 × 7
       module_id name                                                     trajectory
       <chr>     <chr>                                                    <chr>     
     1 M00072    N-glycosylation by oligosaccharyltransferase             gained_on…
     2 M00151    Cytochrome bc1 complex respiratory unit                  gained_on…
     3 M00152    Cytochrome bc1 complex                                   gained_on…
     4 M00154    Cytochrome c oxidase                                     gained_on…
     5 M00095    C5 isoprenoid biosynthesis, mevalonate pathway           gained_on…
     6 M00034    Methionine salvage pathway                               gained_on…
     7 M00100    Sphingosine degradation                                  gained_on…
     8 M00338    Cysteine biosynthesis, homocysteine + serine => cysteine gained_on…
     9 M00580    Pentose phosphate pathway, archaea, fructose-6P => ribo… gained_on…
    10 M01015    GDP-Man biosynthesis, Man => GDP-Man                     gained_on…
    11 M00912    NAD biosynthesis, tryptophan => quinolinate => NAD       gained_on…
    12 M00433    Lysine biosynthesis, 2-oxoglutarate => 2-oxoadipate      gained_on…
    13 M00549    UDP-Glc biosynthesis, Glc => UDP-Glc                     gained_on…
    14 M00778    Type II polyketide backbone biosynthesis, acyl-CoA + ma… gained_on…
    15 M00035    Methionine degradation                                   gained_on…
    16 M00012    Glyoxylate cycle                                         gained_on…
    17 M00849    C5 isoprenoid biosynthesis, mevalonate pathway, archaea  gained_on…
    18 M00374    Dicarboxylate-hydroxybutyrate cycle                      gained_on…
       n_steps_gained delta_coverage n_unique_marginal_taxa n_unique_marginal_kos
                <int>          <dbl>                  <int>                 <int>
     1              1          1                          1                     2
     2              1          1                          1                     1
     3              1          1                          1                     1
     4              1          1                          1                     3
     5              5          0.714                      1                     5
     6              4          0.5                        1                     4
     7              1          0.5                        1                     1
     8              1          0.5                        1                     1
     9              1          0.5                        1                     1
    10              1          0.5                        1                     1
    11              3          0.375                      1                     3
    12              1          0.333                      1                     1
    13              1          0.333                      3                     2
    14              1          0.333                      1                     1
    15              1          0.25                       1                     1
    16              1          0.2                        1                     1
    17              1          0.167                      1                     1
    18              2          0.154                      2                     2

``` r
cat("\n── Exclusive to BETTER (", PAIR_BETTER, ") ────────────────────────────\n")
```


    ── Exclusive to BETTER ( hea23_pat11 ) ────────────────────────────

``` r
mods_all |>
  filter(pair_id == PAIR_BETTER, module_id %in% exclusive_better) |>
  select(module_id, name, trajectory, n_steps_gained, delta_coverage,
         n_unique_marginal_taxa, n_unique_marginal_kos) |>
  arrange(desc(abs(delta_coverage))) |>
  print(n = Inf, width = 120)
```

    # A tibble: 6 × 7
      module_id name                                                      trajectory
      <chr>     <chr>                                                     <chr>     
    1 M00595    Sulfur oxidation, SOX system, thiosulfate => sulfate      gained_on…
    2 M01004    UDP-Galf biosynthesis, UDP-Glc => UDP-Galf                gained_on…
    3 M00632    Galactose degradation, Leloir pathway, galactose => alph… gained_on…
    4 M00888    Galactofuranan biosynthesis, decaprenyl phosphate + UDP-… gained_on…
    5 M00573    Biotin biosynthesis, BioI pathway, long-chain-acyl-ACP =… gained_on…
    6 M00577    Biotin biosynthesis, BioW pathway, pimelate => pimeloyl-… gained_on…
      n_steps_gained delta_coverage n_unique_marginal_taxa n_unique_marginal_kos
               <int>          <dbl>                  <int>                 <int>
    1              1           1                         1                     1
    2              1           0.5                       2                     1
    3              1           0.25                      2                     1
    4              1           0.25                      1                     1
    5              1           0.2                       1                     1
    6              1           0.2                       1                     1

``` r
# 2b. Step-position distribution: are gains early or late in the module?
cat("\n── Step-index distribution for 'gained' flips ───────────────\n")
```


    ── Step-index distribution for 'gained' flips ───────────────

``` r
step_pos <- steps_all |>
  filter(flip_direction == "gained") |>
  group_by(pair_id) |>
  summarise(
    mean_step_index   = round(mean(step_index), 2),
    median_step_index = median(step_index),
    max_step_index    = max(step_index),
    .groups = "drop"
  )
print(step_pos)
```

    # A tibble: 2 × 4
      pair_id     mean_step_index median_step_index max_step_index
      <chr>                 <dbl>             <int>          <int>
    1 hea23_pat11            3.08                 3             10
    2 hea23_pat8             3.11                 2             12

``` r
cat("\n► Hypothesis: if", PAIR_BETTER, "gains steps at earlier indices,\n")
```


    ► Hypothesis: if hea23_pat11 gains steps at earlier indices,

``` r
cat("  it completes modules more efficiently (fewer steps needed).\n")
```

      it completes modules more efficiently (fewer steps needed).

``` r
# =============================================================================
# STAGE 3 – Taxa specificity and reuse (Hypotheses A & B)
# =============================================================================
cat("\n\n══════════════════════════════════════════════════════════════\n")
```



    ══════════════════════════════════════════════════════════════

``` r
cat("STAGE 3 : Taxa specificity and reuse\n")
```

    STAGE 3 : Taxa specificity and reuse

``` r
cat("══════════════════════════════════════════════════════════════\n\n")
```

    ══════════════════════════════════════════════════════════════

``` r
# Expand marginal_taxa (pipe-separated) into one row per taxon per step
steps_expanded <- steps_all |>
  filter(flip_direction == "gained") |>
  mutate(taxa_vec = str_split(marginal_taxa, "\\|")) |>
  unnest(taxa_vec) |>
  filter(taxa_vec != "")   # guard against empty strings

# 3a. Specificity score: proportion of gained steps where n_marginal_taxa == 1
specificity <- steps_all |>
  filter(flip_direction == "gained") |>
  group_by(pair_id, pred_error) |>
  summarise(
    n_gained         = n(),
    n_unambiguous    = sum(n_marginal_taxa == 1),
    specificity_score = round(n_unambiguous / n_gained, 3),   # Hypothesis B
    mean_n_taxa      = round(mean(n_marginal_taxa), 2),
    .groups = "drop"
  )

cat("── Hypothesis B : KO-assignment specificity ─────────────────\n")
```

    ── Hypothesis B : KO-assignment specificity ─────────────────

``` r
print(specificity, width = 100)
```

    # A tibble: 2 × 6
      pair_id     pred_error n_gained n_unambiguous specificity_score mean_n_taxa
      <chr>            <dbl>    <int>         <int>             <dbl>       <dbl>
    1 hea23_pat11    0.00989       13            13                 1           1
    2 hea23_pat8     0.0216        35            35                 1           1

``` r
cat("\n► Higher specificity_score in", PAIR_BETTER,
    "would support the 'unambiguous assignment' hypothesis.\n")
```


    ► Higher specificity_score in hea23_pat11 would support the 'unambiguous assignment' hypothesis.

``` r
# 3b. Taxa reuse: how many gained steps does each taxon explain?  (Hypothesis A)
taxa_reuse <- steps_expanded |>
  group_by(pair_id, taxa_vec) |>
  summarise(n_steps_explained = n(), .groups = "drop")

taxa_reuse_summary <- taxa_reuse |>
  group_by(pair_id) |>
  summarise(
    n_distinct_taxa   = n_distinct(taxa_vec),
    max_reuse         = max(n_steps_explained),
    mean_reuse        = round(mean(n_steps_explained), 2),
    top_taxon         = taxa_vec[which.max(n_steps_explained)],
    top_taxon_steps   = max(n_steps_explained),
    .groups = "drop"
  )

cat("\n── Hypothesis A : taxon reuse concentration ─────────────────\n")
```


    ── Hypothesis A : taxon reuse concentration ─────────────────

``` r
print(taxa_reuse_summary, width = 100)
```

    # A tibble: 2 × 6
      pair_id     n_distinct_taxa max_reuse mean_reuse top_taxon top_taxon_steps
      <chr>                 <int>     <int>      <dbl> <chr>               <int>
    1 hea23_pat11               3        10       6.33 242619                 10
    2 hea23_pat8                5        27       8    252598                 27

``` r
cat("\n── Top taxa per pair (by steps explained) ───────────────────\n")
```


    ── Top taxa per pair (by steps explained) ───────────────────

``` r
taxa_reuse |>
  group_by(pair_id) |>
  slice_max(n_steps_explained, n = 5) |>
  arrange(pair_id, desc(n_steps_explained)) |>
  print(n = Inf, width = 80)
```

    # A tibble: 8 × 3
    # Groups:   pair_id [2]
      pair_id     taxa_vec n_steps_explained
      <chr>       <chr>                <int>
    1 hea23_pat11 242619                  10
    2 hea23_pat11 706433                   8
    3 hea23_pat11 405566                   1
    4 hea23_pat8  252598                  27
    5 hea23_pat8  457405                   6
    6 hea23_pat8  469605                   5
    7 hea23_pat8  1278306                  1
    8 hea23_pat8  405566                   1

``` r
cat("\n► Hypothesis A: if", PAIR_BETTER, "has a single dominant taxon explaining\n")
```


    ► Hypothesis A: if hea23_pat11 has a single dominant taxon explaining

``` r
cat("  many KO gains, the deconvolution solution is more concentrated\n")
```

      many KO gains, the deconvolution solution is more concentrated

``` r
cat("  (parsimonious) and likely has lower residual error.\n")
```

      (parsimonious) and likely has lower residual error.

``` r
# =============================================================================
# STAGE 4 – Module completion efficiency  (Hypothesis C)
# =============================================================================
cat("\n\n══════════════════════════════════════════════════════════════\n")
```



    ══════════════════════════════════════════════════════════════

``` r
cat("STAGE 4 : Module completion efficiency\n")
```

    STAGE 4 : Module completion efficiency

``` r
cat("══════════════════════════════════════════════════════════════\n\n")
```

    ══════════════════════════════════════════════════════════════

``` r
# For each pair × module: did the trajectory fully cover it (covered_est == TRUE)?
# Use step_detail: a module is "completed" if ALL its steps have covered_est TRUE
module_completion <- steps_all |>
  group_by(pair_id, module_id) |>
  summarise(
    n_steps          = n(),
    n_covered_est    = sum(covered_est),
    fully_completed  = all(covered_est),
    gained_steps     = sum(flip_direction == "gained"),
    .groups = "drop"
  )

completion_summary <- module_completion |>
  group_by(pair_id) |>
  summarise(
    n_modules_total     = n(),
    n_fully_completed   = sum(fully_completed),
    pct_fully_completed = round(100 * n_fully_completed / n_modules_total, 1),
    mean_gained_per_mod = round(mean(gained_steps), 2),
    .groups = "drop"
  ) |>
  left_join(error_df, by = "pair_id")

cat("── Module completion rates ───────────────────────────────────\n")
```

    ── Module completion rates ───────────────────────────────────

``` r
print(completion_summary, width = 100)
```

    # A tibble: 2 × 9
      pair_id     n_modules_total n_fully_completed pct_fully_completed
      <chr>                 <int>             <int>               <dbl>
    1 hea23_pat11              34                10                29.4
    2 hea23_pat8               36                19                52.8
      mean_gained_per_mod source target pred_error CRC_stage
                    <dbl> <chr>  <chr>       <dbl> <ord>    
    1                0.38 hea23  pat11     0.00989 ii       
    2                0.97 hea23  pat8      0.0216  ii       

``` r
cat("\n► Hypothesis C: if", PAIR_BETTER, "completes a higher fraction of touched\n")
```


    ► Hypothesis C: if hea23_pat11 completes a higher fraction of touched

``` r
cat("  modules (pct_fully_completed) with fewer gained steps per module\n")
```

      modules (pct_fully_completed) with fewer gained steps per module

``` r
cat("  (mean_gained_per_mod), it represents a more efficient trajectory.\n")
```

      (mean_gained_per_mod), it represents a more efficient trajectory.

``` r
# Modules completed in BETTER but not in WORSE
completed_better <- module_completion |>
  filter(pair_id == PAIR_BETTER, fully_completed) |>
  pull(module_id)

completed_worse  <- module_completion |>
  filter(pair_id == PAIR_WORSE,  fully_completed) |>
  pull(module_id)

cat(sprintf("\nModules fully completed only in %s (better): %d\n",
            PAIR_BETTER, length(setdiff(completed_better, completed_worse))))
```


    Modules fully completed only in hea23_pat11 (better): 4

``` r
cat(sprintf("Modules fully completed only in %s (worse) : %d\n",
            PAIR_WORSE,  length(setdiff(completed_worse,  completed_better))))
```

    Modules fully completed only in hea23_pat8 (worse) : 13

``` r
# =============================================================================
# STAGE 5 – Synthesis: ranked evidence table
# =============================================================================
cat("\n\n══════════════════════════════════════════════════════════════\n")
```



    ══════════════════════════════════════════════════════════════

``` r
cat("STAGE 5 : Synthesis — evidence in favour of", PAIR_BETTER, "\n")
```

    STAGE 5 : Synthesis — evidence in favour of hea23_pat11 

``` r
cat("══════════════════════════════════════════════════════════════\n\n")
```

    ══════════════════════════════════════════════════════════════

``` r
delta_err <- abs(diff(error_df$pred_error[match(PAIRS, error_df$pair_id)]))

synthesis <- traj_summary |>
  select(pair_id, pred_error, n_gained, pct_gained, directionality,
         n_modules_touched) |>
  left_join(error_df |> select(pair_id, source, target, CRC_stage),
            by = "pair_id") |>
  left_join(specificity     |> select(pair_id, specificity_score, mean_n_taxa),
            by = "pair_id") |>
  left_join(taxa_reuse_summary |>
              select(pair_id, n_distinct_taxa, max_reuse, top_taxon, top_taxon_steps),
            by = "pair_id") |>
  left_join(completion_summary |>
              select(pair_id, pct_fully_completed, mean_gained_per_mod),
            by = "pair_id") |>
  arrange(pred_error) |>
  mutate(
    verdict          = if_else(pair_id == PAIR_BETTER, "BETTER", "WORSE"),
    delta_pred_error = delta_err   # same value on both rows for reference
  ) |>
  relocate(verdict, source, target, CRC_stage, pred_error, delta_pred_error,
           .after = pair_id)

cat("── Full synthesis table ──────────────────────────────────────\n")
```

    ── Full synthesis table ──────────────────────────────────────

``` r
print(synthesis, width = 180)
```

    # A tibble: 2 × 19
      pair_id   verdict source target CRC_stage pred_error delta_pred_error n_gained
      <chr>     <chr>   <chr>  <chr>  <ord>          <dbl>            <dbl>    <int>
    1 hea23_pa… BETTER  hea23  pat11  ii           0.00989           0.0117       13
    2 hea23_pa… WORSE   hea23  pat8   ii           0.0216            0.0117       35
      pct_gained directionality n_modules_touched specificity_score mean_n_taxa
           <dbl>          <dbl>             <int>             <dbl>       <dbl>
    1        9.9         -0.122                34                 1           1
    2       25.9          0.163                36                 1           1
      n_distinct_taxa max_reuse top_taxon top_taxon_steps pct_fully_completed
                <int>     <int> <chr>               <int>               <dbl>
    1               3        10 242619                 10                29.4
    2               5        27 252598                 27                52.8
    # ℹ 1 more variable: mean_gained_per_mod <dbl>

``` r
cat("\n── Evidence scorecard ───────────────────────────────────────\n")
```


    ── Evidence scorecard ───────────────────────────────────────

``` r
# Simple side-by-side scorecard: one metric per row, BETTER vs WORSE columns
scorecard_vars <- c("pred_error", "n_gained", "specificity_score",
                    "mean_n_taxa", "max_reuse", "pct_fully_completed",
                    "mean_gained_per_mod")
scorecard <- synthesis |>
  select(verdict, all_of(scorecard_vars)) |>
  pivot_longer(-verdict, names_to = "metric", values_to = "value") |>
  pivot_wider(names_from = verdict, values_from = value) |>
  mutate(
    favours = case_when(
      metric %in% c("pred_error", "n_gained", "mean_n_taxa",
                    "mean_gained_per_mod")   ~ if_else(BETTER < WORSE, "BETTER ✓", "WORSE"),
      metric %in% c("specificity_score",
                    "max_reuse",
                    "pct_fully_completed")   ~ if_else(BETTER > WORSE, "BETTER ✓", "WORSE"),
      TRUE ~ "—"
    )
  )
print(scorecard, width = 100)
```

    # A tibble: 7 × 4
      metric                BETTER   WORSE favours 
      <chr>                  <dbl>   <dbl> <chr>   
    1 pred_error           0.00989  0.0216 BETTER ✓
    2 n_gained            13       35      BETTER ✓
    3 specificity_score    1        1      WORSE   
    4 mean_n_taxa          1        1      WORSE   
    5 max_reuse           10       27      WORSE   
    6 pct_fully_completed 29.4     52.8    WORSE   
    7 mean_gained_per_mod  0.38     0.97   BETTER ✓

``` r
write_csv(synthesis, file.path(OUT_DIR, "whyThisAndNotThat_synthesis.csv"))
write_csv(scorecard, file.path(OUT_DIR, "whyThisAndNotThat_scorecard.csv"))
message("\nSynthesis and scorecard saved to ", OUT_DIR)
```

## the biological narrative:

In a healthy microbiome, a rich and diverse microbial community
maintains many KEGG modules simultaneously active — broad metabolic
coverage is a hallmark of health. As the community shifts toward a
CRC-associated state, it loses taxa and therefore loses functional
redundancy, resulting in fewer modules being fully covered. In the
simulation we have just shown:

hea23 → pat11 (BETTER, lower error): achieves the CRC-like state by
gaining few, targeted KO changes (13 gains, 0.38 per module) without
fully completing many modules (29.4%) — this is biologically realistic
because the destination (pat11) is a depleted, less functionally
complete community

hea23 → pat8 (WORSE, higher error): overshoots by gaining 35 KOs across
more modules and completing 52.8% of them — this is too healthy-looking
for a CRC endpoint, which is why the deconvolution algorithm penalises
it with a higher prediction error.

Although this narrative is intriguing, It is necessary repeat the same
analysis at the cohort level to draw a conclusion. According to this
narrative, the `prediction error` is not just a numerical fit metric —
it is implicitly encoding biological plausibility of the endpoint. A
trajectory that arrives at a metabolically depleted state (few complete
modules, few gained KOs) is penalised less because the target patient
microbiome is metabolically depleted. A trajectory that over-activates
modules to get there is penalised more because it produces an estimated
composition that looks too functional relative to the actual patient.
This means `pct_fully_completed` and `mean_gained_per_mod` are not just
analysis features — they could serve as proxy indicators of trajectory
biological plausibility across all 22 pairs. We will come back to this
part in the final `EpisodeThree`.

## Plots for attribution ananlysis

``` r
# Plot 1: gained steps per pair coloured by module
p1 <- steps_all |>
  filter(flip_direction == "gained") |>
  count(pair_id, module_id) |>
  ggplot(aes(x = pair_id, y = n, fill = pair_id)) +
  geom_boxplot(alpha = 0.6, outlier.shape = 21) +
  geom_jitter(width = 0.1, size = 1.5, alpha = 0.7) +
  labs(title = "Gained steps per module",
       x = NULL, y = "# gained steps") +
  theme_bw() + theme(legend.position = "none")

print(p1)
```

![Gained steps per pair coloured by
module.](Episode2_zoomInIndiSpecificv3_files/figure-commonmark/plot-gained-steps-1.png)

``` r
# Plot 2: taxon reuse distribution
p2 <- taxa_reuse |>
  ggplot(aes(x = pair_id, y = n_steps_explained, fill = pair_id)) +
  geom_boxplot(alpha = 0.6, outlier.shape = 21) +
  geom_jitter(width = 0.1, size = 1.5, alpha = 0.7) +
  labs(title = "Steps explained per taxon (reuse)",
       x = NULL, y = "# module steps explained") +
  theme_bw() + theme(legend.position = "none")
print(p2)
```

![Taxon reuse
distribution.](Episode2_zoomInIndiSpecificv3_files/figure-commonmark/plot-taxa-reuse-1.png)

``` r
# Plot 3: specificity score (bar)
p3 <- specificity |>
  ggplot(aes(x = pair_id, y = specificity_score, fill = pair_id)) +
  geom_col(alpha = 0.8, width = 0.5) +
  scale_y_continuous(limits = c(0, 1)) +
  labs(title = "KO-assignment specificity",
       subtitle = "Fraction of gained steps with n_marginal_taxa == 1",
       x = NULL, y = "Specificity score") +
  theme_bw() + theme(legend.position = "none")

print(p3)
```

![](Episode2_zoomInIndiSpecificv3_files/figure-commonmark/specificity-score-bar-1.png)

``` r
# Plot 4: module completion rate (bar)
p4 <- completion_summary |>
  ggplot(aes(x = pair_id, y = pct_fully_completed, fill = pair_id)) +
  geom_col(alpha = 0.8, width = 0.5) +
  labs(title = "Module completion rate (%)",
       x = NULL, y = "% fully completed modules") +
  theme_bw() + theme(legend.position = "none")

combined_plot <- (p1 | p2) / (p3 | p4) +
  plot_annotation(
    title    = paste("Why", PAIR_BETTER, "and not", PAIR_WORSE, "?"),
    subtitle = sprintf("pred_error  %s = %.4f  |  %s = %.4f",
                       PAIR_BETTER,
                       error_df$pred_error[error_df$pair_id == PAIR_BETTER],
                       PAIR_WORSE,
                       error_df$pred_error[error_df$pair_id == PAIR_WORSE])
  )
print(combined_plot)
```

![](Episode2_zoomInIndiSpecificv3_files/figure-commonmark/modcompl-rate-bar-1.png)

# Inspect deconvolution results by the visualization functions: heatmaps and lollipops

The previous analysis has pointed out some taxa that should be carefully
inspect in their association with the PRMT metabolites scores. We have
developed three visualization function to dive into individual specific
deconvolution results and in particular \* the individual specific
compositional vectors in the three status representative of the
individual trajectory to the disease, (`start`,`hat` and `ref`) \* the
individual specific element-wise weighted matrix $\( \hat{S} \)$ retains
the dimensions of $\( S \)$ but scales each column of $\( S \)$ by the
corresponding element of $\( \mathbf{w} \)$. We named this last and the
associated heatmap visualization function the `lasagna plot`.

## The lasagna plot to explore the trajectories `hea23_pat11` and `hea23_pat8`: connecting plausible recontructed metabolic potentials with bacteria drivers and their contributed metabolites in the context of `PRMT model`.

``` r
# =============================================================================
# SECTION 5 — Define zoom sets
# =============================================================================

# Metabolites to emphasize
zoomInMetabs <- "C00029"   # UDP-glucose; extend with a character vector as needed
CHEMnamsKEGGCMPD[zoomInMetabs]   # quick name check
```

           C00029 
    "UDP-glucose" 

``` r
# Bacteria to emphasize (raw taxon IDs, no suffix)
zoomInBacts <- c("706433", "242619", "563192","UP000008960","476272","28118","888048","566552","388919","411475")
newNAMS[zoomInBacts]   # quick name check
```

                            706433                         242619 
      "Solobacterium_moorei_F0204" "Porphyromonas_gingivalis_W83" 
                            563192                    UP000008960 
           "Bilophila_wadsworthia"          "Anaerostipes_hadrus" 
                            476272                          28118 
       "Blautia_hydrogenotrophica"     "Odoribacter_splanchnicus" 
                            888048                         566552 
     "Streptococcus_parasanguinis"  "Bifidobacterium_catenulatum" 
                            388919                         411475 
         "Streptococcus_sanguinis"       "Flavonifractor_plautii" 

``` r
# Label prefix used in output filenames and plot titles
labelText <- indiStringPairOfInterest   # e.g. "hea23_pat11"

# Weight-change threshold for selecting bacteria
thresh <- 0.01

# Bacteria to force-include regardless of threshold
bactList <- zoomInBacts


# =============================================================================
# SECTION 6 — customizeInput2LasagnaPlot
# =============================================================================
prep_sample <- customizeInput2LasagnaPlot(
  wSmat                            = wSmat,
  deconvoluteRes                   = deconvoluteRes,
  cmpds                            = cmpds,
  zoomInMetabs                     = zoomInMetabs,
  thresh                           = thresh,
  bactList                         = bactList,
  sample_size                       = 30L,   # ← adjust to taste
  labelText                         = labelText
)
```

    Threshold to filter bacteria: 0.01 
    Sorted final bacteria selection:
    1121101_hat 1121101_ref 1121101_start 1203611_hat 1203611_ref 1203611_start 1215915_hat 1215915_ref 1215915_start 1256908_hat 1256908_ref 1256908_start 1278306_hat 1295826_hat 1295826_ref 1295826_start 1384484_hat 1384484_ref 1384484_start 204516_hat 204516_ref 204516_start 226186_hat 226186_ref 226186_start 242619_hat 2585118_hat 2585118_ref 2585118_start 264199_hat 264199_ref 264199_start 28118_hat 28118_ref 28118_start 347253_hat 347253_ref 347253_start 349741_hat 349741_ref 349741_start 367928_hat 367928_ref 367928_start 388919_hat 388919_ref 388919_start 405566_hat 411460_hat 411460_ref 411460_start 411461_hat 411461_ref 411461_start 411462_hat 411462_ref 411462_start 411464_hat 411464_ref 411464_start 411475_hat 411475_ref 411475_start 411476_hat 411476_ref 411476_start 411477_hat 411477_ref 411477_start 411479_hat 411479_ref 411479_start 411487_hat 411487_ref 411487_start 411901_hat 411901_ref 411901_start 411903_hat 411903_ref 411903_start 428125_hat 428125_ref 428125_start 428128_hat 428128_ref 428128_start 435590_hat 435590_ref 435590_start 435591_hat 435591_ref 435591_start 445970_hat 445970_ref 445970_start 457412_hat 457412_ref 457412_start 470146_hat 470146_ref 470146_start 471870_hat 471870_ref 471870_start 476272_hat 476272_ref 476272_start 483215_hat 483215_ref 483215_start 483217_hat 483217_ref 483217_start 515620_hat 515620_ref 515620_start 537011_hat 537011_ref 537011_start 537012_hat 537012_ref 537012_start 537937_hat 537937_ref 537937_start 562982_hat 563192_hat 563192_ref 563192_start 566552_hat 566552_ref 566552_start 585394_hat 585394_ref 585394_start 61171_hat 61171_ref 61171_start 622312_hat 622312_ref 622312_start 649757_hat 649757_ref 649757_start 657314_hat 657314_ref 657314_start 657317_hat 657317_ref 657317_start 657322_hat 657322_ref 657322_start 658087_hat 658087_ref 658087_start 658655_hat 658655_ref 658655_start 658657_hat 658657_ref 658657_start 665950_hat 665950_ref 665950_start 679935_hat 679935_ref 679935_start 706433_hat 717959_hat 717959_ref 717959_start 717962_hat 717962_ref 717962_start 742725_hat 742725_ref 742725_start 742726_hat 742726_ref 742726_start 742821_hat 742821_ref 742821_start 762984_hat 762984_ref 762984_start 888048_hat 888048_ref 888048_start UP000008960_hat UP000008960_ref UP000008960_start 
    Dimensions after full filtering — bacteria: 194  metabolites: 33 
    After bacteria sampling — rows: 30 
    After metabolite sampling — cols: 30 
    Suggested nClBact after sampling: 4 
    Suggested nClCPDS after sampling: 4 

``` r
inputData_sample                     <- prep_sample$inputData
finalSelectionOfBactCategories_sample <- prep_sample$finalSelectionOfBactCategories

cat("Sampled run — bacteria:", nrow(inputData_sample),
    " metabolites:", ncol(inputData_sample), "\n")
```

    Sampled run — bacteria: 30  metabolites: 30 

``` r
# Peek at the auto-suggested cluster numbers attached as attributes
cat("Suggested nClBact:", attr(inputData_sample, "suggested_nClBact"), "\n")
```

    Suggested nClBact: 4 

``` r
cat("Suggested nClCPDS:", attr(inputData_sample, "suggested_nClCPDS"), "\n")
```

    Suggested nClCPDS: 4 

``` r
res_sample <- drawLasagna(
  inputData                           = inputData_sample,
  finalSelectionOfBactCategories      = finalSelectionOfBactCategories_sample,
  finalSelectionOfMetabsSampleOrFull  = "sample",
  zoomInMetabs                        = zoomInMetabs,
  zoomInBacts                         = bactList,
  deconvoluteRes                      = deconvoluteRes,
  nClBact                             = NULL,   # auto-tuned from attribute
  nClCPDS                             = NULL,   # auto-tuned from attribute
  labelText                           = paste0(labelText, "_sample30"),
  newNAMS                             = newNAMS,
  CHEMnamsKEGGCMPD                    = CHEMnamsKEGGCMPD,
  sample_size                         = 30L     # triggers PDF-size scaling
)
```

    Total unique bacteria: 14 
    Rows — start: 14  hat: 14  ref: 14 
    Exported Ref PRMT scores to: LasagnaPlots2CSVfile_hea23_pat11_sample30_PRMTscoresForRef.csv 
    Exported Hat PRMT scores to: LasagnaPlots2CSVfile_hea23_pat11_sample30_PRMTscoresForHat.csv 
    Exported Start PRMT scores to: LasagnaPlots2CSVfile_hea23_pat11_sample30_PRMTscoresForStart.csv 
    Exported Traj PRMT scores to: LasagnaPlots2CSVfile_hea23_pat11_sample30_PRMTscoresForTraj.csv 
    PDF dimensions: 30.8 × 5.7 inches (78 × 14 cm)

    PDF saved to: hea23_pat11_sample30_LasagnaPlot_Horizontal.pdf 

``` r
knitr::include_graphics("hea23_pat11_sample30_lasagnaPlotSubgroupsClusteredTogether.pdf")
```

![drawing a lasagna plot
Subgroup](hea23_pat11_sample30_lasagnaPlotSubgroupsClusteredTogether.pdf)

``` r
#str(res_full, max.level = 1)
# $matrices   : list of 4 reordered matrices
# $clustering : hclust / order info
# $all_bacteria : character vector of unique bacterial IDs

#temp_bact_reordered <- rownames(
#  res_full$matrices$ref[res_full$clustering$start$order, ]
#)
#as.vector(newNAMS[stringr::str_split_fixed(temp_bact_reordered, "_", 2)[, 1]])
```

``` r
#fig.cap="draw Lasagna new layout with sampling and zoom in in taxa responsible for kegg modules shifts in coverage"
res_factor_sample <- drawLasagnaByFactorSubgroups(
  inputData                      = inputData_sample,
  finalSelectionOfBactCategories = finalSelectionOfBactCategories_sample,
  finalSelectionOfMetabs         = cmpds,
  zoomInMetabs                   = zoomInMetabs,
  zoomInBacts                    = bactList,
  deconvoluteRes                 = deconvoluteRes,
  nClBact                        = NULL,
  nClCPDS                        = NULL,
  labelText                      = paste0(labelText, "_sample30"),
  newNAMS                        = newNAMS,
  CHEMnamsKEGGCMPD               = CHEMnamsKEGGCMPD,
  sample_size                    = 30L
)
```

    PDF dimensions: 11.0 × 9.4 inches (28 × 24 cm)

    PDF saved to: hea23_pat11_sample30_lasagnaPlotSubgroupsClusteredTogether.pdf 

    PDF saved to: hea23_pat11_sample30_lasagnaPlotBactByFactorSubgroup.pdf 

``` r
knitr::include_graphics("hea23_pat11_sample30_lasagnaPlotBactByFactorSubgroup.pdf")
```

![drawing a lasagna plot By Factor
Subgroups](hea23_pat11_sample30_lasagnaPlotBactByFactorSubgroup.pdf)

``` r
# =============================================================================
# SECTION 9 — compareMetabolicContributions (downstream analysis)
# =============================================================================
# The CSV filenames now always embed labelText (fixed in drawLasagna).
# Example for the full run:

source(file.path(PROJECT_ROOT, "src", "compareMetabolicContributions.R"))

comparison_result <- compareMetabolicContributions(
  csv_hat_path = paste0("LasagnaPlots2CSVfile_", labelText, "_full_PRMTscoresForHat.csv"),
  csv_ref_path = paste0("LasagnaPlots2CSVfile_", labelText, "_full_PRMTscoresForRef.csv"),
  metabolites_to_compare = c(
    "C00022_Pyruvate",
    "C00162_Fatty acid",
    "C00139_Oxidized ferredoxin",
    "C00138_Reduced ferredoxin"
  ),
  output_prefix = paste0(labelText, "_full_comparison")
)
```

    Reading CSV files...
    HAT data dimensions: 68 bacteria x 33 metabolites
    REF data dimensions: 68 bacteria x 33 metabolites
    Common metabolites: 33 
    Using 4 requested metabolites

    Processing metabolite: C00022_Pyruvate 
      Top bacteria (hat): 10 
      Top bacteria (ref): 10 
      Total unique top bacteria: 20 


    Processing metabolite: C00162_Fatty acid 
      Top bacteria (hat): 10 
      Top bacteria (ref): 10 
      Total unique top bacteria: 20 


    Processing metabolite: C00139_Oxidized ferredoxin 
      Top bacteria (hat): 10 
      Top bacteria (ref): 10 
      Total unique top bacteria: 20 


    Processing metabolite: C00138_Reduced ferredoxin 
      Top bacteria (hat): 10 
      Top bacteria (ref): 10 
      Total unique top bacteria: 20 


    ✓ Plots saved to: hea23_pat11_full_comparison_stacked_barplots.pdf 

    ✓ Comparison grid saved to: hea23_pat11_full_comparison_comparison_grid.pdf 
    ✓ Summary data saved to: hea23_pat11_full_comparison_summary.csv 

    === SUMMARY STATISTICS ===

    Metabolite: C00022_Pyruvate 
      Total contribution (hat): 108.13 
      Total contribution (ref): 88.88 
      Ratio (hat/ref): 1.22 

    Metabolite: C00162_Fatty acid 
      Total contribution (hat): 103.48 
      Total contribution (ref): 91.18 
      Ratio (hat/ref): 1.13 

    Metabolite: C00139_Oxidized ferredoxin 
      Total contribution (hat): 126.2 
      Total contribution (ref): 106.88 
      Ratio (hat/ref): 1.18 

    Metabolite: C00138_Reduced ferredoxin 
      Total contribution (hat): 133.33 
      Total contribution (ref): 113.98 
      Ratio (hat/ref): 1.17 

``` r
knitr::include_graphics("hea23_pat11_full_comparison_comparison_grid.pdf")
```

![To compare Metabolic
Contributions.](hea23_pat11_full_comparison_comparison_grid.pdf)

``` r
sessionInfo()
```

    R version 4.6.0 (2026-04-24)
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
     [1] gridExtra_2.3         reshape2_1.4.5        patchwork_1.3.2      
     [4] scales_1.4.0          pheatmap_1.0.13       lubridate_1.9.5      
     [7] forcats_1.0.1         purrr_1.2.2           readr_2.2.0          
    [10] tidyr_1.3.2           tidyverse_2.0.0       dendextend_1.19.1    
    [13] lsa_0.73.4            SnowballC_0.7.1       stringr_1.6.0        
    [16] RColorBrewer_1.1-3    circlize_0.4.18       ComplexHeatmap_2.28.0
    [19] cowplot_1.2.0         tibble_3.3.1          dplyr_1.2.1          
    [22] ggrepel_0.9.8         ggplot2_4.0.3        

    loaded via a namespace (and not attached):
     [1] tidyselect_1.2.1    viridisLite_0.4.3   farver_2.1.2       
     [4] viridis_0.6.5       S7_0.2.2            fastmap_1.2.0      
     [7] digest_0.6.39       timechange_0.4.0    lifecycle_1.0.5    
    [10] cluster_2.1.8.2     magrittr_2.0.5      compiler_4.6.0     
    [13] rlang_1.2.0         tools_4.6.0         utf8_1.2.6         
    [16] yaml_2.3.12         knitr_1.51          labeling_0.4.3     
    [19] bit_4.6.0           plyr_1.8.9          withr_3.0.2        
    [22] BiocGenerics_0.58.0 clarabel_0.11.2     stats4_4.6.0       
    [25] colorspace_2.1-2    iterators_1.0.14    cli_3.6.6          
    [28] rmarkdown_2.31      crayon_1.5.3        generics_0.1.4     
    [31] otel_0.2.0          CVXR_1.8.2          tzdb_0.5.0         
    [34] rjson_0.2.23        scs_3.2.7           parallel_4.6.0     
    [37] matrixStats_1.5.0   vctrs_0.7.3         Matrix_1.7-5       
    [40] jsonlite_2.0.0      IRanges_2.46.0      GetoptLong_1.1.1   
    [43] hms_1.1.4           S4Vectors_0.50.0    bit64_4.8.0        
    [46] clue_0.3-68         foreach_1.5.2       glue_1.8.1         
    [49] codetools_0.2-20    stringi_1.8.7       shape_1.4.6.1      
    [52] gtable_0.3.6        osqp_1.0.0          gmp_0.7-5.1        
    [55] pillar_1.11.1       htmltools_0.5.9     R6_2.6.1           
    [58] doParallel_1.0.17   vroom_1.7.1         evaluate_1.0.5     
    [61] lattice_0.22-9      png_0.1-9           backports_1.5.1    
    [64] highs_1.12.0-3      Rcpp_1.1.1-1.1      checkmate_2.3.4    
    [67] xfun_0.57           pkgconfig_2.0.3     GlobalOptions_0.1.4

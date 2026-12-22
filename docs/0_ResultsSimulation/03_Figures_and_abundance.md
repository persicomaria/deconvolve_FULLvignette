# Simulation study: performance across dictionary scenarios and abundance analysis


- [Purpose](#purpose)
- [Workflow overview](#workflow-overview)
- [Inputs](#inputs)
- [Outputs](#outputs)
- [Methodological decisions](#methodological-decisions)
- [Analysis](#analysis)
  - [Packages and settings](#packages-and-settings)
  - [Step 1 — Read the tables and label the
    scenarios](#step-1--read-the-tables-and-label-the-scenarios)
  - [Step 2 — Experimental setup: dictionary
    deletion](#step-2--experimental-setup-dictionary-deletion)
  - [Step 3 — Approximation error and estimated
    richness](#step-3--approximation-error-and-estimated-richness)
    - [Summary tables](#summary-tables)
    - [Figures](#figures)
  - [Step 4 — Abundance of the reconstructed
    solutions](#step-4--abundance-of-the-reconstructed-solutions)
    - [Abundance cut-offs](#abundance-cut-offs)
    - [Taxa that carry most of the reconstructed
      abundance](#taxa-that-carry-most-of-the-reconstructed-abundance)
  - [Step 5 — Why is the estimate with the full dictionary so
    wide?](#step-5--why-is-the-estimate-with-the-full-dictionary-so-wide)
- [Output files](#output-files)
- [Session information](#session-information)

# Purpose

This document summarises how well the deconvolution recovers the
simulated communities, and how the result depends on the dictionary that
the algorithm may use. It reads the two tables of `02_Tidy_results.qmd`
and produces

1.  a check of the experimental setup: the share of the dictionary that
    each distance-based scenario deletes (not a result of the
    deconvolution),
2.  the approximation error and the estimated richness for every
    dictionary scenario,
3.  an analysis of how the reconstructed abundance is spread over taxa
    (abundance cut-offs, taxa that carry most of the abundance),
4.  a diagnosis of the wide estimates with the full dictionary (solver
    status, dense solutions).

# Workflow overview

```mermaid
flowchart TD
    A["results/simulation_summary.csv<br>(02_Tidy_results.qmd)"] --> B["Summary per distribution,<br>k and scenario (median, IQR)"]
    B --> C["figures/approximation_error_by_scenario"]
    B --> D["figures/estimated_richness_by_scenario"]
    A --> E["Dictionary deletion<br>by threshold"]
    E --> F["figures/dictionary_deletion_by_threshold"]
    G["results/solution_abundance_summary.csv<br>(02_Tidy_results.qmd)"] --> H["Abundance cut-offs and<br>taxa carrying 50-99 % of abundance"]
    H --> I["figures/taxa_for_cumulative_abundance"]
```

# Inputs

| Input | File | Description |
|----|----|----|
| Solutions | `results/simulation_summary.csv` | One row per community and dictionary scenario (`02_Tidy_results.qmd`) |
| Abundance structure | `results/solution_abundance_summary.csv` | One row per successful solution (`02_Tidy_results.qmd`) |

# Outputs

| Output | Type | Description |
|----|----|----|
| `figures/approximation_error_by_scenario.pdf`, `.png` | figure | Relative approximation error (`predErr`) in every scenario, one panel per $k$ |
| `figures/estimated_richness_by_scenario.pdf`, `.png` | figure | Estimated number of taxa (`kHat`) in every scenario, one panel per $k$ |
| `figures/dictionary_deletion_by_threshold.pdf`, `.png` | figure | Setup check (not a result): share of the dictionary that the distance-based scenarios delete, both distributions pooled |
| `figures/taxa_for_cumulative_abundance.pdf`, `.png` | figure | Number of taxa that carry 50, 90, 95 and 99 % of the reconstructed abundance |
| `results/scenario_summary.csv` | table | Median and quartiles of the metrics per distribution, $k$ and scenario |
| `results/dictionary_deletion_summary.csv` | table | Dictionary size and share deleted per distribution, $k$ and scenario |
| `results/dictionary_deletion_pooled.csv` | table | The same, pooled over the two distributions, per $k$ and threshold (data of the setup figure) |
| `results/abundance_threshold_counts.csv` | table | Number of estimated taxa above each abundance cut-off, per solution |
| `results/abundance_concentration_summary.csv` | table | Median and quartiles of the number of taxa carrying a share of the abundance |
| `results/full_dictionary_diagnostics.csv` | table | Per community with the full dictionary: `kHat`, taxa for 99 % of the abundance, solver status, taxa above each cut-off |
| `results/readme_03_Figures_and_abundance.txt`, `results/sessionInfo_03_Figures_and_abundance.txt` | text | Description of the files; R environment |

# Methodological decisions

- **Scenarios on the horizontal axis.** From left to right:
  `True taxa only` (the dictionary holds only the true taxa),
  `Full dictionary` (all 6,252 bacteria), `True taxa removed` (all
  bacteria but the true taxa), and the distance-based scenarios with the
  thresholds 0.1 to 0.9. A distance-based scenario deletes every
  bacterium whose normalised distance to any true taxon is at most the
  threshold, the true taxa included.
- **Statistics.** Points show the median over the simulated communities
  and error bars the interquartile range (IQR). Only successful
  solutions (`status == "ok"`) enter. The table under every panel gives
  the number of such solutions (`n`) and the median size of the
  dictionary over all 100 communities (`D`, empty dictionaries counted
  as 0).
- **Large thresholds.** The dictionary shrinks with the threshold. Many
  of the larger thresholds delete almost the whole dictionary, and for
  small $k$ the dictionary can be empty, in which case no solution
  exists (`n = 0`). The decline in the number of solutions and in `D` is
  a result of the design, not a failure of the algorithm;
  `dictionary_deletion_by_threshold` shows it.
- **Abundance cut-offs.** Abundances sum to 100, so a cut-off of 0.01
  means 0.01 % of the community.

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
library(tidyr)
library(ggplot2)
library(patchwork)

write_outputs <- isTRUE(params$write_outputs)

distribution_levels <- c("uniform", "gammamix")
distribution_colors <- c(uniform = "#0072B2", gammamix = "#D55E00")
distribution_linetypes <- c(uniform = "solid", gammamix = "dashed")

k_levels <- c(5, 10, 25, 50, 100, 200)
thresholds <- seq(0.1, 0.9, by = 0.1)

scenario_levels <- c("True taxa only", "Full dictionary", "True taxa removed",
                     sprintf("%.1f", thresholds))

# Figure size: 7.5 in wide (full page width of the journal layout), the same as the
# figure of 00_Ground_truth.qmd; all text is set for this size
fig_width <- 7.5
base_size <- 8

# Legend at the bottom, compact
legend_theme <- theme(legend.position = "bottom", legend.box = "horizontal",
                      legend.key.width = grid::unit(1.6, "lines"),
                      legend.text = element_text(size = 7),
                      legend.title = element_text(size = 7),
                      legend.spacing.x = grid::unit(0.8, "lines"),
                      legend.margin = margin(0, 0, 0, 0))

# Save a figure as PDF (manuscript) and PNG (shown below), return the PNG path
save_figure <- function(plot, name, width, height) {
  ggsave(file.path(figure_dir, paste0(name, ".pdf")), plot, width = width, height = height,
         bg = "white")
  ggsave(file.path(figure_dir, paste0(name, ".png")), plot, width = width, height = height,
         dpi = 300, bg = "white")
  file.path(figure_dir, paste0(name, ".png"))
}
```

## Step 1 — Read the tables and label the scenarios

``` r
simulation_summary <- read.csv(file.path(output_dir, "simulation_summary.csv"),
                               stringsAsFactors = FALSE)
solution_summary <- read.csv(file.path(output_dir, "solution_abundance_summary.csv"),
                             check.names = FALSE, stringsAsFactors = FALSE)

label_scenario <- function(scenario, threshold) {
  factor(
    case_when(
      scenario == "potentialIsEqActive" ~ "True taxa only",
      scenario == "zero" ~ "Full dictionary",
      scenario == "delSetIsEqActive" ~ "True taxa removed",
      grepl("^distbasedDelSet", scenario) ~ sprintf("%.1f", threshold)
    ),
    levels = scenario_levels
  )
}

dat <- simulation_summary %>%
  mutate(
    distribution  = factor(distribution, levels = distribution_levels),
    k_true        = factor(k_true, levels = k_levels),
    scenario_plot = label_scenario(scenario, distanceThreshold),
    kHat_ratio    = kHat / as.numeric(as.character(k_true))
  )

stopifnot(!anyNA(dat$scenario_plot), !anyNA(dat$distribution), !anyNA(dat$k_true))

# One row per distribution x k x scenario; scenarios without a successful solution stay as n = 0
scenario_summary <- dat %>%
  filter(status == "ok") %>%
  group_by(distribution, k_true, scenario_plot) %>%
  summarise(
    n = n(),
    predErr_median = median(predErr), predErr_Q1 = quantile(predErr, 0.25),
    predErr_Q3 = quantile(predErr, 0.75),
    estErr_median = median(estErr),
    kHat_median = median(kHat), kHat_Q1 = quantile(kHat, 0.25), kHat_Q3 = quantile(kHat, 0.75),
    kHat_ratio_median = median(kHat_ratio),
    recall_median = median(taxon_recall), precision_median = median(taxon_precision),
    .groups = "drop"
  ) %>%
  complete(distribution, k_true, scenario_plot, fill = list(n = 0L)) %>%
  # D: dictionary size over all communities of the scenario, empty dictionaries included
  left_join(
    dat %>% group_by(distribution, k_true, scenario_plot) %>%
      summarise(D_median = median(n_admissible), .groups = "drop"),
    by = c("distribution", "k_true", "scenario_plot")
  )

# Tables of all k: one row per distribution and k, one column per scenario
scenario_table <- function(metric) {
  scenario_summary %>%
    mutate(scenario = as.character(scenario_plot)) %>%
    select(distribution, k_true, scenario, value = all_of(metric)) %>%
    pivot_wider(names_from = scenario, values_from = value) %>%
    arrange(distribution, k_true) %>%
    rename(k = k_true)
}
```

## Step 2 — Experimental setup: dictionary deletion

This step shows what the dictionary scenarios look like; it checks the
design of the experiment and is not a result of the deconvolution. For
every community, the distance-based scenarios delete all bacteria within
the threshold of any true taxon (the true taxa included). The deletion
depends only on which taxa are true and on the distances between
bacteria, not on the abundance distribution, so the two distributions
are pooled (200 communities per $k$). The figure shows the fraction of
the 6,252 bacteria that is deleted (median and IQR), the table the
dictionary size that remains.

``` r
deletion_dat <- dat %>%
  filter(scenario %in% c("zero", "delSetIsEqActive") | scenario_class == "distance_pruning")

# Per distribution (saved), and pooled over the two distributions (figure)
deletion_summary <- deletion_dat %>%
  group_by(distribution, k_true, scenario_plot) %>%
  summarise(
    n_communities = n(),
    n_successful = sum(status == "ok"),
    n_empty_dictionary = sum(status == "empty_dictionary"),
    D_median = median(n_admissible, na.rm = TRUE),
    fractionDeleted_median = median(fractionDeleted, na.rm = TRUE),
    fractionDeleted_Q1 = quantile(fractionDeleted, 0.25, na.rm = TRUE),
    fractionDeleted_Q3 = quantile(fractionDeleted, 0.75, na.rm = TRUE),
    .groups = "drop"
  )

deletion_pooled <- deletion_dat %>%
  filter(scenario_class == "distance_pruning") %>%
  group_by(k_true, threshold = distanceThreshold) %>%
  summarise(
    n_communities = n(),
    D_median = median(n_admissible, na.rm = TRUE),
    fractionDeleted_median = median(fractionDeleted, na.rm = TRUE),
    fractionDeleted_Q1 = quantile(fractionDeleted, 0.25, na.rm = TRUE),
    fractionDeleted_Q3 = quantile(fractionDeleted, 0.75, na.rm = TRUE),
    .groups = "drop"
  )

# The two distributions use the same deletion rule; largest difference between their medians
deletion_summary %>%
  filter(!scenario_plot %in% c("Full dictionary", "True taxa removed")) %>%
  group_by(k_true, scenario_plot) %>%
  summarise(difference = diff(range(fractionDeleted_median)), .groups = "drop") %>%
  summarise(max_difference_between_distributions = max(difference)) %>%
  knitr::kable(digits = 3)
```

| max_difference_between_distributions |
|-------------------------------------:|
|                                0.012 |

``` r
fig_deletion <- ggplot(deletion_pooled, aes(threshold, fractionDeleted_median)) +
  geom_ribbon(aes(ymin = fractionDeleted_Q1, ymax = fractionDeleted_Q3),
              fill = "grey40", alpha = 0.2) +
  geom_line(linewidth = 0.55, color = "grey15") + geom_point(size = 1.2, color = "grey15") +
  facet_wrap(~ k_true, nrow = 2, labeller = label_bquote(k[true] == .(as.character(k_true)))) +
  scale_x_continuous(breaks = thresholds) +
  labs(x = "Normalised Euclidean-distance threshold",
       y = "Fraction of the dictionary deleted") +
  theme_bw(base_size = base_size) +
  theme(panel.grid.minor = element_blank(), axis.text.x = element_text(size = 6))

png_deletion <- save_figure(fig_deletion, "dictionary_deletion_by_threshold", width = fig_width, height = 4.8)
knitr::include_graphics(png_deletion)
```

![](Figures/dictionary_deletion_by_threshold.png)

Median fraction of the dictionary deleted, by $k$ and threshold (the
points of the figure):

``` r
deletion_pooled %>%
  select(k = k_true, threshold, fractionDeleted_median) %>%
  pivot_wider(names_from = threshold, values_from = fractionDeleted_median) %>%
  knitr::kable(digits = 3)
```

| k   |   0.1 |   0.2 |   0.3 |   0.4 |   0.5 |   0.6 | 0.7 | 0.8 | 0.9 |
|:----|------:|------:|------:|------:|------:|------:|----:|----:|----:|
| 5   | 0.014 | 0.470 | 0.866 | 0.966 | 0.992 | 0.999 |   1 |   1 |   1 |
| 10  | 0.035 | 0.540 | 0.895 | 0.974 | 0.994 | 0.999 |   1 |   1 |   1 |
| 25  | 0.083 | 0.629 | 0.925 | 0.985 | 0.998 | 1.000 |   1 |   1 |   1 |
| 50  | 0.133 | 0.692 | 0.946 | 0.992 | 0.999 | 1.000 |   1 |   1 |   1 |
| 100 | 0.205 | 0.745 | 0.963 | 0.995 | 0.999 | 1.000 |   1 |   1 |   1 |
| 200 | 0.288 | 0.799 | 0.975 | 0.997 | 1.000 | 1.000 |   1 |   1 |   1 |

Median size of the dictionary that remains (`D`; empty dictionaries
counted as 0):

``` r
deletion_pooled %>%
  select(k = k_true, threshold, D_median) %>%
  pivot_wider(names_from = threshold, values_from = D_median) %>%
  knitr::kable(digits = 0)
```

| k   |  0.1 |  0.2 | 0.3 | 0.4 | 0.5 | 0.6 | 0.7 | 0.8 | 0.9 |
|:----|-----:|-----:|----:|----:|----:|----:|----:|----:|----:|
| 5   | 6166 | 3311 | 839 | 212 |  53 |   9 |   2 |   0 |   0 |
| 10  | 6031 | 2878 | 658 | 162 |  36 |   6 |   2 |   0 |   0 |
| 25  | 5732 | 2322 | 468 |  94 |  16 |   2 |   0 |   0 |   0 |
| 50  | 5423 | 1924 | 340 |  51 |   8 |   2 |   0 |   0 |   0 |
| 100 | 4970 | 1594 | 229 |  29 |   4 |   0 |   0 |   0 |   0 |
| 200 | 4454 | 1257 | 159 |  18 |   2 |   0 |   0 |   0 |   0 |

The table above compares the two distributions: the deletion rule is the
same, and the medians differ only slightly (in the largest case by about
one percentage point), because the true taxa are drawn separately for
every community, so each distribution has its own random sample of 100
communities per $k$. This is sampling variation, not an effect of the
abundance distribution, which is why the figure pools both.

The fraction deleted increases with the threshold and with $k$, because
more true taxa each remove their neighbourhood. For the largest
thresholds almost the whole dictionary is deleted, so that fewer
successful solutions remain (`n` in the figures below) and the remaining
dictionary (`D`) becomes small. This decline is part of the design: the
reconstruction is assessed over the range from a dictionary that still
contains close relatives of the true taxa to a dictionary that contains
hardly anything.

## Step 3 — Approximation error and estimated richness

### Summary tables

Median relative approximation error (`predErr`; 0 = exact
reconstruction) per distribution, $k$ and scenario:

``` r
knitr::kable(scenario_table("predErr_median"), digits = 3)
```

| distribution | k | True taxa only | Full dictionary | True taxa removed | 0.1 | 0.2 | 0.3 | 0.4 | 0.5 | 0.6 | 0.7 | 0.8 | 0.9 |
|:---|:---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| uniform | 5 | 0 | 0 | 0.167 | 0.204 | 0.282 | 0.507 | 0.841 | 1.358 | 2.728 | 4.136 | 4.821 | NA |
| uniform | 10 | 0 | 0 | 0.116 | 0.137 | 0.206 | 0.452 | 0.846 | 1.607 | 3.103 | 4.288 | 4.960 | NA |
| uniform | 25 | 0 | 0 | 0.063 | 0.076 | 0.132 | 0.439 | 0.873 | 1.981 | 3.888 | 4.530 | NA | NA |
| uniform | 50 | 0 | 0 | 0.035 | 0.043 | 0.113 | 0.514 | 0.999 | 2.437 | 4.395 | 5.010 | NA | NA |
| uniform | 100 | 0 | 0 | 0.017 | 0.022 | 0.099 | 0.529 | 1.087 | 2.871 | 4.429 | NA | NA | NA |
| uniform | 200 | 0 | 0 | 0.006 | 0.011 | 0.100 | 0.583 | 1.161 | 3.736 | 4.570 | NA | NA | NA |
| gammamix | 5 | 0 | 0 | 0.193 | 0.253 | 0.325 | 0.515 | 0.809 | 1.282 | 2.549 | 3.649 | 4.441 | NA |
| gammamix | 10 | 0 | 0 | 0.153 | 0.208 | 0.278 | 0.541 | 0.897 | 1.569 | 2.878 | 4.082 | 4.752 | NA |
| gammamix | 25 | 0 | 0 | 0.127 | 0.225 | 0.329 | 0.611 | 1.016 | 2.061 | 3.913 | 4.488 | 4.710 | NA |
| gammamix | 50 | 0 | 0 | 0.131 | 0.174 | 0.272 | 0.596 | 1.046 | 2.377 | 4.058 | 4.444 | NA | NA |
| gammamix | 100 | 0 | 0 | 0.088 | 0.129 | 0.231 | 0.611 | 1.086 | 2.858 | 4.199 | 5.548 | NA | NA |
| gammamix | 200 | 0 | 0 | 0.067 | 0.086 | 0.190 | 0.590 | 1.157 | 3.688 | 4.837 | NA | NA | NA |

Median number of estimated taxa (`kHat`; the truth is $k$):

``` r
knitr::kable(scenario_table("kHat_median"), digits = 1)
```

| distribution | k | True taxa only | Full dictionary | True taxa removed | 0.1 | 0.2 | 0.3 | 0.4 | 0.5 | 0.6 | 0.7 | 0.8 | 0.9 |
|:---|:---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| uniform | 5 | 5 | 5.0 | 63.0 | 68.0 | 64.5 | 40.0 | 20 | 8 | 5 | 2 | 1 | NA |
| uniform | 10 | 10 | 11.0 | 101.5 | 104.0 | 88.0 | 39.0 | 18 | 7 | 4 | 2 | 1 | NA |
| uniform | 25 | 25 | 27.5 | 174.5 | 177.0 | 119.0 | 37.0 | 16 | 6 | 2 | 2 | NA | NA |
| uniform | 50 | 50 | 57.0 | 262.5 | 253.0 | 127.5 | 32.0 | 13 | 4 | 2 | 1 | NA | NA |
| uniform | 100 | 100 | 121.0 | 378.0 | 343.0 | 130.5 | 29.0 | 11 | 3 | 2 | NA | NA | NA |
| uniform | 200 | 200 | 1113.5 | 519.0 | 443.0 | 122.5 | 25.0 | 9 | 2 | 1 | NA | NA | NA |
| gammamix | 5 | 5 | 5.0 | 53.0 | 55.0 | 56.0 | 36.0 | 19 | 9 | 4 | 2 | 1 | NA |
| gammamix | 10 | 10 | 10.0 | 74.0 | 68.0 | 58.0 | 33.5 | 18 | 7 | 3 | 2 | 1 | NA |
| gammamix | 25 | 25 | 27.0 | 75.0 | 64.0 | 52.0 | 30.0 | 15 | 5 | 2 | 2 | 1 | NA |
| gammamix | 50 | 50 | 57.5 | 91.0 | 84.0 | 63.0 | 29.0 | 13 | 4 | 2 | 1 | NA | NA |
| gammamix | 100 | 100 | 126.0 | 126.5 | 116.0 | 75.0 | 26.5 | 11 | 3 | 2 | 1 | NA | NA |
| gammamix | 200 | 200 | 802.5 | 162.0 | 152.5 | 84.0 | 24.0 | 9 | 2 | 2 | NA | NA | NA |

Number of successful solutions out of the 100 communities (`n`; the rest
had an empty dictionary or failed):

``` r
knitr::kable(scenario_table("n"))
```

| distribution | k | True taxa only | Full dictionary | True taxa removed | 0.1 | 0.2 | 0.3 | 0.4 | 0.5 | 0.6 | 0.7 | 0.8 | 0.9 |
|:---|:---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| uniform | 5 | 100 | 100 | 100 | 100 | 100 | 100 | 100 | 100 | 96 | 80 | 34 | 0 |
| uniform | 10 | 100 | 100 | 100 | 100 | 100 | 100 | 100 | 100 | 93 | 61 | 13 | 0 |
| uniform | 25 | 100 | 100 | 100 | 100 | 100 | 100 | 100 | 100 | 78 | 34 | 0 | 0 |
| uniform | 50 | 100 | 100 | 100 | 100 | 100 | 100 | 100 | 100 | 60 | 17 | 0 | 0 |
| uniform | 100 | 100 | 100 | 100 | 100 | 100 | 100 | 100 | 95 | 21 | 0 | 0 | 0 |
| uniform | 200 | 100 | 100 | 100 | 100 | 100 | 100 | 100 | 83 | 6 | 0 | 0 | 0 |
| gammamix | 5 | 100 | 100 | 100 | 100 | 100 | 100 | 100 | 100 | 98 | 79 | 23 | 0 |
| gammamix | 10 | 100 | 100 | 100 | 100 | 100 | 100 | 100 | 100 | 94 | 68 | 10 | 0 |
| gammamix | 25 | 100 | 100 | 100 | 100 | 100 | 100 | 100 | 100 | 76 | 35 | 1 | 0 |
| gammamix | 50 | 100 | 100 | 100 | 100 | 100 | 100 | 100 | 100 | 66 | 17 | 0 | 0 |
| gammamix | 100 | 100 | 100 | 100 | 100 | 100 | 100 | 100 | 96 | 31 | 1 | 0 | 0 |
| gammamix | 200 | 100 | 100 | 100 | 100 | 100 | 100 | 100 | 82 | 8 | 0 | 0 | 0 |

Median size of the dictionary (`D`; empty dictionaries counted as 0):

``` r
knitr::kable(scenario_table("D_median"), digits = 0)
```

| distribution | k | True taxa only | Full dictionary | True taxa removed | 0.1 | 0.2 | 0.3 | 0.4 | 0.5 | 0.6 | 0.7 | 0.8 | 0.9 |
|:---|:---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| uniform | 5 | 5 | 6252 | 6247 | 6164 | 3257 | 842 | 217 | 58 | 10 | 2 | 0 | 0 |
| uniform | 10 | 10 | 6252 | 6242 | 6014 | 2878 | 678 | 166 | 37 | 6 | 2 | 0 | 0 |
| uniform | 25 | 25 | 6252 | 6227 | 5756 | 2330 | 450 | 88 | 15 | 2 | 0 | 0 | 0 |
| uniform | 50 | 50 | 6252 | 6202 | 5416 | 1924 | 343 | 56 | 8 | 2 | 0 | 0 | 0 |
| uniform | 100 | 100 | 6252 | 6152 | 4972 | 1600 | 223 | 26 | 3 | 0 | 0 | 0 | 0 |
| uniform | 200 | 200 | 6252 | 6052 | 4472 | 1260 | 158 | 19 | 2 | 0 | 0 | 0 | 0 |
| gammamix | 5 | 5 | 6252 | 6247 | 6166 | 3335 | 836 | 208 | 50 | 8 | 2 | 0 | 0 |
| gammamix | 10 | 10 | 6252 | 6242 | 6071 | 2875 | 648 | 158 | 34 | 6 | 2 | 0 | 0 |
| gammamix | 25 | 25 | 6252 | 6227 | 5722 | 2321 | 486 | 99 | 16 | 2 | 0 | 0 | 0 |
| gammamix | 50 | 50 | 6252 | 6202 | 5424 | 1927 | 336 | 48 | 7 | 2 | 0 | 0 | 0 |
| gammamix | 100 | 100 | 6252 | 6152 | 4970 | 1588 | 239 | 31 | 4 | 0 | 0 | 0 | 0 |
| gammamix | 200 | 200 | 6252 | 6052 | 4437 | 1246 | 160 | 18 | 2 | 0 | 0 | 0 | 0 |

### Figures

Each of the six panels (one per $k$) has two parts. Above: the median
(point) and IQR (bar) over the 100 communities for the two
distributions. Below, aligned with the same scenarios: the number of
successful solutions `n` (out of 100; the rest had an empty dictionary)
and the median dictionary size `D` (empty dictionaries counted as 0),
for each distribution. Without `n` and `D` the curves cannot be
interpreted, because at high thresholds the medians are computed from
fewer and fewer communities on a dictionary that has almost disappeared.

``` r
# One figure with a panel per k: median (point) and IQR (bar) over the scenarios, and under
# each panel a table with n (successful solutions) and D (median dictionary size).
fig_height <- 9.3   # inches; one full page

scenario_figure <- function(metric, ymin, ymax, reference_k = FALSE, log_y = FALSE) {

  row_levels <- rev(c("n uniform", "n gammamix", "D uniform", "D gammamix"))
  row_colors <- distribution_colors[sub("^[nD] ", "", row_levels)]

  panels <- lapply(levels(dat$k_true), function(k) {

    d <- scenario_summary %>% filter(k_true == k)
    d$y  <- d[[metric]]
    d$lo <- d[[ymin]]
    d$hi <- d[[ymax]]

    p_main <- ggplot(d, aes(scenario_plot, y, group = distribution,
                            color = distribution, linetype = distribution))
    if (reference_k) {
      p_main <- p_main + geom_hline(yintercept = as.numeric(k), linetype = "dotted",
                                    color = "grey30", linewidth = 0.4)
    }
    p_main <- p_main +
      geom_line(linewidth = 0.55, na.rm = TRUE, position = position_dodge(width = 0.5)) +
      geom_errorbar(aes(ymin = lo, ymax = hi), width = 0.25, linewidth = 0.45, linetype = "solid",
                    na.rm = TRUE, position = position_dodge(width = 0.5)) +
      geom_point(size = 1.4, na.rm = TRUE, position = position_dodge(width = 0.5)) +
      scale_color_manual(values = distribution_colors, name = NULL) +
      scale_linetype_manual(values = distribution_linetypes, name = NULL) +
      scale_x_discrete(drop = FALSE) +
      labs(title = bquote(k[true] == .(k)), x = NULL, y = NULL) +
      theme_bw(base_size = base_size) +
      theme(panel.grid.minor = element_blank(),
            axis.text.x = element_blank(), axis.ticks.x = element_blank(),
            plot.title = element_text(size = base_size, face = "bold", hjust = 0.5),
            plot.margin = margin(2, 2, 0, 2))
    p_main <- p_main + if (log_y) {
      scale_y_log10(expand = expansion(mult = c(0.05, 0.12)),
                    breaks = c(1, 2, 5, 10, 20, 50, 100, 200, 500, 1000, 2000, 5000))
    } else {
      scale_y_continuous(expand = expansion(mult = c(0.05, 0.12)))
    }

    # n and D under the panel, one row per quantity and distribution
    tab <- d %>%
      select(distribution, scenario_plot, n, D_median) %>%
      pivot_longer(c(n, D_median), names_to = "quantity", values_to = "value") %>%
      mutate(row = factor(paste(ifelse(quantity == "n", "n", "D"), distribution),
                          levels = row_levels),
             label = ifelse(is.na(value), "", as.character(round(value))))

    p_tab <- ggplot(tab, aes(scenario_plot, row, label = label, color = distribution)) +
      geom_text(size = 1.9) +
      scale_color_manual(values = distribution_colors, guide = "none") +
      scale_x_discrete(drop = FALSE,
                       labels = c("True taxa only" = "True taxa\nonly",
                                  "Full dictionary" = "Full\ndictionary",
                                  "True taxa removed" = "True taxa\nremoved")) +
      labs(x = NULL, y = NULL) +
      theme_bw(base_size = base_size) +
      theme(panel.grid = element_blank(), panel.border = element_blank(),
            axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, size = 5.5, lineheight = 0.8),
            axis.text.y = element_text(size = 5.5, color = row_colors),
            axis.ticks = element_blank(),
            plot.margin = margin(0, 2, 2, 2))

    (p_main / p_tab) + plot_layout(heights = c(1, 0.38))
  })

  wrap_plots(panels, ncol = 2, nrow = 3) +
    plot_layout(guides = "collect") & legend_theme
}

# Add the common axis titles around a patchwork figure and return a grob
add_axis_titles <- function(fig, ylab,
                            xlab = "Dictionary scenario / normalised Euclidean-distance threshold") {
  gridExtra::arrangeGrob(
    grid::textGrob(ylab, rot = 90, gp = grid::gpar(fontsize = base_size)),
    gridExtra::arrangeGrob(
      patchwork::patchworkGrob(fig),
      grid::textGrob(xlab, gp = grid::gpar(fontsize = base_size)),
      ncol = 1, heights = c(40, 0.6)),
    ncol = 2, widths = c(0.6, 20))
}
```

#### Approximation error

``` r
fig_error <- add_axis_titles(
  scenario_figure("predErr_median", "predErr_Q1", "predErr_Q3"),
  "Relative approximation error")
png_error <- save_figure(fig_error, "approximation_error_by_scenario",
                         width = fig_width, height = fig_height)
knitr::include_graphics(png_error)
```

![](Figures/approximation_error_by_scenario.png)

#### Estimated richness

The dotted line is the true number of taxa $k$. The vertical axis is
logarithmic, because the estimated richness ranges from a few taxa
(strong pruning) to thousands (full dictionary at large $k$).

``` r
fig_richness <- add_axis_titles(
  scenario_figure("kHat_median", "kHat_Q1", "kHat_Q3", reference_k = TRUE, log_y = TRUE),
  expression(hat(k)))
png_richness <- save_figure(fig_richness, "estimated_richness_by_scenario",
                            width = fig_width, height = fig_height)
knitr::include_graphics(png_richness)
```

![](Figures/estimated_richness_by_scenario.png)

``` r
if (write_outputs) {
  write.csv(scenario_summary, file.path(output_dir, "scenario_summary.csv"), row.names = FALSE)
  write.csv(deletion_summary, file.path(output_dir, "dictionary_deletion_summary.csv"),
            row.names = FALSE)
  write.csv(deletion_pooled, file.path(output_dir, "dictionary_deletion_pooled.csv"),
            row.names = FALSE)
}
```

## Step 4 — Abundance of the reconstructed solutions

### Abundance cut-offs

``` r
cutoff_columns <- grep("^n_wHat_gt_", names(solution_summary), value = TRUE)
cutoff_labels <- c("> 0", "> 1e-8", "> 1e-6", "> 1e-4", "> 0.01 %", "> 0.1 %", "> 1 %")
stopifnot(length(cutoff_columns) == length(cutoff_labels))

threshold_counts <- solution_summary %>%
  select(distribution, k_true, iteration, scenario, scenario_class, distanceThreshold,
         all_of(cutoff_columns)) %>%
  pivot_longer(all_of(cutoff_columns), names_to = "abundance_cutoff", values_to = "n_taxa") %>%
  mutate(abundance_cutoff = factor(abundance_cutoff, levels = cutoff_columns,
                                   labels = cutoff_labels))

threshold_reference <- threshold_counts %>%
  filter(scenario %in% c("potentialIsEqActive", "zero", "delSetIsEqActive")) %>%
  group_by(distribution, k_true, scenario, abundance_cutoff) %>%
  summarise(median_n_taxa = median(n_taxa), .groups = "drop") %>%
  pivot_wider(names_from = abundance_cutoff, values_from = median_n_taxa)

knitr::kable(threshold_reference %>% filter(distribution == "gammamix"), digits = 1)
```

| distribution | k_true | scenario | \> 0 | \> 1e-8 | \> 1e-6 | \> 1e-4 | \> 0.01 % | \> 0.1 % | \> 1 % |
|:---|---:|:---|---:|---:|---:|---:|---:|---:|---:|
| gammamix | 5 | delSetIsEqActive | 53.0 | 53.0 | 53.0 | 53.0 | 53.0 | 47.0 | 22.0 |
| gammamix | 5 | potentialIsEqActive | 5.0 | 5.0 | 5.0 | 5.0 | 5.0 | 5.0 | 5.0 |
| gammamix | 5 | zero | 5.0 | 5.0 | 5.0 | 5.0 | 5.0 | 5.0 | 5.0 |
| gammamix | 10 | delSetIsEqActive | 74.0 | 74.0 | 74.0 | 74.0 | 72.5 | 59.5 | 24.0 |
| gammamix | 10 | potentialIsEqActive | 10.0 | 10.0 | 10.0 | 10.0 | 10.0 | 10.0 | 8.0 |
| gammamix | 10 | zero | 10.0 | 10.0 | 10.0 | 10.0 | 10.0 | 10.0 | 8.0 |
| gammamix | 25 | delSetIsEqActive | 75.0 | 75.0 | 75.0 | 75.0 | 74.0 | 60.5 | 21.0 |
| gammamix | 25 | potentialIsEqActive | 25.0 | 25.0 | 25.0 | 25.0 | 25.0 | 23.0 | 11.0 |
| gammamix | 25 | zero | 27.0 | 27.0 | 27.0 | 27.0 | 27.0 | 24.0 | 11.0 |
| gammamix | 50 | delSetIsEqActive | 91.0 | 91.0 | 91.0 | 91.0 | 90.0 | 79.0 | 23.5 |
| gammamix | 50 | potentialIsEqActive | 50.0 | 50.0 | 50.0 | 50.0 | 49.0 | 43.0 | 12.0 |
| gammamix | 50 | zero | 57.5 | 57.5 | 57.5 | 57.5 | 53.5 | 45.0 | 12.0 |
| gammamix | 100 | delSetIsEqActive | 126.5 | 126.5 | 126.5 | 126.5 | 125.0 | 104.0 | 24.0 |
| gammamix | 100 | potentialIsEqActive | 100.0 | 100.0 | 100.0 | 100.0 | 97.0 | 69.5 | 8.0 |
| gammamix | 100 | zero | 126.0 | 126.0 | 126.0 | 125.0 | 105.0 | 70.0 | 8.0 |
| gammamix | 200 | delSetIsEqActive | 162.0 | 162.0 | 162.0 | 162.0 | 158.5 | 132.5 | 26.0 |
| gammamix | 200 | potentialIsEqActive | 200.0 | 200.0 | 200.0 | 200.0 | 185.0 | 95.0 | 10.0 |
| gammamix | 200 | zero | 802.5 | 802.5 | 802.5 | 742.5 | 217.0 | 90.0 | 10.0 |

``` r
if (write_outputs) {
  write.csv(threshold_counts, file.path(output_dir, "abundance_threshold_counts.csv"),
            row.names = FALSE)
}
```

The table shows, for the three reference scenarios of one distribution,
the median number of estimated taxa above each cut-off. The other
distribution is in `abundance_threshold_counts.csv`.

### Taxa that carry most of the reconstructed abundance

``` r
concentration_long <- solution_summary %>%
  select(distribution, k_true, iteration, scenario,
         starts_with("n_wHat_for_")) %>%
  pivot_longer(starts_with("n_wHat_for_"), names_to = "cumulative_fraction",
               values_to = "n_taxa") %>%
  mutate(
    cumulative_fraction = factor(cumulative_fraction,
      levels = paste0("n_wHat_for_", c("50pct", "90pct", "95pct", "99pct")),
      labels = c("50%", "90%", "95%", "99%")),
    scenario_label = factor(
      case_when(scenario == "potentialIsEqActive" ~ "True taxa only",
                scenario == "zero" ~ "Full dictionary",
                scenario == "delSetIsEqActive" ~ "True taxa removed"),
      levels = c("True taxa only", "Full dictionary", "True taxa removed")),
    distribution = factor(distribution, levels = distribution_levels),
    k_true = factor(k_true, levels = k_levels)
  ) %>%
  filter(!is.na(scenario_label))

concentration_summary <- concentration_long %>%
  group_by(distribution, k_true, scenario_label, cumulative_fraction) %>%
  summarise(n = n(), median_n_taxa = median(n_taxa, na.rm = TRUE),
            Q1_n_taxa = quantile(n_taxa, 0.25, na.rm = TRUE),
            Q3_n_taxa = quantile(n_taxa, 0.75, na.rm = TRUE), .groups = "drop")

# Number of successful solutions (n) and median dictionary size (D) of the three reference scenarios
reference_nD <- dat %>%
  filter(scenario %in% c("potentialIsEqActive", "zero", "delSetIsEqActive")) %>%
  group_by(distribution, k = k_true, scenario_plot) %>%
  summarise(n_D = paste0(sum(status == "ok"), " / ", median(n_admissible)), .groups = "drop") %>%
  pivot_wider(names_from = scenario_plot, values_from = n_D)
knitr::kable(reference_nD)
```

| distribution | k   | True taxa only | Full dictionary | True taxa removed |
|:-------------|:----|:---------------|:----------------|:------------------|
| uniform      | 5   | 100 / 5        | 100 / 6252      | 100 / 6247        |
| uniform      | 10  | 100 / 10       | 100 / 6252      | 100 / 6242        |
| uniform      | 25  | 100 / 25       | 100 / 6252      | 100 / 6227        |
| uniform      | 50  | 100 / 50       | 100 / 6252      | 100 / 6202        |
| uniform      | 100 | 100 / 100      | 100 / 6252      | 100 / 6152        |
| uniform      | 200 | 100 / 200      | 100 / 6252      | 100 / 6052        |
| gammamix     | 5   | 100 / 5        | 100 / 6252      | 100 / 6247        |
| gammamix     | 10  | 100 / 10       | 100 / 6252      | 100 / 6242        |
| gammamix     | 25  | 100 / 25       | 100 / 6252      | 100 / 6227        |
| gammamix     | 50  | 100 / 50       | 100 / 6252      | 100 / 6202        |
| gammamix     | 100 | 100 / 100      | 100 / 6252      | 100 / 6152        |
| gammamix     | 200 | 100 / 200      | 100 / 6252      | 100 / 6052        |

``` r
# One panel per k: median (point) and IQR (bar) of the number of taxa that carry a share of the
# abundance, and under it the plotted medians as a table (one row per distribution and scenario)
scenario_short <- c("True taxa only" = "true only", "Full dictionary" = "full",
                    "True taxa removed" = "removed")
conc_row_levels <- rev(paste0(rep(distribution_levels, each = 3), ", ", scenario_short))
conc_row_colors <- distribution_colors[sub(",.*$", "", conc_row_levels)]

panels <- lapply(levels(concentration_summary$k_true), function(k) {

  d <- concentration_summary %>% filter(k_true == k)

  p_main <- ggplot(d, aes(cumulative_fraction, median_n_taxa,
                          group = interaction(distribution, scenario_label),
                          color = distribution, linetype = scenario_label, shape = scenario_label)) +
    geom_hline(yintercept = as.numeric(k), linetype = "dashed", color = "black", linewidth = 0.4) +
    geom_line(linewidth = 0.55) + geom_point(size = 1.4) +
    geom_errorbar(aes(ymin = Q1_n_taxa, ymax = Q3_n_taxa), width = 0.2, linewidth = 0.45,
                  linetype = "solid") +
    scale_color_manual(values = distribution_colors, name = NULL) +
    scale_linetype_manual(values = c("True taxa only" = "solid", "Full dictionary" = "dashed",
                                     "True taxa removed" = "dotted"), name = "Scenario") +
    scale_shape_manual(values = c("True taxa only" = 16, "Full dictionary" = 17,
                                  "True taxa removed" = 15), name = "Scenario") +
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.15))) +
    labs(title = bquote(k[true] == .(k)), x = NULL, y = NULL) +
    theme_bw(base_size = base_size) +
    theme(panel.grid.minor = element_blank(),
          axis.text.x = element_blank(), axis.ticks.x = element_blank(),
          plot.title = element_text(size = base_size, face = "bold", hjust = 0.5),
          plot.margin = margin(2, 2, 0, 2))

  tab <- d %>%
    mutate(row = factor(paste0(distribution, ", ", scenario_short[as.character(scenario_label)]),
                        levels = conc_row_levels),
           label = as.character(round(median_n_taxa)))

  p_tab <- ggplot(tab, aes(cumulative_fraction, row, label = label, color = distribution)) +
    geom_text(size = 1.9) +
    scale_color_manual(values = distribution_colors, guide = "none") +
    labs(x = NULL, y = NULL) +
    theme_bw(base_size = base_size) +
    theme(panel.grid = element_blank(), panel.border = element_blank(),
          axis.text.x = element_text(size = 6),
          axis.text.y = element_text(size = 5.5, color = conc_row_colors),
          axis.ticks = element_blank(),
          plot.margin = margin(0, 2, 2, 2))

  (p_main / p_tab) + plot_layout(heights = c(1, 0.5))
})

fig_concentration <- add_axis_titles(
  wrap_plots(panels, ncol = 2, nrow = 3) + plot_layout(guides = "collect") & legend_theme &
    theme(legend.key.width = grid::unit(2, "lines"),
          legend.text = element_text(size = 6.5, margin = margin(l = 2, r = 6))),
  "Number of taxa required",
  xlab = "Cumulative fraction of the reconstructed abundance")

png_concentration <- save_figure(fig_concentration, "taxa_for_cumulative_abundance",
                                 width = fig_width, height = fig_height)
knitr::include_graphics(png_concentration)
```

![](Figures/taxa_for_cumulative_abundance.png)

``` r
if (write_outputs) {
  write.csv(concentration_summary, file.path(output_dir, "abundance_concentration_summary.csv"),
            row.names = FALSE)
}
```

The table above shows, for every distribution and the three reference
scenarios, the number of successful solutions `n` and the median
dictionary size `D` (`n / D`). Under each panel of the figure the
plotted medians are written for the same rows. The dashed horizontal
line is the true number of taxa. A solution with a spread-out estimate
needs many more taxa than $k$ to reach 99 % of the abundance, while a
solution that finds the true taxa needs about $k$.

## Step 5 — Why is the estimate with the full dictionary so wide?

With the full dictionary, `kHat` counts every taxon whose estimated
abundance is at least 1e-5 % (`zero_threshold` of
`deconvoluteCOREv2.R`). The dictionary matrix has 1,296 rows (compounds)
and 6,252 columns (taxa), so the system has far more unknowns than
equations. Many different non-negative combinations of taxa then
reproduce the same profile exactly, and an interior-point solver (ECOS)
returns a point in the middle of this set of solutions, which can be
dense: thousands of taxa with tiny abundances. If this is the reason,
`kHat` is large while the number of taxa needed for 99 % of the
abundance stays close to $k$. The tables below separate the two cases
for every community with the full dictionary.

``` r
keys <- c("distribution", "k_true", "iteration", "scenario")

full_dictionary <- simulation_summary %>%
  filter(scenario == "zero") %>%
  select(all_of(keys), status, solver_status, kHat, predErr, n_admissible) %>%
  left_join(solution_summary %>%
              select(all_of(keys), max_wHat, n_wHat_for_99pct, all_of(cutoff_columns)),
            by = keys) %>%
  mutate(distribution = factor(distribution, levels = distribution_levels),
         share_of_dictionary = kHat / n_admissible)

# 1. Distribution of kHat per distribution and k
full_dictionary %>%
  filter(status == "ok") %>%
  group_by(distribution, k = k_true) %>%
  summarise(n = n(), kHat_min = min(kHat), kHat_Q1 = quantile(kHat, 0.25),
            kHat_median = median(kHat), kHat_Q3 = quantile(kHat, 0.75), kHat_max = max(kHat),
            taxa_for_99pct_median = median(n_wHat_for_99pct), .groups = "drop") %>%
  knitr::kable(digits = 0)
```

| distribution | k | n | kHat_min | kHat_Q1 | kHat_median | kHat_Q3 | kHat_max | taxa_for_99pct_median |
|:---|---:|---:|---:|---:|---:|---:|---:|---:|
| uniform | 5 | 100 | 5 | 5 | 5 | 5 | 48 | 5 |
| uniform | 10 | 100 | 10 | 10 | 11 | 12 | 61 | 10 |
| uniform | 25 | 100 | 25 | 25 | 28 | 34 | 76 | 25 |
| uniform | 50 | 100 | 50 | 52 | 57 | 66 | 114 | 50 |
| uniform | 100 | 100 | 101 | 109 | 121 | 154 | 186 | 102 |
| uniform | 200 | 100 | 276 | 824 | 1114 | 5600 | 5912 | 524 |
| gammamix | 5 | 100 | 5 | 5 | 5 | 5 | 48 | 5 |
| gammamix | 10 | 100 | 10 | 10 | 10 | 11 | 56 | 9 |
| gammamix | 25 | 100 | 25 | 25 | 27 | 32 | 90 | 21 |
| gammamix | 50 | 100 | 50 | 52 | 58 | 70 | 117 | 43 |
| gammamix | 100 | 100 | 101 | 113 | 126 | 154 | 179 | 80 |
| gammamix | 200 | 100 | 613 | 749 | 802 | 885 | 5574 | 242 |

Median number of taxa above each abundance cut-off with the full
dictionary (the truth is $k$):

``` r
full_dictionary %>%
  filter(status == "ok") %>%
  group_by(distribution, k = k_true) %>%
  summarise(across(all_of(cutoff_columns), median), .groups = "drop") %>%
  setNames(c("distribution", "k", cutoff_labels)) %>%
  knitr::kable(digits = 0)
```

| distribution |   k | \> 0 | \> 1e-8 | \> 1e-6 | \> 1e-4 | \> 0.01 % | \> 0.1 % | \> 1 % |
|:-------------|----:|-----:|--------:|--------:|--------:|----------:|---------:|-------:|
| uniform      |   5 |    5 |       5 |       5 |       5 |         5 |        5 |      5 |
| uniform      |  10 |   11 |      11 |      11 |      11 |        11 |       10 |     10 |
| uniform      |  25 |   28 |      28 |      28 |      28 |        27 |       26 |     22 |
| uniform      |  50 |   57 |      57 |      57 |      57 |        57 |       52 |     37 |
| uniform      | 100 |  121 |     121 |     121 |     121 |       115 |      103 |     47 |
| uniform      | 200 | 1114 |    1114 |    1114 |     826 |       474 |      186 |      0 |
| gammamix     |   5 |    5 |       5 |       5 |       5 |         5 |        5 |      5 |
| gammamix     |  10 |   10 |      10 |      10 |      10 |        10 |       10 |      8 |
| gammamix     |  25 |   27 |      27 |      27 |      27 |        27 |       24 |     11 |
| gammamix     |  50 |   58 |      58 |      58 |      58 |        54 |       45 |     12 |
| gammamix     | 100 |  126 |     126 |     126 |     125 |       105 |       70 |      8 |
| gammamix     | 200 |  802 |     802 |     802 |     742 |       217 |       90 |     10 |

Solver status. `optimal` means that the solver converged;
`optimal_inaccurate` that it reached its tolerances only with reduced
accuracy; `user_limit` that it stopped at its iteration limit before it
converged. First the full-dictionary solutions, with the metrics by
status (an estimate from a solver that stopped at its limit is not a
converged solution):

``` r
full_dictionary %>%
  group_by(distribution, k = k_true, status, solver_status) %>%
  summarise(n = n(), predErr_median = median(predErr, na.rm = TRUE),
            kHat_median = median(kHat, na.rm = TRUE),
            taxa_for_99pct_median = median(n_wHat_for_99pct, na.rm = TRUE),
            .groups = "drop") %>%
  knitr::kable(digits = 3)
```

| distribution | k | status | solver_status | n | predErr_median | kHat_median | taxa_for_99pct_median |
|:---|---:|:---|:---|---:|---:|---:|---:|
| uniform | 5 | ok | optimal | 100 | 0 | 5.0 | 5.0 |
| uniform | 10 | ok | optimal | 100 | 0 | 11.0 | 10.0 |
| uniform | 25 | ok | optimal | 100 | 0 | 27.5 | 25.0 |
| uniform | 50 | ok | optimal | 100 | 0 | 57.0 | 50.0 |
| uniform | 100 | ok | optimal | 100 | 0 | 121.0 | 102.0 |
| uniform | 200 | ok | optimal | 38 | 0 | 5639.0 | 741.0 |
| uniform | 200 | ok | optimal_inaccurate | 12 | 0 | 824.0 | 459.5 |
| uniform | 200 | ok | user_limit | 50 | 0 | 855.0 | 469.5 |
| gammamix | 5 | ok | optimal | 100 | 0 | 5.0 | 5.0 |
| gammamix | 10 | ok | optimal | 100 | 0 | 10.0 | 9.0 |
| gammamix | 25 | ok | optimal | 100 | 0 | 27.0 | 21.0 |
| gammamix | 50 | ok | optimal | 100 | 0 | 57.5 | 43.0 |
| gammamix | 100 | ok | optimal | 93 | 0 | 126.0 | 80.0 |
| gammamix | 100 | ok | optimal_inaccurate | 7 | 0 | 150.0 | 81.0 |
| gammamix | 200 | ok | optimal | 1 | 0 | 5574.0 | 503.0 |
| gammamix | 200 | ok | optimal_inaccurate | 15 | 0 | 714.0 | 176.0 |
| gammamix | 200 | ok | user_limit | 84 | 0 | 813.0 | 258.5 |

The same count for all scenarios (number of solutions per solver
status), to see whether the solver limit is specific to the full
dictionary:

``` r
simulation_summary %>%
  filter(status == "ok") %>%
  mutate(scenario_plot = label_scenario(scenario, distanceThreshold)) %>%
  count(scenario_plot, solver_status) %>%
  pivot_wider(names_from = solver_status, values_from = n, values_fill = 0) %>%
  knitr::kable()
```

| scenario_plot     | optimal | optimal_inaccurate | user_limit |
|:------------------|--------:|-------------------:|-----------:|
| True taxa only    |    1187 |                 13 |          0 |
| Full dictionary   |    1032 |                 34 |        134 |
| True taxa removed |    1200 |                  0 |          0 |
| 0.1               |    1200 |                  0 |          0 |
| 0.2               |    1200 |                  0 |          0 |
| 0.3               |    1200 |                  0 |          0 |
| 0.4               |    1200 |                  0 |          0 |
| 0.5               |    1156 |                  0 |          0 |
| 0.6               |     727 |                  0 |          0 |
| 0.7               |     392 |                  0 |          0 |
| 0.8               |      81 |                  0 |          0 |

The ten communities with the largest `kHat` (share of the dictionary
that is used in `share_of_dictionary`):

``` r
full_dictionary %>%
  filter(status == "ok") %>%
  arrange(desc(kHat)) %>%
  select(distribution, k = k_true, iteration, solver_status, kHat, share_of_dictionary,
         n_wHat_for_99pct, max_wHat, predErr) %>%
  head(10) %>%
  knitr::kable(digits = 3)
```

| distribution | k | iteration | solver_status | kHat | share_of_dictionary | n_wHat_for_99pct | max_wHat | predErr |
|:---|---:|---:|:---|---:|---:|---:|---:|---:|
| uniform | 200 | 48 | optimal | 5912 | 0.946 | 898 | 0.985 | 0 |
| uniform | 200 | 5 | optimal | 5865 | 0.938 | 829 | 1.044 | 0 |
| uniform | 200 | 71 | optimal | 5860 | 0.937 | 1148 | 0.971 | 0 |
| uniform | 200 | 24 | optimal | 5829 | 0.932 | 1008 | 0.864 | 0 |
| uniform | 200 | 15 | optimal | 5801 | 0.928 | 655 | 0.958 | 0 |
| uniform | 200 | 55 | optimal | 5794 | 0.927 | 1499 | 1.015 | 0 |
| uniform | 200 | 20 | optimal | 5769 | 0.923 | 771 | 0.963 | 0 |
| uniform | 200 | 68 | optimal | 5741 | 0.918 | 796 | 0.915 | 0 |
| uniform | 200 | 95 | optimal | 5731 | 0.917 | 710 | 0.933 | 0 |
| uniform | 200 | 2 | optimal | 5710 | 0.913 | 596 | 0.965 | 0 |

``` r
if (write_outputs) {
  write.csv(full_dictionary, file.path(output_dir, "full_dictionary_diagnostics.csv"),
            row.names = FALSE)
}
```

``` r
# ---- Figure for internal use: estimated richness (kHat) versus taxa needed for 99 % of the abundance ----
# Paste at the end of Step 5 of 03_Figures_and_abundance.qmd (uses `full_dictionary`, `k_levels`,
# `distribution_levels`, `base_size`, `fig_width`, `figure_dir`, `save_figure` defined there).

quantity_levels <- c("kHat (all taxa >= 1e-5 %)", "Taxa carrying 99 % of the abundance")
quantity_colors <- setNames(c("grey60", "#009E73"), quantity_levels)

k99_long <- full_dictionary %>%
  filter(status == "ok") %>%
  transmute(distribution, k_true, solver_status,
            `kHat (all taxa >= 1e-5 %)` = kHat,
            `Taxa carrying 99 % of the abundance` = n_wHat_for_99pct) %>%
  pivot_longer(all_of(quantity_levels), names_to = "quantity", values_to = "n_taxa") %>%
  mutate(k_true = factor(k_true, levels = k_levels),
         quantity = factor(quantity, levels = quantity_levels),
         solver_status = factor(solver_status,
                                levels = c("optimal", "optimal_inaccurate", "user_limit")))

# True richness as a dashed segment over the pair of boxes of each k
k_reference <- data.frame(k_true = factor(k_levels, levels = k_levels), k = k_levels)

fig_k99 <- ggplot(k99_long, aes(k_true, n_taxa)) +
  geom_boxplot(aes(fill = quantity), position = position_dodge(width = 0.8), width = 0.7,
               outlier.shape = NA, linewidth = 0.3, alpha = 0.55) +
  geom_point(aes(fill = quantity, shape = solver_status),
             position = position_jitterdodge(jitter.width = 0.2, dodge.width = 0.8),
             size = 0.7, alpha = 0.5, color = "grey15") +
  geom_errorbar(data = k_reference, aes(x = k_true, ymin = k, ymax = k), inherit.aes = FALSE,
                width = 0.85, linetype = "dashed", linewidth = 0.4) +
  facet_wrap(~ distribution, ncol = 2) +
  scale_y_log10(breaks = c(1, 2, 5, 10, 20, 50, 100, 200, 500, 1000, 2000, 5000)) +
  scale_fill_manual(values = quantity_colors, name = NULL) +
  scale_shape_manual(values = c(optimal = 21, optimal_inaccurate = 24, user_limit = 4),
                     name = "Solver status", drop = FALSE) +
  guides(fill = guide_legend(override.aes = list(shape = NA, alpha = 0.55))) +
  labs(x = expression(k[true]), y = "Number of taxa (full dictionary; dashed = true richness)") +
  theme_bw(base_size = base_size) +
  theme(panel.grid.minor = element_blank(), legend.position = "bottom",
        legend.text = element_text(size = 7), legend.title = element_text(size = 7))

png_k99 <- save_figure(fig_k99, "khat_vs_taxa_for_99pct", width = fig_width, height = 3.8)
knitr::include_graphics(png_k99)
```

![](Figures/khat_vs_taxa_for_99pct.png)

# Output files

``` r
if (write_outputs) {
  writeLines(c(
    "Chapter 0_ResultsSimulation, document 03_Figures_and_abundance.qmd",
    "",
    "figures/approximation_error_by_scenario.pdf|png     relative approximation error in every dictionary scenario, panel per k",
    "figures/estimated_richness_by_scenario.pdf|png      estimated number of taxa in every dictionary scenario, panel per k",
    "figures/dictionary_deletion_by_threshold.pdf|png     fraction of the dictionary deleted by the distance-based scenarios",
    "figures/taxa_for_cumulative_abundance.pdf|png        number of taxa carrying 50, 90, 95 and 99 % of the reconstructed abundance",
    "results/scenario_summary.csv                         median and IQR of the metrics per distribution, k and scenario",
    "results/dictionary_deletion_summary.csv              dictionary size and fraction deleted per distribution, k and scenario",
    "results/dictionary_deletion_pooled.csv               the same, pooled over the two distributions, per k and threshold",
    "results/abundance_threshold_counts.csv               number of estimated taxa above each abundance cut-off, per solution",
    "results/abundance_concentration_summary.csv          taxa needed for a share of the reconstructed abundance (median, quartiles)",
    "results/full_dictionary_diagnostics.csv              per community with the full dictionary: kHat, taxa for 99 % of the abundance, solver status",
    "results/sessionInfo_03_Figures_and_abundance.txt     R environment of the last run"
  ), file.path(output_dir, "readme_03_Figures_and_abundance.txt"))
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
    [1] patchwork_1.3.2 ggplot2_4.0.3   tidyr_1.3.2     dplyr_1.2.1    

    loaded via a namespace (and not attached):
     [1] gtable_0.3.6       jsonlite_2.0.0     compiler_4.6.1     tidyselect_1.2.1  
     [5] gridExtra_2.3      png_0.1-9          textshaping_1.0.5  systemfonts_1.3.2 
     [9] scales_1.4.0       yaml_2.3.12        fastmap_1.2.0      R6_2.6.1          
    [13] labeling_0.4.3     generics_0.1.4     knitr_1.51         tibble_3.3.1      
    [17] pillar_1.11.1      RColorBrewer_1.1-3 rlang_1.3.0        xfun_0.59         
    [21] S7_0.2.2           otel_0.2.0         cli_3.6.6          withr_3.0.2       
    [25] magrittr_2.0.5     digest_0.6.39      grid_4.6.1         rstudioapi_0.19.0 
    [29] lifecycle_1.0.5    vctrs_0.7.3        evaluate_1.0.5     glue_1.8.1        
    [33] farver_2.1.2       ragg_1.5.2         rmarkdown_2.31     purrr_1.2.2       
    [37] tools_4.6.1        pkgconfig_2.0.3    htmltools_0.5.9   

``` r
if (write_outputs) {
  writeLines(capture.output(sessionInfo()),
             file.path(output_dir, "sessionInfo_03_Figures_and_abundance.txt"))
}
```

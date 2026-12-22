# Simulation study: ground-truth communities


- [Purpose](#purpose)
- [Workflow overview](#workflow-overview)
- [Inputsf](#inputsf)
- [Outputs](#outputs)
- [Methodological decisions](#methodological-decisions)
- [Analysis](#analysis)
  - [Packages and settings](#packages-and-settings)
  - [Step 1 — The simulation matrix](#step-1--the-simulation-matrix)
  - [Step 2 — Distances between
    bacteria](#step-2--distances-between-bacteria)
  - [Step 3 — Draw valid communities](#step-3--draw-valid-communities)
  - [Step 4 — Check the communities](#step-4--check-the-communities)
  - [Step 5 — Save the communities](#step-5--save-the-communities)
  - [Step 6 — Abundance distributions](#step-6--abundance-distributions)
- [Output files](#output-files)
- [Session information](#session-information)

# Purpose

This document generates the **ground-truth (GT) communities** of the
simulation study and describes how they are built. A GT community is a
known bacterial composition; its metabolic profile is computed from the
simulation matrix $S$, and the deconvolution (`01_Simulations.qmd`)
tries to recover the composition from that profile.

Run from start to end, the document

1.  checks the simulation matrix $S$ and finds bacteria with identical
    metabolic profiles,
2.  draws `n_iter` valid communities for every combination of richness
    $k$ and abundance distribution,
3.  saves them, together with the generation summary and a figure of
    their abundance distributions.

All random draws depend on one seed (`seed` in the header), so the same
seed gives the same communities.

# Workflow overview

```mermaid
flowchart TD
    A["data/Smat_simulation.rda<br>(1,296 compounds × 6,252 KEGG organisms)"] --> B["Check S and find<br>identical columns"]
    B --> C["Normalized Euclidean distance<br>between all pairs of taxa"]
    C --> D["Draw a community:<br>k active taxa + abundances"]
    D --> E{"Two active taxa<br>at distance 0?"}
    E -- yes --> D
    E -- no --> F["Accepted community"]
    F --> G["results/ground_truth_communities.csv"]
    F --> H["results/ground_truth_generation_summary.csv"]
    F --> I["figures/ground_truth_abundance_distributions"]
```

# Inputsf

| Input | File / object | Description |
|----|----|----|
| Simulation matrix | `data/Smat_simulation.rda` (object `Smat`) | Metabolic-potential matrix $S$ of the simulation study: 1,296 compounds (rows, KEGG compound identifiers) × 6,252 bacteria (columns, KEGG organism codes). It is **not** the matrix of the CRC analysis (`Smat2026`). |
| Distance functions | `src/distanceSimulationUtils.R` | Normalized Euclidean distance between the columns of $S$ |
| GT generators | `src/groundTruthGenerators.R` | Uniform and gamma-mixture communities, rejection of invalid draws |
| Parameters | header of this document | `seed`, `n_iter`, `k_values`, `distributions`, `distance_threshold` |

# Outputs

| Output | Type | Description |
|----|----|----|
| `results/ground_truth_communities.csv` | table | One row per active taxon of every accepted community: `distribution`, `k`, `iteration`, `taxon`, `abundance` (the abundance of all other taxa is 0) |
| `results/ground_truth_generation_summary.csv` | table | Per distribution and $k$: draws, rejections, smallest distance between two active taxa |
| `results/smat_identical_columns.csv` | table | Bacteria of $S$ that have exactly the same column as another bacterium |
| `figures/ground_truth_abundance_distributions.pdf` (+ `.png`) | figure | Rank-abundance curves of the accepted communities |
| `results/sessionInfo_00_Ground_truth.txt`, `results/readme_00_Ground_truth.txt`, `figures/readme_00_Ground_truth.txt` | text | R environment and description of the files |

# Methodological decisions

- **Simulation matrix.** The simulations use `Smat_simulation.rda`:
  1,296 compounds × 6,252 bacteria. Columns are named by KEGG organism
  code. R renames a code that is a reserved word (`for` becomes `for.`).
- **Richness.** The communities have $k \in \{5, 10, 25, 50, 100, 200\}$
  active taxa.
- **Active taxa.** The $k$ active taxa are sampled uniformly and without
  replacement from the 6,252 bacteria.
- **Abundances.** Two distributions are used. After drawing, abundances
  are divided by their sum and multiplied by 100, so every community
  sums to 100.
  - `uniform`: $a_i \sim \mathrm{U}(0, 1)$, independently for each
    active taxon.
  - `gammamix`: each active taxon is *dominant* with probability 0.05
    and then
    $a_i \sim \mathrm{Gamma}(\text{shape}=3,\ \text{scale}=10)$;
    otherwise it is *rare* and
    $a_i \sim \mathrm{Gamma}(\text{shape}=1,\ \text{scale}=0.5)$. This
    gives a few abundant taxa and many rare ones.
- **Valid communities.** A draw is rejected if two of its active taxa
  are at normalized Euclidean distance $\le 0$, i.e. if they have
  identical metabolic profiles. Such taxa cannot be separated by any
  deconvolution, so a community containing both would make the recovery
  of the true taxa impossible by construction. Rejected draws are
  discarded and drawing continues until `n_iter` communities are
  accepted.
- **Distance.** The distance between two bacteria is the Euclidean
  distance between their columns of $S$, divided by the largest such
  distance in the matrix (so all distances lie in $[0, 1]$). Distances
  between identical columns are set to exactly 0, to avoid differences
  caused by rounding.
- **Reproducibility.** `set.seed()` is called once for every combination
  of distribution and $k$, with
  `seed + 100000 * (index of distribution) + k`. Each combination is
  therefore reproducible independently of the others, and increasing
  `n_iter` keeps the communities already generated (the first `n_iter`
  accepted draws are kept). Random numbers come from R’s default
  generators (Mersenne-Twister, Inversion, Rejection sampling);
  `sessionInfo_00_Ground_truth.txt` records the R version.

# Analysis

## Packages and settings

``` r
library(ggplot2)

source(file.path(src_dir, "distanceSimulationUtils.R"))
source(file.path(src_dir, "groundTruthGenerators.R"))

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

seed               <- params$seed
n_iter             <- params$n_iter
k_values           <- params$k_values
distributions      <- params$distributions
distance_threshold <- params$distance_threshold

generators <- list(
  uniform  = generate_uniform_community,
  gammamix = generate_gammamix_community
)
stopifnot(all(distributions %in% names(generators)))
```

## Step 1 — The simulation matrix

``` r
load(file.path(data_dir, "Smat_simulation.rda"))
stopifnot(exists("Smat"))

Smat <- as.matrix(Smat)
stopifnot(!is.null(rownames(Smat)), !is.null(colnames(Smat)))
stopifnot(!anyNA(Smat), !anyDuplicated(colnames(Smat)))

p <- ncol(Smat)
taxa <- colnames(Smat)

data.frame(
  compounds = nrow(Smat),
  bacteria  = p,
  nonzero_fraction = round(mean(Smat != 0), 3),
  min = min(Smat),
  max = max(Smat)
)
```

      compounds bacteria nonzero_fraction min  max
    1      1296     6252            0.363 -24 23.5

Several bacteria have exactly the same column in $S$, i.e. the same
metabolic profile.

``` r
identical_groups <- identicalColumnGroups(Smat)

identical_table <- data.frame(
  group = rep(seq_along(identical_groups), lengths(identical_groups)),
  taxon = unlist(identical_groups)
)
write.csv(identical_table, file.path(output_dir, "smat_identical_columns.csv"),
          row.names = FALSE)

n_identical_taxa  <- nrow(identical_table)
n_identical_pairs <- sum(choose(lengths(identical_groups), 2))
```

341 of the 6252 bacteria (5.5 %) share their profile with at least one
other bacterium. They form 109 groups (largest group: 40 bacteria),
which gives 1224 pairs of identical bacteria
(`results/smat_identical_columns.csv`).

## Step 2 — Distances between bacteria

``` r
SmatDIST <- computeSmatDistance(Smat, normalize = TRUE)
SmatDIST <- setIdenticalToZero(SmatDIST, identical_groups)

stopifnot(
  identical(rownames(SmatDIST), taxa),
  max(abs(base::diag(SmatDIST))) == 0
)

raw_max_distance <- attr(SmatDIST, "raw_max_distance")

dist_upper <- SmatDIST[upper.tri(SmatDIST)]
n_zero_pairs <- sum(dist_upper == 0)
smallest_nonzero <- min(dist_upper[dist_upper > 0])
rm(dist_upper)

# Pairs at distance 0 are exactly the identical pairs
stopifnot(n_zero_pairs == n_identical_pairs)
```

The largest Euclidean distance between two columns of $S$ is 71.2;
dividing by it gives distances in $[0, 1]$. There are 1224 pairs at
distance 0 (the identical pairs above); the smallest non-zero distance
is 6.4^{-4}. A threshold of 0 therefore rejects exactly the communities
that contain an identical pair.

## Step 3 — Draw valid communities

``` r
gt <- list()        # gt[[distribution]][[as.character(k)]]
summary_rows <- list()

for (di in seq_along(distributions)) {

  distribution <- distributions[di]
  gt[[distribution]] <- list()

  for (k in k_values) {

    set.seed(seed + 100000L * di + k)

    res <- generate_valid_communities(
      generator = generators[[distribution]],
      taxa      = taxa,
      k         = k,
      n         = n_iter,
      SmatDIST  = SmatDIST,
      threshold = distance_threshold
    )

    gt[[distribution]][[as.character(k)]] <- res$communities

    summary_rows[[length(summary_rows) + 1]] <- data.frame(
      distribution          = distribution,
      k                     = k,
      n_communities         = n_iter,
      n_draws               = res$n_draws,
      n_rejected            = res$n_draws - n_iter,
      rejected_fraction     = (res$n_draws - n_iter) / res$n_draws,
      min_active_distance   = if (all(is.na(res$min_dist))) NA_real_ else min(res$min_dist)
    )
  }
}

generation_summary <- do.call(rbind, summary_rows)
write.csv(generation_summary,
          file.path(output_dir, "ground_truth_generation_summary.csv"),
          row.names = FALSE)

knitr::kable(transform(generation_summary,
                       rejected_fraction = round(rejected_fraction, 3),
                       min_active_distance = signif(min_active_distance, 3)))
```

| distribution | k | n_communities | n_draws | n_rejected | rejected_fraction | min_active_distance |
|:---|---:|---:|---:|---:|---:|---:|
| uniform | 5 | 100 | 100 | 0 | 0.000 | 0.03260 |
| uniform | 10 | 100 | 100 | 0 | 0.000 | 0.01460 |
| uniform | 25 | 100 | 101 | 1 | 0.010 | 0.00988 |
| uniform | 50 | 100 | 107 | 7 | 0.065 | 0.00273 |
| uniform | 100 | 100 | 124 | 24 | 0.194 | 0.00308 |
| uniform | 200 | 100 | 282 | 182 | 0.645 | 0.00214 |
| gammamix | 5 | 100 | 100 | 0 | 0.000 | 0.06110 |
| gammamix | 10 | 100 | 100 | 0 | 0.000 | 0.01990 |
| gammamix | 25 | 100 | 102 | 2 | 0.020 | 0.00499 |
| gammamix | 50 | 100 | 110 | 10 | 0.091 | 0.00346 |
| gammamix | 100 | 100 | 125 | 25 | 0.200 | 0.00346 |
| gammamix | 200 | 100 | 244 | 144 | 0.590 | 0.00214 |

## Step 4 — Check the communities

Every accepted community is checked: abundances are non-negative and sum
to 100, there are exactly $k$ active taxa, all taxa belong to $S$, and
no two active taxa have identical profiles.

``` r
n_checked <- 0L

for (distribution in distributions) {
  for (k in k_values) {
    for (w in gt[[distribution]][[as.character(k)]]) {
      stopifnot(
        identical(names(w), taxa),
        all(w >= 0),
        isTRUE(all.equal(sum(w), 100, tolerance = 1e-8)),
        sum(w > 0) == k,
        is.na(min_active_distance(w, SmatDIST)) ||
          min_active_distance(w, SmatDIST) > distance_threshold
      )
      n_checked <- n_checked + 1L
    }
  }
}

n_checked
```

    [1] 1200

All 1200 communities pass the checks. The abundance distributions are
compared in the figure below (rank-abundance curves; one thin line per
community, the thick line is the median over communities at each rank).

## Step 5 — Save the communities

Only the non-zero abundances are stored; all other taxa have abundance
0.

``` r
gt_table <- do.call(rbind, lapply(distributions, function(distribution) {
  do.call(rbind, lapply(k_values, function(k) {
    comms <- gt[[distribution]][[as.character(k)]]
    do.call(rbind, lapply(seq_along(comms), function(i) {
      w <- comms[[i]]
      active <- which(w > 0)
      data.frame(
        distribution = distribution,
        k            = k,
        iteration    = i,
        taxon        = names(w)[active],
        abundance    = unname(w[active])
      )
    }))
  }))
}))

write.csv(gt_table, file.path(output_dir, "ground_truth_communities.csv"),
          row.names = FALSE)

# The file reproduces the communities (read back and compare)
back <- read.csv(file.path(output_dir, "ground_truth_communities.csv"),
                 stringsAsFactors = FALSE)
w1 <- gt[[distributions[1]]][[as.character(k_values[1])]][[1]]
b1 <- back[back$distribution == distributions[1] & back$k == k_values[1] &
             back$iteration == 1, ]
stopifnot(all.equal(w1[b1$taxon], setNames(b1$abundance, b1$taxon)))

c(rows = nrow(gt_table),
  communities = nrow(unique(gt_table[c("distribution", "k", "iteration")])))
```

           rows communities 
          78000        1200 

## Step 6 — Abundance distributions

``` r
gt_table$distribution <- factor(gt_table$distribution, levels = distributions)
gt_table$rank <- ave(-gt_table$abundance,
                     gt_table$distribution, gt_table$k, gt_table$iteration,
                     FUN = rank, ties.method = "first")

median_curve <- aggregate(abundance ~ distribution + k + rank, gt_table, median)

gt_table$curve <- with(gt_table, paste(distribution, k, iteration))
gt_table$k_label <- factor(paste0("k = ", gt_table$k),
                           levels = paste0("k = ", k_values))
median_curve$k_label <- factor(paste0("k = ", median_curve$k),
                               levels = paste0("k = ", k_values))

p_gt <- ggplot() +
  geom_line(data = gt_table,
            aes(rank, abundance, group = curve, colour = distribution),
            alpha = 0.15, linewidth = 0.2) +
  geom_line(data = median_curve,
            aes(rank, abundance, colour = distribution), linewidth = 0.8) +
  facet_wrap(~ k_label, scales = "free_x", nrow = 2) +
  scale_x_continuous(breaks = function(x) unique(round(pretty(x)))) +
  scale_y_log10(labels = scales::label_number(drop0trailing = TRUE)) +
  scale_colour_manual(values = c(uniform = "#0072B2", gammamix = "#D55E00")) +
  labs(x = "Rank of the active taxon", y = "Abundance (sum = 100)",
       colour = "Distribution") +
  theme_bw(base_size = 9) +
  theme(legend.position = "bottom", strip.background = element_blank())

ggsave(file.path(figure_dir, "ground_truth_abundance_distributions.pdf"),
       p_gt, width = 7.5, height = 4.2)
ggsave(file.path(figure_dir, "ground_truth_abundance_distributions.png"),
       p_gt, width = 7.5, height = 4.2, dpi = 300)
```

![](Figures/ground_truth_abundance_distributions.png)

# Output files

``` r
writeLines(c(
  "Chapter 0_ResultsSimulation, document 00_Ground_truth.qmd",
  "",
  "ground_truth_communities.csv           non-zero abundances of every ground-truth community (distribution, k, iteration, taxon, abundance; sum = 100)",
  "ground_truth_generation_summary.csv    draws, rejections and smallest distance between active taxa, per distribution and k",
  "smat_identical_columns.csv             bacteria of Smat_simulation with identical metabolic profiles (group, taxon)",
  "sessionInfo_00_Ground_truth.txt       R environment of the last run of 00_Ground_truth.qmd",
  "",
  "01_Simulations.qmd adds one file per distribution and k: deconvolution_<distribution>_k<k>.rds",
  paste0("Generated with seed = ", seed, ", n_iter = ", n_iter)
), file.path(output_dir, "readme_00_Ground_truth.txt"))

writeLines(c(
  "ground_truth_abundance_distributions.pdf / .png",
  "  Rank-abundance curves of all ground-truth communities (00_Ground_truth.qmd)."
), file.path(figure_dir, "readme_00_Ground_truth.txt"))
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
    [1] ggplot2_4.0.3

    loaded via a namespace (and not attached):
     [1] vctrs_0.7.3        cli_3.6.6          knitr_1.51         rlang_1.3.0       
     [5] xfun_0.59          otel_0.2.0         png_0.1-9          generics_0.1.4    
     [9] textshaping_1.0.5  S7_0.2.2           jsonlite_2.0.0     glue_1.8.1        
    [13] htmltools_0.5.9    ragg_1.5.2         scales_1.4.0       rmarkdown_2.31    
    [17] grid_4.6.1         tibble_3.3.1       evaluate_1.0.5     fastmap_1.2.0     
    [21] yaml_2.3.12        lifecycle_1.0.5    compiler_4.6.1     dplyr_1.2.1       
    [25] RColorBrewer_1.1-3 pkgconfig_2.0.3    rstudioapi_0.19.0  systemfonts_1.3.2 
    [29] farver_2.1.2       digest_0.6.39      R6_2.6.1           tidyselect_1.2.1  
    [33] pillar_1.11.1      magrittr_2.0.5     withr_3.0.2        tools_4.6.1       
    [37] gtable_0.3.6      

``` r
writeLines(capture.output(sessionInfo()), file.path(output_dir, "sessionInfo_00_Ground_truth.txt"))
```

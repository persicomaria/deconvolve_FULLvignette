# POST HOC deconvolution overview
Maria Persico
2026-05-14

- [<span class="toc-section-number">1</span> Overview](#sec-overview)
- [<span class="toc-section-number">2</span> Hexbin plot of prediction
  errors](#sec-hexbin)
- [<span class="toc-section-number">3</span> PCA
  biplot](#sec-factor-pcabiplot)
  - [<span class="toc-section-number">3.1</span> Run
    prcomp](#run-prcomp)
  - [<span class="toc-section-number">3.2</span> PCA
    biplot](#pca-biplot)
  - [<span class="toc-section-number">3.3</span> Scree
    plot](#scree-plot)
  - [<span class="toc-section-number">3.4</span> PCA scores: first 15
    samples](#pca-scores-first-15-samples)
- [<span class="toc-section-number">4</span> KEGG modules gain and lost
  analysis](#sec-keggmodGainLost)
  - [<span class="toc-section-number">4.1</span> Volcano plot
    (observed)](#volcano-plot-observed)
  - [<span class="toc-section-number">4.2</span> Delta prevalence
    comparison](#delta-prevalence-comparison)
  - [<span class="toc-section-number">4.3</span> Cross-validation
    scatter](#cross-validation-scatter)
  - [<span class="toc-section-number">4.4</span> Volcano plot
    (boosted)](#volcano-plot-boosted)
  - [<span class="toc-section-number">4.5</span> Trajectory
    breakdown](#trajectory-breakdown)
- [<span class="toc-section-number">5</span> Fisher test empowered
  table](#sec-fishertestEmpowered)
- [<span class="toc-section-number">6</span> Session
  information](#sec-session)

``` r
knitr::clean_cache()
```

# Overview

The specific application presented here focuses on 32 healthy
individuals (**hea1…hea32**) paired computationally with a set of
colorectal cancer (CRC) patients from the Wirbel et al. cohort
(<span class="nocase">Wirbel et al.</span> 2019), (**pat1 to pat22**).
Those for which the prediction error after applying the deconvolution
procedure was very small — they have therefore been labelled the
*closest* to the associated healthy individual.

# Hexbin plot of prediction errors

``` r
load("./DataRR/pred_err_matrix.rda")
pred_err_matrix_revB <- pred_err_matrix
PEMB <- pred_err_matrix_revB[paste0("hea", 1:32), paste0("pat", 1:22)]

library(hexbin)
library(reshape2)

df <- melt(as.matrix(PEMB), varnames = c("Feature", "Patient"),
           value.name = "Value")

df$PatientIndex <- as.numeric(factor(df$Patient, levels = colnames(PEMB)))
df$FeatureIndex <- as.numeric(factor(df$Feature, levels = rownames(PEMB)))

ggplot(df, aes(x = PatientIndex, y = FeatureIndex, z = Value)) +
  stat_summary_hex(bins = 25, fun = mean) +
  scale_fill_viridis_c(option = "C", name = "Mean value") +
  scale_x_continuous(
    breaks = seq_along(colnames(PEMB)),
    labels = colnames(PEMB)
  ) +
  scale_y_continuous(
    breaks = seq_along(rownames(PEMB)),
    labels = rownames(PEMB)
  ) +
  labs(
    title = "Hexbin representation of PEMB",
    x     = "Patients",
    y     = "Features"
  ) +
  # ── FIX: removed coord_fixed() — it was the main cause of white space ──────
  # coord_fixed() forces equal x/y unit lengths. Because patients (22) ≠
  # features (32), it left large empty margins. Use coord_cartesian() instead.
  coord_cartesian(expand = FALSE) +
  theme(
    axis.text.x  = element_text(angle = 90, vjust = 0.5, size = 11),
    axis.text.y  = element_text(size = 11),
    panel.grid   = element_blank(),
    legend.title = element_text(size = 13),
    legend.text  = element_text(size = 11)
  )
```

![The landscape of prediction errors after applying the deconvolution
workflow.](Episode1_overview_hexbin_pcaBiplot_tableKeggModGainLostv4_files/figure-commonmark/hexbin-plot-1.png)

> [!NOTE]
>
> **The prediction error**
>
> The `prediction error` is derived from the formula $\| d -S \hat{w}\|$
> and in our setting measures how the metabolic potential of the
> microbial consortium under study $d$ can be well reproduced by the
> algorithmically estimated compositional vector multiplied by the
> sensing matrix: $S \hat{w}$.
>
> **The `estimation error` and the `variable selection error`**
>
> These two errors have been evaluated in the Simulation section and we
> invite the reader to identify in the README file of this github
> repository the correct hyperlink pointing to that section. If the
> compositional vectors of the post-processed Wirbel cohort dataset are
> the `ground-truth relative abundance vectors`, then the
> `estimation error`, $\| w - \hat{w}\|$, in our setting measures how
> well this ground-truth relative abundance vector $w$ is approximated
> by the estimated one $\hat{w}$.
>
> The `variable selection error` can be measured for example by the
> number of False Positives $FP=card(A^c \cap \hat{A})$ and False
> Negatives $FN=card(A\cap \hat{A}^c)$, with
> $\hat{A}=\{j: \hat{w}_j \neq 0\}$ and $*^c$ the complement of set $*$.
> In our setting this error measures the ability of the estimator to
> identify the ground-truth set of microbiotal species which compose the
> metabolic potential of a generic sample individual $d$.

> [!IMPORTANT]
>
> The blank hexbins….

# PCA biplot

    Smat:  4195 metabolic modules  ×  320 species

    d-vector matrix:  4195 modules  ×  96 individuals (32 wref | 32 wstart | 32 what)

    Categories present: wref, wstart, what 

    Dimension of filtered d-vector matrix: 2825 96 

## Run prcomp

    PC1 explains 30.8% | PC2 explains 13.9%

## PCA biplot

``` r
stopifnot(exists("pr"), exists("params"), 
          file.exists(file.path(PROJECT_ROOT, "src", "make_pca_biplot.R")))

CATEGORY_COLOURS <- c(
  wref   = "#2166AC",
  wstart = "#F4A582",
  what   = "#1A7A3F"
)

CATEGORY_SHAPES <- c(
  wref   = 16,
  wstart = 17,
  what   = 15
)

params <- list(
  show_loadings = TRUE,
  loading_mode  = "top_n",
  top_n         = 10L,
  criterion     = "magnitude",
  pcRange       = 1:2,
  arrow_scale   = 8L,
  var_threshold = 10L,
  save_pdf      = FALSE,
  exp_flag      = "dvectors"
)

source(file.path(PROJECT_ROOT, "src", "helpers_pcabiplot.R"))
source(file.path(PROJECT_ROOT, "src", "make_pca_biplot.R"))

biplot_out <- make_pca_biplot(
  pr            = pr,
  pcRange       = params$pcRange,
  arrow_scale   = params$arrow_scale,
  show_loadings = params$show_loadings,
  loading_mode  = params$loading_mode,
  top_n         = params$top_n,
  criterion     = params$criterion,
  manual        = params$manual_loadings,
  exp_flag      = params$exp_flag,
  save_pdf      = params$save_pdf
)

# Guard: makes failure loud instead of silent
stopifnot(
  exists("biplot_out"),
  is.list(biplot_out),
  !is.null(biplot_out$plot),
  !is.null(biplot_out$scores)
)
message("✔ biplot_out ready")

print(biplot_out$plot)
```

![PCA biplot with manual
loadings.](Episode1_overview_hexbin_pcaBiplot_tableKeggModGainLostv4_files/figure-commonmark/make-pcabiplot-1.png)

## Scree plot

| PC   | Eigenvalue | Variance_pct | Cumulative_pct |
|:-----|-----------:|-------------:|---------------:|
| PC1  |   870.6835 |        30.82 |          30.82 |
| PC2  |   391.9233 |        13.87 |          44.69 |
| PC3  |   354.5954 |        12.55 |          57.25 |
| PC4  |   237.0295 |         8.39 |          65.64 |
| PC5  |   177.1026 |         6.27 |          71.91 |
| PC6  |   127.6846 |         4.52 |          76.43 |
| PC7  |   112.5092 |         3.98 |          80.41 |
| PC8  |    87.2555 |         3.09 |          83.50 |
| PC9  |    76.9623 |         2.72 |          86.22 |
| PC10 |    73.7983 |         2.61 |          88.83 |

Top 10 principal components

Scree plot: variance explained per principal component.

![Scree plot: variance explained per principal
component.](Episode1_overview_hexbin_pcaBiplot_tableKeggModGainLostv4_files/figure-commonmark/def_colors_shapes-1.png)

## PCA scores: first 15 samples

| sample_id           | category | label       |      PC1 |      PC2 |
|:--------------------|:---------|:------------|---------:|---------:|
| wref\_\_hea1_pat17  | wref     | hea1_pat17  |  -0.1330 |  -9.5088 |
| wref\_\_hea2_pat1   | wref     | hea2_pat1   |  48.7755 |  11.0904 |
| wref\_\_hea3_pat9   | wref     | hea3_pat9   |  -5.2105 |  -7.5075 |
| wref\_\_hea4_pat8   | wref     | hea4_pat8   |  23.6381 |  -0.5174 |
| wref\_\_hea5_pat9   | wref     | hea5_pat9   |  -5.2105 |  -7.5075 |
| wref\_\_hea6_pat1   | wref     | hea6_pat1   |  48.7755 |  11.0904 |
| wref\_\_hea7_pat6   | wref     | hea7_pat6   | -43.7721 |  68.0277 |
| wref\_\_hea8_pat10  | wref     | hea8_pat10  | -35.7127 |  -6.8108 |
| wref\_\_hea9_pat1   | wref     | hea9_pat1   |  48.7755 |  11.0904 |
| wref\_\_hea10_pat13 | wref     | hea10_pat13 | -12.1255 | -12.0379 |
| wref\_\_hea11_pat18 | wref     | hea11_pat18 | -34.3012 | -18.5387 |
| wref\_\_hea12_pat10 | wref     | hea12_pat10 | -35.7127 |  -6.8108 |
| wref\_\_hea13_pat1  | wref     | hea13_pat1  |  48.7755 |  11.0904 |
| wref\_\_hea14_pat1  | wref     | hea14_pat1  |  48.7755 |  11.0904 |
| wref\_\_hea15_pat9  | wref     | hea15_pat9  |  -5.2105 |  -7.5075 |

First 15 samples in PCA space

# KEGG modules gain and lost analysis

Integrated Differential KEGG Module Activity Analysis:

- **Layer 1**: Observed CRC (n=22) vs Healthy (n=32) — Fisher’s exact
  test
- **Layer 2**: In-silico augmentation via 32 EST triplet profiles
  - 2a. Power-boosted Fisher test (obs. CRC + pseudo-CRC EST)
  - 2b. Trajectory evidence score (non-parametric cross-validation)
- **Integration**: Evidence-tier ranking by convergence across all three
  signals

## Volcano plot (observed)

`{r volcano-fig, echo=FALSE, eval=TRUE,     fig.cap="Volcano plot: observed Fisher test results (CRC vs Healthy)."} # ── FIX: use knitr::include_graphics() instead of bare Markdown image syntax. # This respects out.width set globally and works correctly in both HTML and GFM. knitr::include_graphics("output/fishertestEmpowered/01_volcano_observed.png")`

## Delta prevalence comparison

![Delta prevalence comparison across
groups.](output/02_delta_prev_comparison.png)

## Cross-validation scatter

![Cross-validation scatter plot.](output/03_crossvalidation_scatter.png)

## Volcano plot (boosted)

![Power-boosted volcano plot (observed CRC + pseudo-CRC
EST).](output/05_volcano_boosted.png)

## Trajectory breakdown

![Trajectory breakdown across EST triplet
profiles.](output/06_trajectory_breakdown.png)

# Fisher test empowered table

``` r
integr_res.df <- read.csv(
  file = "/home/maria/deconvolve_github_persicomaria/FULL/codechuncks/output/fishertestEmpowered/integrated_results.csv"
)


head(integr_res.df, 5) %>%
  knitr::kable(digits = 4,caption = "Per module evidence table Fisher p boosted")
```

| module_id | name | evidence_tier | stars | prevalence_CRC_obs | prevalence_H_obs | delta_prev_obs | OR_obs | p_obs | q_obs | prevalence_CRC_boost | delta_prev_boost | OR_boost | p_boost | q_boost | n_triplets_obs | n_gained | n_lost | score_enrich | score_deplete | net_traj_score | traj_strong |
|:---|:---|:---|:---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|:---|
| M00595 | Sulfur oxidation, SOX system, thiosulfate =\> sulfate | Moderate | ★★ | 0.2273 | 0.0000 | 0.2273 | Inf | 0.0083 | 0.4626 | 0.2593 | 0.2593 | Inf | 0.0015 | 0.0647 | 15 | 9 | 0 | 0.6000 | 0 | 0.6000 | TRUE |
| M00152 | Cytochrome bc1 complex | Moderate | ★★ | 0.4091 | 0.0938 | 0.3153 | 6.4358 | 0.0088 | 0.4626 | 0.3333 | 0.2396 | 4.7556 | 0.0182 | 0.3451 | 20 | 8 | 0 | 0.4000 | 0 | 0.4000 | TRUE |
| M00021 | Cysteine biosynthesis, serine =\> cysteine | Suggestive | ★ | 0.1818 | 0.1250 | 0.0568 | 1.5425 | 0.7019 | 1.0000 | 0.5185 | 0.3935 | 7.3664 | 0.0002 | 0.0282 | 24 | 20 | 0 | 0.8333 | 0 | 0.8333 | TRUE |
| M00549 | UDP-Glc biosynthesis, Glc =\> UDP-Glc | Suggestive | ★ | 0.1818 | 0.1562 | 0.0256 | 1.1959 | 1.0000 | 1.0000 | 0.5556 | 0.3993 | 6.5982 | 0.0003 | 0.0282 | 29 | 22 | 0 | 0.7586 | 0 | 0.7586 | TRUE |
| M00156 | Cytochrome c oxidase, cbb3-type | Inconclusive | — | 0.3636 | 0.0000 | 0.3636 | Inf | 0.0003 | 0.0642 | 0.1482 | 0.1482 | Inf | 0.0232 | 0.3735 | 9 | 0 | 0 | 0.0000 | 0 | 0.0000 | FALSE |

Per module evidence table Fisher p boosted

``` r
knitr::include_graphics("output/integrated_analysis_framework.svg")
```

![](output/integrated_analysis_framework.svg)

# Session information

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
    [1] stats     graphics  grDevices utils     datasets  methods   base     

    other attached packages:
    [1] reshape2_1.4.5 hexbin_1.28.5  cowplot_1.2.0  tibble_3.3.1   dplyr_1.2.1   
    [6] ggrepel_0.9.8  ggplot2_4.0.3 

    loaded via a namespace (and not attached):
     [1] gtable_0.3.6       jsonlite_2.0.0     compiler_4.6.0     tidyselect_1.2.1  
     [5] Rcpp_1.1.1-1.1     stringr_1.6.0      png_0.1-9          scales_1.4.0      
     [9] yaml_2.3.12        fastmap_1.2.0      lattice_0.22-9     plyr_1.8.9        
    [13] R6_2.6.1           labeling_0.4.3     generics_0.1.4     knitr_1.51        
    [17] pillar_1.11.1      RColorBrewer_1.1-3 rlang_1.2.0        stringi_1.8.7     
    [21] xfun_0.57          S7_0.2.2           otel_0.2.0         viridisLite_0.4.3 
    [25] cli_3.6.6          withr_3.0.2        magrittr_2.0.5     digest_0.6.39     
    [29] grid_4.6.0         lifecycle_1.0.5    vctrs_0.7.3        evaluate_1.0.5    
    [33] glue_1.8.1         farver_2.1.2       codetools_0.2-20   rmarkdown_2.31    
    [37] tools_4.6.0        pkgconfig_2.0.3    htmltools_0.5.9   

<div id="refs" class="references csl-bib-body hanging-indent">

<div id="ref-Wirbel2019" class="csl-entry">

<span class="nocase">Wirbel, Jakob, Paul Theodor Pyl, Ece Kartal, et
al.</span> 2019. “Meta-Analysis of Fecal Metagenomes Reveals Global
Microbial Signatures That Are Specific for Colorectal Cancer.” *Nature
Medicine* 25 (4): 679–89. <https://doi.org/10.1038/s41591-019-0406-6>.

</div>

</div>

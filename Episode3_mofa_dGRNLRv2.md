# MOFA-based decomposition of microbiome-metabolome trajectories
Maria Persico
2026-04-16

# Overview

Factor-based multi-omics integration approaches provide a powerful
strategy for identifying coordinated biological variation across
molecular modalities. In particular, latent variable frameworks such as
Multi-Omics Factor Analysis (MOFA) (Argelaguet et al. 2018) allow the
decomposition of heterogeneous datasets into interpretable latent
factors capturing shared variation across molecular layers while
preserving modality-specific information.

We applied MOFA within a statistical framework designed to integrate
metagenomic and metabolomic profiles derived from cohort-scale studies.
Samples are represented along computational trajectories that capture
transitions between physiological states. Multiple data **views**
describe complementary aspects of system dynamics: how microbial
communities and metabolic profiles move along inferred trajectories, and
how far samples lie from reference states associated with disease
progression.

The specific application presented here focuses on 32 healthy
individuals (**hea1…hea32**) paired computationally with a subset of
colorectal cancer (CRC) patients from the Wirbel et al. cohort (Wirbel
et al. 2019), (**pat1, pat6**). This subset of patients are those for
which the prediction error after applying the deconvolution procedure
was very small — they have therefore been labelled the *closest* to the
associated healthy individual.

# Input data and trajectory representation

A **post-deconvolution procedure** enables derivation of the SWmat — a
weighted sum matrix with dimensions (KEGG compound IDs) × (NCBI taxon
IDs) — encoding the per-taxon contribution to each metabolic compound.

## The granular difference representation (dGRNLR)

For each healthy–CRC pair, the MOFA input generation workflow manages
three microbiome–metabolome state vectors:

- **start** ($w_{\text{start}}$): healthy individual’s original
  microbial composition and associated metabolic PRMT profile.
- **hat** ($\hat{w}$): the algorithmically shifted state of the healthy
  individual, optimised to approach the CRC patient’s reference.
- **ref** ($w_{\text{ref}}$): the CRC patient’s own microbial
  composition and metabolic PRMT profile (the attractor target).

Each state vector is derived from the SWmat and vectorised into named
feature vectors following the naming convention:

$$\texttt{dGRNLR\_{component}\_{KeggID}\_{ncbiTaxonID}}$$

where `component` ∈ {`hat`, `start`, `ref`} and taxon IDs include both
NCBI numeric identifiers and UniProt proteome IDs (e.g. `UP000008960`).

## View construction and view selection

Two difference vectors are computed per pair to form the MOFA views:

$$\text{View 1 (trajectory)}: \hat{w} - w_{\text{start}}$$

$$\text{View 2 (convergence residual)}: \hat{w} - w_{\text{ref}}$$

The **trajectory view** encodes *how much* the algorithm shifted the
healthy microbiome towards each associated CRC patient. The
**convergence residual view** encodes *how much gap remains* after the
shift — a direct measure of how well the deconvolution algorithm could
bridge the healthy-to-CRC transition.

An alternative view combination (Option A: trajectory + attractor
distance $w_{\text{ref}} - w_{\text{start}}$) was also evaluated through
the `select_best_mofa_views()` function using four quantitative
criteria: total variance explained, inter-view factor correlation,
silhouette score at optimal $k$, and fraction of weak factors.

# View comparison and model selection

``` r
knitr::kable(
  result$comparison,
  caption = paste0(
    "Comparison of view combinations for MOFA input. ",
    "Option B was selected based on its substantially higher total variance ",
    "explained and acceptable inter-view correlation, not indicating genuinely ",
    "complementary views but understandable in high dmension setting. The silhouette advantage of Option A reflects ",
    "its lower-dimensional factor space (7 vs 10 factors) rather than ",
    "superior biological signal."
  ),
  digits = 3
)
```

| option                           | total_r2 | interView_cor | silhouette | weak_frac |
|:---------------------------------|---------:|--------------:|-----------:|----------:|
| Option A (hat-start + ref-start) |  -32.785 |         1.000 |      0.468 |         0 |
| Option B (hat-start + hat-ref)   |   48.752 |         0.852 |      0.331 |         0 |

Comparison of view combinations for MOFA input. Option B was selected
based on its substantially higher total variance explained and
acceptable inter-view correlation, not indicating genuinely
complementary views but understandable in high dmension setting. The
silhouette advantage of Option A reflects its lower-dimensional factor
space (7 vs 10 factors) rather than superior biological signal.

> [!NOTE]
>
> **What negative R² means in MOFA.** MOFA’s R² measures how much better
> the factor model explains the data compared to predicting the mean for
> every sample:
> $R^2 = 1 - \text{SS}_{\text{residual}} / \text{SS}_{\text{total}}$. A
> negative R² means the model’s predictions are *worse* than the null
> model — the factor loadings have been pushed to extreme values due to
> numerical instability caused by perfect inter-view correlation (Option
> A).
>
> **Why Option B is preferred here.** Option B achieves ~49% total
> variance explained with an inter-view correlation of 0.852 — high but
> not pathological. The residual correlation arises because both views
> share the $\hat{w}$ term; however, the views remain meaningfully
> distinct for biological interpretation.

# Convergence quality diagnostics

Because the pairs were selected for minimal prediction error, we verify
that the convergence ratio (hat–ref signal / ref–start signal) is
appropriately small — confirming that the deconvolution algorithm
successfully bridged the healthy-to-CRC gap for these optimal pairs.

``` r
cat("Ratio hat-ref / ref-start (optimal trajectories):\n")
```

    Ratio hat-ref / ref-start (optimal trajectories):

``` r
print(summary(convergence_ratio))
```

       Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
    0.01303 0.03177 0.04847 0.04889 0.06218 0.10401 

``` r
cat("\nPer pair:\n")
```


    Per pair:

``` r
print(round(sort(convergence_ratio), 3))
```

     hea31_pat8  hea29_pat8  hea14_pat1  hea1_pat17   hea9_pat1 hea22_pat10 
          0.013       0.014       0.021       0.021       0.022       0.023 
      hea4_pat8 hea10_pat13  hea25_pat1   hea2_pat1 hea21_pat11  hea17_pat1 
          0.024       0.030       0.032       0.034       0.038       0.039 
     hea8_pat10  hea28_pat8   hea7_pat6   hea6_pat1  hea24_pat6 hea11_pat18 
          0.040       0.044       0.044       0.048       0.049       0.053 
     hea15_pat9  hea19_pat1  hea20_pat9 hea12_pat10 hea30_pat10   hea3_pat9 
          0.056       0.057       0.058       0.059       0.061       0.062 
     hea26_pat8 hea23_pat11  hea32_pat8  hea13_pat1  hea27_pat6 hea16_pat10 
          0.062       0.067       0.068       0.070       0.079       0.084 
     hea18_pat9   hea5_pat9 
          0.091       0.104 

> [!IMPORTANT]
>
> The median ratio of **~0.05** means the algorithm closed 95% of the
> gap between start and ref for these optimal pairs (vs. ~59% closure in
> the single-patient analysis). The near-zero hat–ref vector confirms
> that hat ≈ ref for virtually all pairs, which explains the elevated
> inter-view correlation in Option B and validates the pair selection
> criterion.

# FACTOR DIAGNOSTICS


    Variance explained per factor per view:

             hat_minus_start hat_minus_ref
    Factor1          12.9341       10.5446
    Factor2           7.5093        1.4882
    Factor3           3.7865        0.6762
    Factor4           0.9784        2.4476
    Factor5           3.0907        0.0017
    Factor6           1.3933        0.9471
    Factor7           1.6331        0.0090
    Factor8           0.6284        0.0000
    Factor9           0.2562        0.3212
    Factor10          0.0440        0.0000


    Total R² per view:

    hat_minus_start   hat_minus_ref 
            32.4520         16.2999 

    Factors retained after training: 10 

    [[1]]

![loadings derived from raw features;secondary label on each bar shows
the raw feature ID so traceability back to dGRNLR\_<keggID>\_<taxonID>
is
preserved.](02_report_mofa_dGRNLRv2_files/figure-commonmark/var_exp-1.png)


    [[2]]

![loadings derived from raw features;secondary label on each bar shows
the raw feature ID so traceability back to dGRNLR\_<keggID>\_<taxonID>
is
preserved.](02_report_mofa_dGRNLRv2_files/figure-commonmark/var_exp-2.png)

![loadings derived from raw features;secondary label on each bar shows
the raw feature ID so traceability back to dGRNLR\_<keggID>\_<taxonID>
is
preserved.](02_report_mofa_dGRNLRv2_files/figure-commonmark/var_exp-3.png)

![loadings derived from raw features;secondary label on each bar shows
the raw feature ID so traceability back to dGRNLR\_<keggID>\_<taxonID>
is
preserved.](02_report_mofa_dGRNLRv2_files/figure-commonmark/var_exp-4.png)

![loadings derived from raw features;secondary label on each bar shows
the raw feature ID so traceability back to dGRNLR\_<keggID>\_<taxonID>
is
preserved.](02_report_mofa_dGRNLRv2_files/figure-commonmark/var_exp-5.png)

![loadings derived from raw features;secondary label on each bar shows
the raw feature ID so traceability back to dGRNLR\_<keggID>\_<taxonID>
is
preserved.](02_report_mofa_dGRNLRv2_files/figure-commonmark/var_exp-6.png)

![loadings derived from raw features;secondary label on each bar shows
the raw feature ID so traceability back to dGRNLR\_<keggID>\_<taxonID>
is
preserved.](02_report_mofa_dGRNLRv2_files/figure-commonmark/var_exp-7.png)

![loadings derived from raw features;secondary label on each bar shows
the raw feature ID so traceability back to dGRNLR\_<keggID>\_<taxonID>
is
preserved.](02_report_mofa_dGRNLRv2_files/figure-commonmark/var_exp-8.png)

![loadings derived from raw features;secondary label on each bar shows
the raw feature ID so traceability back to dGRNLR\_<keggID>\_<taxonID>
is
preserved.](02_report_mofa_dGRNLRv2_files/figure-commonmark/var_exp-9.png)

![loadings derived from raw features;secondary label on each bar shows
the raw feature ID so traceability back to dGRNLR\_<keggID>\_<taxonID>
is
preserved.](02_report_mofa_dGRNLRv2_files/figure-commonmark/var_exp-10.png)

![loadings derived from raw features;secondary label on each bar shows
the raw feature ID so traceability back to dGRNLR\_<keggID>\_<taxonID>
is
preserved.](02_report_mofa_dGRNLRv2_files/figure-commonmark/var_exp-11.png)

![loadings derived from raw features;secondary label on each bar shows
the raw feature ID so traceability back to dGRNLR\_<keggID>\_<taxonID>
is
preserved.](02_report_mofa_dGRNLRv2_files/figure-commonmark/var_exp-12.png)

    [[1]]

![loadings derived from raw features;secondary label on each bar shows
the raw feature ID so traceability back to dGRNLR\_<keggID>\_<taxonID>
is
preserved.](02_report_mofa_dGRNLRv2_files/figure-commonmark/var_exp-13.png)


    [[2]]

![loadings derived from raw features;secondary label on each bar shows
the raw feature ID so traceability back to dGRNLR\_<keggID>\_<taxonID>
is
preserved.](02_report_mofa_dGRNLRv2_files/figure-commonmark/var_exp-14.png)


    [[3]]

![loadings derived from raw features;secondary label on each bar shows
the raw feature ID so traceability back to dGRNLR\_<keggID>\_<taxonID>
is
preserved.](02_report_mofa_dGRNLRv2_files/figure-commonmark/var_exp-15.png)


    [[4]]

![loadings derived from raw features;secondary label on each bar shows
the raw feature ID so traceability back to dGRNLR\_<keggID>\_<taxonID>
is
preserved.](02_report_mofa_dGRNLRv2_files/figure-commonmark/var_exp-16.png)


    [[5]]

![loadings derived from raw features;secondary label on each bar shows
the raw feature ID so traceability back to dGRNLR\_<keggID>\_<taxonID>
is
preserved.](02_report_mofa_dGRNLRv2_files/figure-commonmark/var_exp-17.png)


    [[6]]

![loadings derived from raw features;secondary label on each bar shows
the raw feature ID so traceability back to dGRNLR\_<keggID>\_<taxonID>
is
preserved.](02_report_mofa_dGRNLRv2_files/figure-commonmark/var_exp-18.png)


    [[7]]

![loadings derived from raw features;secondary label on each bar shows
the raw feature ID so traceability back to dGRNLR\_<keggID>\_<taxonID>
is
preserved.](02_report_mofa_dGRNLRv2_files/figure-commonmark/var_exp-19.png)


    [[8]]

![loadings derived from raw features;secondary label on each bar shows
the raw feature ID so traceability back to dGRNLR\_<keggID>\_<taxonID>
is
preserved.](02_report_mofa_dGRNLRv2_files/figure-commonmark/var_exp-20.png)


    [[9]]

![loadings derived from raw features;secondary label on each bar shows
the raw feature ID so traceability back to dGRNLR\_<keggID>\_<taxonID>
is
preserved.](02_report_mofa_dGRNLRv2_files/figure-commonmark/var_exp-21.png)


    [[10]]

![loadings derived from raw features;secondary label on each bar shows
the raw feature ID so traceability back to dGRNLR\_<keggID>\_<taxonID>
is
preserved.](02_report_mofa_dGRNLRv2_files/figure-commonmark/var_exp-22.png)

# Factor score plot: the 2D picture of our dGRNLR data

## Clustering the factor matrix

``` r
factors_matrix      <- get_factors(mofa_B)[[1]]

meta_aligned <- metadata[match(rownames(factors_matrix), metadata$sample), ]
colnames(meta_aligned)
```

     [1] "sample"        "healthy_id"    "patient"       "pred_err"     
     [5] "ajcc"          "tnm"           "age"           "age_category" 
     [9] "gender"        "BMI"           "CRC_stage"     "stage_num"    
    [13] "high_pred_err" "route"        

``` r
factor_meta_df <- as.data.frame(factors_matrix) %>%
  bind_cols(meta_aligned %>% select(stage_num, pred_err))

factor_meta_cor <- sapply(colnames(factors_matrix), function(f) {
  c(
    stage_num = cor(factor_meta_df[[f]], factor_meta_df$stage_num,
                    method = "spearman", use = "complete.obs"),
    pred_err  = cor(factor_meta_df[[f]], factor_meta_df$pred_err,
                    method = "spearman", use = "complete.obs")
  )
})

cat("\nFactor ~ metadata Spearman correlations:\n")
```


    Factor ~ metadata Spearman correlations:

``` r
print(round(factor_meta_cor, 3))
```

              Factor1 Factor2 Factor3 Factor4 Factor5 Factor6 Factor7 Factor8
    stage_num   0.232   0.579   0.376   0.029  -0.178  -0.049  -0.070  -0.071
    pred_err    0.276   0.021   0.102  -0.431  -0.013  -0.113  -0.014  -0.128
              Factor9 Factor10
    stage_num  -0.046   -0.201
    pred_err   -0.109    0.059

``` r
noisy   <- names(which(abs(factor_meta_cor["pred_err", ]) > 0.8)) # before it was 0.4 and this was the reason why factor 2 was excluded
weak    <- names(which(factor_classes == "weak"))
exclude <- union(noisy, weak)

factors_to_use <- setdiff(colnames(factors_matrix), exclude)
cat("\nFactors used for clustering :", paste(factors_to_use, collapse = ", "), "\n")
```


    Factors used for clustering : Factor1, Factor2, Factor3, Factor4, Factor5, Factor6, Factor7, Factor8, Factor9, Factor10 

``` r
cat("Factors excluded             :", paste(exclude,         collapse = ", "), "\n")
```

    Factors excluded             :  

``` r
#Factors excluded             : Factor2 
cluster_input <- factors_matrix[, factors_to_use, drop = FALSE]
plot(hc_final, labels = rownames(cluster_input),
     main = paste0("Ward D2 dendrogram — factor space (", 
                   ncol(cluster_input), " factors)"),
     xlab = "", sub = "", cex = 0.8)


ROUTE_COLOURS <- c(
  "Route_1" = "#E41A1C",
  "Route_2" = "#377EB8",
  "Route_3" = "#FFD700",
  "Route_4" = "#4DAF4A",
  "Route_5" = "#66C",
  "Route_6" = "#FC8",
  "Route_7" = "#E78"
)


rect.hclust(hc_final, k = HC_K, border = unname(ROUTE_COLOURS[1:HC_K]))
```

![in factor_matrix the rows are healthy–patient pairs;we derive groups
by clustering then we explore options for optimal number of clusters by
using a
dendrogram.](02_report_mofa_dGRNLRv2_files/figure-commonmark/dendrogram-draw-1.png)

![routes in low rank
space](02_report_mofa_dGRNLRv2_files/figure-commonmark/umap_factor_score_plot-1.png)

# MOFA factor heatmaps

The dual heatmap below displays (left panel) the scaled MOFA factor
scores for all 32 healthy–patient pairs, clustered by ward linkage on
Pearson distance of the factor matrix, and (right panel) the log₁₀
reference microbiome abundances (wRef) for the top taxa driving each
factor.

``` r
ht_combined <- ht_left + ht_right

draw(
  ht_combined,
  heatmap_legend_side    = "right",
  annotation_legend_side = "right",
  merge_legends          = FALSE,
  gap                    = unit(10, "mm")
)
```

![Dual heatmap: MOFA factor scores (left) and log10 wRef abundances for
top taxa per factor (right). Rows are healthy–patient pairs clustered by
ward linkage on Pearson distance of the factor matrix. Left-side
annotations show route assignment, CRC stage, and prediction
error.](02_report_mofa_dGRNLRv2_files/figure-commonmark/heatmap-draw-1.png)

# Factor weight visualisation

Raw MOFA feature names follow the pattern
`dGRNLR_<KeggID>_<ncbiTaxonID>`, which is too long for weight-plot axes
and causes label collisions. Before visualisation, feature names are
remapped to the compact format `<AbbrevSpecies> | <ChemName>` (e.g.
`F.prausnitzii | Acetyl-CoA`) using the KEGG compound database and
NCBI/UniProt taxonomy lookups. Species names are abbreviated to
initial + epithet following standard microbiological convention. The
renaming is applied to a pre-computed copy of the trained MOFA object
(`mofa_B_labeled`) to preserve the original for downstream analyses.

``` r
# Quick sanity check: show the first few renamed features per view
for (vn in views_names(mofa_B_labeled)) {
  cat(sprintf("\nView: %s — first 6 features:\n", vn))
  print(head(features_names(mofa_B_labeled)[[vn]]))
}
```


    View: hat_minus_start — first 6 features:
    [1] "R.gnavus | S-Adenosyl"    "R.gnavus | D-Galactos"   
    [3] "E.rectale | S-Adenosyl"   "R.gnavus | S-Adenosyl_1" 
    [5] "E.rectale | S-Adenosyl_1" "R.gnavus | Reduced fe"   

    View: hat_minus_ref — first 6 features:
    [1] "R.sp | S-Adenosyl"       "R.sp | S-Adenosyl_1"    
    [3] "B.dorei | S-Adenosyl"    "B.dorei | D-Galactos"   
    [5] "B.dorei | S-Adenosyl_1"  "B.fragilis | D-Galactos"

# Session information

``` r
sessionInfo()
```

    R version 4.5.3 (2026-03-11)
    Platform: x86_64-pc-linux-gnu
    Running under: Debian GNU/Linux 12 (bookworm)

    Matrix products: default
    BLAS:   /usr/lib/x86_64-linux-gnu/blas/libblas.so.3.11.0 
    LAPACK: /usr/lib/x86_64-linux-gnu/lapack/liblapack.so.3.11.0  LAPACK version 3.11.0

    locale:
     [1] LC_CTYPE=en_US.UTF-8       LC_NUMERIC=C              
     [3] LC_TIME=en_US.UTF-8        LC_COLLATE=en_US.UTF-8    
     [5] LC_MONETARY=en_US.UTF-8    LC_MESSAGES=en_US.UTF-8   
     [7] LC_PAPER=en_US.UTF-8       LC_NAME=C                 
     [9] LC_ADDRESS=C               LC_TELEPHONE=C            
    [11] LC_MEASUREMENT=en_US.UTF-8 LC_IDENTIFICATION=C       

    time zone: Europe/Rome
    tzcode source: system (glibc)

    attached base packages:
    [1] grid      stats     graphics  grDevices utils     datasets  methods  
    [8] base     

    other attached packages:
     [1] patchwork_1.3.2       umap_0.2.10.0         pheatmap_1.0.13      
     [4] knitr_1.51            circlize_0.4.17       ComplexHeatmap_2.24.1
     [7] RColorBrewer_1.1-3    tibble_3.3.1          tidyr_1.3.2          
    [10] dplyr_1.1.4           ggrepel_0.9.6         ggplot2_4.0.1        
    [13] MOFA2_1.18.0          rlang_1.1.7           reticulate_1.45.0    

    loaded via a namespace (and not attached):
     [1] tidyselect_1.2.1      farver_2.1.2          filelock_1.0.3       
     [4] S7_0.2.1              fastmap_1.2.0         digest_0.6.39        
     [7] lifecycle_1.0.5       cluster_2.1.8.2       Cairo_1.7-0          
    [10] magrittr_2.0.4        compiler_4.5.3        tools_4.5.3          
    [13] yaml_2.3.12           corrplot_0.95         askpass_1.2.1        
    [16] S4Arrays_1.8.1        labeling_0.4.3        DelayedArray_0.34.1  
    [19] plyr_1.8.9            abind_1.4-8           HDF5Array_1.36.0     
    [22] Rtsne_0.17            withr_3.0.2           purrr_1.2.1          
    [25] BiocGenerics_0.54.1   stats4_4.5.3          colorspace_2.1-2     
    [28] Rhdf5lib_1.30.0       scales_1.4.0          iterators_1.0.14     
    [31] cli_3.6.5             rmarkdown_2.30        crayon_1.5.3         
    [34] generics_0.1.4        otel_0.2.0            RSpectra_0.16-2      
    [37] reshape2_1.4.5        rjson_0.2.23          rhdf5_2.52.1         
    [40] stringr_1.6.0         parallel_4.5.3        XVector_0.48.0       
    [43] matrixStats_1.5.0     basilisk_1.20.0       vctrs_0.7.1          
    [46] Matrix_1.7-4          jsonlite_2.0.0        dir.expiry_1.16.0    
    [49] IRanges_2.42.0        GetoptLong_1.1.0      S4Vectors_0.46.0     
    [52] clue_0.3-66           h5mread_1.0.1         foreach_1.5.2        
    [55] glue_1.8.0            codetools_0.2-20      cowplot_1.2.0        
    [58] uwot_0.2.4            stringi_1.8.7         gtable_0.3.6         
    [61] shape_1.4.6.1         pillar_1.11.1         basilisk.utils_1.20.0
    [64] rappdirs_0.3.4        htmltools_0.5.9       rhdf5filters_1.20.0  
    [67] openssl_2.3.4         R6_2.6.1              doParallel_1.0.17    
    [70] evaluate_1.0.5        lattice_0.22-9        png_0.1-8            
    [73] Rcpp_1.1.1            SparseArray_1.8.1     xfun_0.56            
    [76] MatrixGenerics_1.20.0 forcats_1.0.1         pkgconfig_2.0.3      
    [79] GlobalOptions_0.1.3  

<div id="refs" class="references csl-bib-body hanging-indent"
entry-spacing="0">

<div id="ref-Argelaguet2018" class="csl-entry">

Argelaguet, Ricard, Britta Velten, Damien Arnol, Sascha Dietrich,
Thorsten Zenz, John C Marioni, Florian Buettner, Wolfgang Huber, and
Oliver Stegle. 2018. “Multi-Omics Factor Analysis—a Framework for
Unsupervised Integration of Multi-Omics Data Sets.” *Molecular Systems
Biology* 14 (6): e8124. <https://doi.org/10.15252/msb.20178124>.

</div>

<div id="ref-Wirbel2019" class="csl-entry">

Wirbel, Jakob, Paul Theodor Pyl, Ece Kartal, Konrad Zych, Alireza
Kashani, Alessio Milanese, Jonas S Fleck, et al. 2019. “Meta-Analysis of
Fecal Metagenomes Reveals Global Microbial Signatures That Are Specific
for Colorectal Cancer.” *Nature Medicine* 25 (4): 679–89.
<https://doi.org/10.1038/s41591-019-0406-6>.

</div>

</div>

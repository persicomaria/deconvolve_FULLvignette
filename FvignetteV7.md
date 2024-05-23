deconvolve full vignette
================
truetruetrue
2024-05-08

- [Introduction](#intro)
- [Multiple Source Target](#multiple-source-target)

# Introduction

MICROBIOME_DECONVOLVE is a software tool enabling novel approaches to
understand the impact of deregulated microbial metabolites on human host
health. It is implemented as a chain of R workflows. Here is a reference
to the plot below (ref:drawingMainFig).

``` r
knitr::include_graphics("./figure/drawingMainFig.v6.png")
```

<div class="figure">

<img src="./figure/drawingMainFig.v6.png" alt="(ref:drawingMainFig)" width="1056" />
<p class="caption">
(ref:drawingMainFig)
</p>

</div>

``` r
#"github_document" 
```

# Multiple Source Target

To provide an example of how our tool can be applied in a cohort
analysis when patients’ microbial flora (multiple sources) needs to be
`rebalanced` to approach healthy individuals’ microbial flora (multiple
targets) we leverage on a published metagenomics dataset provided by
Wirbel and co-authors([Wirbel et al.
2019](#ref-wirbel_meta-analysis_2019) ). As explained in @ref(intro) bla
bla bla

![](../../Deconvolve/mainFigure/HowToSmatDrefwithDictio.pdf)<!-- -->![](../../Deconvolve/mainFigure/deconvolveProjectSSTversusMSTwithPCAgrid.pdf)<!-- -->
\# Session info {#sin}

For reproducibility purposes, below is the `sessionInfo()` output:

``` r
sessionInfo()
```

    ## R version 4.3.1 (2023-06-16)
    ## Platform: x86_64-pc-linux-gnu (64-bit)
    ## Running under: Debian GNU/Linux 10 (buster)
    ## 
    ## Matrix products: default
    ## BLAS/LAPACK: /usr/lib/x86_64-linux-gnu/libopenblasp-r0.3.5.so;  LAPACK version 3.8.0
    ## 
    ## locale:
    ##  [1] LC_CTYPE=en_US.UTF-8       LC_NUMERIC=C              
    ##  [3] LC_TIME=en_US.UTF-8        LC_COLLATE=en_US.UTF-8    
    ##  [5] LC_MONETARY=en_US.UTF-8    LC_MESSAGES=C             
    ##  [7] LC_PAPER=en_US.UTF-8       LC_NAME=C                 
    ##  [9] LC_ADDRESS=C               LC_TELEPHONE=C            
    ## [11] LC_MEASUREMENT=en_US.UTF-8 LC_IDENTIFICATION=C       
    ## 
    ## time zone: Europe/Vienna
    ## tzcode source: system (glibc)
    ## 
    ## attached base packages:
    ## [1] stats     graphics  grDevices utils     datasets  methods   base     
    ## 
    ## loaded via a namespace (and not attached):
    ##  [1] compiler_4.3.1    fastmap_1.1.1     cli_3.6.2         tools_4.3.1      
    ##  [5] htmltools_0.5.8.1 rstudioapi_0.16.0 yaml_2.3.8        rmarkdown_2.26   
    ##  [9] highr_0.10        knitr_1.46        xfun_0.43         digest_0.6.35    
    ## [13] rlang_1.1.3       png_0.1-8         evaluate_0.23

as explained in [si](#sin)

See Figure @ref(fig:cars-plot).

<figure>
<img src="FvignetteV7_files/figure-gfm/cars-plot-1.png"
alt="The cars data." />
<figcaption aria-hidden="true">The cars data.</figcaption>
</figure>

Also see Equation @ref(eq:mean).

And see Table @ref(tab:mtcars).bla bla e.g.,
$f(k) = {n \choose k} p^{k} (1-p)^{n-k}$

|                   |  mpg | cyl | disp |  hp | drat |
|:------------------|-----:|----:|-----:|----:|-----:|
| Mazda RX4         | 21.0 |   6 |  160 | 110 | 3.90 |
| Mazda RX4 Wag     | 21.0 |   6 |  160 | 110 | 3.90 |
| Datsun 710        | 22.8 |   4 |  108 |  93 | 3.85 |
| Hornet 4 Drive    | 21.4 |   6 |  258 | 110 | 3.08 |
| Hornet Sportabout | 18.7 |   8 |  360 | 175 | 3.15 |

The mtcars data.

<div id="refs" class="references csl-bib-body hanging-indent"
entry-spacing="0">

<div id="ref-wirbel_meta-analysis_2019" class="csl-entry">

Wirbel, Jakob, Paul Theodor Pyl, Ece Kartal, Konrad Zych, Alireza
Kashani, Alessio Milanese, Jonas S. Fleck, et al. 2019. “Meta-Analysis
of Fecal Metagenomes Reveals Global Microbial Signatures That Are
Specific for Colorectal Cancer.” *Nature Medicine* 25 (4): 679–89.
<https://doi.org/10.1038/s41591-019-0406-6>.

</div>

</div>

deconvolve full vignette
================
truetruetrue
2024-05-08

## R Markdown

This is an R Markdown document. Markdown is a simple formatting syntax
for authoring HTML, PDF, and MS Word documents. For more details on
using R Markdown see <http://rmarkdown.rstudio.com>.

When you click the **Knit** button a document will be generated that
includes both content as well as the output of any embedded R code
chunks within the document. You can embed an R code chunk like this:

``` r
summary(cars)
```

    ##      speed           dist       
    ##  Min.   : 4.0   Min.   :  2.00  
    ##  1st Qu.:12.0   1st Qu.: 26.00  
    ##  Median :15.0   Median : 36.00  
    ##  Mean   :15.4   Mean   : 42.98  
    ##  3rd Qu.:19.0   3rd Qu.: 56.00  
    ##  Max.   :25.0   Max.   :120.00

## Multiple Source Target

To provide an example of how our tool can be applied in a cohort
analysis when patients’ microbial flora (multiple sources) needs to be
`rebalanced` to approach healthy individuals’ microbial flora (multiple
targets) we leverage on a published metagenomics dataset provided by
Wirbel and co-authors([Wirbel et al.
2019](#ref-wirbel_meta-analysis_2019) ).

![](FvignetteV2_files/figure-gfm/pressure-1.png)<!-- -->

Note that the `echo = FALSE` parameter was added to the code chunk to
prevent printing of the R code that generated the plot.

<div id="refs" class="references csl-bib-body hanging-indent">

<div id="ref-wirbel_meta-analysis_2019" class="csl-entry">

Wirbel, Jakob, Paul Theodor Pyl, Ece Kartal, Konrad Zych, Alireza
Kashani, Alessio Milanese, Jonas S. Fleck, et al. 2019. “Meta-Analysis
of Fecal Metagenomes Reveals Global Microbial Signatures That Are
Specific for Colorectal Cancer.” *Nature Medicine* 25 (4): 679–89.
<https://doi.org/10.1038/s41591-019-0406-6>.

</div>

</div>

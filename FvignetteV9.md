---
title: "deconvolve full vignette"
author:
-   name: Maria Persico 
    affiliation: RECETOX
    email: Maria.Persico@RECETOX.MUNI.CZ
-   name: Daniela De Canditiis 
    affiliation: IAC (Istituto per le Applicazioni del Calcolo Mauro Picone)
    email: d.decanditiis@iac.cnr.it   
-   name: Eva Budinska
    affiliation: RECETOX
    email: eva.budinska@RECETOX.MUNI.CZ
bibliography: "/home/maria/deconvolve_github_persicomaria/deconvolve_FULLvignette/26Jan24.bib"
link-citations: "true"
date: '2024-05-08'
output:

   bookdown::html_document2:
    keep_md: TRUE
    keep_tex: yes
    toc_depth: 3
    number_sections: true
    theme: united
    highlight: tango
    fig_caption: yes
   bookdown::pdf_document2:
    keep_tex: yes
fig_width: 7
---



# Introduction {#intro}

MICROBIOME_DECONVOLVE is a software tool enabling novel approaches to understand the impact of deregulated microbial metabolites on human host health. It is implemented as a chain of R workflows.
Here is a reference to the plot below (ref:drawingMainFig).



```r
knitr::include_graphics("./figure/drawingMainFig.v6.png")
```

<div class="figure">
<img src="./figure/drawingMainFig.v6.png" alt="(ref:drawingMainFig)" width="1056" />
<p class="caption">(\#fig:inkscapefig)(ref:drawingMainFig)</p>
</div>

```r
#"github_document" 
```

# Multiple Source Target

To provide an example of how our tool can be applied in a cohort analysis when patients' microbial flora (multiple sources) needs to be `rebalanced` to approach healthy individuals' microbial flora (multiple targets) we leverage on a published metagenomics dataset provided by Wirbel and co-authors[ @wirbel_meta-analysis_2019 ]. As explained in \@ref(intro) bla bla bla

![](../../Deconvolve/mainFigure/HowToSmatDrefwithDictio.pdf)<!-- -->![](../../Deconvolve/mainFigure/deconvolveProjectSSTversusMSTwithPCAgrid.pdf)<!-- -->

# Usability in personalized medicine: workflow MST {#advceupm}

Microbial consortia of interest may also stem from a contrast between experimental groups. To meet the needs of users interested in a tool dealing simultaneusly with multiple source target microbial community we have implemented specific workflows collectively named `DECONVOLVE in personalized medicine`.
Details about the cohort that we have chosen to develop our implementation can be found here:[Wirbel Cohort](DOCS/wirbelCohort.md)


```
## [1] 1320  311
```

```
## [1] "COR"  "Smat"
```

# The cohort study published by Wirbel and co-authors in 2019
With regard the module completeness 

```r
#@loadwirbelstart
load("./Data/Wirbel2019_H.final.corrected.rda")
load("./Data/Wirbel2019_CRC.final.corrected.rda")

knitr::kable(head(Wirbel2019_CRC.final.df[1:6,1:6]))
```



|   |X                              | SAMEA4817899| SAMEA4817900| SAMEA4817901| SAMEA4817906| SAMEA4817917|
|:--|:------------------------------|------------:|------------:|------------:|------------:|------------:|
|1  |s__Abiotrophia_defectiva       |    0.0000000|     0.000000|     0.000000|    0.0000000|    0.0000000|
|4  |s__Actinomyces_graevenitzii    |    0.0000000|     0.000000|     0.000000|    0.0000000|    0.0011092|
|5  |s__Actinomyces_odontolyticus   |    0.1042919|     0.000000|     0.000000|    0.0059059|    0.0000000|
|6  |s__Actinomyces_oris            |    0.0000000|     0.000000|     0.000000|    0.0000000|    0.0000000|
|7  |s__Actinomyces_turicensis      |    0.0000000|     0.590987|     0.191024|    0.0000000|    0.0000000|
|9  |s__Adlercreutzia_equolifaciens |    0.1274115|     0.000000|     0.000000|    0.0628379|    0.0000000|

```r
knitr::kable(head(Wirbel2019_H.final.df[1:6,1:6]))
```



|   |X                              | SAMEA4817895| SAMEA4817896| SAMEA4817897| SAMEA4817902| SAMEA4817904|
|:--|:------------------------------|------------:|------------:|------------:|------------:|------------:|
|2  |s__Acidaminococcus_fermentans  |            0|    0.0000000|    0.0000000|     0.000000|    0.0000000|
|3  |s__Acidaminococcus_intestini   |            0|    0.0000000|    0.0000000|     0.000000|    0.0000000|
|5  |s__Actinomyces_odontolyticus   |            0|    0.0011862|    0.0019313|     0.000000|    0.0000000|
|7  |s__Actinomyces_turicensis      |            0|    0.0000000|    0.0000000|     0.000000|    0.0000000|
|9  |s__Adlercreutzia_equolifaciens |            0|    0.0000000|    0.0241348|     1.174970|    0.1593559|
|11 |s__Akkermansia_muciniphila     |            0|    0.0059054|    8.2854057|     0.636538|    0.6483430|

```r
#@loadwirbelend
```
# Session info {#sin}

For reproducibility purposes, below is the `sessionInfo()` output:


```r
sessionInfo()
```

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
##  [1] digest_0.6.35     R6_2.5.1          bookdown_0.39     fastmap_1.1.1    
##  [5] xfun_0.43         cachem_1.0.8      knitr_1.46        htmltools_0.5.8.1
##  [9] png_0.1-8         rmarkdown_2.26    lifecycle_1.0.4   cli_3.6.2        
## [13] sass_0.4.9        jquerylib_0.1.4   compiler_4.3.1    highr_0.10       
## [17] rstudioapi_0.16.0 tools_4.3.1       evaluate_0.23     bslib_0.7.0      
## [21] yaml_2.3.8        jsonlite_1.8.8    rlang_1.1.3
```
as explained in [si](#sin)

See Figure \@ref(fig:cars-plot).

<div class="figure">
<img src="FvignetteV9_files/figure-html/cars-plot-1.png" alt="The cars data."  />
<p class="caption">(\#fig:cars-plot)The cars data.</p>
</div>

Also see Equation \@ref(eq:mean).

\begin{equation}
\bar{X} = \frac{\sum_{i=1}^n X_i}{n} (\#eq:mean)
\end{equation}

And see Table \@ref(tab:mtcars).bla bla e.g., $f(k) = {n \choose k} p^{k} (1-p)^{n-k}$ 
For details about the mathematical formulation of the problem see here: [Mathematical Formulation](DOCS/mathformula.md)

Table: (\#tab:mtcars)The mtcars data.

|                  |  mpg| cyl| disp|  hp| drat|
|:-----------------|----:|---:|----:|---:|----:|
|Mazda RX4         | 21.0|   6|  160| 110| 3.90|
|Mazda RX4 Wag     | 21.0|   6|  160| 110| 3.90|
|Datsun 710        | 22.8|   4|  108|  93| 3.85|
|Hornet 4 Drive    | 21.4|   6|  258| 110| 3.08|
|Hornet Sportabout | 18.7|   8|  360| 175| 3.15|


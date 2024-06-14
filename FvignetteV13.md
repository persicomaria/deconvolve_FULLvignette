deconvolve full vignette
================
truetruetrue
2024-05-31

true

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

## Description of our methodological framework: mathematical formulation

These is the equation describing our mathematical formulation of the
problem: \$= ~ \|Sw-d\|^2 \| w\|\_1 . \$

``` r
knitr::include_graphics("./figure/dbp.png")
```

<div class="figure">

<img src="./figure/dbp.png" alt="(ref:mathformula)" width="366" />
<p class="caption">
(ref:mathformula)
</p>

</div>

## Description of our methodological framework: usability

![](../../Deconvolve/mainFigure/HowToSmatDrefwithDictio.pdf)<!-- -->![](../../Deconvolve/mainFigure/deconvolveProjectSSTversusMSTwithPCAgrid.pdf)<!-- -->

# Multiple Source Target

To provide an example of how our tool can be applied in a cohort
analysis when patients’ microbial flora (multiple sources) needs to be
`rebalanced` to approach healthy individuals’ microbial flora (multiple
targets) we leverage on a published metagenomics dataset provided by
Wirbel and co-authors(see [Wirbel et al.
2019](#ref-wirbel_meta-analysis_2019); [Larsen et al.
2011](#ref-larsen_predicted_2011) ). As explained in @ref(intro) bla bla
bla

# Usability in personalized medicine: workflow MST

Microbial consortia of interest may also stem from a contrast between
experimental groups. To meet the needs of users interested in a tool
dealing simultaneusly with multiple source target microbial community we
have implemented specific workflows collectively named
`DECONVOLVE in personalized medicine`. Details about the cohort that we
have chosen to develop our implementation can be found here:[Wirbel
Cohort](DOCS/README.md)

    ## [1] 1320  311

    ##  [1] "allCohortLoadingsAsCMPDSids"             
    ##  [2] "CHEMnamsKEGGCMPD"                        
    ##  [3] "CHEMnamsKEGGCMPDinv"                     
    ##  [4] "collectCMPSids"                          
    ##  [5] "COMMON2"                                 
    ##  [6] "COMMON3"                                 
    ##  [7] "COR"                                     
    ##  [8] "d.vec.referenceCRC_restrictedScenario1_2"
    ##  [9] "d.vec.referenceH_restrictedScenario1_2"  
    ## [10] "encoding"                                
    ## [11] "i"                                       
    ## [12] "idxActiveSpeciesCRC"                     
    ## [13] "idxActiveSpeciesH"                       
    ## [14] "inputFile"                               
    ## [15] "keep"                                    
    ## [16] "l"                                       
    ## [17] "ListOfMatchingCompoundsAllCohort"        
    ## [18] "loadingsObjectByPatient"                 
    ## [19] "m"                                       
    ## [20] "pcatoolsRes"                             
    ## [21] "relevant"                                
    ## [22] "reordered.listOfDataFramesCRC"           
    ## [23] "reordered.listOfDataFramesH"             
    ## [24] "res.vec"                                 
    ## [25] "selcmp"                                  
    ## [26] "S.mat"                                   
    ## [27] "Smat"                                    
    ## [28] "S.matrix.updatedTue30thMay2023"          
    ## [29] "sorted.res.vec"                          
    ## [30] "tmp.2.df"                                
    ## [31] "tmp.df"                                  
    ## [32] "tmp.vec"                                 
    ## [33] "tmp.vec.ids"                             
    ## [34] "Wirbel2019_CRC.final.df"                 
    ## [35] "Wirbel2019_H.final.df"

# The cohort study published by Wirbel and co-authors in 2019

With regard the module completeness

``` r
#@loadwirbelstart

knitr::kable(head(Wirbel2019_CRC.final.df[1:6,1:6]))
```

|     | X                                | SAMEA4817899 | SAMEA4817900 | SAMEA4817901 | SAMEA4817906 | SAMEA4817917 |
|:----|:---------------------------------|-------------:|-------------:|-------------:|-------------:|-------------:|
| 1   | s\_\_Abiotrophia_defectiva       |    0.0000000 |     0.000000 |     0.000000 |    0.0000000 |    0.0000000 |
| 4   | s\_\_Actinomyces_graevenitzii    |    0.0000000 |     0.000000 |     0.000000 |    0.0000000 |    0.0011092 |
| 5   | s\_\_Actinomyces_odontolyticus   |    0.1042919 |     0.000000 |     0.000000 |    0.0059059 |    0.0000000 |
| 6   | s\_\_Actinomyces_oris            |    0.0000000 |     0.000000 |     0.000000 |    0.0000000 |    0.0000000 |
| 7   | s\_\_Actinomyces_turicensis      |    0.0000000 |     0.590987 |     0.191024 |    0.0000000 |    0.0000000 |
| 9   | s\_\_Adlercreutzia_equolifaciens |    0.1274115 |     0.000000 |     0.000000 |    0.0628379 |    0.0000000 |

``` r
knitr::kable(head(Wirbel2019_H.final.df[1:6,1:6]))
```

|     | X                                | SAMEA4817895 | SAMEA4817896 | SAMEA4817897 | SAMEA4817902 | SAMEA4817904 |
|:----|:---------------------------------|-------------:|-------------:|-------------:|-------------:|-------------:|
| 2   | s\_\_Acidaminococcus_fermentans  |            0 |    0.0000000 |    0.0000000 |     0.000000 |    0.0000000 |
| 3   | s\_\_Acidaminococcus_intestini   |            0 |    0.0000000 |    0.0000000 |     0.000000 |    0.0000000 |
| 5   | s\_\_Actinomyces_odontolyticus   |            0 |    0.0011862 |    0.0019313 |     0.000000 |    0.0000000 |
| 7   | s\_\_Actinomyces_turicensis      |            0 |    0.0000000 |    0.0000000 |     0.000000 |    0.0000000 |
| 9   | s\_\_Adlercreutzia_equolifaciens |            0 |    0.0000000 |    0.0241348 |     1.174970 |    0.1593559 |
| 11  | s\_\_Akkermansia_muciniphila     |            0 |    0.0059054 |    8.2854057 |     0.636538 |    0.6483430 |

``` r
#@loadwirbelend
```

# How to identify the patient’s closest healthy metabolome in the selected cohort study?

As explained in @ref(mst) paragraph we are discussing here that part of
our methodology with usability in personalized medicine. Our procedure
is blind respect the multidimensional distance of vectors we provide as
input; nonetheless we want to provide as set of multiple target source
vectors paired vectors that have been checked as the ones having
smallest distance according to norm2. The following chunck of code
illustrate this concept and implement the code to achieve such
desiderata; the user running this chunck of code will end up with a list
of `difference vectors`; the user will have the possibility to visualize
the distance between the paired theoretical metabolomes as a network
with the length of edges proportional to the l2 norm base distance.

``` r
# load required data

load("~/Deconvolve/Data/S.matrix.updatedTue30thMay2023.rda")
load("~/Deconvolve/Data/reordered.listOfDataFramesBoth.rda")

dim(S.matrix.updatedTue30thMay2023)
```

\[1\] 3578 308

``` r
#[1] 3578  308
S.mat<-S.matrix.updatedTue30thMay2023

# derive theoretical metabolome from all metagenomic samples belonging to Wirbel's cohort study
# healthy individulas (reference metabolome representing healthy status)
d.vec.referenceH_restrictedScenario1_2=matrix(0,dim(S.mat)[1],length(reordered.listOfDataFramesH),dimnames = list(rownames(S.mat)))
d.vec.referenceCRC_restrictedScenario1_2=matrix(0,dim(S.mat)[1],length(reordered.listOfDataFramesCRC))

for(l in 1:length(reordered.listOfDataFramesH)){
  #this is character 
  
  idxActiveSpeciesH=which(reordered.listOfDataFramesH[[l]]$ V2!=0) 
  
  COMMON2=intersect(colnames(S.mat),rownames(reordered.listOfDataFramesH[[l]])[idxActiveSpeciesH] )
  #COMMONX=intersect(colnames(S.mat),rownames(reordered.listOfDataFramesH[[l]])[idxActiveSpeciesH] )
  
  d.vec.referenceH_restrictedScenario1_2[,l] = as.matrix(S.mat[,COMMON2])%*%as.matrix(reordered.listOfDataFramesH[[l]][COMMON2,2])#
}

rownames(d.vec.referenceH_restrictedScenario1_2)<-rownames(S.mat)
colnames(d.vec.referenceH_restrictedScenario1_2)<-paste0('pat',1:32)

# CRC individuals (reference metabolome representing CRC disease)

for(m in 1:length(reordered.listOfDataFramesCRC)){
  #this is character vector
  idxActiveSpeciesCRC=which(reordered.listOfDataFramesCRC[[m]]$ V2!=0) 
  COMMON3=intersect(colnames(S.mat),rownames(reordered.listOfDataFramesCRC[[m]])[idxActiveSpeciesCRC] )
  
  d.vec.referenceCRC_restrictedScenario1_2[,m] = as.matrix(S.mat[,COMMON3])%*%as.matrix(reordered.listOfDataFramesCRC[[m]][COMMON3,2])#
}
rownames(d.vec.referenceCRC_restrictedScenario1_2)<-rownames(S.mat)
colnames(d.vec.referenceCRC_restrictedScenario1_2)<-paste0('pat',1:22)
#
knitr::kable(head(d.vec.referenceCRC_restrictedScenario1_2[1:6,1:6]))
```

|        |       pat1 |      pat2 |      pat3 |      pat4 |      pat5 |      pat6 |
|:-------|-----------:|----------:|----------:|----------:|----------:|----------:|
| C00469 |  0.0000000 |  0.000000 |  0.000000 |  0.000000 |  0.000000 |   0.00000 |
| C00084 |  0.0061604 |  0.000000 |  0.000000 |  0.000000 |  0.000000 |   0.00000 |
| C00473 | -5.2522353 | -3.013591 | -3.279761 | -6.817796 | -2.403275 | -12.95801 |
| C00376 |  0.0000000 |  0.000000 |  0.000000 |  0.000000 |  0.000000 |   0.00000 |
| C05577 |  0.0000000 |  0.000000 |  0.000000 |  0.000000 |  0.000000 |   0.00000 |
| C05576 |  0.0000000 |  0.000000 |  0.000000 |  0.000000 |  0.000000 |   0.00000 |

``` r
knitr::kable(head(d.vec.referenceH_restrictedScenario1_2[1:6,1:6]))
```

|        |      pat1 |      pat2 |      pat3 |       pat4 |      pat5 |      pat6 |
|:-------|----------:|----------:|----------:|-----------:|----------:|----------:|
| C00469 |  0.000000 |   0.00000 |  0.000000 |  0.0000000 |  0.000000 |  0.000000 |
| C00084 |  0.000000 |   0.00000 |  0.000000 |  0.0000000 |  0.000000 |  0.000000 |
| C00473 | -4.860718 | -10.52866 | -5.091096 | -3.0731700 | -6.499021 | -8.942019 |
| C00376 |  0.000000 |   0.00000 |  0.000000 |  0.0000000 |  0.000000 |  0.000000 |
| C05577 |  0.000000 |   0.00000 |  0.000000 |  0.0425414 |  0.000000 |  0.000000 |
| C05576 |  0.000000 |   0.00000 |  0.000000 |  0.0000000 |  0.000000 |  0.000000 |

# Are we ready for the metabolome deconvolution?

# Running `DECONVOLVE` in the context of multi source-target

# Projecting all the theoretical metabolomes in the PCA space and performing loadings analysis enables identifying metabolites relevant in describing the metabolic space of the cohort.

    ## [1] 224

|        | pat1 | pat2 | pat4 | pat16 | pat5 | pat17 | pat21 | pat11 | pat18 | pat15 | pat14 |
|:-------|-----:|-----:|-----:|------:|-----:|------:|------:|------:|------:|------:|------:|
| C00041 |    1 |    0 |    0 |     0 |    0 |     0 |     0 |     0 |     0 |     0 |     0 |
| C00085 |    1 |    1 |    0 |     1 |    0 |     1 |     0 |     1 |     0 |     1 |     1 |
| C00123 |    1 |    0 |    0 |     1 |    0 |     0 |     0 |     1 |     1 |     0 |     1 |
| C00407 |    1 |    1 |    0 |     0 |    1 |     1 |     1 |     1 |     1 |     1 |     0 |
| C00439 |    1 |    0 |    0 |     0 |    0 |     0 |     0 |     0 |     0 |     0 |     0 |
| C00692 |    1 |    1 |    0 |     0 |    0 |     1 |     1 |     0 |     1 |     1 |     0 |

    ## [1] 18602

    ## [1] 224

    ## [1] 19

    ## [1] 19

|                                           | InAtLeast5patients |
|:------------------------------------------|:-------------------|
| UDP-N-acetylmuramate                      | C01050             |
| L-Isoleucine                              | C00407             |
| D-Fructose 6-phosphate                    | C00085             |
| D-Glyceraldehyde                          | C00577             |
| L-Arginyl-tRNA(Arg)                       | C02163             |
| 8-Amino-7-oxononanoate                    | C01092             |
| L-Leucine                                 | C00123             |
| UDP-N-acetylmuramoyl-L-alanyl-D-glutamate | C00692             |
| L-Valyl-tRNA(Val)                         | C02554             |
| 5-Phosphoribosylamine                     | C03090             |
| L-Leucyl-tRNA                             | C02047             |
| L-Threonyl-tRNA(Thr)                      | C02992             |
| Glycan G13035:                            | G13035             |
| Glycan G13042:                            | G13042             |
| D-Alanyl-D-alanine                        | C00993             |
| gamma-L-Glutamylputrescine                | C15699             |
| \[Enzyme\]-cysteine                       | C15811             |
| Xanthosine 5’-phosphate                   | C00655             |
| dTDP-D-fucose                             | C07277             |

19 compounds.

    ## [1] 1

# Session info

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
    ## other attached packages:
    ## [1] PCAtools_2.14.0 ggrepel_0.9.5   ggplot2_3.5.0  
    ## 
    ## loaded via a namespace (and not attached):
    ##  [1] dqrng_0.3.2               sass_0.4.9               
    ##  [3] utf8_1.2.4                generics_0.1.3           
    ##  [5] SparseArray_1.2.4         stringi_1.8.3            
    ##  [7] lattice_0.22-6            digest_0.6.35            
    ##  [9] magrittr_2.0.3            sparseMatrixStats_1.14.0 
    ## [11] evaluate_0.23             grid_4.3.1               
    ## [13] fastmap_1.1.1             plyr_1.8.9               
    ## [15] jsonlite_1.8.8            Matrix_1.6-5             
    ## [17] fansi_1.0.6               scales_1.3.0             
    ## [19] codetools_0.2-20          jquerylib_0.1.4          
    ## [21] abind_1.4-5               cli_3.6.2                
    ## [23] crayon_1.5.2              rlang_1.1.3              
    ## [25] XVector_0.42.0            cowplot_1.1.3            
    ## [27] munsell_0.5.1             withr_3.0.0              
    ## [29] cachem_1.0.8              DelayedArray_0.28.0      
    ## [31] yaml_2.3.8                S4Arrays_1.2.1           
    ## [33] beachmat_2.18.1           tools_4.3.1              
    ## [35] parallel_4.3.1            reshape2_1.4.4           
    ## [37] BiocParallel_1.36.0       dplyr_1.1.4              
    ## [39] colorspace_2.1-0          BiocGenerics_0.48.1      
    ## [41] rsvd_1.0.5                vctrs_0.6.5              
    ## [43] R6_2.5.1                  png_0.1-8                
    ## [45] matrixStats_1.3.0         stats4_4.3.1             
    ## [47] lifecycle_1.0.4           stringr_1.5.1            
    ## [49] zlibbioc_1.48.2           IRanges_2.36.0           
    ## [51] S4Vectors_0.40.2          BiocSingular_1.18.0      
    ## [53] irlba_2.3.5.1             ScaledMatrix_1.10.0      
    ## [55] pkgconfig_2.0.3           pillar_1.9.0             
    ## [57] bslib_0.7.0               gtable_0.3.4             
    ## [59] glue_1.7.0                Rcpp_1.0.12              
    ## [61] xfun_0.43                 tibble_3.2.1             
    ## [63] tidyselect_1.2.1          highr_0.10               
    ## [65] rstudioapi_0.16.0         MatrixGenerics_1.14.0    
    ## [67] knitr_1.46                farver_2.1.1             
    ## [69] htmltools_0.5.8.1         DelayedMatrixStats_1.24.0
    ## [71] rmarkdown_2.26            compiler_4.3.1

# References

<div id="refs" class="references csl-bib-body hanging-indent"
entry-spacing="0">

<div id="ref-larsen_predicted_2011" class="csl-entry">

Larsen, Peter E, Frank R Collart, Dawn Field, Folker Meyer, Kevin P
Keegan, Christopher S Henry, John McGrath, John Quinn, and Jack A
Gilbert. 2011. “Predicted Relative Metabolomic Turnover (PRMT):
Determining Metabolic Turnover from a Coastal Marine Metagenomic
Dataset.” *Microbial Informatics and Experimentation* 1 (1): 4.
<https://doi.org/10.1186/2042-5783-1-4>.

</div>

<div id="ref-wirbel_meta-analysis_2019" class="csl-entry">

Wirbel, Jakob, Paul Theodor Pyl, Ece Kartal, Konrad Zych, Alireza
Kashani, Alessio Milanese, Jonas S. Fleck, et al. 2019. “Meta-Analysis
of Fecal Metagenomes Reveals Global Microbial Signatures That Are
Specific for Colorectal Cancer.” *Nature Medicine* 25 (4): 679–89.
<https://doi.org/10.1038/s41591-019-0406-6>.

</div>

</div>

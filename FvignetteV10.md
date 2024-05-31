# Introduction

MICROBIOME_DECONVOLVE is a software tool enabling novel approaches to
understand the impact of deregulated microbial metabolites on human host
health. It is implemented as a chain of R workflows. Here is a reference
to the plot below (ref:drawingMainFig).

``` r
knitr::include_graphics("./figure/drawingMainFig.v6.png")
```

<img src="./figure/drawingMainFig.v6.png" alt="(ref:drawingMainFig)" width="1056" />
<p class="caption">
(ref:drawingMainFig)
</p>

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

![](../../Deconvolve/mainFigure/HowToSmatDrefwithDictio.pdf)![](../../Deconvolve/mainFigure/deconvolveProjectSSTversusMSTwithPCAgrid.pdf)

# Usability in personalized medicine: workflow MST

Microbial consortia of interest may also stem from a contrast between
experimental groups. To meet the needs of users interested in a tool
dealing simultaneusly with multiple source target microbial community we
have implemented specific workflows collectively named
`DECONVOLVE in personalized medicine`. Details about the cohort that we
have chosen to develop our implementation can be found here:[Wirbel
Cohort](DOCS/wirbelCohort.md)

    ## [1] 1320  311

    ## [1] "COR"  "Smat"

# The cohort study published by Wirbel and co-authors in 2019

With regard the module completeness

``` r
#@loadwirbelstart
load("./Data/Wirbel2019_H.final.corrected.rda")
load("./Data/Wirbel2019_CRC.final.corrected.rda")

knitr::kable(head(Wirbel2019_CRC.final.df[1:6,1:6]))
```

|     | X                                | SAMEA4817899 | SAMEA4817900 | SAMEA4817901 | SAMEA4817906 | SAMEA4817917 |
|:--|:---------------------|---------:|---------:|---------:|---------:|---------:|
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
|:--|:---------------------|---------:|---------:|---------:|---------:|---------:|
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
    ## loaded via a namespace (and not attached):
    ##  [1] compiler_4.3.1    fastmap_1.1.1     cli_3.6.2         tools_4.3.1      
    ##  [5] htmltools_0.5.8.1 rstudioapi_0.16.0 yaml_2.3.8        rmarkdown_2.26   
    ##  [9] highr_0.10        knitr_1.46        xfun_0.43         digest_0.6.35    
    ## [13] rlang_1.1.3       png_0.1-8         evaluate_0.23

as explained in [si](#sin)

See Figure @ref(fig:cars-plot).

<figure>
<img src="FvignetteV10_files/figure-markdown_github/cars-plot-1.png"
alt="The cars data." />
<figcaption aria-hidden="true">The cars data.</figcaption>
</figure>

Also see Equation @ref(eq:mean).

And see Table @ref(tab:mtcars).bla bla e.g.,
$f(k) = {n \choose k} p^{k} (1-p)^{n-k}$ For details about the
mathematical formulation of the problem see here: [Mathematical
Formulation](DOCS/mathformula.md)

|                   |  mpg | cyl | disp |  hp | drat |
|:------------------|-----:|----:|-----:|----:|-----:|
| Mazda RX4         | 21.0 |   6 |  160 | 110 | 3.90 |
| Mazda RX4 Wag     | 21.0 |   6 |  160 | 110 | 3.90 |
| Datsun 710        | 22.8 |   4 |  108 |  93 | 3.85 |
| Hornet 4 Drive    | 21.4 |   6 |  258 | 110 | 3.08 |
| Hornet Sportabout | 18.7 |   8 |  360 | 175 | 3.15 |

The mtcars data.

Wirbel, Jakob, Paul Theodor Pyl, Ece Kartal, Konrad Zych, Alireza
Kashani, Alessio Milanese, Jonas S. Fleck, et al. 2019. “Meta-Analysis
of Fecal Metagenomes Reveals Global Microbial Signatures That Are
Specific for Colorectal Cancer.” *Nature Medicine* 25 (4): 679–89.
<https://doi.org/10.1038/s41591-019-0406-6>.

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

# Multiple Source Target

To provide an example of how our tool can be applied in a cohort
analysis when patients’ microbial flora (multiple sources) needs to be
`rebalanced` to approach healthy individuals’ microbial flora (multiple
targets) we leverage on a published metagenomics dataset provided by
Wirbel and co-authors(see [Wirbel et al.
2019](#ref-wirbel_meta-analysis_2019); [Larsen et al.
2011](#ref-larsen_predicted_2011) ). As explained in @ref(intro) bla bla
bla

![](../../Deconvolve/mainFigure/HowToSmatDrefwithDictio.pdf)<!-- -->![](../../Deconvolve/mainFigure/deconvolveProjectSSTversusMSTwithPCAgrid.pdf)<!-- -->

# Usability in personalized medicine: workflow MST

Microbial consortia of interest may also stem from a contrast between
experimental groups. To meet the needs of users interested in a tool
dealing simultaneusly with multiple source target microbial community we
have implemented specific workflows collectively named
`DECONVOLVE in personalized medicine`. Details about the cohort that we
have chosen to develop our implementation can be found here:[Wirbel
Cohort](DOCS/wirbelCohort.md)

    ## [1] 1320  311

    ## [1] "COR"       "encoding"  "inputFile" "Smat"

# The cohort study published by Wirbel and co-authors in 2019

With regard the module completeness

``` r
#@loadwirbelstart
load("./Data/Wirbel2019_H.final.corrected.rda")
load("./Data/Wirbel2019_CRC.final.corrected.rda")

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

``` r
library("PCAtools")
```

    ## Loading required package: ggplot2

    ## Loading required package: ggrepel

    ## 
    ## Attaching package: 'PCAtools'

    ## The following objects are masked from 'package:stats':
    ## 
    ##     biplot, screeplot

``` r
load("~/Deconvolve/Data/PCAtoolsResultsCloseFarPrototypes.rda")
load("~/Deconvolve/Data/CHEMnamsKEGGCMPDwithGlycansWithInv.rda")
loadingsObjectByPatient=list()
collectCMPSids=c()
for(i in 1:22){
  
  loadingsObjectByPatient[[i]]<-plotloadings(pcatoolsRes[[i]],
                                            # we do not want to draw the loading plot here
                                            rangeRetain = 0.05,
                                            absolute = TRUE
  )
  collectCMPSids<-c(collectCMPSids,loadingsObjectByPatient[[i]]$data$var)
}
```

    ## -- variables retained:

    ## C01092, C06481, C04478, C00439, C06024, C15699, C03512, C04932, C00041, C02553, C01050, C00407, C00123, C00085, C02992, C02554, C03127, C02047, C03090, C06319, C06408, C14771, C14770, C14769, C14768, C06452, C00692, C14775, C14774, C14773, C14772, C00993, C17556, C05449, C04851, C05897, C05447, C16375, C16388

    ## -- variables retained:

    ## C01050, C06481, C00313, C00333, C05447, C16375, C16388, C06023, C15699, C06251, C00407, C00655, C01112, C01063, C02989, C01355, C05512, C07277, C00085, C03090, C02554, C02163, C00993, C00692, C04631, C05402, C05404

    ## -- variables retained:

    ## C04919, C01050, C15699, C11970, C11954, C11962, C07277, C00407, C03090, C06481, C02163, C00692, C00577, C05841, C00582, C04631, C00558, C05402, C05404, C02282, C15492

    ## -- variables retained:

    ## C01050, C04919, C15699, C05840, C02163, C05951, C02166, C00616, C05892, C02362, C00618, C01355, C04257, C01909, C06503, C07277, C05161, C01186, C16417

    ## -- variables retained:

    ## C06025, C01092, G13035, G13042, C01050, C01909, C00492, C00795, C00436, C15811, C00407, C03127, C02554, C01037, C02647, C00577, C07086, C11521, C02362, C00582, C01355, C06454

    ## -- variables retained:

    ## C06408, C14179, C04652, C16217, C01626, C15492, C18172, C18174, C15532, C15908, C15943, C00242, C01131, G01813, C06416, C00141, C00311, C05449, C01699, C15650, C06503, C05894, C05823, C03519, C06319, C00387, C00333, C00437, C00618, C01091, C16216, C06022, C01909, C05796, C01762, C00861, G10694, C06032, C05447, C16375, C16388, C06399, C05773, C11867, C05984, C02992, C03127, C02047, C00993, C00407, C00123, C04851, C05897, C17556, C04882, C04702, C00692, C01050, C01170, C16737

    ## -- variables retained:

    ## C01092, C00085, G13035, G13042, C01050, C15811, C06022, C00123, C02992, C02554, C02047, C04652, C00655, C03794, C00692, C00582, C07086, C02362

    ## -- variables retained:

    ## C01050, C15699, G01813, C16217, C06407, C11540, C14179, C16313, C17542, C17550, C17541, C03539, C00127, C03997, C02362, C00785, C05402, C05404, C03680, C00880, C17022, C00417, C01170

    ## -- variables retained:

    ## G13035, G13042, C00085, C01092, C01050, G13034, G13041, C00655, C02591, C11867, C02504, C01099, C07277, C14179, C16146, C16145, C18032, C00558, C00636, C00620, C03090, C11922, C06192

    ## -- variables retained:

    ## C06506, C15811, C06893, C01050, C00311, C00123, C00655, C00407, C02992, C02047, C05402, C05404, C01355, C05791, C12632, G09660, C00705, C02163, C00993, C00577, C00582, C00436, C07086

    ## -- variables retained:

    ## G13035, G13042, C00085, C01092, C15699, C05946, G13034, G13041, C00270, C11927, C00492, C03479, C06251, C11920, C04778, C15811, C00407, C00123, C02992, C04932, C04824, C06240, C02163, C16390, C16159

    ## -- variables retained:

    ## C06506, C06319, C06022, C01050, C00141, C06416, C06408, C04652, C00311, C06156, C17556, C04851, C05897, C11867, C03402, C00123, C02220, C00085, C00993, C02163, C00577, C00180, G13037, C01586, C02686

    ## -- variables retained:

    ## C01092, C06025, G13035, G13042, C01050, C00861, C01131, C02504, C18172, C18174, C16349, C16350, C16351, C16371, C16372, C00795, C16313, G00149, G13058, C00993, C04257, C03287, C03402, C18031, C18030

    ## -- variables retained:

    ## C00085, C01092, G13035, G13042, C04478, G13039, C03287, G13034, G13041, C01187, G13037, C01112, C06025, C16242, C00123, C03090, C02992, C02047, C05447, C16375, C16388, C15813, C00577, C02163, C15699, C06416, C02934, C16155, C00283, C16153, C03239

    ## -- variables retained:

    ## C00085, C01050, C00407, C02591, C03090, C07277, C05984, C04631, C05823, C00795, C00577, C02163, C00692, C15650, C07086, C06319

    ## -- variables retained:

    ## C00085, C01092, C01050, C01367, C01368, C05822, C06193, C05335, C05336, C02430, C00123, C02992, C02554, C02047, C04824, C04738, C03402, C04932, C00577, C11922, C03972, C06377, C04257, C00387, C18032, C05539

    ## -- variables retained:

    ## G13035, G13042, C00085, C01092, C06025, C01050, G13034, G13041, C06040, C17326, C04257, C06041, C17327, C00795, C00935, C15811, C00407, C03090, C02554, C00063, C00577, C05449, C00692, C01037, C18031, C18032, C11922

    ## -- variables retained:

    ## C01092, C01050, C01355, C00123, C11927, C02047, C00407, C03090, C00577, C00692, C17022, C18031, C18030

    ## -- variables retained:

    ## C00111, C01050, C01909, C04824, C00436, C00123, C00407, C00655, C02992, C02554, C02047, C03127, C00085, C11927, C05823, C00577, C02163, C06451, C06452

    ## -- variables retained:

    ## G13035, G13042, C00085, C06025, C01092, C01050, G13034, G13041, C11927, C06251, C15811, C00407, C03090, C02554, C02163, C04932, C00577, C07086, C18030, C00582, C18031

    ## -- variables retained:

    ## C06022, C05946, C02220, C01050, C16618, C00407, C07277, C15811, C00993, C00795, C05823, C02989, C00217, C02163, C00692, C16243, C05402, C05404, C17326, C16349, C16350, C16351, C16371, C16372, C06319, C01170, C04257, C16159

    ## -- variables retained:

    ## C06022, C02220, C01050, C16618, C00311, C00655, C02554, C04631, C00407, C11867, C01212, C16216, C02282, C02163, C00692, C15812, C04932, C06251, C11402, C11403, C11418, C00577, C02362, C01113

``` r
allCohortLoadingsAsCMPDSids<-unique(collectCMPSids)
length(allCohortLoadingsAsCMPDSids)
```

    ## [1] 224

``` r
#131

ListOfMatchingCompoundsAllCohort <- lapply(1:22, function(i) {
  
  tmp.logical=as.vector(CHEMnamsKEGGCMPDinv) %in% loadingsObjectByPatient[[i]]$data$var
  ifelse(tmp.logical==T,1,0)
 
})

tmp.df<-as.data.frame(ListOfMatchingCompoundsAllCohort)
colnames(tmp.df)<-paste0('pat',1:22)
dim(tmp.df)
```

    ## [1] 18602    22

``` r
knitr::kable(head(tmp.df))
```

| pat1 | pat2 | pat3 | pat4 | pat5 | pat6 | pat7 | pat8 | pat9 | pat10 | pat11 | pat12 | pat13 | pat14 | pat15 | pat16 | pat17 | pat18 | pat19 | pat20 | pat21 | pat22 |
|-----:|-----:|-----:|-----:|-----:|-----:|-----:|-----:|-----:|------:|------:|------:|------:|------:|------:|------:|------:|------:|------:|------:|------:|------:|
|    0 |    0 |    0 |    0 |    0 |    0 |    0 |    0 |    0 |     0 |     0 |     0 |     0 |     0 |     0 |     0 |     0 |     0 |     0 |     0 |     0 |     0 |
|    0 |    0 |    0 |    0 |    0 |    0 |    0 |    0 |    0 |     0 |     0 |     0 |     0 |     0 |     0 |     0 |     0 |     0 |     0 |     0 |     0 |     0 |
|    0 |    0 |    0 |    0 |    0 |    0 |    0 |    0 |    0 |     0 |     0 |     0 |     0 |     0 |     0 |     0 |     0 |     0 |     0 |     0 |     0 |     0 |
|    0 |    0 |    0 |    0 |    0 |    0 |    0 |    0 |    0 |     0 |     0 |     0 |     0 |     0 |     0 |     0 |     0 |     0 |     0 |     0 |     0 |     0 |
|    0 |    0 |    0 |    0 |    0 |    0 |    0 |    0 |    0 |     0 |     0 |     0 |     0 |     0 |     0 |     0 |     0 |     0 |     0 |     0 |     0 |     0 |
|    0 |    0 |    0 |    0 |    0 |    0 |    0 |    0 |    0 |     0 |     0 |     0 |     0 |     0 |     0 |     0 |     0 |     0 |     0 |     0 |     0 |     0 |

``` r
res.vec=rowSums(tmp.df)
length(res.vec)
```

    ## [1] 18602

``` r
names(res.vec)<-as.vector(CHEMnamsKEGGCMPD)
sorted.res.vec=sort(res.vec, decreasing = T,index.return=T)
head(sorted.res.vec$x)
```

    ##   UDP-N-acetylmuramate           L-Isoleucine D-Fructose 6-phosphate 
    ##                     20                     14                     12 
    ##       D-Glyceraldehyde    L-Arginyl-tRNA(Arg) 8-Amino-7-oxononanoate 
    ##                     12                     12                     11

``` r
#UDP-N-acetylmuramate 8-Amino-7-oxononanoate D-Fructose 6-phosphate         Glycan G13035: 
 # 19                     11                      9                      8 
#Glycan G13042:           L-Isoleucine 
#8                      7 
tail(sorted.res.vec$x)
```

    ## Glycan G00017: Glycan G00140: Glycan G00029: Glycan G00032: Glycan G00022: 
    ##              0              0              0              0              0 
    ## Glycan G13059: 
    ##              0

``` r
relevant=which(sorted.res.vec$x != 0)

keep=sorted.res.vec$x[relevant]
names(keep)<-names(sorted.res.vec$x)[relevant]
length(keep) # 131
```

    ## [1] 224

``` r
tail(keep)
```

    ## Undecaprenyl-diphospho-N-acetylmuramoyl-(N-acetylglucosamine)-L-alanyl-gamma-D-glutamyl-L-lysyl-(L-alanyl)-D-alanyl-D-alanine 
    ##                                                                                                                             1 
    ##                                                                                                                Glycan G13039: 
    ##                                                                                                                             1 
    ##                                                                                                                Glycan G09660: 
    ##                                                                                                                             1 
    ##                                                                                                                Glycan G10694: 
    ##                                                                                                                             1 
    ##                                                                                                                Glycan G00149: 
    ##                                                                                                                             1 
    ##                                                                                                                Glycan G13058: 
    ##                                                                                                                             1

``` r
length(which(keep > 5))
```

    ## [1] 19

``` r
#keep[(which(keep > 5))]
tmp.vec=names(keep[(which(keep > 1))])
length(tmp.vec)
```

    ## [1] 102

``` r
tmp.vec.ids=CHEMnamsKEGGCMPDinv[tmp.vec]
tmp.vec.ids
```

    ##                                                                                    UDP-N-acetylmuramate 
    ##                                                                                                "C01050" 
    ##                                                                                            L-Isoleucine 
    ##                                                                                                "C00407" 
    ##                                                                                  D-Fructose 6-phosphate 
    ##                                                                                                "C00085" 
    ##                                                                                        D-Glyceraldehyde 
    ##                                                                                                "C00577" 
    ##                                                                                     L-Arginyl-tRNA(Arg) 
    ##                                                                                                "C02163" 
    ##                                                                                  8-Amino-7-oxononanoate 
    ##                                                                                                "C01092" 
    ##                                                                                               L-Leucine 
    ##                                                                                                "C00123" 
    ##                                                               UDP-N-acetylmuramoyl-L-alanyl-D-glutamate 
    ##                                                                                                "C00692" 
    ##                                                                                       L-Valyl-tRNA(Val) 
    ##                                                                                                "C02554" 
    ##                                                                                   5-Phosphoribosylamine 
    ##                                                                                                "C03090" 
    ##                                                                                           L-Leucyl-tRNA 
    ##                                                                                                "C02047" 
    ##                                                                                    L-Threonyl-tRNA(Thr) 
    ##                                                                                                "C02992" 
    ##                                                                                          Glycan G13035: 
    ##                                                                                                "G13035" 
    ##                                                                                          Glycan G13042: 
    ##                                                                                                "G13042" 
    ##                                                                                      D-Alanyl-D-alanine 
    ##                                                                                                "C00993" 
    ##                                                                              gamma-L-Glutamylputrescine 
    ##                                                                                                "C15699" 
    ##                                                                                       [Enzyme]-cysteine 
    ##                                                                                                "C15811" 
    ##                                                                                 Xanthosine 5'-phosphate 
    ##                                                                                                "C00655" 
    ##                                                                                           dTDP-D-fucose 
    ##                                                                                                "C07277" 
    ##                                                                                        Phenylacetyl-CoA 
    ##                                                                                                "C00582" 
    ##                                                                                              D-Tagatose 
    ##                                                                                                "C00795" 
    ##                                                                                                 Fructan 
    ##                                                                                                "C01355" 
    ##                                                                                        2-Oxosuccinamate 
    ##                                                                                                "C02362" 
    ##                                                                      N-Acetyl-D-mannosamine 6-phosphate 
    ##                                                                                                "C04257" 
    ##                                                                                    Lipid A disaccharide 
    ##                                                                                                "C04932" 
    ##                                                                                               Melibiose 
    ##                                                                                                "C05402" 
    ##                                                               D-Gal alpha 1->6D-Gal alpha 1->6D-Glucose 
    ##                                                                                                "C05404" 
    ##                                                          UDP-3-O-(3-hydroxytetradecanoyl)-D-glucosamine 
    ##                                                                                                "C06022" 
    ##                                                             Di[3-deoxy-D-manno-octulosonyl]-lipid IV(A) 
    ##                                                                                                "C06025" 
    ##                                                                                            Precorrin 6Y 
    ##                                                                                                "C06319" 
    ##                                                                                       Phenylacetic acid 
    ##                                                                                                "C07086" 
    ##                                                                                          Glycan G13034: 
    ##                                                                                                "G13034" 
    ##                                                                                          Glycan G13041: 
    ##                                                                                                "G13041" 
    ##                                                                                              Isocitrate 
    ##                                                                                                "C00311" 
    ##                                                                                            Dethiobiotin 
    ##                                                                                                "C01909" 
    ##                                                                                   L-Isoleucyl-tRNA(Ile) 
    ##                                                                                                "C03127" 
    ##                                                           UDP-N-acetyl-3-(1-carboxyvinyl)-D-glucosamine 
    ##                                                                                                "C04631" 
    ##                                                      3alpha,7alpha-Dihydroxy-5beta-cholest-24-enoyl-CoA 
    ##                                                                                                "C05447" 
    ##                                                                                       3-Mercaptolactate 
    ##                                                                                                "C05823" 
    ##                                                                                Lauroyl-KDO2-lipid IV(A) 
    ##                                                                                                "C06251" 
    ##                                                                                          Gibberellin A7 
    ##                                                                                                "C11867" 
    ##                                                                        dTDP-4-oxo-2,6-dideoxy-L-mannose 
    ##                                                                                                "C11927" 
    ##                                (6Z,9Z,12Z,15Z,18Z,21Z)-3-Hydroxytetracosahexa-6,9,12,15,18,21-enoyl-CoA 
    ##                                                                                                "C16375" 
    ##                                      (6Z,9Z,12Z,15Z,18Z)-3-Hydroxytetracosapenta-6,9,12,15,18-enoyl-CoA 
    ##                                                                                                "C16388" 
    ##                                                                                     dTDP-D-angolosamine 
    ##                                                                                                "C18031" 
    ##                                                                                   N-Carbamoylputrescine 
    ##                                                                                                "C00436" 
    ##                                                                              UDP-N-acetyl-D-mannosamine 
    ##                                                                                                "C01170" 
    ##                                                                                         2-Aminomuconate 
    ##                                                                                                "C02220" 
    ##                                                                                 L-Asparaginyl-tRNA(Asn) 
    ##                                                                                                "C03402" 
    ##                                                          UDP-2,3-bis(3-hydroxytetradecanoyl)glucosamine 
    ##                                                                                                "C04652" 
    ##                                                                                                 Lipid X 
    ##                                                                                                "C04824" 
    ##                                   MurAc(oyl-L-Ala-D-gamma-Glu-L-Lys-D-Ala-D-Ala)-diphospho-undecaprenol 
    ##                                                                                                "C04851" 
    ##                                                    3alpha,7alpha-Dihydroxy-5beta-24-oxocholestanoyl-CoA 
    ##                                                                                                "C05449" 
    ## Undecaprenyl-diphospho-N-acetylmuramoyl-L-alanyl-D-glutamyl-meso-2,6-diaminopimeloyl-D-alanyl-D-alanine 
    ##                                                                                                "C05897" 
    ##                                                                                            Precorrin 8X 
    ##                                                                                                "C06408" 
    ##                                                                                             Precorrin 5 
    ##                                                                                                "C06416" 
    ##                                                                                       L-Seryl-tRNA(Sec) 
    ##                                                                                                "C06481" 
    ##                                                                        dTDP-4-oxo-2,6-dideoxy-D-glucose 
    ##                                                                                                "C11922" 
    ##                                                                                            Sulfoacetate 
    ##                                                                                                "C14179" 
    ##                                                                di-trans,poly-cis-Undecaprenyl phosphate 
    ##                                                                                                "C17556" 
    ##                                                                           dTDP-2,6-dideoxy-D-kanosamine 
    ##                                                                                                "C18030" 
    ##                                                                     dTDP-4-oxo-2,3,6-trideoxy-D-glucose 
    ##                                                                                                "C18032" 
    ##                                                                             3-Methyl-2-oxobutanoic acid 
    ##                                                                                                "C00141" 
    ##                                                                                         D-Galacturonate 
    ##                                                                                                "C00333" 
    ##                                                                                               Guanosine 
    ##                                                                                                "C00387" 
    ##                                                                                               Raffinose 
    ##                                                                                                "C00492" 
    ##                                                                                          D-Tagaturonate 
    ##                                                                                                "C00558" 
    ##                                                                                    3-Dehydro-L-gulonate 
    ##                                                                                                "C00618" 
    ##                                                                                            L-Rhamnulose 
    ##                                                                                                "C00861" 
    ##                                                                                    7,8-Diaminononanoate 
    ##                                                                                                "C01037" 
    ##                                                                                 D-Arabinose 5-phosphate 
    ##                                                                                                "C01112" 
    ##                                                                                L-Rhamnulose 1-phosphate 
    ##                                                                                                "C01131" 
    ##                                                                                         Glutaminyl-tRNA 
    ##                                                                                                "C02282" 
    ##                                                                                   alpha-Isopropylmalate 
    ##                                                                                                "C02504" 
    ##                                                                                    Sucrose 6'-phosphate 
    ##                                                                                                "C02591" 
    ##                                                                                    L-Methionine S-oxide 
    ##                                                                                                "C02989" 
    ##                                                                                  L-Glutamyl 5-phosphate 
    ##                                                                                                "C03287" 
    ##                                                                3-Deoxy-D-manno-octulosonate 8-phosphate 
    ##                                                                                                "C04478" 
    ##       2,3,2'3'-Tetrakis(3-hydroxytetradecanoyl)-D-glucosaminyl-1,6-beta-D-glucosamine 1,4'-bisphosphate 
    ##                                                                                                "C04919" 
    ##                                                                           (4R)-4-Hydroxy-2-oxoglutarate 
    ##                                                                                                "C05946" 
    ##                                                                                  2-Hydroxybutanoic acid 
    ##                                                                                                "C05984" 
    ##                                                                          (S)-2-Hydroxypropylphosphonate 
    ##                                                                                                "C06452" 
    ##                                                                           Hydrogenobyrinate a,c diamide 
    ##                                                                                                "C06503" 
    ##                                                                         Adenosyl cobyrinate a,c diamide 
    ##                                                                                                "C06506" 
    ##                                                                          all-trans-13,14-Dihydroretinol 
    ##                                                                                                "C15492" 
    ##                                                               2,3-Diketo-5-methylthiopentyl-1-phosphate 
    ##                                                                                                "C15650" 
    ##                                                                                       2-Formylglutarate 
    ##                                                                                                "C16159" 
    ##                                                                                       3-Oxostearoyl-CoA 
    ##                                                                                                "C16216" 
    ##                                                                               3-Hydroxyoctadecanoyl-CoA 
    ##                                                                                                "C16217" 
    ##                                                             Delphinidin 3-glucoside 5-caffoyl-glucoside 
    ##                                                                                                "C16313" 
    ##                                    Pelargonidin 3-O-beta-D-glucoside 5-O-(6-coumaroyl-beta-D-glucoside) 
    ##                                                                                                "C16349" 
    ##                                        Cyanidin 3-O-beta-D-glucoside 5-O-(6-coumaroyl-beta-D-glucoside) 
    ##                                                                                                "C16350" 
    ##                                     Delphinidin 3-O-beta-D-glucoside 5-O-(6-coumaroyl-beta-D-glucoside) 
    ##                                                                                                "C16351" 
    ##                                                            Pelargonidin 3-glucoside 5-caffeoylglucoside 
    ##                                                                                                "C16371" 
    ##                                                                Cyanidin 3-glucoside 5-caffeoylglucoside 
    ##                                                                                                "C16372" 
    ##                                                                         6-Thioxanthine 5'-monophosphate 
    ##                                                                                                "C16618" 
    ##                                                                                O-Phosphoseryl-tRNA(Cys) 
    ##                                                                                                "C17022" 
    ##                                                              CDP-4-dehydro-3,6-dideoxy-D-glucose epimer 
    ##                                                                                                "C17326" 
    ##                                                                                       Carboxyspermidine 
    ##                                                                                                "C18172" 
    ##                                                                                    Carboxynorspermidine 
    ##                                                                                                "C18174" 
    ##                                                                                          Glycan G13037: 
    ##                                                                                                "G13037" 
    ##                                                                                          Glycan G01813: 
    ##                                                                                                "G01813"

``` r
selcmp<- as.vector(tmp.vec.ids)
length(selcmp) # 54
```

    ## [1] 102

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
    ##  [1] dqrng_0.3.2               utf8_1.2.4               
    ##  [3] generics_0.1.3            SparseArray_1.2.4        
    ##  [5] stringi_1.8.3             lattice_0.22-6           
    ##  [7] digest_0.6.35             magrittr_2.0.3           
    ##  [9] sparseMatrixStats_1.14.0  evaluate_0.23            
    ## [11] grid_4.3.1                fastmap_1.1.1            
    ## [13] plyr_1.8.9                Matrix_1.6-5             
    ## [15] fansi_1.0.6               scales_1.3.0             
    ## [17] codetools_0.2-20          abind_1.4-5              
    ## [19] cli_3.6.2                 rlang_1.1.3              
    ## [21] crayon_1.5.2              XVector_0.42.0           
    ## [23] cowplot_1.1.3             munsell_0.5.1            
    ## [25] withr_3.0.0               DelayedArray_0.28.0      
    ## [27] yaml_2.3.8                S4Arrays_1.2.1           
    ## [29] beachmat_2.18.1           tools_4.3.1              
    ## [31] parallel_4.3.1            reshape2_1.4.4           
    ## [33] BiocParallel_1.36.0       dplyr_1.1.4              
    ## [35] colorspace_2.1-0          BiocGenerics_0.48.1      
    ## [37] rsvd_1.0.5                vctrs_0.6.5              
    ## [39] R6_2.5.1                  png_0.1-8                
    ## [41] matrixStats_1.3.0         stats4_4.3.1             
    ## [43] lifecycle_1.0.4           stringr_1.5.1            
    ## [45] zlibbioc_1.48.2           S4Vectors_0.40.2         
    ## [47] BiocSingular_1.18.0       IRanges_2.36.0           
    ## [49] irlba_2.3.5.1             ScaledMatrix_1.10.0      
    ## [51] pkgconfig_2.0.3           pillar_1.9.0             
    ## [53] gtable_0.3.4              glue_1.7.0               
    ## [55] Rcpp_1.0.12               xfun_0.43                
    ## [57] tibble_3.2.1              tidyselect_1.2.1         
    ## [59] highr_0.10                rstudioapi_0.16.0        
    ## [61] MatrixGenerics_1.14.0     knitr_1.46               
    ## [63] farver_2.1.1              htmltools_0.5.8.1        
    ## [65] DelayedMatrixStats_1.24.0 rmarkdown_2.26           
    ## [67] compiler_4.3.1

as explained in [si](#sin)

See Figure @ref(fig:cars-plot).

<figure>
<img src="FvignetteV12_files/figure-gfm/cars-plot-1.png"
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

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
link-citations: true
date: "2024-05-08"
output: github_document 
 
---



## R Markdown

This is an R Markdown document. Markdown is a simple formatting syntax for authoring HTML, PDF, and MS Word documents. For more details on using R Markdown see <http://rmarkdown.rstudio.com>.

When you click the **Knit** button a document will be generated that includes both content as well as the output of any embedded R code chunks within the document. You can embed an R code chunk like this:


```r
summary(cars)
```

```
##      speed           dist       
##  Min.   : 4.0   Min.   :  2.00  
##  1st Qu.:12.0   1st Qu.: 26.00  
##  Median :15.0   Median : 36.00  
##  Mean   :15.4   Mean   : 42.98  
##  3rd Qu.:19.0   3rd Qu.: 56.00  
##  Max.   :25.0   Max.   :120.00
```

## Multiple Source Target

To provide an example of how our tool can be applied in a cohort analysis when patients' microbial flora (multiple sources) needs to be `rebalanced` to approach healthy individuals' microbial flora (multiple targets) we leverage on a published metagenomics dataset provided by Wirbel and co-authors[ @wirbel_meta-analysis_2019 ]. 

![plot of chunk pressure](figure/pressure-1.png)

Note that the `echo = FALSE` parameter was added to the code chunk to prevent printing of the R code that generated the plot.

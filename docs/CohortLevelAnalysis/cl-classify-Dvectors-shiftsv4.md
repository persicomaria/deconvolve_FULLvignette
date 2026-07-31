# Cohort Level: classify Dvectors shifts


- [Purpose](#purpose)
- [Workflow overview](#workflow-overview)
- [Example](#example)
- [Interpretation](#interpretation)
- [Inputs](#inputs)
- [Outputs](#outputs)
- [Assumptions](#assumptions)
- [Methodological decisions](#methodological-decisions)
- [Main functions](#main-functions)
- [Appendix](#appendix)
- [Bibliography](#bibliography)

# Purpose

> **Objective.** This workflow is aimed at deriving an heatmap rows
> metabolites and columns individuals suitable to identify clusters of
> individuals showing similar patterns in PRMT metabolite scores transition
> categories. `Transition categories` describe the direction and magnitude of metabolic changes between two compared `estimated metabolomes`.
> We have defined 12 `transition categories`:

``` md

 Colors are used consistently across visualizations to represent the type of transitions between PRMT metabolite scores values: the values in the `Start microbial community` trajected towards the values of the `Estimated microbial community`.

| transCatName | explanation | color code |
|---|---|---|
| NegmoreNeg | Strong negative state reinforced: the transition moves from a negative PRMT metabolite scores level toward a more negative state. | navyblue |
| NeglessNeg | Negative state maintained but with reduced negative intensity: the transition remains negative while moving closer to zero. | royalblue2 |
| 0Neg | Transition from a neutral state toward a negative state. | turquoise |
| Neg0 | Transition from a negative state toward a neutral state, indicating decreasing in negative contribution. | light blue |
| PosNeg | Complete reversal from a positive state to a negative state. | violet |
| Pos0 | Transition from a positive state toward neutrality, indicating disappearance of positive contribution. | light yellow |
| 0Pos | Transition from a neutral state toward a positive state. | pink |
| NegPos | Complete reversal from a negative state to a positive state. | yellow |
| PoslessPos | Positive state maintained but with reduced positive intensity. | tomato2 |
| PosmorePos | Strong positive state maintained or reinforced: the transition moves toward a more positive state. | darkred |
| Unknown | Transition category could not be assigned or the direction of change is undefined. | green |
| No change | No detectable transition between the two compared states. | white |
```

The scientific objective of this workflow is to find subgroups of
individuals trajecting towards the disease with specific subgroups of
metabolites; the question it addresses within the deconvolution pipeline
is: “is it possible to derive association of type individuals -
`metabolites drivers` using a classification strategy for the `D shits`
followed by appropriate and effective visualization and clustering strategy?”
It is of some worth to stress that the `in cluster individuals` are drawn by the `deconvolution` process towards certain references individuals and reference associated metadata stages.

# Workflow overview

``` mermaid
flowchart TD
    A["Collect trajectory data from dcvltn result"]
    B["Feature engineering (optional)"]
    C["View construction"]
    D["MOFA model selection\nNumber of factors"]
    E["Post-hoc analyses"]
    F["Visualization"]
    G["PDF and/or PNG files"]

    A --> B
    B --> C
    C --> D
    D --> E
    E --> F
    F --> G

    G --> H{"Biological interpretation"}

    H --> I["Are there Distinct Phenotypic Groups?"]
    H --> L["Are there drivers metabolites known in literature?"]
    H --> M["Interesting associations between patient alignment and patient metadata?"]
```

``` r
PROJECT_ROOT <- "/home/maria/deconvolve_github_persicomaria/FULL/clean_codechuncks"
BASE_DIR <- "/home/maria/deconvolve_github_persicomaria/FULL/codechuncks/ReverseB_Smat_18Sept2025"
SRC_DIR <- file.path(PROJECT_ROOT, "src")
DATA_DIR <- file.path(PROJECT_ROOT, "DataRR")
METADATA<-"/home/maria/deconvolve_github_persicomaria/FULL/clean_codechuncks/DataRR/wirbel_meta.csv"
# Quarto staging environment
DOCS_DIR <- "/home/maria/deconvolve_github_persicomaria/testing_fullVignette_dcvltn_project/docs"

FIG_DIR <- file.path(DOCS_DIR, "../figures")

load(file.path(DATA_DIR, "indiStringPairs.rda"))
load(file.path(DATA_DIR, "pred_err_df_closest.rda"))
load(file.path(DATA_DIR, "wirbel_meta_public.rda"))

################################### function definitions ####################################################################

############################################# used at row ...
"%w/o%" <- function(x, y) x[!x %in% y] #--  x without y

############################################# used at rows ...
col_fun <- c("NegmoreNeg" = "navyblue",
             "NeglessNeg" = "royalblue2",
             "0Neg" = "turquoise",
             "Neg0" = "light blue",
             "PosNeg" = "violet",
             "Pos0" = "light yellow",
             "0Pos" = "pink",
             "NegPos" = "yellow",
             "PoslessPos" = "tomato2",
             "PosmorePos" = "darkred",
             "Unknown"= "green",# later white
             "No change"="white")

classify_transition <- function(a, b) {
  if (a==b){return("No change")
  } else if (a < 0 & b < 0) {
    return(ifelse(b > a, "NeglessNeg", "NegmoreNeg"))
  } else if (a < 0 & b >= 0) {
    return(ifelse(b > 0, "NegPos", "Neg0"))
  } else if (a == 0 & b!=0) {
    return(ifelse(b > 0, "0Pos", "0Neg"))
  } else if (a > 0 & b <= 0) {
    return(ifelse(b < 0, "PosNeg", "Pos0"))
  } else if (a > 0 & b > 0) {
    return(ifelse(b >= a, "PosmorePos", "PoslessPos"))
  } else {
    return("Unknown")
  }
}  

# a elements are meant to be elements of wSmatStart-> A matrix 
# b elements are considered taken from wSmatHat-> B matrix 
# the transition goes from A to B
# examples where the function is applied :
#categorical_matrix <- matrix(mapply(classify_transition, A, B), nrow = nrow(A), ncol = ncol(A)) 
#dShift.cat.tmp[[heaString]]<-mapply(classify_transition, cbind(dStart.restricted), cbind(dHat.restricted))

#transitionFTest1<-function(a,b){if (a > 0 & b > 0){
#if(b-a <0){return("PosNeg")}else if(b-a >0){return(ifelse(b >= a, "PosmorePos", "PoslessPos"))} 
#}
#}

#a<-50
#b<-48
#transitionFTest1(a,b)
#[1] "PosNeg"
```

# Example

Describe one representative use case. Non-executed code illustrating the
calling pattern:

``` r
#ele<-"hea1_pat17"
fileNameList_result2_indiOfInterest.all <- setNames(
  file.path(BASE_DIR,
            paste0("proc_res_WvecRescaled_ReverseB_smat18Sept2025_",
                   indiStringPairs, ".rda")),
  indiStringPairs
)
cat("=== STEP 1: Loading SWmat components for all individuals ===\n")

dshifts_store <- setNames(
  lapply(indiStringPairs, function(ele) {
    
    fpath2 <- fileNameList_result2_indiOfInterest.all[ele]
    
    if (!file.exists(fpath2)) {
      warning(sprintf("[%s] File not found: %s — skipping.", ele, fpath2))
      return(NULL)
    }
    
    # Load into a temporary environment to avoid polluting .GlobalEnv
    tmp_env <- new.env(parent = emptyenv())
    load(fpath2, envir = tmp_env)
    
    if (!exists("result2", envir = tmp_env)) {
      warning(sprintf("[%s] Object 'result2' not found in %s — skipping.", ele, fpath2))
      return(NULL)
    }
    
    r2 <- tmp_env$result2
    #names(r2)
    
    #wSmatHat.restricted.tmp<-r2$wSmatHat[r2$final_variables_cmpds, r2$finalSelectionOfBacteria]
    #cat("dim of wSmat.restricted.tmp \n")
    #cat(dim(wSmatHat.restricted.tmp),"\n")
    #r2$finalSelectionOfBacteria
    #colnames(r2$wSmatHat)
    required_slots <- c("wSmatHat", "wSmatStart", "wSmatRef")
    missing_slots  <- setdiff(required_slots, names(r2))
    if (length(missing_slots) > 0) {
      warning(sprintf("[%s] Missing slots: %s — skipping.",
                      ele, paste(missing_slots, collapse = ", ")))
      return(NULL)
    }
    
    bss_hat<-stringr::str_split_fixed(r2$finalSelectionOfBacteria[grep('_hat', r2$finalSelectionOfBacteria)],"_",2)[,1]
    bss_start<-stringr::str_split_fixed(r2$finalSelectionOfBacteria[grep('_start', r2$finalSelectionOfBacteria)],"_",2)[,1]
    bss_ref<-stringr::str_split_fixed(r2$finalSelectionOfBacteria[grep('_ref', r2$finalSelectionOfBacteria)],"_",2)[,1]
    #mss<-r2$final_variables_cmpds
    #list(
    #  hat   = r2$wSmatHat[mss, bss_hat],
    #  start = r2$wSmatStart[mss, bss_start],
    #  ref   = r2$wSmatRef[mss, bss_ref]
    #)
    #View(hat)
    #dHat.restricted<-rowSums(wSmat.restricted.tmp)
    #dStart.restricted<-rowSums(wSmatStart.restricted.tmp)
    #dShift.tmp[[heaString]]<-dHat.restricted-dStart.restricted
    
    #list(
    #  dhat   = rowSums(r2$wSmatHat[mss, bss_hat]),
    #  dstart =  rowSums(r2$wSmatStart[mss, bss_start]),
    #  dref   =  rowSums(r2$wSmatRef[mss, bss_ref])
    #)
    list(
      dhat   = rowSums(r2$wSmatHat[, bss_hat]),
      dstart =  rowSums(r2$wSmatStart[, bss_start]),
      dref   =  rowSums(r2$wSmatRef[, bss_ref])
    )
   }),
  indiStringPairs
)
# Remove individuals that failed to load
#n_before <- length(swmat_store)
#swmat_store <- Filter(Negate(is.null), swmat_store)
#cat(sprintf("  Loaded %d / %d individuals successfully.\n",
#            length(swmat_store), n_before))
# Remove individuals that failed to load
n_before <- length(dshifts_store)
dshifts_store <- Filter(Negate(is.null), dshifts_store)
cat(sprintf("  Loaded %d / %d individuals successfully.\n",
            length(dshifts_store), n_before))
str(dshifts_store)

# =============================================================================
# STEP 2a — Derive shared metabolite universe
# =============================================================================
targeted_metabs_universe <- unique(unlist(
lapply(indiStringPairs, function(ele) {
    
    fpath2 <- fileNameList_result2_indiOfInterest.all[ele]
    
    if (!file.exists(fpath2)) {
      warning(sprintf("[%s] File not found: %s — skipping.", ele, fpath2))
      return(NULL)
    }
    
    # Load into a temporary environment to avoid polluting .GlobalEnv
    tmp_env <- new.env(parent = emptyenv())
    load(fpath2, envir = tmp_env)
    
    if (!exists("result2", envir = tmp_env)) {
      warning(sprintf("[%s] Object 'result2' not found in %s — skipping.", ele, fpath2))
      return(NULL)
    }
    
    r2 <- tmp_env$result2
   
    r2$final_variables_cmpds
   
    #targeted_metabs_universe<-c(targeted_metabs_universe,mss)
    #targeted_metabs_universe<-unique(targeted_metabs_universe)
    
  }) #,
  #indiStringPairs
))
# =============================================================================
# STEP 2b — Derive Dshift categorical
# =============================================================================
classify_transition <- function(a, b) {
  if (a==b){return("No change")
  } else if (a < 0 & b < 0) {
    return(ifelse(b > a, "NeglessNeg", "NegmoreNeg"))
  } else if (a < 0 & b >= 0) {
    return(ifelse(b > 0, "NegPos", "Neg0"))
  } else if (a == 0 & b!=0) {
    return(ifelse(b > 0, "0Pos", "0Neg"))
  } else if (a > 0 & b <= 0) {
    return(ifelse(b < 0, "PosNeg", "Pos0"))
  } else if (a > 0 & b > 0) {
    return(ifelse(b >= a, "PosmorePos", "PoslessPos"))
  } else {
    return("Unknown")
  }
}  

source(file.path(SRC_DIR, "build_transition_matrix.R"))
#load(file.path(SRC_DIR, "build_transition_matrix.R"))
#source("./src/build_transition_matrix.R")
trans_mat <- build_transition_matrix(
  dshifts_store = dshifts_store,
  indiStringPairs = indiStringPairs,
  targeted_metabs_universe = targeted_metabs_universe,
  myComb = c("dhat","dstart")
)
```

![](cl-classify-Dvectors-shiftsv4_files/figure-commonmark/chunck2-1.png)

# Interpretation

Explain how the outputs should be read — computationally (what the
numbers mean) and biologically (what they imply for the CRC cohort). The
values inside the matrix visualized as heatmap are PRMT metabolite
scores for the individual’ matrix column whole community

# Inputs

| Input | File / object | Description |
|----|----|----|
| Swmat for the individuals paired with closest | procres | a multi slot list with slotnames |

# Outputs

| Output | Type     | Description               |
|--------|----------|---------------------------|
| matrix | R object | matrix for ComplexHeatmap |

# Assumptions

> [!NOTE]
>
> The function `classify_transition.R` has to be sourced in the R
> environment. required pre-processing: steps collecting the D vectors
> from procres results.
>
> classify_transition \<- function(a, b) { if (a==b){return(“No change”)
> } else if (a \< 0 & b \< 0) { return(ifelse(b \> a, “NeglessNeg”,
> “NegmoreNeg”)) } else if (a \< 0 & b \>= 0) { return(ifelse(b \> 0,
> “NegPos”, “Neg0”)) } else if (a == 0 & b!=0) { return(ifelse(b \> 0,
> “0Pos”, “0Neg”)) } else if (a \> 0 & b \<= 0) { return(ifelse(b \< 0,
> “PosNeg”, “Pos0”)) } else if (a \> 0 & b \> 0) { return(ifelse(b \>=
> a, “PosmorePos”, “PoslessPos”)) } else { return(“Unknown”) } }

# Methodological decisions

Explain the principal methodological choices adopted in this workflow
and their rationale (e.g. distance metric, clustering algorithm, colour
scale).

With regard the distance metric used in the clustering algorithm… With
regard the criterion used to establish the value of
final_variables_cmpds: With regard the criterion used to establish the
value of finalSelectionOfBacteria:

# Main functions

| Function / source | Role |
|-------------------|------|
|                   |      |

# Appendix

# Bibliography

<div id="refs" class="references csl-bib-body hanging-indent">

<div id="ref-argelaguet2018" class="csl-entry">

<span class="nocase">Argelaguet, Ricard et al.</span> 2018. “Multi-Omics
Factor Analysis.” *Molecular Systems Biology* 14 (8): e8124.

</div>

</div>

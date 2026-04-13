# it requires 1)new Smat newSmatrix18Sept2025YesFilterForLowCurrencyMetabNoDupl.rda
# it requires 2)function to extract the wvec from post processed Wirbel dataset : 0_Sept9-25deriveDvectors_WirbelCohort.
# it requires filt_by_variance.R
# it requires 1_ldgsFgv3.R
setwd("~/deconvolve_github_persicomaria/FULL/codechuncks/")


load("./DataRR/newSmatrix18Sept2025YesFilterForLowCurrencyMetabNoDupl.rda")
#load("/home/maria/deconvolve_github_persicomaria/SMATpipeline/DataRR/newSmatrix18Sept2025YesFilterForLowCurrencyMetabNoDupl.rda")
dim(SMAT2025lowCurrencyMetabFilteredOut.nodupl)
# [1] 4195  320
range(SMAT2025lowCurrencyMetabFilteredOut.nodupl)
Smat <- SMAT2025lowCurrencyMetabFilteredOut.nodupl#

source("./scripts/d0_Sept9-25deriveDvectors_WirbelCohort.R")
# now we have df (data frame of d vectors)
head(d.vec.ref_start_WvecRescaled)

df<-d.vec.ref_start_WvecRescaled
dim(df)
#[1] 4195   54

range(df)
#[1] -4009.157  5460.581
range(df)[2]/4# [1] 1365.145
range(df)[1]/4 #[1] -1002.289
colnames(df)
#[1] "hea1"  "hea2"  "hea3"  "hea4"  "hea5"  "hea6"  "hea7"  "hea8"  "hea9"  "hea10" "hea11" "hea12" "hea13" "hea14" "hea15" "hea16" "hea17" "hea18" "hea19"
#[20] "hea20" "hea21" "hea22" "hea23" "hea24" "hea25" "hea26" "hea27" "hea28" "hea29" "hea30" "hea31" "hea32" "pat1"  "pat2"  "pat3"  "pat4"  "pat5"  "pat6"
#[39] "pat7"  "pat8"  "pat9"  "pat10" "pat11" "pat12" "pat13" "pat14" "pat15" "pat16" "pat17" "pat18" "pat19" "pat20" "pat21" "pat22"

df[1:5,1:5]
#          hea1        hea2        hea3       hea4       hea5
#C00012   157.1140    25.06233    19.31183    22.7164   109.2216
#C00014  4204.3964  2529.44930  2557.52744  3154.2654  3703.8445
#C00016  -233.8966  -103.95548  -119.00780  -118.9598  -218.7620
#C00018   177.8300   366.84155   277.26799   102.1151   188.7668
#C00019 -4009.1567 -3665.38829 -3247.63278 -2426.1373 -3929.1484

df[1:5,50:54]
#            pat18       pat19        pat20       pat21       pat22
#C00012    39.36517    92.25006     9.396576    45.99990    36.06182
#C00014  2271.94843  3580.81699  2718.301516  2820.41469  2632.00503
#C00016   -89.73824  -133.73280  -119.684831   -84.47206   -96.66623
#C00018   253.67471    36.71871   102.925665   222.50881   185.29289
#C00019 -2759.94058 -2180.84433 -3025.625384 -2175.24742 -2194.88920

dvec_mat<-t(df)
dim(dvec_mat) #rows indi , cols metabolites

source("~/deconvolve_github_persicomaria/FULL/codechuncks/src/filt_by_variance.R")
thresholds <- c(10,100,200, 500,1000,1500,2000,2500)

filtered_list <- list()

for (thr in thresholds) {
  filtered_list[[as.character(thr)]] <- list()

  filtered_mat <- filter_modules_by_variance(dvec_mat, threshold = thr)

  filtered_list[[as.character(thr)]] <- filtered_mat

  cat("Threshold:", thr,
      "-> Dimensions:", dim(filtered_mat)[1], "x", dim(filtered_mat)[2], "\n")
}
#Threshold: 10 -> Dimensions: 54 x 2979
#Threshold: 100 -> Dimensions: 54 x 2055
#Threshold: 200 -> Dimensions: 54 x 1546
#Threshold: 500 -> Dimensions: 54 x 744
#Threshold: 1000 -> Dimensions: 54 x 430
#Threshold: 1500 -> Dimensions: 54 x 276
#Threshold: 2000 -> Dimensions: 54 x 216
#Threshold: 2500 -> Dimensions: 54 x 173

##################################### sourcing src/1_ldgsFgv3.R #####################################
source("~/deconvolve_github_persicomaria/FULL/codechuncks/src/1_ldgsFgv3.R")
library(ggplot2)
library(ggrepel)
library(dplyr)
library(tibble)
library(gridExtra)
library(grid)
library(cowplot)

pcRange<-1:2
#mat<-filtered_list[["10"]]
exp_flag<-"pca_on_dstartdref_biplot_LdgsAsGroundTruth"
save_pdf=TRUE
dataset_id="prmtScores"
# --- PCA + biplot ---

filtered_list[["10"]][1:5,1:5]
#      C00012   C00014    C00016   C00018    C00019
#hea1 157.11397 4204.396 -233.8966 177.8300 -4009.157
#hea2  25.06233 2529.449 -103.9555 366.8415 -3665.388
#hea3  19.31183 2557.527 -119.0078 277.2680 -3247.633
#hea4  22.71640 3154.265 -118.9598 102.1151 -2426.137
#hea5 109.22161 3703.844 -218.7620 188.7668 -3929.148

load("./DataRR/CHEMnamsKEGGCMPDwithGlycansWithInv.rda")
chemNamesFromLiterature=CHEMnamsKEGGCMPD[c("C05357","C05358","C03680","C00681")]
#C05357                           C05358
#"Oxidized azurin"                 "Reduced azurin"
#C03680                           C00681
#"4-Imidazolone-5-propanoate" "1-Acyl-sn-glycerol 3-phosphate"
annotations <- c("C05357" = "Oxidized azurin",
                 "C05358" = "Reduced azurin",
                 "C03680" = "4-Imidazolone-5-propanoate",
                 "C00681" = "1-Acyl-sn-glycerol 3-phosphate")
pca_out <-pca_biplot_with_table(filtered_list[["10"]],
                                pcRange = pcRange,
                                arrow_scale_param=3150,
                                ldgsForeground=c("C05357","C05358","C03680","C00681"),
                                ldgsAnnotations = annotations,
                                exp_flag = exp_flag,
                                save_pdf = save_pdf,
                                dataset_id = dataset_id)
###############################################################################################
# preparing all the required object for pca_colored by proximity biplot
# attention :proximity measures association or alignment between individuals in the score plot and variables
# the proximity DOES NOT measure how well the variable is represented by the plane.
# proximity matrix logic is aimed at selecting the top loadings most aligned (on average) with the individuals’ score directions.
#For each variable
# j:
#
  #proximity_scorej=1N∑i=1N∣cos⁡(θij)∣
#where
#cos⁡(θij)
#cos(θij ) is the cosine similarity between:

  #the score vector of individual i in the selected PC space, and

#the loading vector of variable j in that same PC space

source("~/deconvolve_github_persicomaria/FULL/codechuncks/src/2.R") # derive prox mat
# --- Proximity matrix ---
prox <- proximity_matrix(pca_out$prcomp, pcRange = pcRange)
head(prox)
range(prox)# -1 ,1
dim(prox)
##########


n <- nrow(prox)  # number of samples (rows)
p <- ncol(prox)  # number of features (columns)
cat(p,"\n")

# Heuristic 1: based on rows
n_row_clu <- max(2, round(sqrt(n / 2)))  # at least 2 clusters

# Heuristic 2: based on columns
n_col_clu <- max(2, round(sqrt(p)))      # at least 2 clusters

exp_flag="hm_on_prox_dstartdref"
source("~/deconvolve_github_persicomaria/FULL/codechuncks/src/3.R") # hm prox matrix
clu_out <- cluster_proximity_heatmap(prox,
                                     n_row_clu = n_row_clu,
                                     n_col_clu = n_col_clu,
                                     exp_flag = exp_flag,
                                     save_pdf = save_pdf,
                                     dataset_id = dataset_id)

##

##################################### sourcing src/new5.R #####################################
source("~/deconvolve_github_persicomaria/FULL/codechuncks/src/haveFunWithLoadingsAndProximity.v2.R")
annotations <- c("C05357" = "Oxidized azurin",
                 "C05358" = "Reduced azurin",
                 "C03680" = "4-Imidazolone-5-propanoate",
                 "C00681" = "1-Acyl-sn-glycerol 3-phosphate",
                 "C05981"= "Phosphatidylinositol-3,4,5-trisphosphate",
                 "C11554"= "1-Phosphatidyl-1D-myo-inositol 3,4-bisphosphate",
                 "C01194"= "1-Phosphatidyl-D-myo-inositol"
)

p_cluster <- pca_cluster_biplot(pca_out = pca_out,
                                arrow_scale_param = 1300,
                                ldgsForeground =c("C05357","C05358",
                                                  "C03680","C00681",
                                                  "C05981","C11554",
                                                  "C01194"),
                                ldgsAnnotations = annotations,
                                row_clusters = clu_out$row_clusters,
                                pcRange = 1:2, exp_flag = "FeatPRMTscores", dataset_id = 1)

##

p_cluster <- pca_cluster_biplot(pca_out = pca_out,
                                arrow_scale_param = 965,
                                ldgsForeground = NULL,
                                ldgsAnnotations = NULL,
                                row_clusters = clu_out$row_clusters,
                                pcRange = 1:2,
                                exp_flag = "FeatPRMTscores",
                                dataset_id = NULL,
                                save_pdf = TRUE,
                                criterion = "quality",   # "magnitude", "contrib", or "quality"
                                top_n = 10

                                )

### end for BEFORE DECONVOLUTION PART


load("./DataRR/pred_err_matrix.rda")
pred_err_matrix_revB<-pred_err_matrix
PEMB<-pred_err_matrix_revB[paste0("hea",c(1:32)),paste0("pat",c(1:22))]
dim(PEMB)
closestB<-apply(PEMB,1,function(x) names(sort(x))[1])
names(closestB)

indiStringPairs=paste(names(closestB),'_',as.vector(closestB),sep="")

# UPDATING indiStringPairs

# I am adding "hea27_pat8" because this pair is important in the narrative of the presentation scheduled for 10-11-25

indiStringPairs<-c(indiStringPairs,"hea27_pat8")





# Assume: indiStringPairs <- c("hea1_pat10", "hea2_pat11", ...)
fileNameListDCVLTN<- setNames(
  paste0("/home/maria/deconvolve_github_persicomaria/FULL/codechuncks/ReverseB_Smat_18Sept2025/dcvltn_WvecRescaled_Smat18Sept2025_", indiStringPairs, ".rda"),
  indiStringPairs
)
is.vector(fileNameListDCVLTN)
as.vector(fileNameListDCVLTN[1])



dcvltnRes2DhatsCollection <- setNames(

  lapply(names(fileNameListDCVLTN), function(ele) {
    fpath <- fileNameListDCVLTN[ele]

    if (!file.exists(fpath)) {
      warning("File not found: ", fpath)
      return(NULL)
    }

    load(fpath)  # loads 'result' into environment

    # === your code block ===
    dcvltn.tmp<-result$dHat


    return(dcvltn.tmp)
  })
  ,names(fileNameListDCVLTN)  # <-- assign names here
)
#

str(dcvltnRes2DhatsCollection)

dHat.heaCollection.mat<-do.call(cbind,dcvltnRes2DhatsCollection)
dim(dHat.heaCollection.mat)
#

dvec_mat<-t(cbind(df,dHat.heaCollection.mat))
dim(dvec_mat) #rows indi , cols metabolites
rownames(dvec_mat)
source("~/deconvolve_github_persicomaria/FULL/codechuncks/src/filt_by_variance.R")
thresholds <- c(10,100,200, 500,1000,1500,2000,2500)

filtered_list <- list()

for (thr in thresholds) {
  filtered_list[[as.character(thr)]] <- list()

  filtered_mat <- filter_modules_by_variance(dvec_mat, threshold = thr)

  filtered_list[[as.character(thr)]] <- filtered_mat

  cat("Threshold:", thr,
      "-> Dimensions:", dim(filtered_mat)[1], "x", dim(filtered_mat)[2], "\n")
}
#Threshold: 10 -> Dimensions: 87 x 2899
#Threshold: 100 -> Dimensions: 87 x 1962
#Threshold: 200 -> Dimensions: 87 x 1609
#Threshold: 500 -> Dimensions: 87 x 797
#Threshold: 1000 -> Dimensions: 87 x 506
#Threshold: 1500 -> Dimensions: 87 x 341
#Threshold: 2000 -> Dimensions: 87 x 246
#Threshold: 2500 -> Dimensions: 87 x 204
dim(filtered_list[["10"]])

source("./src/haveFunWithLoadingsAndProximity.v3.R")

load("./DataRR/CHEMnamsKEGGCMPDwithGlycansWithInv.rda")
chemNamesFromLiterature=CHEMnamsKEGGCMPD[c("C05357","C05358","C03680","C00681")]
#C05357                           C05358
#"Oxidized azurin"                 "Reduced azurin"
#C03680                           C00681
#"4-Imidazolone-5-propanoate" "1-Acyl-sn-glycerol 3-phosphate"
annotations <- c("C05357" = "Oxidized azurin",
                 "C05358" = "Reduced azurin",
                 "C03680" = "4-Imidazolone-5-propanoate",
                 "C00681" = "1-Acyl-sn-glycerol 3-phosphate")
pca_out <-pca_biplot_with_table(filtered_list[["10"]],
                                pcRange = pcRange,
                                arrow_scale_param=3150,
                                ldgsForeground=c("C05357","C05358","C03680","C00681"),
                                ldgsAnnotations = annotations,
                                exp_flag = exp_flag,
                                save_pdf = save_pdf,
                                dataset_id = dataset_id)


###############################################################################################
# preparing all the required object for pca_colored by proximity biplot

source("~/deconvolve_github_persicomaria/FULL/codechuncks/src/2.R") # derive prox mat
# --- Proximity matrix ---
prox <- proximity_matrix(pca_out$prcomp, pcRange = pcRange)
head(prox)
range(prox)# -1 ,1
dim(prox)
##########


n <- nrow(prox)  # number of samples (rows)
p <- ncol(prox)  # number of features (columns)
cat(p,"\n")

# Heuristic 1: based on rows
n_row_clu <- max(2, round(sqrt(n / 2)))  # at least 2 clusters

# Heuristic 2: based on columns
n_col_clu <- max(2, round(sqrt(p)))      # at least 2 clusters

exp_flag="hm_on_prox_dstartdref"
source("~/deconvolve_github_persicomaria/FULL/codechuncks/src/3.R") # hm prox matrix
clu_out <- cluster_proximity_heatmap(prox,
                                     n_row_clu = n_row_clu,
                                     n_col_clu = n_col_clu,
                                     exp_flag = exp_flag,
                                     save_pdf = save_pdf,
                                     dataset_id = dataset_id)

##

##################################### sourcing src/new5.R #####################################
source("~/deconvolve_github_persicomaria/FULL/codechuncks/src/haveFunWithLoadingsAndProximity.v3.R")
annotations <- c("C05357" = "Oxidized azurin",
                 "C05358" = "Reduced azurin",
                 "C03680" = "4-Imidazolone-5-propanoate",
                 "C00681" = "1-Acyl-sn-glycerol 3-phosphate",
                 "C05981"= "Phosphatidylinositol-3,4,5-trisphosphate",
                 "C11554"= "1-Phosphatidyl-1D-myo-inositol 3,4-bisphosphate",
                 "C01194"= "1-Phosphatidyl-D-myo-inositol"
)
#
p_cluster <- pca_cluster_biplot(
  pca_out = pca_out,
  arrow_scale_param = 965,
  ldgsForeground = c("C05357","C05358","C03680","C00681","C05981","C11554","C01194"),
  ldgsAnnotations = annotations,#c(C00014 = "Important metabolite", C00018 = "Marker compound"),
  row_clusters = clu_out$row_clusters,
  pcRange = 1:2,
  exp_flag = "FeatPRMTscores",
  criterion = "quality",
  top_n = 10,
  show_chemNams = CHEMnamsKEGGCMPD  # named vector KEGG→chemical name
)


p_cluster <- pca_cluster_biplot(
  pca_out = pca_out,
  arrow_scale_param = 965,
  ldgsForeground = NULL,
  ldgsAnnotations = NULL,
  row_clusters = clu_out$row_clusters,
  pcRange = 1:2,
  exp_flag = "PRMTscoresTop10Ldgs",
  dataset_id = NULL,
  save_pdf = TRUE,
  criterion = "contrib",   # "magnitude", "contrib", or "quality"
  top_n = 10
)
source("~/deconvolve_github_persicomaria/FULL/codechuncks/src/haveFunWithLoadingsAndProximity.v4.R")

p_cluster <- pca_cluster_biplot(
  pca_out = pca_out,
  arrow_scale_param = 965,
  ldgsForeground = NULL,
  ldgsAnnotations = NULL,
  row_clusters = clu_out$row_clusters,
  pcRange = 1:2,
  exp_flag = "PRMTscoresTop10Ldgs",
  dataset_id = NULL,
  save_pdf = TRUE,
  criterion = "proximity",#"contrib",   # "magnitude", "contrib", or "quality"
  top_n = 10,
  show_chemNams = CHEMnamsKEGGCMPD
)


p_cluster <- pca_cluster_biplot(
  pca_out = pca_out,
  arrow_scale_param = 965,
  ldgsForeground = NULL,
  ldgsAnnotations = NULL,
  row_clusters = clu_out$row_clusters,
  pcRange = 1:2,
  exp_flag = "PRMTscoresTop10Ldgs",
  dataset_id = NULL,
  save_pdf = TRUE,
  criterion = "contrib",   # "magnitude", "contrib", or "quality"
  top_n = 10,
  show_chemNams = CHEMnamsKEGGCMPD
)



p_cluster <- pca_cluster_biplot(
  pca_out = pca_out,
  arrow_scale_param = 965,
  ldgsForeground = NULL,
  ldgsAnnotations = NULL,
  row_clusters = clu_out$row_clusters,
  pcRange = 1:2,
  exp_flag = "PRMTscoresTop10Ldgs",
  dataset_id = NULL,
  save_pdf = TRUE,
  criterion =  "magnitude", #"contrib", or "quality"
  top_n = 10,
  show_chemNams = CHEMnamsKEGGCMPD
)

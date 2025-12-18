#####----Build/Derive prerequisites and fundamental data structure------------------------------------ block 0 -----------------------------------


## ----derive_matrixOf_dVecs: dStart dRef---------------------------------------------------------------------------------------------------------------
# the single individual raw metagenomics data belong to Wirbel's cohorty study are integrated with our Sensing matrix (alias dictionary of metabolite scores
# Smat); this is our embedding strategy to derive an individual specific metabolic potential representative of the metabolic activity of
# its gut microbiome
# we named this part of the workflow the "pre deconvolution"
# requirements: 
# the new Smat,
# the source function in ./scripts/d0_Sept9-25deriveDvectors_WirbelCohort.R 
# also reordered.listOfDataFramesCRC because the aforementioined function loads reordered.listOfDataFramesH  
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
save(df, file="./DataRR/dVecsDF_dref_dstart.rda")

## ----pca_prmtScores_dVec_dStart_dRef---------------------------------------------------------------------------------------------------------------
# this part of the workflow wants to shows the usability of our embedding strategy in exploring feature space
# as metabolic potential of single individuals' gut microbiome; the original variables are the PRMT metabolite scores 
# whose proximity to samples-individual in PCA score plot is used to establish the importance of that metabolite to derive the 
# plotted principal components. 
# requirements: the matrix with metabolic profiles before the deconvolution, alias dVecsDF_dref_dstart
# this codechunk requires fine tuning of threshold for variance of vector of prmt scores
# description we started with 22 estimated metabolic profiles of patients and 32 metabolic profiles of healthy individuals.
# we first apply clustering to all individuals (healthy + diseased) using as input two different distance matrices; 
# for both distance matrices, their derivation is described in details in Math and Methods section 
# as results of clustering, we have identified mixed subgroups, containing both healthy and diseased individuals
# this reinforces our starting point hypothesis that CRC is an heterogeneous disease

load("./DataRR/dVecsDF_dref_dstart.rda")
#features are PRMT scores
# now you have the r object df in the R env

range(df)[2]/4# [1] 1365.145
range(df)[1]/4 #[1] -1002.289


source("~/deconvolve_github_persicomaria/FULL/codechuncks/src/filt_by_variance.R")

#View(df)

dvec_mat<-t(df)
dim(dvec_mat)
#[1]   54 4195

#View(dvec_mat)
# explore different thresholds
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

dim(filtered_list[["2500"]])
#[1]  54 173

#intersect(colnames(filtered_list[["10"]]),"C03680")
#colnames(filtered_list[["10"]])

#dim(filtered_list[["10"]])

dvec_mat<-filtered_list[["10"]]
#View(dvec_mat)
sel_metabs_by_thresOnVariance<-colnames(dvec_mat)
intersect(sel_metabs_by_thresOnVariance,"C03680")  # C03680 has been suggested by Eva (17-10-25?) as interesting metabolite to look at

source("~/deconvolve_github_persicomaria/FULL/codechuncks/src/1.R")
library(dplyr)
library(ggplot2)
library(ggrepel)
library(rlang)

pcRange<-1:2
#mat<-filtered_list[["10"]]
exp_flag<-"pca_on_dstartdref_biplot"
save_pdf=TRUE
dataset_id="prmtScores"
# --- PCA + biplot ---

pca_out <- pca_biplot(dvec_mat,
                      pcRange = pcRange,
                      exp_flag = exp_flag,
                      save_pdf = save_pdf,
                      dataset_id = dataset_id)
save(pca_out,file="./DataRR/pca_out_prmtScores_dVec_dStart_dRef.rda")

#intersect("C03680",pca_out$loadings[,1]) # C03680 has been suggested by Eva (17-10-25?) as interesting metabolite to look at

# comments:
#in the space of PCs (first and second components ), based on prmt metabolite scores features, there are no separate groups
#where the CRC individuals cluster together 
#and are separated from other clusters containing the healthy ones 
# we observe the same when using as features the proximities values.

## ----pca_proximity_dVec_dStart_dRef---------------------------------------------------------------------------------------------------------------
# comments:
#we introduce the concept of proximity in the space of PCs. 

load("./DataRR/pca_out_prmtScores_dVec_dStart_dRef.rda")

source("~/deconvolve_github_persicomaria/FULL/codechuncks/src/2.R") # derive prox mat
# --- Proximity matrix ---
prox <- proximity_matrix(pca_out$prcomp, pcRange = pcRange)
head(prox)
range(prox)# -1 ,1
intersect(colnames(prox),"C03680")  # C03680 has been suggested by Eva (17-10-25?) as interesting metabolite to look at
sort(prox[,"C03680"],decreasing = T)
#pat11       pat20       hea15        hea4       pat14       pat17        pat5       hea20       hea19        hea9       hea24 
#0.98731235  0.98622445  0.97987306  0.97259434  0.97171446  0.89474113  0.87951859  0.86127072  0.82391859  0.80592153  0.79755118 
#hea8        pat3        pat2       hea21       hea32       pat19       hea22        hea7       hea13        pat4       hea27 
#0.79538732  0.72301421  0.67474721  0.58167522  0.55559992  0.54983677  0.53962030  0.50871331  0.50593707  0.48701941  0.47709644 
#pat1       hea23       pat21        pat9        hea6       pat15        pat8       pat13       pat22       hea17       pat16 
#0.37433169  0.37328006  0.35991185  0.35825666  0.31823612  0.23495344  0.21902878  0.21063485  0.17085904 -0.05872316 -0.08744945 
#hea11       hea28       hea14       hea16       hea30       pat18       hea12       hea25       hea18        hea3        pat7 
#-0.13181887 -0.13613927 -0.16767180 -0.17476086 -0.18221743 -0.21326133 -0.23689398 -0.31767614 -0.32047314 -0.38018816 -0.40095487 
#pat10       hea10       hea26       hea29       hea31        pat6        hea2       pat12        hea1        hea5 
#-0.48638087 -0.49052328 -0.50377185 -0.55645659 -0.65718886 -0.67393258 -0.73155180 -0.85130904 -0.92288971 -0.93358174 

#prox_bin<-prox>0.65
#View(prox_bin+0)
#dim(prox_bin)
#[1]   54 2979
prox_bin<-prox>abs(0.85)#<-NaN
View(prox_bin+0)
dim(prox_bin)

sort(prox[,"C05358"],decreasing = T)
sort(prox[,"C05357"],decreasing = T)
sort(prox[,"C00681"],decreasing = T)
sort(prox[,"C00048"],decreasing = T)


# --- Heatmap + clustering ---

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

## ----pca_projectionInsteadOfProximity_dVec_dStart_dRef---------------------------------------------------------------------------------------------------------------
load("./DataRR/pca_out_prmtScores_dVec_dStart_dRef.rda")
library(ggplot2)
library(ggrepel)
library(dplyr)
library(tidyr)
reduced.loadings <- pca_out$loadings
reduced.scores <- pca_out$scores

# Add ID columns
reduced.loadings$Variable <- reduced.loadings$feature#rownames(reduced.loadings)
reduced.scores$Sample <- reduced.scores$indi#rownames(reduced.scores)

# --------------------------------------------------------
# 2) Use ALL variables
# --------------------------------------------------------

variables_of_interest <- reduced.loadings$feature#rownames(reduced.loadings)

reduced.loadings.sub <- reduced.loadings %>%
  filter(Variable %in% variables_of_interest)

# --------------------------------------------------------
# 3) Scale loadings for arrows
# --------------------------------------------------------

scale_factor <- 10

reduced.loadings.sub <- reduced.loadings.sub %>%
  mutate(
    PC1_scaled = PC1 * scale_factor,
    PC2_scaled = PC2 * scale_factor
  )
scores_proj <- reduced.scores %>%
  select(Sample, PC1, PC2) %>%
  rename(
    PC1_sample = PC1,
    PC2_sample = PC2
  )

loadings_proj <- reduced.loadings.sub %>%
  select(Variable, PC1, PC2) %>%
  rename(
    PC1_loading = PC1,
    PC2_loading = PC2
  )

# Normalize loading vectors
loadings_proj <- loadings_proj %>%
  mutate(
    length = sqrt(PC1_loading^2 + PC2_loading^2),
    PC1_unit = PC1_loading / length,
    PC2_unit = PC2_loading / length
  )

# --------------------------------------------------------
# 6) Cross join without name clash
# --------------------------------------------------------

projections <- expand_grid(
  scores_proj,
  loadings_proj
) %>%
  mutate(
    projection = PC1_sample * PC1_unit + PC2_sample * PC2_unit
  ) %>%
  select(Sample, Variable, projection)

# --------------------------------------------------------
# 7) Closest variable for each sample
# --------------------------------------------------------

closest_variable <- projections %>%
  group_by(Sample) %>%
  slice_max(projection) %>%
  ungroup()

print(closest_variable)
dim(closest_variable)# 65 3
closest_variable.df<-as.data.frame(closest_variable)
intersect(closest_variable.df[,2],c("C05357","C05358","C03680"))

knitr::kable(closest_variable)

## ----predErr_pairwise_dHat_collectorFunction---------------------------------------------------------------------------------------------------------------

##################################################### how to derive the PEM matrix ####################
files_toload<-dir("~/deconvolve_github_persicomaria/FULL/codechuncks/ReverseB_Smat_18Sept2025/", pattern="dcvltn_WvecRescaled")
files_toload_full<-dir("~/deconvolve_github_persicomaria/FULL/codechuncks/ReverseB_Smat_18Sept2025", pattern="dcvltn_WvecRescaled", full.names = T)
library(corrplot)
nams<-c(paste0("pat",1:22),paste0("hea",1:32))
pred_err_matrix<-matrix(NA, nrow=length(nams), ncol=length(nams))
colnames(pred_err_matrix)<-rownames(pred_err_matrix)<-nams
head(pred_err_matrix)

dHat.hea.df=list()
dHat.pat.df=list()
#i=7
for (i in 1:length(files_toload))
{
 #i=7
   tmp<-stringr::str_split_fixed(files_toload[i],"_|\\.",5)[,c(4:5)]
  load(files_toload_full[i])
  cat(paste0("processing ",tmp, "..."),"\n")
  tmp[2]<-strsplit(tmp[2],".",1)[[1]][1]
  pred_err_matrix[tmp[1],tmp[2]]<-result$predErr
  if(grepl("hea",tmp[1])){
    dHat.hea.df[[paste0(tmp[1],'_', tmp[2],sep="")]]<-result$dHat
  }else if(grepl("pat",tmp[1])){
    cat(paste0("maybe skipping? ",tmp[1], "..."),"\n");
    dHat.pat.df[[paste0(tmp[1],'_', tmp[2],sep="")]]<-result$dHat
    #next;
    }
  rm(result)
}
save(dHat.hea.df,file="dHat.hea.df.rda")
save(dHat.pat.df,file="dHat.pat.df.rda")
save(pred_err_matrix,file="pred_err_matrix.rda")

save(dHat.hea.df,file="./DataRR/dHat.hea.df.rda")
save(dHat.pat.df,file="./DataRR/dHat.pat.df.rda")
save(pred_err_matrix,file="./DataRR/pred_err_matrix.rda")

dHat.hea.mat<-do.call(cbind,dHat.hea.df)
dim(dHat.hea.mat)
colnames(dHat.hea.mat)

dHat.pat.mat<-do.call(cbind,dHat.pat.df)
colnames(dHat.pat.mat)
dim(dHat.pat.mat)

save(dHat.pat.mat,file="./DataRR/dHat.pat.mat.rda")
save(dHat.hea.mat,file="./DataRR/dHat.hea.mat.rda")

## ----pca_proximity_dVec_dStart_dRef_selected_dHat--------------------------------------------------------------------------------------------------------------

sel.cn<-paste0(names(closestB),'_',closestB,sep="")
dHat.sel.clPredErr<-dHat.hea.mat[,sel.cn]
dim(dHat.sel.clPredErr)
colnames(dHat.sel.clPredErr)<-paste0('e_',colnames(dHat.sel.clPredErr),sep="")


#hea1     pat17
#hea2      pat1
#hea3      pat9
#hea4      pat8
#hea5      pat9
#hea6      pat1
#hea7      pat6
#hea8     pat10
#hea9      pat1
#hea10    pat13
#hea11    pat18
#hea12    pat10
#hea13     pat1
#hea14     pat1
#hea15     pat9
#hea16    pat10
#hea17     pat1
#hea18     pat9
#hea19     pat1
#hea20     pat9
#hea21    pat11
#hea22    pat10
#hea23    pat11
#hea24     pat6
#hea25     pat1
#hea26     pat8
#hea27     pat6
#hea28     pat8
#hea29     pat8
#hea30    pat10
#hea31     pat8
#hea32     pat8
#closestAB<-data.frame(closestA, closestB)

#head(closestAB)

#closestA
#closestB
#closestB==closestA
#which(closestB!=closestA)
dim(dvec_mat)


dvec_mat_preFilt<-cbind(df,dHat.sel.clPredErr)
dim(dvec_mat_preFilt)
dvec_mat_preFilt_t<-t(dvec_mat_preFilt)
dim(dvec_mat_preFilt_t)
head(dvec_mat_preFilt_t)
#View(dvec_mat)
# explore different thresholds
thresholds <- c(100,200, 500,1000,1500,2000,2500)

filtered_list <- list()

for (thr in thresholds) {
  filtered_mat <- filter_modules_by_variance(dvec_mat_preFilt_t, threshold = thr)
  filtered_list[[as.character(thr)]] <- filtered_mat
  
  cat("Threshold:", thr, 
      "-> Dimensions:", dim(filtered_mat)[1], "x", dim(filtered_mat)[2], "\n")
}

dim(filtered_list[["2500"]])
#[1]  86 205#[1]  54 173
dvec2_mat<-filtered_list[["2500"]]


#dim(dvec_mat)

pcRange<-1:2
#mat<-filtered_list[["10"]]
exp_flag<-"pca_on_dstart_dref_dHat_biplot"
save_pdf=TRUE
dataset_id="prmtScores"
# --- PCA + biplot ---
pca_out <- pca_biplot(dvec2_mat,
                      pcRange = pcRange,
                      exp_flag = exp_flag,
                      save_pdf = save_pdf,
                      dataset_id = dataset_id)
save(pca_out,file="./DataRR/pca_out_prmtScores_dVec_dStart_dRef_dHat.rda")

prox <- proximity_matrix(pca_out$prcomp, pcRange = pcRange)
head(prox)

# --- Heatmap + clustering ---

n <- nrow(prox)  # number of samples (rows)
p <- ncol(prox)  # number of features (columns)
cat(p,"\n")

# Heuristic 1: based on rows
n_row_clu <- max(2, round(sqrt(n / 2)))  # at least 2 clusters

# Heuristic 2: based on columns
n_col_clu <- max(2, round(sqrt(p)))      # at least 2 clusters

exp_flag="hm_on_prox_dstart_dref_dhat"
source("~/deconvolve_github_persicomaria/FULL/codechuncks/src/3.R") # hm prox matrix
clu_out <- cluster_proximity_heatmap(prox,
                                     n_row_clu = n_row_clu,
                                     n_col_clu = n_col_clu,
                                     exp_flag = exp_flag,
                                     save_pdf = save_pdf,
                                     dataset_id = dataset_id)



## ----pca_projectionInsteadOfProximity_dVec_dStart_dRef_selected_dHat---------------------------------------------------------------------------------------------------------------
#load("./DataRR/pca_out_prmtScores_dVec_dStart_dRef.rda")
library(ggplot2)
library(ggrepel)
library(dplyr)
library(tidyr)
reduced.loadings <- pca_out$loadings
reduced.scores <- pca_out$scores

# Add ID columns
reduced.loadings$Variable <- reduced.loadings$feature#rownames(reduced.loadings)
reduced.scores$Sample <- reduced.scores$indi#rownames(reduced.scores)

# --------------------------------------------------------
# 2) Use ALL variables
# --------------------------------------------------------

variables_of_interest <- reduced.loadings$feature#rownames(reduced.loadings)

reduced.loadings.sub <- reduced.loadings %>%
  filter(Variable %in% variables_of_interest)

# --------------------------------------------------------
# 3) Scale loadings for arrows
# --------------------------------------------------------

scale_factor <- 10

reduced.loadings.sub <- reduced.loadings.sub %>%
  mutate(
    PC1_scaled = PC1 * scale_factor,
    PC2_scaled = PC2 * scale_factor
  )
scores_proj <- reduced.scores %>%
  select(Sample, PC1, PC2) %>%
  rename(
    PC1_sample = PC1,
    PC2_sample = PC2
  )

loadings_proj <- reduced.loadings.sub %>%
  select(Variable, PC1, PC2) %>%
  rename(
    PC1_loading = PC1,
    PC2_loading = PC2
  )

# Normalize loading vectors
loadings_proj <- loadings_proj %>%
  mutate(
    length = sqrt(PC1_loading^2 + PC2_loading^2),
    PC1_unit = PC1_loading / length,
    PC2_unit = PC2_loading / length
  )

# --------------------------------------------------------
# 6) Cross join without name clash
# --------------------------------------------------------

projections <- expand_grid(
  scores_proj,
  loadings_proj
) %>%
  mutate(
    projection = PC1_sample * PC1_unit + PC2_sample * PC2_unit
  ) %>%
  select(Sample, Variable, projection)

# --------------------------------------------------------
# 7) Closest variable for each sample
# --------------------------------------------------------

closest_variable <- projections %>%
  group_by(Sample) %>%
  slice_max(projection) %>%
  ungroup()

print(closest_variable)
#View(closest_variable)

grep("5357",closest_variable$Variable)

knitr::kable(closest_variable)


# --- Summarize clusters ---
source("~/deconvolve_github_persicomaria/FULL/codechuncks/src/4.R")

topModSort=21
load("DataRR/CHEMnamsKEGGCMPDwithGlycansWithInv.rda")
kegg_info_df<-data.frame(keggCmpsIds=names(CHEMnamsKEGGCMPD),chemNams=as.vector(CHEMnamsKEGGCMPD))
#colnames(keggModuleDataListOf3Slots[[2]])
#colnames(keggModuleDataListOf3Slots[[2]])[1]<-"module"
#kegg_info_df<-keggModuleDataListOf3Slots[[2]]
colnames(kegg_info_df)[1]<-"module"
head(kegg_info_df)
head(prox)
cluster_summary <- summarize_clusters(prox,
                                      clu_out$row_clusters,
                                      topModSort = topModSort,
                                      kegg_info_df = kegg_info_df)


#@@@@@@@@@@@@@@@@@@ this must be tested @@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@
# Step 5: PCA colored by proximity-based clusters
source("~/deconvolve_github_persicomaria/FULL/codechuncks/src/5.R")

p_cluster <- pca_cluster_biplot(pca_out = pca_out, row_clusters = clu_out$row_clusters,
                                pcRange = 1:2, exp_flag = "map_to_module", dataset_id = 1)

# Step 6: Final table
source("~/deconvolve_github_persicomaria/FULL/codechuncks/src/6.R")
outdir="."
final_table <- generate_final_table(scores = pca_out$scores,
                                    row_clusters = clu_out$row_clusters,
                                    cluster_summary = cluster_summary,
                                    outdir=".")

head(final_table)
## ----pairwise_pred_err_as_bipartite_network--------------------------------------------------------------------------------------------------------------- 

load("pred_err_matrix.rda")

### chunck_loadPEM_deriveNetwork

# we did pairwise but maybe it is not the most clever way....it depends from the size of the cohort study...
load("~/deconvolve_github_persicomaria/FULL/codechuncks/ReverseB_Smat_18Sept2025/pred_err_matrix_RevB_Smat_18Sept2025notRescaled.rda")
dim(pred_err_matrix)

pred_err_matrix_revB<-pred_err_matrix
# given that I am in scenario reverse B, this is the portion of the matrix I am interested in
PEMB<-pred_err_matrix_revB[paste0("hea",c(1:32)),paste0("pat",c(1:22))]
dim(PEMB)
View(PEMB)

hist(as.vector(PEMB))

#closestA<-apply(PEMA,1,function(x) names(sort(x))[1])
closestB<-apply(PEMB,1,function(x) names(sort(x))[1])
closestB.df<-data.frame( closestB)

library(network)
library(sna)
library(ggnet)
library(scales)
#install.packages("network")
#install.packages("sna")
#install.packages("scales")
#install.packages("GGally")

#devtools::install_github("briatte/ggnet")

# here I am focused on the closest 
pair_indices<-closestB
seq_along(pair_indices)

pair_indices[7]

groupX_index<-1:32
groupY_index<-(1:22)+32

plot_bipartite_pairs <- function(df, groupX_index, groupY_index, pair_indices) {
  healthy_names <- colnames(df)[groupX_index]
  patient_names <- colnames(df)[groupY_index]
  
  mat <- matrix(0, nrow = length(healthy_names), ncol = length(patient_names),
                dimnames = list(healthy_names, patient_names))
  
  for (i in seq_along(pair_indices)) { #
    j <- pair_indices[i]
    cat(pair_indices[i],"\n")
    mat[names(pair_indices[i]),as.character(pair_indices[i])] <- PEMB[names(pair_indices[i]),as.character(pair_indices[i])]#1
  }
  
  bip <- network(mat,
                 matrix.type = "bipartite",
                 ignore.eval = FALSE,
                 names.eval = "weights")
  
  ggnet2(bip,
         label = TRUE,
         color = "bipartite",
         size = 4,
         label.size = 3,
         shape = "bipartite",
         edge.color = "gray50")
}

#groupX_index = 1:32
#groupY_index = 33:54



pdf("result_pairingByCentroids_asBipartiteGraph.pdf", width = 8, height = 6)
plot_bipartite_pairs(df, groupX_index, groupY_index,pair_indices )
#result_pairingByCentroids$pair_indices
dev.off()


# pairing_indices: indices like 54, 47, 39
# groupY_index: e.g., 33:54

# Find the relative index within the patient group
relative_indices <- match(result_pairingByCentroids$pair_indices, groupY_index)
#shuffled(alias first argument for match function)=reference(second argument for match function)[matchOutput]
# Then label accordingly

pair_vector <- paste("pat", relative_indices, sep = "")
names(pair_vector) <- colnames(df)[groupX_index]

## ----Individual specific trajectory------------------------------------ block I -----------------------------------


## ----pca_proximity_dVec_dStart_dRef_dHatHea27_pairedPat3andPat6---------------------------------------------------------------------------------------------------------------

## ----pca_proximity_dVec_compareClusters_knn---------------------------------------------------------------------------------------------------------------

## ----lasagnaplot---------------------------------------------------------------------------------------------------------------
sessionInfo()

## ----lollipop----------------------------------------------------------------------------------------------------------------
# requirements
# PEM closest
# PEM farest
# dVec collector script

library(ggplot2)

### lollipop graph for metabolites
complexDatM<-list()
for (i in 1:32)
{
  heaString=paste0("hea",i)
  
  allmet_rebal<-union(
    union(names(deconvolveResultScenario1_Rebal[[heaString]]$dstart),names(deconvolveResultScenario1_Rebal[[heaString]]$dHat_rebalORInt)),
    names(deconvolveResultScenario1_Rebal[[heaString]]$dref))
  allmet_int<-union(
    union(names(deconvolveResultScenario2_Intervention_extendedsset21[[heaString]]$dstart),
          names(deconvolveResultScenario2_Intervention_extendedsset21[[heaString]]$dHat_rebalORInt)),
    names(deconvolveResultScenario2_Intervention_extendedsset21[[heaString]]$dref))
  allmet<-union(allmet_int, allmet_rebal)

}
## ----FocusOnXTRS_hm_indi_metabsPRMTshifts------------------------------------ block IV A-----------------------------------
# this is a cohort level analysis; based on algorithmic choices operated on extras set of bacteria, build a matrix 
#rows-> indi col-> metabsPRMTShifts 
# to derive such values, derive the diff bw SW_start and SW_ref (required data structure: proc_res_SWmats)
## ----FocusOnXTRS_hm_indi_keggModMapPRMTshifts------------------------------------ block IV B----------------------------------------------------------------------
# this is a cohort level analysis; based on algorithmic choices operated on extras set of bacteria, build a matrix 
#rows-> keggModulesMappedPRMTShifts  col-> individual paired with patient prototype
# variant: rows-> keggModules_metabolite PRMTShifts (dstart_dhat or the other possible shifts)
# col-> individual paired with patient prototype
# this matrix will be input for an heatmap where the values are
# prmt scores shifts mapped at the level of kegg modules (or metabolite belonging to module X)
# to derive such values, derive the diff bw SW_start and SW_ref
# original script:exploreXTRSselCohortLevel.v8.R
#-rw-rw-r-- 1 maria maria 18768 Jul 17 21:05 ./exploreXTRSselCohortLevel.v8.R
# original pdf : hm_wSmatStart_minus_wSmatHat_ss_KeggModules_Xtrs33.pdf
# laptop: ./PairwiseWirbellCohortDeconvolution/hm_PRMTscoreswSmatStartXtrs33_minus_PRMTscoreswSmatHatXtrs33_KEGGModules_groupBy.pdf
#./PairwiseWirbellCohortDeconvolution/hm_PRMTscoreswSmatStartXtrs33_minus_PRMTscoreswSmatHatXtrs33_metabs2KEGGModules.pdf
# todos : reducing the size of input matrix by restricting the analysis only to metabolites as main drivers of the change

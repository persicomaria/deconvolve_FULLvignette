## ----setup, include=FALSE-----------------------------------------------------
knitr::opts_chunk$set(message = FALSE, warning = FALSE, fig.width = 7, fig.height = 5)
knitr::opts_knit$set(root.dir = "~/deconvolve_github_persicomaria/FULL/codechuncks/")
knitr::opts_chunk$set(cache=TRUE, autodep = TRUE)

library(dplyr);
#install.packages("pheatmap")
#install.packages("ComplexHeatmap")
library(tidyr);
library(ggplot2);
library(pheatmap);
library(readr);
library(tibble);
library(stringr)
setwd("~/deconvolve_github_persicomaria/FULL/codechuncks/")
#source("./src/gap_pipeline.R")


## ----loadInputDataWirbelCohortExample-----------------------------------------


load("./Data/reordered.listOfDataFramesBoth.rda")
#load("./DataRR/S_reverseDnodupl.rda")
load("~/deconvolve_github_persicomaria/SMATpipeline/newSMATfromNewEMMmatrixJulyAugust2025/DataRR/newSmatrix2025nodupl.rda") # July 28
load("./DataRR/Smat23.rda")
load("./DataRR/newNAMSnewNAMSinv.rda")

Smat<-SMAT2025nodupl
dim(Smat)





## ----session------------------------------------------------------------------

knitr::opts_chunk$set(cache=TRUE, autodep = TRUE)
source("./scripts/d0_deriveDvectors_WirbelCohort.R")


## ----d1a_pairing,echo=TRUE,include=TRUE,warning=FALSE, message=FALSE, results='asis',cache=TRUE----
knitr::opts_chunk$set(cache=TRUE, autodep = TRUE)
source("./scripts/d1a_pairing_allOrderedPairs.R")


## ----d1b_pairing,echo=TRUE,include=TRUE,warning=FALSE, message=FALSE, results='asis',cache=TRUE----
knitr::opts_chunk$set(cache=TRUE, autodep = TRUE)
source("./scripts/d1b_pairing_centroidsBased.R")
#@<<<-
str(result)

# Cluster assignments of patients
print(result$cluster_labels)
print(result$pair_indices)
print(names(result$pair_indices))
print(as.vector(result$pair_indices))
dim(result$centroids)
head(result$centroids[1:5,1:16])


## ----visual_centroids_pairing,echo=TRUE,include=TRUE,warning=FALSE, message=FALSE, results='asis',figure=T,fig.align="center", fig.cap=c("pca of dVec, health individuals paired with centroid representative of CRC individuals"),fig.width=16,fig.height=26,cache=TRUE----
#knitr::opts_chunk$set(cache=TRUE, autodep = TRUE)
source("./scripts/d1d_visual_pairing_centroidsBased.R")

#pdf(my2SeptTest.pdf)
#plot(toplot)
#dev.off()

#@<<<-

load("./DataRR/keggModuleData.rda")

#install.packages("hash")
library(factoextra)
library("FactoMineR")

dim(result$centroids)
result$pair_indices

groupX_index<-1:32
groupY_index<-33:54

relative_indices <- match(result$pair_indices, groupY_index)
pair_vector <- paste("pat", relative_indices, sep = "")
names(pair_vector) <- colnames(df)[groupX_index]

library(hash)
gap_dRef_dStart_matrix_fromSmat28July2025<-matrix(NA, nrow=length(names(pair_vector)), ncol=length(names(keggModuleDataListOf3Slots[[1]])),
                                                  dimnames = list(names(pair_vector),
                                                                  names(keggModuleDataListOf3Slots[[1]]))
                                                  )
rownames(gap_dRef_dStart_matrix_fromSmat28July2025)<-names(pair_vector)

colnames(gap_dRef_dStart_matrix_fromSmat28July2025)<-names(keggModuleDataListOf3Slots[[1]])

head(gap_dRef_dStart_matrix_fromSmat28July2025)
#View(gap_dRef_dStart_matrix_fromSmat2023)

#files_toload_full_ss <-files_toload_full[grep("dcvltn" ,files_toload_full)]

for (i in names(pair_vector))#
{
  dStart.tmp<-df[,i]
  target=as.character(pair_vector[i])
  clusterID=as.character(result$cluster_labels[target])
  dRef.tmp<-result$centroids[clusterID,]
  dVec2KEGGmod<-hash()
  for(j in names(keggModuleDataListOf3Slots[[1]])){
    #j=7
    cmpds.sel<-keggModuleDataListOf3Slots[[1]][[j]]
    incommoncpd.ref=intersect(cmpds.sel, names(dRef.tmp))
    incommoncpd.start=intersect(cmpds.sel, names(dStart.tmp))
    cat("how many cmpds in common start community and in module ",j,"? ",length(incommoncpd.start),"\n")
    cat("how many cmpds in common ref community and in module ",j,"? ",length(incommoncpd.ref),"\n")
    union.common=union(incommoncpd.ref,incommoncpd.start)
    
    #gap_dref_dstart_norm2<-norm(as.matrix(result$dRef[union.common,] - result$dStart[union.common]),"F")
    
    #cat(gap_dref_dstart_norm2,"\n")
    #dVec2KEGGmod[[i]] <- sum(dStart.tmp[union.common])
    #dVec2KEGGmod[[target]]<- sum(dRef.tmp[union.common])
    
    gap_dref_dstart_algebricSum<- sum(dRef.tmp[union.common])- sum(dStart.tmp[union.common])
    gap_dRef_dStart_matrix_fromSmat28July2025[i,j] <- gap_dref_dstart_algebricSum #dVec2KEGGmod[[i]]
    #gap_dRef_dStart_matrix_SmatRelease20July2025[target,j]<-dVec2KEGGmod[[full.key.2]]
    #listOfH[[heaString]][[key]][["hNegmoreNeg"]]<-hNegmoreNeg[[key]]
    
  }
  
  
  
  
}


#View(gap_dRef_dStart_matrix_fromSmat28July2025)
gap_mat<-gap_dRef_dStart_matrix_fromSmat28July2025


suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(pheatmap)
  library(readr)
  library(tibble)
  library(stringr)
  library(stats)
})
######### approx biclustering
# Suppose you already loaded your matrix
# gap_mat <- load_gap_matrix("gap_matrix.csv", rownames_col = 1)
source("./src/approx_biclustering.R")
res <- approx_biclustering(gap_mat, n_row_clusters = 5, n_col_clusters = 5, file_prefix = "gap_approx")

# Inspect row cluster assignments (individuals → cluster)
head(res$row_clusters)

# Inspect col cluster assignments (modules → cluster)
head(res$col_clusters)

### with complexHM included
#install.packages("ComplexHeatmap")
#library(devtools)
#install_github("jokergoo/ComplexHeatmap")
library(ComplexHeatmap)
source("./src/approx_biclustering_csvExport_HM.R")
# Load your matrix
# gap_mat <- load_gap_matrix("gap_matrix.csv", rownames_col = 1)

res <- approx_biclustering(
  gap_mat, 
  n_row_clusters = 5, 
  n_col_clusters = 5,
  file_prefix = "gap_approx",
  plot_heatmap = TRUE
)

# Row and column cluster memberships
head(res$row_clusters)  # individuals → cluster ID
head(res$col_clusters)  # modules → cluster ID

######## stratification of healthy indi in cohort based on gap matrix


source("~/deconvolve_github_persicomaria/FULL/codechuncks/src/pca_on_gaps.R")
pca_res <- pca_on_gaps(gap_mat, top_modules = 50)
scores <- as.data.frame(pca_res$prcomp$x) %>%
  tibble::rownames_to_column("pair")

scores$cluster <- factor(res$row_clusters[ scores$pair ])

p<-ggplot(scores, aes(PC1, PC2, color = cluster)) +
  geom_point(size = 3) +
  theme_minimal() +
  labs(title = "PCA of gap profiles, colored by approx row clusters")



plot(p)
#dev.off()
############# stratification with loadings kegg modules 
source("~/deconvolve_github_persicomaria/FULL/codechuncks/src/pca_on_gaps_biplot.R")
pca_res <- pca_on_gaps(gap_mat, top_modules = 50)

# Individuals (scores)
scores <- pca_res$scores
# Modules (loadings, scaled for plotting)
loadings <- pca_res$loadings
loadings$PC1 <- loadings$PC1 * 10   # scale arrows to be visible
loadings$PC2 <- loadings$PC2 * 10

library(ggrepel)

ggplot() +
  geom_point(data = scores, aes(x = PC1, y = PC2), color = "steelblue", alpha = 0.7) +
  geom_segment(data = loadings, aes(x = 0, y = 0, xend = PC1, yend = PC2),
               arrow = arrow(length = unit(0.2, "cm")), color = "darkred") +
  geom_text_repel(data = loadings, aes(x = PC1, y = PC2, label = kegg_module),
                  color = "darkred", size = 3) +
  theme_minimal() +
  labs(title = "PCA biplot: individuals (points) and KEGG modules (arrows)")

mat<-pca_res$proximity
n_row_clusters<-5
n_col_clusters<-12
# --- Row clustering
d_rows <- dist(mat, method = "euclidean")
hc_rows <- hclust(d_rows, method = "ward.D2")
row_clusters <- cutree(hc_rows, k = n_row_clusters)

# --- Column clustering
d_cols <- dist(t(mat), method = "euclidean")
hc_cols <- hclust(d_cols, method = "ward.D2")
col_clusters <- cutree(hc_cols, k = n_col_clusters)
library(ComplexHeatmap)
  row_anno <- rowAnnotation(Cluster = factor(row_clusters))
  col_anno <- HeatmapAnnotation(Cluster = factor(col_clusters))
  
  ht <- Heatmap(mat,
                cluster_rows = hc_rows,
                cluster_columns = hc_cols,
                top_annotation = col_anno,
                left_annotation = row_anno,
                show_row_names = FALSE,
                show_column_names = FALSE,
                name = "gap")
  draw(ht)

############# histogram 
hist_plot <- plot_gap_hist(gap_mat)

# Clustering
hc_res <- cluster_rows_hclust(gap_mat, k = hclust_k, top_modules = pca_top_modules)
km_res <- kmeans_rows(gap_mat, k = kmeans_k, top_modules = pca_top_modules)


#library(pheatmap )
  # Plots (returned as ggplot objects or pheatmap grob)

#  hm <- plot_top_heatmap(gap_mat, top_modules = top_modules_for_heatmap, top_pairs = top_pairs_for_heatmap, scale_rows = TRUE, clustering = TRUE)

#plot(hm) 

#source("~/deconvolve_github_persicomaria/FULL/codechuncks/allRcode/gap_pipeline.modified29Aug2025Ore1442.R")
#source("~/deconvolve_github_persicomaria/FULL/codechuncks/src/gap_pipeline.135.R")
#res <- run_full_analysis(
 # gap_mat,
  #top_modules_for_heatmap = 30,
  #top_pairs_for_heatmap   = 50,
  #pca_top_modules         = 50,
  #hclust_k                = 3,
  #kmeans_k                = 3,
  #threshold               = NULL,   # e.g. set to 0.5 to mask small gaps
  #threshold_direction     = "abs"   # "abs", "pos", or "neg"
#)

source("./scripts/d0_deriveDvectors_WirbelCohort.R")
u.pair_vector<-colnames(df)#c(names(pair_vector),unique(as.vector(pair_vector)))

PRMTsumKeggModuleRestricted_matrix_fromSmat28July2025<-matrix(NA, nrow=length(u.pair_vector), ncol=length(names(keggModuleDataListOf3Slots[[1]])),
                                                              dimnames = list(u.pair_vector,
                                                                              names(keggModuleDataListOf3Slots[[1]]))
)
rownames(PRMTsumKeggModuleRestricted_matrix_fromSmat28July2025)<-u.pair_vector

colnames(PRMTsumKeggModuleRestricted_matrix_fromSmat28July2025)<-names(keggModuleDataListOf3Slots[[1]])


for (i in u.pair_vector){
  if(length(grep(i,names(pair_vector))) != 0){
    dStart.tmp<-df[,i]
    for(j in names(keggModuleDataListOf3Slots[[1]])){
      #j=7
      cmpds.sel<-keggModuleDataListOf3Slots[[1]][[j]]
      #incommoncpd.ref=intersect(cmpds.sel, names(dRef.tmp))
      incommoncpd.start=intersect(cmpds.sel, names(dStart.tmp))
      #cat("how many cmpds in common start community and in module ",j,"? ",length(incommoncpd.start),"\n")
      #cat("how many cmpds in common ref community and in module ",j,"? ",length(incommoncpd.ref),"\n")
      #union.common=union(incommoncpd.ref,incommoncpd.start)
      
      #gap_dref_dstart_norm2<-norm(as.matrix(result$dRef[union.common,] - result$dStart[union.common]),"F")
      
      #cat(gap_dref_dstart_norm2,"\n")
      #dVec2KEGGmod[[i]] <- sum(dStart.tmp[union.common])
      #dVec2KEGGmod[[target]]<- sum(dRef.tmp[union.common])
      
      #gap_dref_dstart_algebricSum<- sum(dRef.tmp[union.common])- sum(dStart.tmp[union.common])
      #gap_dRef_dStart_matrix_fromSmat28July2025[i,j] <- gap_dref_dstart_algebricSum #dVec2KEGGmod[[i]]
      PRMTsumKeggModuleRestricted_matrix_fromSmat28July2025[i,j]<-sum(dStart.tmp[incommoncpd.start]) #dVec2KEGGmod[[full.key.2]]
        #listOfH[[heaString]][[key]][["hNegmoreNeg"]]<-hNegmoreNeg[[key]]
        
    }
    
  }else if(length(grep(i,as.vector(pair_vector))) != 0){
    dRef.tmp<-df[,i]
    for(j in names(keggModuleDataListOf3Slots[[1]])){
      #j=7
      cmpds.sel<-keggModuleDataListOf3Slots[[1]][[j]]
      incommoncpd.ref=intersect(cmpds.sel, names(dRef.tmp))
      #incommoncpd.start=intersect(cmpds.sel, names(dStart.tmp))
      #cat("how many cmpds in common start community and in module ",j,"? ",length(incommoncpd.start),"\n")
      #cat("how many cmpds in common ref community and in module ",j,"? ",length(incommoncpd.ref),"\n")
      #union.common=union(incommoncpd.ref,incommoncpd.start)
      
      #gap_dref_dstart_norm2<-norm(as.matrix(result$dRef[union.common,] - result$dStart[union.common]),"F")
      
      #cat(gap_dref_dstart_norm2,"\n")
      #dVec2KEGGmod[[i]] <- sum(dStart.tmp[union.common])
      #dVec2KEGGmod[[target]]<- sum(dRef.tmp[union.common])
      
      #gap_dref_dstart_algebricSum<- sum(dRef.tmp[union.common])- sum(dStart.tmp[union.common])
      #gap_dRef_dStart_matrix_fromSmat28July2025[i,j] <- gap_dref_dstart_algebricSum #dVec2KEGGmod[[i]]
      PRMTsumKeggModuleRestricted_matrix_fromSmat28July2025[i,j]<-sum(dRef.tmp[incommoncpd.ref]) 
  }
  
  #target=as.character(pair_vector[i])
  #clusterID=as.character(result$cluster_labels[target])
  #dRef.tmp<-result$centroids[clusterID,]
  #dVec2KEGGmod<-hash()
}
}
View(PRMTsumKeggModuleRestricted_matrix_fromSmat28July2025)

## ----session3-----------------------------------------------------------------
sessionInfo()


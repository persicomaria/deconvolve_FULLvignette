

setwd("~/deconvolve_github_persicomaria/SMATpipeline/newSMATfromNewEMMmatrixJulyAugust2025/")
load("./DataRR/kosbyspe_25816_331.rda")
load("./DataRR/ko_cmpd_matrix_with_pathways.rdata")#load("./DataRR/newEMM.rda")
dim(ko_cmpd_matrix)
#20-8-2025  [1] 5698 5357 [1] 28 July 2025 7934 7136
ko_cmpd_matrix[1:5,1:5]
max(ko_cmpd_matrix)
#20-8-2025-> 97

kosbyspe[1:5,1:5]

shared_kos <- intersect(rownames(kosbyspe), rownames(ko_cmpd_matrix))
length(shared_kos)

reduced_kosBYspe <- kosbyspe[shared_kos,]
dim(reduced_kosBYspe)
#


reduced_EMM.mat <- ko_cmpd_matrix[shared_kos,]
dim(reduced_EMM.mat)
#

reduced_EMM.mat[1:5,1:5]

# based on inspecting old xls file generated in some Eva's script where 3 EMM matrices have been compared based on colsSums 
highCurrencyMetabolites<-c("C00001" ,"C00002" ,"C00008" ,"C00080" ,"C00009" ,"C00007" ,"C00013" ,"C00003" ,"C00004" ,"C00005" ,"C00006" ,"C00011" ,"C00010" ,"C00017" ,"C00562" ,"C00020" ,"C03024" ,"C03161" ,"C00585" ,"C01167" ,"C00615" ,"C00028" ,"C00030" ,"C00015" ,"C00044" ,"C00282" ,"C00035")

idx2del=which(colnames(ko_cmpd_matrix) %in% highCurrencyMetabolites)

reduced_EMM.mat2 <- ko_cmpd_matrix[shared_kos,-idx2del]
dim(reduced_EMM.mat2)
# [1] 5477 5330
reduced_EMM.mat2[1:5,1:5]


reduced_kosBYspe[1:5,1:5]
max(reduced_kosBYspe)
#[1] 940
normalized=(reduced_kosBYspe >=1)+0
normalized[1:5,1:5]
max(normalized)
# 1


###########################################################################################################################
####################################### Get the S matrix by matrix mult ####################################################
###########################################################################################################################
#S.matrix <- as.matrix(reduced_EMM.mat) %*% as.matrix(reduced_kosBYspe)
S.matrix.20Aug2025 <- as.matrix(t(reduced_EMM.mat))  %*%  as.matrix(normalized)# reduced_kosBYspe
dim(S.matrix.20Aug2025)
# [1] 5357  331
save(S.matrix.20Aug2025,file="./DataRR/new_Smatrix_20August2025.rda")

length(which(rowSums(S.matrix.20Aug2025) != 0))
length(which(colSums(S.matrix.20Aug2025) != 0))
Smatrix.cleaned.20Aug2025 <- S.matrix.20Aug2025[rowSums(S.matrix.20Aug2025) != 0, colSums(S.matrix.20Aug2025) != 0]
cat("dim cleaned Smat", dim(Smatrix.cleaned.20Aug2025), "\n")
#dim cleaned Smat ->3320 328 for version of Wed 20-8-25... #for release of 28-7-25 dim were S matrix cleaned ->2757 327
save(Smatrix.cleaned.20Aug2025,file="./DataRR/new_Smatrix.cleaned.20Aug2025.rda")
Smatrix.cleaned.20Aug2025[1:5,1:5]
max(Smatrix.cleaned.20Aug2025)
min(Smatrix.cleaned.20Aug2025)

which(duplicated(colnames(Smatrix.cleaned.20Aug2025)))
colnames(Smatrix.cleaned.20Aug2025)[which(duplicated(colnames(Smatrix.cleaned.20Aug2025)))]

which(colnames(Smatrix.cleaned.20Aug2025) %in% colnames(Smatrix.cleaned.20Aug2025)[which(duplicated(colnames(Smatrix.cleaned.20Aug2025)))] )
#  [1]  26  92 135 139 140 187 201 307 310 317 322 323 326 327

# del only the first 7 ,keep the newest
del<-which(colnames(Smatrix.cleaned.20Aug2025) %in% colnames(Smatrix.cleaned.20Aug2025)[which(duplicated(colnames(Smatrix.cleaned.20Aug2025)))] )[1:7]
SMATwed20August2025nodupl<-Smatrix.cleaned.20Aug2025[,-del]
dim(SMATwed20August2025nodupl)
dim(Smatrix.cleaned.20Aug2025) 
save(SMATwed20August2025nodupl,file="./DataRR/new_Smatrix.cleaned.20Aug2025noDupl.rda")
length(which(rowSums(reduced_EMM.mat) != 0)) #[1] 5228 #2390
reduced_EMM.mat.20Aug2025<-reduced_EMM.mat
save(reduced_EMM.mat,file="./DataRR/reduced_EMM.mat.20Aug2025.rda")


zero_sd_cols <- which(apply(Smatrix.cleaned.20Aug2025, 2, function(x) sd(x, na.rm = TRUE) == 0))
if(zero_sd_cols != 0){cor1 <- cor(Smatrix.cleaned.20Aug2025[,-zero_sd_cols], use = "pairwise.complete.obs")}
#cor2 <- cor(mat2_common[,-zero_sd_cols], use = "pairwise.complete.obs")
cor1=cor(Smatrix.cleaned.20Aug2025, use = "pairwise.complete.obs")

min(cor1)#[1] -0.00286568
max(cor1)

#install.packages("Cairo")
#install.packages("Cairo", type = "source")
#install.packages("ragg")    # a modern alternative for high-quality graphics

#install.packages("devtools")
#library(devtools)
#if (!requireNamespace("BiocManager", quietly=TRUE))
#  install.packages("BiocManager")
#BiocManager::install("ComplexHeatmap")
library("circlize")
library("ComplexHeatmap")

heat_col_fun <- colorRamp2(c(-1,-0.5,-0.25, 0,0.25, 0.5,1), c("blue","turquoise","palegreen" ,"white","orange","magenta", "brown"))

ht1 <- Heatmap(cor1,
               name = "Pipeline 1",
               col = heat_col_fun,
               cluster_rows = FALSE,
               cluster_columns = FALSE,
               show_row_dend = FALSE,
               show_column_dend = FALSE,
               row_names_gp = gpar(fontsize = 1.1),
               column_names_gp = gpar(fontsize = 1.1),
               row_names_rot = 0,
               column_names_rot = 45,
               heatmap_legend_param = list(title = "Pearson R"))
# --- STEP 6: Save side-by-side heatmaps ---
pdf("corr_heatmap_Smat20Aug2025.pdf", width = 64, height = 47)
draw(ht1,heatmap_legend_side = "right",
     heatmap_legend_size =   title_gp = gpar(fontsize = 14, fontface = "bold"),
       #labels_gp = gpar(fontsize = 12)  
     )
dev.off()

#```{r cars}
#summary(cars2)
#```



#```{r cars}
#summary(cars1)
#```



#```{r cars}
#summary(cars6)
#```

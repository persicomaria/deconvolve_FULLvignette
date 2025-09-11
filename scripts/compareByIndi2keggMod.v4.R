### this script is aimed at comparing how the d vectors of type start/ ref (pre-deconvolution) differ 
# based on which input matrix is used for encoding (SmatRelease2023 versus Smat5Sept2025)

setwd("~/deconvolve_github_persicomaria/FULL/codechuncks/")

library(factoextra)
library("FactoMineR")

library(dplyr)
library(tidyr)


load("./DataRR/keggModuleData.rda")

load("./DataRR/newNAMSnewNAMSinv.rda")

# Derive D vectors of type "start" and "ref" (pre-deconvolution)

load("./DataRR/S_reverseDnodupl.rda")
dim(S_reverseDnodupl)
#[1] 3578  317

Smat<-S_reverseDnodupl

# this script requires having Smat in the R environment
#moreover it requires access to folder DataRR , see load("./DataRR/reordered.listOfDataFramesBoth.rda")
source("./scripts/d0_deriveDvectors_WirbelCohort.R")

dim(WvectorsCollectorDF_rescaled)
dim(d.vec.ref_start_WvecRescaled)

#> dim(WvectorsCollectorDF_rescaled)
#[1] 327  54
#> dim(d.vec.ref_start_WvecRescaled)
#[1] 3578   54

d.vec.ref_start_WvecRescaled_fromSmat2023<-d.vec.ref_start_WvecRescaled
df_fromSmat2023<-d.vec.ref_start_WvecRescaled_fromSmat2023

head(colnames(df_fromSmat2023))
tail(colnames(df_fromSmat2023))

groupX_index<-1:32
groupY_index<-33:54

hea.indi <- colnames(df_fromSmat2023)[groupX_index]#
pat.indi <- colnames(df_fromSmat2023)[groupY_index]

u.indi_vector<-colnames(df_fromSmat2023)#c(hea.indi,unique(pat.indi))

PRMTsumKeggModuleRestricted_matrix_fromSmatRelease2023<-matrix(NA, nrow=length(u.indi_vector), 
                                                               ncol=length(names(keggModuleDataListOf3Slots[[1]])),
                                                               dimnames = list(u.indi_vector,
                                                                               names(keggModuleDataListOf3Slots[[1]]))
                                                               )
rownames(PRMTsumKeggModuleRestricted_matrix_fromSmatRelease2023)<-u.indi_vector

colnames(PRMTsumKeggModuleRestricted_matrix_fromSmatRelease2023)<-names(keggModuleDataListOf3Slots[[1]])

for (i in u.indi_vector){
  if(length(grep(i,hea.indi)) != 0){
    dStart.tmp<-df_fromSmat2023[,i]
    for(j in names(keggModuleDataListOf3Slots[[1]])){
      
      cmpds.sel<-keggModuleDataListOf3Slots[[1]][[j]]
      
      incommoncpd.start=intersect(cmpds.sel, names(dStart.tmp))
      
      PRMTsumKeggModuleRestricted_matrix_fromSmatRelease2023[i,j]<-sum(dStart.tmp[incommoncpd.start]) 
      
    }
    
  }else if(length(grep(i,pat.indi)) != 0){
    dRef.tmp<-df_fromSmat2023[,i]
    for(j in names(keggModuleDataListOf3Slots[[1]])){
      
      cmpds.sel<-keggModuleDataListOf3Slots[[1]][[j]]
      incommoncpd.ref=intersect(cmpds.sel, names(dRef.tmp))
      
      PRMTsumKeggModuleRestricted_matrix_fromSmatRelease2023[i,j]<-sum(dRef.tmp[incommoncpd.ref]) 
    }
  }
}
dim(PRMTsumKeggModuleRestricted_matrix_fromSmatRelease2023)
PRMTsumKeggModuleRestricted_matrix_fromSmatRelease2023[1:5,1:5] #
min(PRMTsumKeggModuleRestricted_matrix_fromSmatRelease2023)
max(PRMTsumKeggModuleRestricted_matrix_fromSmatRelease2023)
#[1] -257.6022
#[1] 169.5652
save(PRMTsumKeggModuleRestricted_matrix_fromSmatRelease2023,file="./DataRR/PRMTsumKeggModuleRestricted_matrix_fromSmatRelease2023.rda")
#load("./DataRR/PRMTsumKeggModuleRestricted_matrix_fromSmatRelease2023.rda")
variances <- apply(as.matrix(PRMTsumKeggModuleRestricted_matrix_fromSmatRelease2023), 2, var)
mean(variances)
# [1] 85.89327
non_constant <- which(variances > 250)
length(non_constant)
# 42
indi2KEGGmod_mat_smatRelease2023_filtVarUp250<-PRMTsumKeggModuleRestricted_matrix_fromSmatRelease2023[,non_constant]
save(indi2KEGGmod_mat_smatRelease2023_filtVarUp250,file="indi2KEGGmod_mat_fromSmatrelease2023_54_42.rda")

dim(indi2KEGGmod_mat_smatRelease2023_filtVarUp250)

non_constant <- which(variances > 150)
indi2KEGGmod_mat_smatRelease2023_filtVarUp150<-PRMTsumKeggModuleRestricted_matrix_fromSmatRelease2023[,non_constant]

load("./DataRR/keggModuleData.rda")
#load("~/deconvolve_github_persicomaria/FULL/codechuncks/DataRR/newSmatrix5Sept2025nodupl.rda")


################################################################################################################################
############################################# now apply encoding based on SMAT2025nodupl ###################################
################################################################################################################################
load("./DataRR/newSmatrix5Sept2025nodupl.rda")
dim(SMAT2025nodupl)
Smat<-SMAT2025nodupl
dim(Smat)

source("./scripts/d0_deriveDvectors_WirbelCohort.R")

dim(WvectorsCollectorDF_rescaled)
#[1] 320  54
dim(d.vec.ref_start_WvecRescaled)
#[1] 3470   54
d.vec.ref_start_WvecRescaled_fromSmat5Sept2025<-d.vec.ref_start_WvecRescaled
df_fromSmat5Sept2025<-d.vec.ref_start_WvecRescaled_fromSmat5Sept2025

groupX_index<-1:32
groupY_index<-33:54

hea.indi <- colnames(df_fromSmat5Sept2025)[groupX_index]#
pat.indi <- colnames(df_fromSmat5Sept2025)[groupY_index]

u.indi_vector<-colnames(df_fromSmat5Sept2025)#c(hea.indi,unique(pat.indi))

PRMTsumKeggModuleRestricted_matrix_fromSmat5Sept2025<-matrix(NA, nrow=length(u.indi_vector), ncol=length(names(keggModuleDataListOf3Slots[[1]])),
                                                             dimnames = list(u.indi_vector,
                                                                             names(keggModuleDataListOf3Slots[[1]]))
)
rownames(PRMTsumKeggModuleRestricted_matrix_fromSmat5Sept2025)<-u.indi_vector

colnames(PRMTsumKeggModuleRestricted_matrix_fromSmat5Sept2025)<-names(keggModuleDataListOf3Slots[[1]])

for (i in u.indi_vector){
  if(length(grep(i,hea.indi)) != 0){
    dStart.tmp<-df_fromSmat5Sept2025[,i]
    for(j in names(keggModuleDataListOf3Slots[[1]])){
      
      cmpds.sel<-keggModuleDataListOf3Slots[[1]][[j]]
      
      incommoncpd.start=intersect(cmpds.sel, names(dStart.tmp))
      
      PRMTsumKeggModuleRestricted_matrix_fromSmat5Sept2025[i,j]<-sum(dStart.tmp[incommoncpd.start]) 
      
    }
    
  }else if(length(grep(i,pat.indi)) != 0){
    dRef.tmp<-df_fromSmat5Sept2025[,i]
    for(j in names(keggModuleDataListOf3Slots[[1]])){
      
      cmpds.sel<-keggModuleDataListOf3Slots[[1]][[j]]
      incommoncpd.ref=intersect(cmpds.sel, names(dRef.tmp))
      
      PRMTsumKeggModuleRestricted_matrix_fromSmat5Sept2025[i,j]<-sum(dRef.tmp[incommoncpd.ref]) 
    }
    
    
  }
}
dim(PRMTsumKeggModuleRestricted_matrix_fromSmat5Sept2025)
PRMTsumKeggModuleRestricted_matrix_fromSmat5Sept2025[1:5,1:5] #
min(PRMTsumKeggModuleRestricted_matrix_fromSmat5Sept2025)
max(PRMTsumKeggModuleRestricted_matrix_fromSmat5Sept2025)
#> min(PRMTsumKeggModuleRestricted_matrix_fromSmat5Sept2025)
#[1] -4625.806
#> max(PRMTsumKeggModuleRestricted_matrix_fromSmat5Sept2025)
#[1] 4345.816
################################################### filtering ##############################################################
variances <- apply(as.matrix(PRMTsumKeggModuleRestricted_matrix_fromSmat5Sept2025), 2, var)
cat("min of variances\n")
min(variances)
cat("max of variances\n")
max(variances)
non_constant <- which(variances > 50000)
length(non_constant)
#54 35
# 54 71
# 54 138
# 8-9-25 54 42 
indi2KEGGmod_mat_smat5Sept25<-PRMTsumKeggModuleRestricted_matrix_fromSmat5Sept2025[,non_constant]
dim(indi2KEGGmod_mat_smat5Sept25)
#save(indi2KEGGmod_mat_smat5Sept25,file="./DataRR/indi2KEGGmod_mat_fromSmat5Sept2025.rda")
save(indi2KEGGmod_mat_smat5Sept25,file="indi2KEGGmod_mat_fromSmat5Sept2025_54_42.rda")


##################################################################################################################################################
########################################## the real comparison starts here ########################################################################
### indi2KEGGmod_mat_smat5Sept25
###################################################################################################################################################
#indi2KEGGmod_mat_fromSmatrelease2023_54_42
load("indi2KEGGmod_mat_fromSmat5Sept2025_54_42.rda")
load("indi2KEGGmod_mat_fromSmatrelease2023_54_42.rda") #"./compare/indi2KEGGmod_mat_fromSmatrelease2023_54_42")

dim(indi2KEGGmod_mat_smat5Sept25)
#
dim(indi2KEGGmod_mat_smatRelease2023_filtVarUp250)

#setwd("~/deconvolve_github_persicomaria/FULL/codechuncks/compare/")
#source("~/deconvolve_github_persicomaria/FULL/codechuncks/src/pca_on_IndiBydvecKEGGmod_biplot.R")

#intersect(kegg_info_Smat5Sept2025$module,kegg_info$module)

i2km.list=list()
i2km.list[[1]]<-indi2KEGGmod_mat_smatRelease2023_filtVarUp250
i2km.list[[2]]<-indi2KEGGmod_mat_smat5Sept25

source("~/deconvolve_github_persicomaria/FULL/codechuncks/src/derive_cluster_topkm_expanded.v5.R")
dim(i2km.list[[1]])
dim(i2km.list[[2]])

res_out_table=list()
for(i in 1:length(i2km.list)){
  cat(i,"\n")
  if(i==1){
    exp_flag="Smat2023_"
  }else if(i==2){
    exp_flag="Smat2025_"
  }
  
  
  res_out_table[[i]] <- cluster_topkm_expanded(i2km.list[[i]],
                                               n_row_clu = 6,
                                               n_col_clu=8,
                                               topMod=50,
                                               topModSort=5,
                                               visualize =TRUE,
                                               exp_flag,
                                               pcRange=1:2)#,exp_flag
  cat("end for ",i,"\n")
  
  }
str(res_out_table[[1]]$output_table)
str(res_out_table[[1]]$modules)

res_out_table[[1]]$match_table
res_out_table[[2]]$match_table

int_smat23_smat25=intersect(res_out_table[[1]]$modules,res_out_table[[2]]$modules)
peculiarsmat23=setdiff(res_out_table[[1]]$modules,res_out_table[[2]]$modules)
peculiarsmat25=setdiff(res_out_table[[2]]$modules,res_out_table[[1]]$modules)

keggModuleDataListOf3Slots[[2]][int_smat23_smat25,]

keggModuleDataListOf3Slots[[2]][peculiarsmat25,]

keggModuleDataListOf3Slots[[2]][peculiarsmat23,]

write.table(res_out_table[[1]]$output_table,row.names = F,col.names = T,sep = "\t",file ="indi2KEGGmod_smatRelease2023_filtVarUp250.csv" )
write.table(res_out_table[[2]]$output_table,row.names = F,col.names = T,sep = "\t",file="indi2KEGGmod_smat5Sept2025_filtVarUp50000.csv")

load("ClusteringResultsProximity_indi2KEGGmod_11_September_2025_15_56_24.rda")
View(proximity)
max(proximity)
##@ Turn top modules list into a dataframe
#cluster_top <- data.frame(
#  cluster = names(top_modules_per_cluster),
#  top_modules = sapply(top_modules_per_cluster, paste, collapse = ", ")
#)
#
##################################################################################################################################################
########################################## the real comparison starts here ########################################################################
### indi2KEGGmod_mat_smat5Sept25
###################################################################################################################################################


##################################################################################################################################################
########################################## the comparison continue with ########################################################################
### indi2KEGGmod_mat_smat2023
###################################################################################################################################################

# Query KEGG
#kegg_entries <- keggGet(paste0("md:", modules))
#kegg_entries_SmatRelease2023 <- kegg_entries
# Extract valid IDs
#valid_ids <- sapply(kegg_entries, function(x) x$ENTRY)

# Build data.frame only for valid ones
#kegg_info <- data.frame(
#  module = valid_ids,
#  description = sapply(kegg_entries, function(x) x$NAME)
#)

#print(kegg_info)
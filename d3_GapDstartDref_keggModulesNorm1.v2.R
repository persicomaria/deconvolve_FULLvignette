setwd("/home/maria/deconvolve_github_persicomaria/FULL/codechuncks/PairwiseWirbellCohortDeconvolution/results_test_decvltnV10/")

files_toload<-dir("~/deconvolve_github_persicomaria/FULL/codechuncks/PairwiseWirbellCohortDeconvolution/results_test_decvltnV10")
files_toload_full<-dir("~/deconvolve_github_persicomaria/FULL/codechuncks/PairwiseWirbellCohortDeconvolution/results_test_decvltnV10",
                       , pattern="WvecRescaled", full.names = T
                       )

find_value <- function(m, val, tol = 1e-4) {
  # Flatten matrix
  vec <- as.vector(m)
  
  # Find closest index
  idx <- which.min(abs(vec - val))
  
  # Check if it's within tolerance
  if (abs(vec[idx] - val) > tol) {
    warning("No value found within tolerance")
    return(NULL)
  }
  
  # Map back to row/col
  coords <- arrayInd(idx, dim(m))
  
  list(
    row = rownames(m)[coords[1]],
    col = colnames(m)[coords[2]],
    value = m[coords[1], coords[2]],
    index = idx
  )
}

library(stringr)

grep("^dcv" ,files_toload)

nams<-stringr::str_split_fixed((stringr::str_split_fixed(files_toload[grep("^dcv" ,files_toload)],"\\.",2)[,1]),"_",3)[,3]
#stringr::str_split_fixed((stringr::str_split_fixed(files_toload,"_",2)[,2]),"_",2)[,1]
#nams<-c(paste0("pat",1:22),paste0("hea",1:32))
#strsplit(files_toload[1], "_")
load("../DataRR/keggModuleData.rda")
gap_dRef_dStart_matrix<-matrix(NA, nrow=length(nams), ncol=length(names(keggModuleDataListOf3Slots[[1]])),dimnames = list(nams,names(keggModuleDataListOf3Slots[[1]])))
rownames(gap_dRef_dStart_matrix)<-nams

colnames(gap_dRef_dStart_matrix)<-names(keggModuleDataListOf3Slots[[1]])

head(gap_dRef_dStart_matrix)
View(gap_dRef_dStart_matrix)

files_toload_full_ss <-files_toload_full[grep("dcvltn" ,files_toload_full)]

for (i in nams)#files_toload
{
  #i="hea1_pat19"
  #tmp<-stringr::str_split_fixed(files_toload[i],"_|\\.",5)[,c(3:4)]
  #tmp<-stringr::str_split_fixed(files_toload[i],"_|\\.",5)[,c(4:5)]
  #load(files_toload_full[i])
  #cat(paste0("processing ",tmp, "..."),"\n")
  #gap_dRef_dStart_matrix[tmp[1],tmp[2]]<-result$predErr
  #tmpIndi1<-tmp[1]#strsplit(tmp[2],"_",1)[[1]][1]
  #tmpIndi2<-strsplit(tmp[2],".",1)[[1]][1]
  
  #idx=grep(i,files_toload_full[grep("^dcv" ,files_toload_full)]
   
    
  idx=grep(i,files_toload_full_ss)
  
  load(files_toload_full_ss[idx])
#str(result)
# # gap_dRef_dStart_matrix[i]<-norm(result$dRef - result$dStart,"F")
for(j in names(keggModuleDataListOf3Slots[[1]])){
  cmpds.sel<-keggModuleDataListOf3Slots[[1]][[j]]
  incommoncpd.ref=intersect(cmpds.sel, rownames(result$dRef))
  incommoncpd.start=intersect(cmpds.sel, names(result$dStart))
  cat("how many cmpds in common start community and in module ",j,"? ",length(incommoncpd.start),"\n")
  cat("how many cmpds in common ref community and in module ",j,"? ",length(incommoncpd.start),"\n")
 union.common=union(incommoncpd.ref,incommoncpd.start)
  
  gap_dref_dstart_norm2<-norm(as.matrix(result$dRef[union.common,] - result$dStart[union.common]),"F")
  
  cat(gap_dref_dstart_norm2,"\n")
  
  gap_dRef_dStart_matrix[i,j]<-gap_dref_dstart_norm2
  
}

  #rm(result)
}

head(sort(as.vector(gap_dRef_dStart_matrix),decreasing=T))

#mymatrix <- matrix(
#  1:12, 
#  nrow = 4, 
#  ncol = 3, 
#  dimnames = list(c("a","b","c","d"), c("A","B","C"))
#)

col.collector=c()
row.collector=c()

for(val in head(sort(as.vector(gap_dRef_dStart_matrix),decreasing=T))){
  res.find.col=find_value(gap_dRef_dStart_matrix, val)$col
  res.find.row=find_value(gap_dRef_dStart_matrix, val)$row
  cat(res.find.col,"\n")
  cat(res.find.row,"\n")
  
  col.collector=c(col.collector,res.find.col)
  row.collector=c(row.collector,res.find.row)
  
}

ModulesHighestGaps<-unique(col.collector)
indiPairsAssociatedWithModulesHighestGaps<-unique(row.collector)

rownames( keggModuleDataListOf3Slots[[2]])<-keggModuleDataListOf3Slots[[2]]$keggModulID

keggModuleDataListOf3Slots[[2]][ModulesHighestGaps,]
#          keggModulID                                               ModuleDesc             Pathway                   Unknown
#M00060      M00060          KDO2-lipid A biosynthesis, Raetz pathway, LpxL-LpxM type   Lipopolysaccharide metabolism      NA
#M00009      M00009                            Citrate cycle (TCA cycle, Krebs cycle) Central carbohydrate metabolism      NA
#M00104      M00104 Bile acid biosynthesis, cholesterol => cholate--chenodeoxycholate             Sterol biosynthesis      NA
#M00845      M00845  Arginine biosynthesis, glutamate => acetylcitrulline => arginine Arginine and proline metabolism      NA
#M00122      M00122                   Cobalamin biosynthesis, cobinamide => cobalamin Cofactor and vitamin metabolism      NA

GapsInKEGGmodules_Dref_Dstart<-keggModuleDataListOf3Slots[[2]][ModulesHighestGaps,]

#find_value(gap_dRef_dStart_matrix, 135.812)

setwd("/home/maria/deconvolve_github_persicomaria/FULL/codechuncks/results_reverseB_xtrs33_SmatRelease28July2025/")

files_toload<-dir("~/deconvolve_github_persicomaria/FULL/codechuncks/results_reverseB_xtrs33_SmatRelease28July2025")
files_toload_full<-dir("~/deconvolve_github_persicomaria/FULL/codechuncks/results_reverseB_xtrs33_SmatRelease28July2025",
                       , pattern="WvecRescaled", full.names = T
)
grep("^dcv" ,files_toload)
grep("dcvltn_WvecRescaled_SmatJuly2025_hea1_pat1",files_toload)

nams<-stringr::str_split_fixed((stringr::str_split_fixed(files_toload[grep("^dcv" ,files_toload)],"\\.",2)[,1]),"_",4)[,4]

gap_dRef_dStart_matrix_SmatRelease20July2025<-matrix(NA, nrow=length(nams), ncol=length(names(keggModuleDataListOf3Slots[[1]])),dimnames = list(nams,names(keggModuleDataListOf3Slots[[1]])))
rownames(gap_dRef_dStart_matrix_SmatRelease20July2025)<-nams
colnames(gap_dRef_dStart_matrix_SmatRelease20July2025)<-names(keggModuleDataListOf3Slots[[1]])

head(gap_dRef_dStart_matrix_SmatRelease20July2025)
View(gap_dRef_dStart_matrix_SmatRelease20July2025)

files_toload_full_ss <-files_toload_full[grep("dcvltn" ,files_toload_full)]

for (i in nams)#files_toload
{
  #i="hea1_pat19"
  cat(i,"\n")
  #tmp<-stringr::str_split_fixed(files_toload[i],"_|\\.",5)[,c(3:4)]
  #tmp<-stringr::str_split_fixed(files_toload[i],"_|\\.",5)[,c(4:5)]
  #load(files_toload_full[i])
  #cat(paste0("processing ",tmp, "..."),"\n")
  #gap_dRef_dStart_matrix[tmp[1],tmp[2]]<-result$predErr
  #tmpIndi1<-tmp[1]#strsplit(tmp[2],"_",1)[[1]][1]
  #tmpIndi2<-strsplit(tmp[2],".",1)[[1]][1]
  
  #idx=grep(i,files_toload_full[grep("^dcv" ,files_toload_full)]
  
  
  idx=grep(paste(i,"\\.",sep=""),files_toload_full_ss)
  
  load(files_toload_full_ss[idx])
  #str(result)
  # # gap_dRef_dStart_matrix[i]<-norm(result$dRef - result$dStart,"F")
  for(j in names(keggModuleDataListOf3Slots[[1]])){
    cmpds.sel<-keggModuleDataListOf3Slots[[1]][[j]]
    incommoncpd.ref=intersect(cmpds.sel, rownames(result$dRef))
    incommoncpd.start=intersect(cmpds.sel, names(result$dStart))
    cat("how many cmpds in common start community and in module ",j,"? ",length(incommoncpd.start),"\n")
    cat("how many cmpds in common ref community and in module ",j,"? ",length(incommoncpd.ref),"\n")
    union.common=union(incommoncpd.ref,incommoncpd.start)
    
    gap_dref_dstart_norm2<-norm(as.matrix(result$dRef[union.common,] - result$dStart[union.common]),"F")
    
    cat(gap_dref_dstart_norm2,"\n")
    
    gap_dRef_dStart_matrix_SmatRelease20July2025[i,j]<-gap_dref_dstart_norm2
    
  }
  
  #rm(result)
}

head(sort(as.vector(gap_dRef_dStart_matrix_SmatRelease20July2025),decreasing=T),20)

col.collector=c()
row.collector=c()

for(val in head(sort(as.vector(gap_dRef_dStart_matrix_SmatRelease20July2025),decreasing=T),200)){
  res.find.col=find_value(gap_dRef_dStart_matrix_SmatRelease20July2025, val)$col
  res.find.row=find_value(gap_dRef_dStart_matrix_SmatRelease20July2025, val)$row
  cat(res.find.col,"\n")
  cat(res.find.row,"\n")
  
  col.collector=c(col.collector,res.find.col)
  row.collector=c(row.collector,res.find.row)
  
}

ModulesHighestGaps<-unique(col.collector)
indiPairsAssociatedWithModulesHighestGaps<-unique(row.collector)

#rownames( keggModuleDataListOf3Slots[[2]])<-keggModuleDataListOf3Slots[[2]]$keggModulID



GapsInKEGGmodules_SmatRelease20July2025_Dref_Dstart<-keggModuleDataListOf3Slots[[2]][ModulesHighestGaps,]

######################### sum of diff vector  instead norm2 #############################################

for (i in nams)#files_toload
{
  #i="hea1_pat19"
  cat(i,"\n")
  #tmp<-stringr::str_split_fixed(files_toload[i],"_|\\.",5)[,c(3:4)]
  #tmp<-stringr::str_split_fixed(files_toload[i],"_|\\.",5)[,c(4:5)]
  #load(files_toload_full[i])
  #cat(paste0("processing ",tmp, "..."),"\n")
  #gap_dRef_dStart_matrix[tmp[1],tmp[2]]<-result$predErr
  #tmpIndi1<-tmp[1]#strsplit(tmp[2],"_",1)[[1]][1]
  #tmpIndi2<-strsplit(tmp[2],".",1)[[1]][1]
  
  #idx=grep(i,files_toload_full[grep("^dcv" ,files_toload_full)]
  
  
  idx=grep(paste(i,"\\.",sep=""),files_toload_full_ss)
  
  load(files_toload_full_ss[idx])
  #str(result)
  # # gap_dRef_dStart_matrix[i]<-norm(result$dRef - result$dStart,"F")
  for(j in names(keggModuleDataListOf3Slots[[1]])){
    cmpds.sel<-keggModuleDataListOf3Slots[[1]][[j]]
    incommoncpd.ref=intersect(cmpds.sel, rownames(result$dRef))
    incommoncpd.start=intersect(cmpds.sel, names(result$dStart))
    cat("how many cmpds in common start community and in module ",j,"? ",length(incommoncpd.start),"\n")
    cat("how many cmpds in common ref community and in module ",j,"? ",length(incommoncpd.ref),"\n")
    union.common=union(incommoncpd.ref,incommoncpd.start)
    
    gap_dref_dstart_norm2<-sum(as.matrix(result$dRef[union.common,] - result$dStart[union.common]))
    
    cat(gap_dref_dstart_norm2,"\n")
    
    gap_dRef_dStart_matrix_SmatRelease20July2025[i,j]<-gap_dref_dstart_norm2
    
  }
  
  #rm(result)
}
gap_dRef_dStart_matrix_SmatRelease20July2025_diffVecSum<-gap_dRef_dStart_matrix_SmatRelease20July2025
dim(gap_dRef_dStart_matrix_SmatRelease20July2025_diffVecSum)

pca_gapMatrix_SmatRelease20July2025_diffVecSum <- prcomp(gap_dRef_dStart_matrix_SmatRelease20July2025_diffVecSum, scale. = FALSE)
head(rownames(pca_gapMatrix_SmatRelease20July2025_diffVecSum$x))

plot(pca_gapMatrix_SmatRelease20July2025_diffVecSum)
setwd("~/deconvolve_github_persicomaria/FULL/codechuncks/results_reverseB_xtrs33_SmatRelease28July2025")

library(factoextra)
library("FactoMineR")

install.packages("Cairo", type = "source")
install.packages("svglite")


library(Cairo)

svg("PCA_gap_dRef_dStart_matrix.svg")
pca_bis<-PCA(gap_dRef_dStart_matrix_SmatRelease20July2025_diffVecSum, scale.unit=FALSE)



fviz_pca_ind(pca_bis)# ,col.ind = grps
dev.off()
head(sort(as.vector(gap_dRef_dStart_matrix_SmatRelease20July2025),decreasing=T),20)

col.collector=c()
row.collector=c()

for(val in head(sort(as.vector(gap_dRef_dStart_matrix_SmatRelease20July2025),decreasing=T),200)){
  res.find.col=find_value(gap_dRef_dStart_matrix_SmatRelease20July2025, val)$col
  res.find.row=find_value(gap_dRef_dStart_matrix_SmatRelease20July2025, val)$row
  cat(res.find.col,"\n")
  cat(res.find.row,"\n")
  
  col.collector=c(col.collector,res.find.col)
  row.collector=c(row.collector,res.find.row)
  
}

ModulesHighestGaps<-unique(col.collector)
indiPairsAssociatedWithModulesHighestGaps<-unique(row.collector)

#rownames( keggModuleDataListOf3Slots[[2]])<-keggModuleDataListOf3Slots[[2]]$keggModulID



GapsInKEGGmodules_SummOfDiffVec_SmatRelease20July2025_Dref_Dstart<-keggModuleDataListOf3Slots[[2]][ModulesHighestGaps,]

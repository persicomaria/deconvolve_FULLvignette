setwd("/run/user/1000/gvfs/smb-share:server=ces-hsm.cerit-sc.cz,share=export/home/40822/000020-Shares/999990-rcxag/Projects/1_Internal/1_MethodDevelopment/deconvolve_FULLvignette-main/")
source("./src/deconvoluteMAIN.v8.R") #in this v2 version, I use v5 of deconvoluteMAIn, where I zero the minima in bimodal distribution 
source("./ompMAIN.R")
library(openxlsx)


load("./Data/Smat_reverseA.rda")
load("./Data/Smat_reverseB.rda")
load("./Data/Smat23.rda")

load("./Data/reordered.listOfDataFramesBoth.rda")
load("./Data/prototype_scenario1_2_reverse_afterKOSbySPEnorm.rda")
load("./Data/NAMSandNAMSinv.updated.rda")

color.palette  <- c(rep("white",40),"#F8F8F8","snow3","lightblue1","palegreen1","yellow","orange","firebrick1","violetred2","violetred1","darkorchid4")

# Scenario reverse A ----
deconvoluteMAINResultScenario_ReverseA_checkStochasticBis<-list()
setdiffEXTRAS.hea.list<-list()
for (i in 1:32)
{
heaString=paste('hea',i,sep="") 
patString=paste('pat',prototype_scenario1_2_reverse[i],sep="")

##  assembling set of species reference (for disease because this is 1 b reverse workflow) ----
keepRef = which(rownames(reordered.listOfDataFramesCRC[[prototype_scenario1_2_reverse[i]]]) %in% colnames(S_reverseA))

myWrefReordered=which(reordered.listOfDataFramesCRC[[prototype_scenario1_2_reverse[i]]]$ V2[keepRef] !=0)
myWrefReordered.complementar=which(reordered.listOfDataFramesCRC[[prototype_scenario1_2_reverse[i]]]$ V2[keepRef] ==0)

speciesInDiseasedProto = rownames(reordered.listOfDataFramesCRC[[prototype_scenario1_2_reverse[i]]])[keepRef][myWrefReordered]
speciesZerosInDiseasedProto = rownames(reordered.listOfDataFramesCRC[[prototype_scenario1_2_reverse[i]]])[keepRef][myWrefReordered.complementar]

wref <- reordered.listOfDataFramesCRC[[prototype_scenario1_2_reverse[i]]]$ V2[keepRef][myWrefReordered] # [myWstartReordered]
names(wref) <- speciesInDiseasedProto

#  assembling set of species for healthy ind (this is 1 b reverse workflow, we want to make healthy ind an diseased ind) ----
keep=which(rownames(reordered.listOfDataFramesH[[i]]) %in% colnames(S_reverseA))

myWstartReordered=which(reordered.listOfDataFramesH[[i]]$ V2[keep] !=0)
myWstartReordered.complementar=which(reordered.listOfDataFramesH[[i]]$ V2[keep] ==0)

speciesInHealthyInd=rownames(reordered.listOfDataFramesH[[i]])[keep][myWstartReordered]
speciesZerosInHealthyInd=rownames(reordered.listOfDataFramesH[[i]])[keep][myWstartReordered.complementar]

wstart_Reverse<-reordered.listOfDataFramesH[[i]]$ V2[keep][myWstartReordered] 
names(wstart_Reverse)<-speciesInHealthyInd 

#actually I need this in reverse B but not in reverse A
setdiffEXTRAS.hea.list[[heaString]]=setdiff(colnames(Smat23),names(wstart_Reverse))
extraSpecies=rep(0,length(setdiffEXTRAS.hea.list[[heaString]]))
names(extraSpecies)<-setdiffEXTRAS.hea.list[[heaString]]

SmatHealthyIndSpecies=S_reverseA[,names(wstart_Reverse)]

commonSpeciesR<-intersect(colnames(S_reverseA), names(wref)) 
dref = as.matrix(S_reverseA[,commonSpeciesR]) %*% as.matrix(wref[commonSpeciesR]) 
names(dref)<-rownames(S_reverseA)

commonSpeciesR<-intersect(colnames(S_reverseA), names(wStart)) 
dref = as.matrix(S_reverseA[,commonSpeciesR]) %*% as.matrix(wStart[commonSpeciesR]) 
rownames(dref)<-rownames(S_reverseA)


A<-deconvoluteMAIN(
  S_reverseA,# the dictionary of functions for the healthy individual closest to a certain CRC individual
  dref,
  wref,
  wStart,    # the healthy individual we want to convert in diseased individual
  ompCall=FALSE,
  maxit=200)

B<-deconvoluteMAIN(
  S_reverseA[,names(wstart_Reverse)],# the dictionary of functions for the healthy individual closest to a certain CRC individual
  dref,
  wref,
  wstart_Reverse,    # the healthy individual we want to convert in diseased individual
  ompCall=TRUE,
  maxit=200)

MAT<-log10(cbind(wStart=A$wStart[names(A$wHat)],wHat=A$wHat, wHatOMP=B$wHat)+1e-20)
orig_mat_nams<-rownames(MAT)
rownames(MAT)<-newNAMS[rownames(MAT)]

MAT_nolog<-cbind(wStart=A$wStart[names(A$wHat)],wHat=A$wHat, wHatOMP=B$wHat)
rownames(MAT_nolog)<-newNAMS[rownames(MAT_nolog)]

# comparing results heatmap
library(gplots)

# marking which group is the one with 0s in the wHat
whichgrp0<-names(which(MAT[,"wHatOMP"]==-20))
whichgrp1<-setdiff(rownames(MAT),whichgrp0)

# adding information about the correlation (in other words, did the omp get rid off the correlated species?)
corRes<-cor(S_reverseA[,names(wstart_Reverse)])


grps_col<-rep("black",nrow(MAT))
grps_col[which(MAT[,"wHatOMP"]==-20)]<-"red"
names(grps_col)<-rownames(MAT)

Props<-round(MAT_nolog, 2)
Props[MAT_nolog<1e-2]<-formatC(MAT_nolog[MAT_nolog<1e-2], format = "e", digits = 2)
Props[MAT_nolog==0]<-0


pdf(paste0(heaString,"_results_cmp_wHat_wHatOMP_reverseA_v2.pdf"), height=14, width=14)
par(mfrow=c(1,1))
#D<-heatmap.2(MAT, trace="none", col=colorRampPalette(c("light grey","light grey","light grey","light grey","light grey","white","white","orange","red"))(100), mar=c(5,20), symkey = FALSE, symbreaks = FALSE,colRow=grps_col, cexCol = 0.9, srtCol=45, offsetCol = -0.5, offsetRow = -0.5, Colv = FALSE, dendrogram = "row", cellnote = Props, notecol="grey10")
D<-heatmap.2(MAT, trace="none", col=colorRampPalette(color.palette)(100), mar=c(5,20), symkey = FALSE, symbreaks = FALSE,colRow=grps_col, cexCol = 0.9, srtCol=45, offsetCol = -0.5, offsetRow = -0.5, Colv = FALSE, dendrogram = "row", cellnote = Props, notecol="grey10")

cortoplot<-corRes[orig_mat_nams[D$rowInd],orig_mat_nams[D$rowInd]]
rownames(cortoplot)<-colnames(cortoplot)<-newNAMS[rownames(cortoplot)]

cortoplot1<-cortoplot[which(rownames(cortoplot) %in% whichgrp1),which(rownames(cortoplot) %in% whichgrp1)] # the ones selected by whatOMP
cortoplot2<-cortoplot[which(rownames(cortoplot) %in% whichgrp0),which(rownames(cortoplot) %in% whichgrp0)] # the ones zeroed by whatOMP

resClustCorr<-hclust(dist(cortoplot))

#maximal bacterial correlation, except for diagonal

cortoplot_upper.tri<-cortoplot
cortoplot_upper.tri[!upper.tri(cortoplot)]<-0

cortoplot1_upper.tri<-cortoplot1
cortoplot1_upper.tri[!upper.tri(cortoplot1)]<-0

cortoplot2_upper.tri<-cortoplot2
cortoplot2_upper.tri[!upper.tri(cortoplot2)]<-0

cor_combined<-cortoplot[rownames(cortoplot2),rownames(cortoplot1)]

corrplot::corrplot(cortoplot[resClustCorr$order,resClustCorr$order], col = corrplot:::COL2('RdBu', 200)[200:1], tl.col = grps_col[rownames(cortoplot[resClustCorr$order,resClustCorr$order])], tl.cex = 0.5)
par(mfrow=c(3,1))
hist(apply(cortoplot_upper.tri,1,max), xlim=c(0,1), main="ALL")
hist(apply(cortoplot1_upper.tri,1,max), xlim=c(0,1), main="selected by OMP")
hist(apply(cortoplot2_upper.tri,1,max), xlim=c(0,1), main="zeroed by OMP")
dev.off()

#creating table of removed by OMP, their values in wHat without OMP and three most correlated bacteria that remained

tab_removed<-data.frame(
  names=rownames(cor_combined),
  IDs=newNAMSinv[rownames(cor_combined)],
  MAT_nolog[rownames(cor_combined),],
  round(t(apply(cor_combined, 1, function(x) sort(x, decreasing = T)[1:3])),2),
  t(apply(cor_combined, 1, function(x) names(sort(x, decreasing = T)[1:3])))
)

names(tab_removed)[-c(1:5)]<-c("cor_bact1", "cor_bact2", "cor_bact3", "nam_bact1","nam_bact2","nam_bact3")
write.xlsx(tab_removed, file=paste0("tab_comp_OMP_",heaString,"_reverseA_v2.xlsx"))

deconvoluteMAINResultScenario_ReverseA_checkStochasticBis[[heaString]]$resnoOMP<-A
deconvoluteMAINResultScenario_ReverseA_checkStochasticBis[[heaString]]$resOMP<-B
deconvoluteMAINResultScenario_ReverseA_checkStochasticBis[[heaString]]$tab<-tab_removed
}


# Scenario reverse B ----
deconvoluteMAINResultScenario_ReverseB_checkStochasticBis<-list()
setdiffEXTRAS.hea.list<-list()
for (i in 1:32)
{
  heaString=paste('hea',i,sep="") 
  #cat(heaString, sep="\n")
  patString=paste('pat',prototype_scenario1_2_reverse[i],sep="")
  
  #  assembling set of species reference (for disease because this is 1 b reverse workflow)
  keepRef = which(rownames(reordered.listOfDataFramesCRC[[prototype_scenario1_2_reverse[i]]]) %in% colnames(S_reverseB))
  
  myWrefReordered=which(reordered.listOfDataFramesCRC[[prototype_scenario1_2_reverse[i]]]$ V2[keepRef] !=0)
  myWrefReordered.complementar=which(reordered.listOfDataFramesCRC[[prototype_scenario1_2_reverse[i]]]$ V2[keepRef] ==0)
  
  speciesInDiseasedProto = rownames(reordered.listOfDataFramesCRC[[prototype_scenario1_2_reverse[i]]])[keepRef][myWrefReordered]
  speciesZerosInDiseasedProto = rownames(reordered.listOfDataFramesCRC[[prototype_scenario1_2_reverse[i]]])[keepRef][myWrefReordered.complementar]
  
  wref <- reordered.listOfDataFramesCRC[[prototype_scenario1_2_reverse[i]]]$ V2[keepRef][myWrefReordered] # [myWstartReordered]
  names(wref) <- speciesInDiseasedProto
  
  #  assembling set of species for healthy ind (this is 1 b reverse workflow, we want to make healthy ind an diseased ind)
  keep=which(rownames(reordered.listOfDataFramesH[[i]]) %in% colnames(S_reverseB))
  
  myWstartReordered=which(reordered.listOfDataFramesH[[i]]$ V2[keep] !=0)
  myWstartReordered.complementar=which(reordered.listOfDataFramesH[[i]]$ V2[keep] ==0)
  
  speciesInHealthyInd=rownames(reordered.listOfDataFramesH[[i]])[keep][myWstartReordered]
  speciesZerosInHealthyInd=rownames(reordered.listOfDataFramesH[[i]])[keep][myWstartReordered.complementar]
  
  wstart_Reverse<-reordered.listOfDataFramesH[[i]]$ V2[keep][myWstartReordered] 
  names(wstart_Reverse)<-speciesInHealthyInd 
  
  #actually I need this in reverse B but not in reverse A
  setdiffEXTRAS.hea.list[[heaString]]=setdiff(colnames(Smat23),names(wstart_Reverse))
  extraSpecies=rep(0,length(setdiffEXTRAS.hea.list[[heaString]]))
  names(extraSpecies)<-setdiffEXTRAS.hea.list[[heaString]]
  
  SmatHealthyIndSpecies=S_reverseB[,names(wstart_Reverse)]
  
  commonSpeciesR<-intersect(colnames(S_reverseB), names(wref)) 
  #dref = as.matrix(S_reverseB[,commonSpeciesR]) %*% as.matrix(wref[commonSpeciesR]) # changed by Eva 25-11-24 - no need for common species
  dref = as.matrix(S_reverseB[,names(wref)]) %*% as.matrix(wref) # changed by Eva 25-11-24 - no need for common species extra defined
  names(dref)<-rownames(S_reverseB)
  
  A<-deconvoluteMAIN(
    S_reverseB[,union(names(wstart_Reverse), names(extraSpecies))],# the dictionary of functions for the healthy individual closest to a certain CRC individual
    dref,
    wref,
    wstart_Reverse,
    xtrs=names(extraSpecies),# the healthy individual we want to convert in diseased individual
    ompCall=FALSE,
    maxit=200)
  
  B<-deconvoluteMAIN(
    S_reverseB[,union(names(wstart_Reverse), names(extraSpecies))],# the dictionary of functions for the healthy individual closest to a certain CRC individual
    dref,
    wref,
    wstart_Reverse,    # the healthy individual we want to convert in diseased individual
    xtrs=names(extraSpecies),
    ompCall=TRUE,
    maxit=200)
  
  allbact<-union(names(A$wHat), names(wref))
  MAT_new<-log10(cbind(wStart=A$wStart[allbact],wHat=A$wHat[allbact], wHatOMP=B$wHat[allbact], wRef=wref[allbact])+1e-20)
  rownames(MAT_new)<-newNAMS[allbact]
  
  MAT_new_nolog<-cbind(wStart=A$wStart[allbact],wHat=A$wHat[allbact], wHatOMP=B$wHat[allbact], wRef=wref[allbact])
  rownames(MAT_new_nolog)<-newNAMS[allbact]
  
  MAT<-log10(cbind(wStart=A$wStart[names(A$wHat)],wHat=A$wHat, wHatOMP=B$wHat)+1e-20)
  orig_mat_nams<-names(A$wHat)
  rownames(MAT)<-newNAMS[orig_mat_nams]
  
  MAT_nolog<-cbind(wStart=A$wStart[names(A$wHat)],wHat=A$wHat, wHatOMP=B$wHat)
  rownames(MAT_nolog)<-newNAMS[names(A$wHat)]
  
  MAT[which(is.na(MAT[,1])),1]<--20
  MAT_new[which(is.na(MAT_new))]<--20
  
  MAT_nolog[which(is.na(MAT_nolog[,1])),1]<-0
  MAT_new_nolog[which(is.na(MAT_new_nolog))]<-0
  
  Props<-round(MAT_new_nolog, 2)
  Props[MAT_new_nolog<1e-2]<-formatC(MAT_new_nolog[MAT_new_nolog<1e-2], format = "e", digits = 2)
  Props[MAT_new_nolog==0]<-0
  
  # comparing results heatmap
  library(gplots)

  #grps<-dendextend::cutree(D$rowDendrogram, k=2)
  
  # marking which group is the one with 0s in the wHat
  whichgrp0<-names(which(MAT_new[,"wHatOMP"]==-20))
  whichgrp1<-setdiff(rownames(MAT_new),whichgrp0)
  
  grps_col<-rep("black",nrow(MAT_new))
  grps_col[which(MAT_new[,"wHatOMP"]==-20)]<-"red"
  names(grps_col)<-rownames(MAT_new)
  
  pdf(paste0(heaString,"_results_cmp_wHat_wHatOMP_reverseB_v2.pdf"), height=21, width=14)
  par(mfrow=c(1,1))
  D<-heatmap.2(MAT_new, trace="none", col=colorRampPalette(color.palette)(100), mar=c(5,20), symkey = FALSE, symbreaks = FALSE,colRow=grps_col, cexCol = 0.9, srtCol=45, offsetCol = -0.5, offsetRow = -0.5, dendrogram="row", Colv = FALSE, notecol="black", cellnote=Props)
  # adding information about the correlation (in other words, did the omp get rid off the correlated species?)
  corRes<-cor(S_reverseB[,allbact])
  cortoplot<-corRes[allbact[D$rowInd],allbact[D$rowInd]]
  rownames(cortoplot)<-colnames(cortoplot)<-newNAMS[rownames(cortoplot)]
  
  cortoplot1<-cortoplot[which(rownames(cortoplot) %in% whichgrp1),which(rownames(cortoplot) %in% whichgrp1)] # the ones selected by whatOMP
  cortoplot2<-cortoplot[which(rownames(cortoplot) %in% whichgrp0),which(rownames(cortoplot) %in% whichgrp0)] # the ones zeroed by whatOMP
  
  resClustCorr<-hclust(dist(cortoplot))
  
  
  #maximal bacterial correlation, except for diagonal
  
  cortoplot_upper.tri<-cortoplot
  cortoplot_upper.tri[!upper.tri(cortoplot)]<-0
  
  cortoplot1_upper.tri<-cortoplot1
  cortoplot1_upper.tri[!upper.tri(cortoplot1)]<-0
  
  cortoplot2_upper.tri<-cortoplot2
  cortoplot2_upper.tri[!upper.tri(cortoplot2)]<-0
  
  cor_combined<-cortoplot[rownames(cortoplot2),rownames(cortoplot1)]
  
  corrplot::corrplot(cortoplot[resClustCorr$order,resClustCorr$order], col = corrplot:::COL2('RdBu', 200)[200:1], tl.col = grps_col[rownames(cortoplot[resClustCorr$order,resClustCorr$order])], tl.cex = 0.5)
  par(mfrow=c(3,1))
  hist(apply(cortoplot_upper.tri,1,max), xlim=c(0,1), main="ALL")
  hist(apply(cortoplot1_upper.tri,1,max), xlim=c(0,1), main="selected by OMP")
  hist(apply(cortoplot2_upper.tri,1,max), xlim=c(0,1), main="zeroed by OMP")
  dev.off()
  
  #creating table of removed by OMP, their values in wHat without OMP and three most correlated bacteria that remained
  
  tab_removed<-data.frame(
    names=rownames(cor_combined),
    IDs=newNAMSinv[rownames(cor_combined)],
    MAT_new_nolog[rownames(cor_combined),],
    round(t(apply(cor_combined, 1, function(x) sort(x, decreasing = T)[1:3])),2),
    t(apply(cor_combined, 1, function(x) names(sort(x, decreasing = T)[1:3])))
  )
  
  names(tab_removed)[-c(1:6)]<-c("cor_bact1", "cor_bact2", "cor_bact3", "nam_bact1","nam_bact2","nam_bact3")
  write.xlsx(tab_removed, file=paste0("tab_comp_OMP_",heaString,"_reverseB_v2.xlsx"))
  
  deconvoluteMAINResultScenario_ReverseB_checkStochasticBis[[heaString]]$resnoOMP<-A
  deconvoluteMAINResultScenario_ReverseB_checkStochasticBis[[heaString]]$resOMP<-B
  deconvoluteMAINResultScenario_ReverseB_checkStochasticBis[[heaString]]$tab<-tab_removed
}

#save(deconvoluteMAINResultScenario_ReverseB_checkStochasticBis, file="deconvoluteMAINResultScenario_ReverseB_checkStochasticBis.rdata")
#save(deconvoluteMAINResultScenario_ReverseA_checkStochasticBis, file="deconvoluteMAINResultScenario_ReverseA_checkStochasticBis.rdata")

#lapply(deconvoluteMAINResultScenario_ReverseB_checkStochasticBis, function(x) which(x$tab$wStart==0 & x$tab$wHatOMP>-20))

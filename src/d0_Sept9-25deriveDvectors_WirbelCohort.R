# in R markdown : source("./scripts/d0_loadRelAbuWirbelCohort.R")

# input1: reordered.listOfDataFramesH, reordered.listOfDataFramesCRC
# example: reordered.listOfDataFramesH[[19]]["1006003",]
#                  V1         V2
#1006003 Citrobacter_freundii 0.01113072

#input2: any release of matrix Smat compatible with the compositional vectors in reordered.listOfDataFramesBoth.rda

# output: WvectorsCollectorDF_rescaled,d.vec.references_WvecRescaled, in file="./RR/data2PairwiseCohort.rda

#setwd("~/deconvolve_github_persicomaria/FULL/codechuncks/")
##load("./DataRR/Smat_reverseB.rda")
#load("./DataRR/Smat23.rda")
#load("./DataRR/newNAMSnewNAMSinv.rda")
#load("./DataRR/S_reverseDnodupl.rda")
#dim(S_reverseDnodupl)
#[1] 3578  317

#Smat<-S_reverseDnodupl

load("./DataRR/reordered.listOfDataFramesBoth.rda")

###########################################################################################################################



# HEALTHY
d.vec.referenceH_restrictedScenario1_2=matrix(0,dim(Smat)[1],length(reordered.listOfDataFramesH),dimnames = list(rownames(Smat)))
WvectorsCollectorDFh<-matrix(0,dim(Smat)[2],length(reordered.listOfDataFramesH),dimnames = list(colnames(Smat)) )
WvectorsCollectorDFh_rescaled<-matrix(0,dim(Smat)[2],length(reordered.listOfDataFramesH),dimnames = list(colnames(Smat)) )

for(l in 1:length(reordered.listOfDataFramesH)){
  #
  heaString<-paste('hea',l,sep="")
  #cat(heaString,"\n")
  
  idxActiveSpeciesH=which(reordered.listOfDataFramesH[[l]]$ V2!=0) 
  
  COMMON2=intersect(colnames(Smat),rownames(reordered.listOfDataFramesH[[l]])[idxActiveSpeciesH] )
  
  tmp.vec<-rep(0,dim(Smat)[2])
  names(tmp.vec)<-colnames(Smat)
  idx<-which(names(tmp.vec) %in% COMMON2)
  tmp.vec[idx]<-as.vector(reordered.listOfDataFramesH[[l]][COMMON2,2])
  WvectorsCollectorDFh[,l]<-tmp.vec
  
  #
  myVec.tmp<-as.vector(reordered.listOfDataFramesH[[l]][COMMON2,2])
  myVec.rescaled<-(myVec.tmp/sum(myVec.tmp))*100
  d.vec.referenceH_restrictedScenario1_2[,l] = as.matrix(Smat[,COMMON2])%*%as.matrix(myVec.rescaled) #as.matrix(reordered.listOfDataFramesH[[l]][COMMON2,2])#
  
  tmp.vec2<-rep(0,dim(Smat)[2])
  names(tmp.vec2)<-colnames(Smat)
  idx<-which(names(tmp.vec2) %in% COMMON2)
  tmp.vec2[idx]<-myVec.rescaled #as.vector(reordered.listOfDataFramesH[[l]][COMMON2,2])
  WvectorsCollectorDFh_rescaled[,l]<-tmp.vec2
}

#rownames(d.vec.referenceH_restrictedScenario1_2)<-rownames(Smat)
colnames(d.vec.referenceH_restrictedScenario1_2)<-paste0('hea',1:32)
head(d.vec.referenceH_restrictedScenario1_2)
#View(d.vec.referenceH_restrictedScenario1_2)
dim(d.vec.referenceH_restrictedScenario1_2)

reordered.listOfDataFramesH[[19]]["1006003",2]
reordered.listOfDataFramesH[[19]]["1006003",]
#                  V1         V2
#1006003 Citrobacter_freundii 0.01113072

colnames(WvectorsCollectorDFh)<-paste0('hea',1:32)
colnames(WvectorsCollectorDFh_rescaled)<-paste0('hea',1:32)
head(WvectorsCollectorDFh)
dim(WvectorsCollectorDFh)

# CRC 

d.vec.referenceCRC_restrictedScenario1_2=matrix(0,dim(Smat)[1],length(reordered.listOfDataFramesCRC),dimnames = list(rownames(Smat)))
WvectorsCollectorDFcrc<-matrix(0,dim(Smat)[2],length(reordered.listOfDataFramesCRC),dimnames = list(colnames(Smat)) )
WvectorsCollectorDFcrc_rescaled<-matrix(0,dim(Smat)[2],length(reordered.listOfDataFramesCRC),dimnames = list(colnames(Smat)) )
for(m in 1:length(reordered.listOfDataFramesCRC)){
  #
  patString<-paste('pat',m,sep="")
  #cat(patString,"\n")
  
  idxActiveSpeciesCRC=which(reordered.listOfDataFramesCRC[[m]]$ V2!=0) 
  
  COMMON3=intersect(colnames(Smat),rownames(reordered.listOfDataFramesCRC[[m]])[idxActiveSpeciesCRC] )
  
  tmp.vec<-rep(0,dim(Smat)[2])
  names(tmp.vec)<-colnames(Smat)
  idx<-which(names(tmp.vec) %in% COMMON3)
  tmp.vec[idx]<-as.vector(reordered.listOfDataFramesCRC[[m]][COMMON3,2])
  WvectorsCollectorDFcrc[,m]<-tmp.vec
  
  #
  myVec.tmp<-as.vector(reordered.listOfDataFramesCRC[[m]][COMMON3,2])
  myVec.rescaled<-(myVec.tmp/sum(myVec.tmp))*100
  d.vec.referenceCRC_restrictedScenario1_2[,m] = as.matrix(Smat[,COMMON3])%*%as.matrix(myVec.rescaled) #as.matrix(reordered.listOfDataFramesH[[m]][COMMON2,2])#
  
  tmp.vec2<-rep(0,dim(Smat)[2])
  names(tmp.vec2)<-colnames(Smat)
  idx<-which(names(tmp.vec2) %in% COMMON3)
  tmp.vec2[idx]<-myVec.rescaled #as.vector(reordered.listOfDataFramesH[[m]][COMMON2,2])
  WvectorsCollectorDFcrc_rescaled[,m]<-tmp.vec2
  
}

colnames(d.vec.referenceCRC_restrictedScenario1_2)<-paste0('pat',1:22)
head(d.vec.referenceCRC_restrictedScenario1_2)#

colnames(WvectorsCollectorDFcrc)<-paste0('pat',1:22)
colnames(WvectorsCollectorDFcrc_rescaled)<-paste0('pat',1:22)

dim(WvectorsCollectorDFcrc)
head(WvectorsCollectorDFcrc)

reordered.listOfDataFramesCRC[[18]]["1002367",2]
reordered.listOfDataFramesCRC[[18]]["1002367",]

#                          V1       V2
#1002367 Prevotella_stercorea 3.588848
##############################################################################################################################

WvectorsCollectorDF<-cbind(WvectorsCollectorDFcrc,WvectorsCollectorDFh)

WvectorsCollectorDF_rescaled <-cbind(WvectorsCollectorDFcrc_rescaled,WvectorsCollectorDFh_rescaled) #

# this has been derived after rescaling the w vector
d.vec.ref_start_WvecRescaled<-cbind(d.vec.referenceH_restrictedScenario1_2, d.vec.referenceCRC_restrictedScenario1_2)
head(d.vec.ref_start_WvecRescaled)
#save(WvectorsCollectorDF,WvectorsCollectorDF_rescaled,d.vec.ref_start_WvecRescaled,file="./RR/data2PairwiseCohort_SmatRelease2023.rda")

setwd("~/deconvolve_github_persicomaria/FULL/codechuncks/RR_Tue13May2025/")


load("../DataRR/Smat_reverseB.rda")
load("../DataRR/newNAMSnewNAMSinv.rda")
#dim(Smat)
Smat<-S_reverseB
dim(Smat)
#[1] 3578  317
colnames(Smat)[which(duplicated(colnames(Smat)))]
#[1] "1123263"MP "411465"MP  "469606"MP  "469618"  "469621"  "562982"  "596315" 

which(duplicated(colnames(Smat)))
# 296 299 306 311 312 315 316
newNAMS[colnames(Smat)[which(duplicated(colnames(Smat)))]]
#               1123263                        411465                        469606                        469618 
#"Solobacterium_moorei"            "Parvimonas_micra"     "Fusobacterium_nucleatum"        "Fusobacterium_varium" 
#                       469621                        562982                        596315 
#"Fusobacterium_periodonticum"         "Gemella_morbillorum" "Peptostreptococcus_stomatis" 

bact.release2024.dupl<-colnames(Smat)[which(duplicated(colnames(Smat)))]
load("../DataRR/Smat23.rda")

Smat1<-Smat[,-which(duplicated(colnames(Smat)))]
dim(Smat1)
#[1] 3578  310

idx.remove=which(colnames(Smat1) %in% bact.release2024.dupl)
#> idx.remove
#[1]  23  81 122 126 127 172 186
which(colnames(Smat) == colnames(Smat1)[23])
# 23 296
identical(Smat[,296],Smat23[,colnames(Smat1)[23]])
# TRUE
which(colnames(Smat) == colnames(Smat1)[81])
# 81 299
identical(Smat[,299],Smat23[,colnames(Smat1)[81]])
# TRUE
Smat2<-Smat1[-idx.remove]
Smat3<-cbind(Smat2,Smat23[,bact.release2024.dupl])
dim(Smat3)
Smat<-Smat3

# how did I derive this?
load("../Data/reordered.listOfDataFramesBoth.rda")

# HEALTHY
d.vec.referenceH_restrictedScenario1_2=matrix(0,dim(Smat)[1],length(reordered.listOfDataFramesH),dimnames = list(rownames(Smat)))
d.vec.referenceCRC_restrictedScenario1_2=matrix(0,dim(Smat)[1],length(reordered.listOfDataFramesCRC))

WvectorsCollectorDFh<-matrix(0,dim(Smat)[2],length(reordered.listOfDataFramesH) )
#WvectorsCollector.h<-list()

for(l in 1:length(reordered.listOfDataFramesH)){
  #
  heaString<-paste('hea',l,sep="")
  cat(heaString,"\n")
  WvectorsCollector.h[[heaString]]<-list()
  
  idxActiveSpeciesH=which(reordered.listOfDataFramesH[[l]]$ V2!=0) 
  
  COMMON2=intersect(colnames(Smat),rownames(reordered.listOfDataFramesH[[l]])[idxActiveSpeciesH] )
  #
  
  d.vec.referenceH_restrictedScenario1_2[,l] = as.matrix(Smat[,COMMON2])%*%as.matrix(reordered.listOfDataFramesH[[l]][COMMON2,2])#
  tmp.vec<-rep(0,dim(Smat)[2])
  names(tmp.vec)<-colnames(Smat)
  idx<-which(names(tmp.vec) %in% COMMON2)
  WvectorsCollector.h[[heaString]]<-tmp.vec[idx]<-reordered.listOfDataFramesH[[l]][COMMON2,2]
  cat(length(WvectorsCollector.h[[heaString]]),"\n",length(tmp.vec),"\n")
  #WvectorsCollector.DFh<-WvectorsCollector.DFh[[heaString]]
  #WvectorsCollectorDFh<-cbind(WvectorsCollectorDFh,tmp.vec)
  WvectorsCollectorDFh[,l]<-tmp.vec
}

rownames(d.vec.referenceH_restrictedScenario1_2)<-rownames(Smat)
colnames(d.vec.referenceH_restrictedScenario1_2)<-paste0('hea',1:32)
#View(d.vec.referenceH_restrictedScenario1_2)
dim(d.vec.referenceH_restrictedScenario1_2)
colnames(WvectorsCollectorDFh)<-paste0('hea',1:32)
rownames(WvectorsCollectorDFh)<-colnames(Smat)

# CRC 
#WvectorsCollector.crc<-list()


WvectorsCollectorDFcrc<-matrix(0,dim(Smat)[2],length(reordered.listOfDataFramesCRC) )
for(m in 1:length(reordered.listOfDataFramesCRC)){
  #
  patString<-paste('pat',m,sep="")
  cat(patString,"\n")
  WvectorsCollector.crc[[patString]]<-list()
  
  idxActiveSpeciesCRC=which(reordered.listOfDataFramesCRC[[m]]$ V2!=0) 
  COMMON3=intersect(colnames(Smat),rownames(reordered.listOfDataFramesCRC[[m]])[idxActiveSpeciesCRC] )
  
  d.vec.referenceCRC_restrictedScenario1_2[,m] = as.matrix(Smat[,COMMON3])%*%as.matrix(reordered.listOfDataFramesCRC[[m]][COMMON3,2])#
  
  tmp.vec<-rep(0,dim(Smat)[2])
  names(tmp.vec)<-colnames(Smat)
  idx<-which(names(tmp.vec) %in% COMMON3)
  WvectorsCollector.crc[[patString]]<-tmp.vec[idx]<-reordered.listOfDataFramesCRC[[m]][COMMON3,2]
  cat(length(WvectorsCollector.crc[[patString]]),"\n",length(tmp.vec),"\n")
  WvectorsCollectorDFcrc[,m]<-tmp.vec
 # WvectorsCollectorDFcrc<-cbind(WvectorsCollectorDFcrc,tmp.vec)
}
rownames(d.vec.referenceCRC_restrictedScenario1_2)<-rownames(Smat)
colnames(d.vec.referenceCRC_restrictedScenario1_2)<-paste0('pat',1:22)
#View(d.vec.referenceCRC_restrictedScenario1_2)#[which(rowSums(d.vec.referenceCRC_restrictedScenario1_2) != 0),])

#Wvectors.crc<-do.call(cbind,WvectorsCollector.crc)
#dim(Wvectors.crc)
rownames(WvectorsCollectorDFcrc)<-colnames(Smat)
colnames(WvectorsCollectorDFcrc)<-paste0('pat',1:22)

##############################################################################################################################
WvectorsCollectorDF<-cbind(WvectorsCollectorDFcrc,WvectorsCollectorDFh)
d.vec.references<-cbind(d.vec.referenceH_restrictedScenario1_2, d.vec.referenceCRC_restrictedScenario1_2)

save(WvectorsCollectorDF,d.vec.references,file="data2PairwiseCohort.rda")

####################################################### check ################################################################
dim(d.vec.referenceCRC_restrictedScenario1_2)
#[1] 3578   22
dim(d.vec.referenceH_restrictedScenario1_2)
#[1] 3578   32

dim(d.vec.references)
#Wvectors.both<-do.call(cbind,WvectorsCollector)
dim(WvectorsCollectorDF)
View(WvectorsCollectorDF)

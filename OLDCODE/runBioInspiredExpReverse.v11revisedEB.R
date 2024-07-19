#### first you have to find the set overlap wirbel tanoue (seven bacteria, see R script checkIfDisjoReverseInt.R )
# second set overlap wirbel probiotics (only one bacteria, see R script checkIfDisjoReverseInt.R ) )
#length(intersect(c( "435591", "411479", "483217" ,"762982", "657322" ,"UP000004923" ,"UP000002861"),colnames(SmatTgtQSexp)))
# ok!
#intersect(c(  "626939" ,"435590"),colnames(SmatTgtQSexp))
#colnames(SmatTgtQSexp)

# THE OVERLAPS HAVE BEEN EVALUATED BASED ON TAXON IDS NOW WE WANT CORRESPONDING SCIENTIFIC NAMES OF "IN COMMON" AND OF "SETDIFFS"
#length(intersect(Probiotics10.ncbitxids,wirbelmapped2agoraNCBItaxonIDs))
#intersect(Probiotics10.ncbitxids,wirbelmapped2agoraNCBItaxonIDs)
#Lactiplantibacillus plantarum (strain JDM1) ncbi taxon id:644042
#intersect(tanoue15.ncbitxids,wirbelmapped2agoraNCBItaxonIDs)
#[1] "435591" "411479" "483217" "762982" "657322" "626939:UP000004923" "435590:UP000002861"
rm(list=ls())
ls()
#setwd("/run/user/1000/gvfs/smb-share:server=ces-hsm.cerit-sc.cz,share=export/home/40822/000020-Shares/999990-rcxag/Projects/1_Internal/1_MethodDevelopment/deconvolve_FULLvignette-main/")

setwd("~/deconvolve_github_persicomaria/FULL/codechuncks/") #"~/deconvolve_github_persicomaria/FULL/codechuncks/"
load("Data/S.mat.keep.ntarget.nsou.QS.rda")
ls()
#[1] "SmatSouQSexp" "SmatTgtQSexp"
dim(SmatTgtQSexp)
#3578   15 Tanoue set

dim(SmatSouQSexp)
#[1] 3578  296

load("Data/probiotics.10.rda")
probiotics
#[1] "316435"      "252598"      "644042"      "UP000307517" "2100482"     "1256225"     "326425"      "405566"      "1408260"    
#[10] "1042402" 

"%w/o%" <- function(x, y) x[!x %in% y] #--  x without y

bacteria.wirbel.withoutProbiotics= colnames(SmatSouQSexp) %w/o% probiotics
length(bacteria.wirbel.withoutProbiotics)
# 286
tanoueOVERLAPwirbel=c( "435591", "411479", "483217" ,"762982", "657322" ,"UP000004923" ,"UP000002861")

intersect(bacteria.wirbel.withoutProbiotics,tanoueOVERLAPwirbel)
#character(0)
intersect(bacteria.wirbel.withoutProbiotics,"644042") # I want to add this because belongs to Wirbel's cohort (Wirbel mapped on AGORA773)
#character(0)
bacteria.exp1.expreverse1=c(bacteria.wirbel.withoutProbiotics,"644042",tanoueOVERLAPwirbel )
length(bacteria.exp1.expreverse1)
# 294 
S.mat<-cbind(SmatSouQSexp[,c(bacteria.wirbel.withoutProbiotics,"644042")],SmatTgtQSexp[,tanoueOVERLAPwirbel])
dim(S.mat)

Smat23<-read.table("Data/Smatrix23Strain.1br.csv",header=T,sep="\t",check.names = F)
dim(Smat23)
length(colnames(Smat23))
colnames(Smat23)
rownames(Smat23)<-  Smat23[,1]
Smat23<-Smat23[,-1]
dim(Smat23)
#save(Smat23,file="/home/maria/deconvolve_github_persicomaria/deconvolve_FULLvignette/Data/Smat_23Extras.rda")

load("Data/Smat_Wirbel_segata2019_16fusobac.rda")

#S.extrasFor1br.mat=read.csv("/home/maria/deconvolve_newgithub/deconvolve_FULLvignette/Data/Smat_Wirbel_segata2019_16fusobac.rda"
#                            ,sep="\t",
#                            header=T,
#                            check.names=F) #check.names is extremely important !!!!!!!!!!!!!!!!!!!!!!!!!!!!

#dim(S.extrasFor1br.mat)
#rownames(S.extrasFor1br.mat)<-S.extrasFor1br.mat[,1]
#S.extrasFor1br.mat<-S.extrasFor1br.mat[,-1]
#dim(S.extrasFor1br.mat)
#colnames(S.extrasFor1br.mat)

#S.mat<-cbind(S.extrasFor1br.mat,S.mat)
dim(S.mat)
#[1] 3578  317
head(colnames(S.mat))

#save(S.mat,file="/home/maria/deconvolve_github_persicomaria/deconvolve_FULLvignette/Data/Smat_Wirbel_segata2019_16fusobac.rda")

###################################### pairing #######################################################################
################################## find closest prototype ###############################################################

load("Data/reordered.listOfDataFramesBoth.rda")
# or load("~/Deconvolve/Data/WirbelAsListOfDFwithTXNids.rda")

# this is useless because MAIN function for Deconvolve actually generates dref ReverseInternally...but I can use this part of the script as test for MAIN function
d.vec.referenceH_restrictedScenario1_2<-matrix(0,dim(S.mat)[1],length(reordered.listOfDataFramesH),dimnames = list(rownames(S.mat)))
d.vec.referenceCRC_restrictedScenario1_2<-matrix(0,dim(S.mat)[1],length(reordered.listOfDataFramesCRC))

for(l in 1:length(reordered.listOfDataFramesH)){
  #this is character 
  
  idxActiveSpeciesH=which(reordered.listOfDataFramesH[[l]]$ V2!=0) 
  
  COMMON2=intersect(colnames(S.mat),rownames(reordered.listOfDataFramesH[[l]])[idxActiveSpeciesH] )
  #COMMONX=intersect(colnames(S.mat),rownames(reordered.listOfDataFramesH[[l]])[idxActiveSpeciesH] )
  
  d.vec.referenceH_restrictedScenario1_2[,l] = as.matrix(S.mat[,COMMON2])%*%as.matrix(reordered.listOfDataFramesH[[l]][COMMON2,2])#
}

rownames(d.vec.referenceH_restrictedScenario1_2)<-rownames(S.mat)
colnames(d.vec.referenceH_restrictedScenario1_2)<-paste0('pat',1:32)

# CRC 
for(m in 1:length(reordered.listOfDataFramesCRC)){
  #this is character vector
  idxActiveSpeciesCRC=which(reordered.listOfDataFramesCRC[[m]]$ V2!=0) 
  COMMON3=intersect(colnames(S.mat),rownames(reordered.listOfDataFramesCRC[[m]])[idxActiveSpeciesCRC] )
  
  d.vec.referenceCRC_restrictedScenario1_2[,m] = as.matrix(S.mat[,COMMON3])%*%as.matrix(reordered.listOfDataFramesCRC[[m]][COMMON3,2])#
}
rownames(d.vec.referenceCRC_restrictedScenario1_2)<-rownames(S.mat)
colnames(d.vec.referenceCRC_restrictedScenario1_2)<-paste0('pat',1:22)
#View(d.vec.referenceCRC_restrictedScenario1_2[which(rowSums(d.vec.referenceCRC_restrictedScenario1_2) != 0),])

dim(d.vec.referenceCRC_restrictedScenario1_2)
#[1] 3578   22
dim(d.vec.referenceH_restrictedScenario1_2)
#[1] 3578   32
head(d.vec.referenceH_restrictedScenario1_2)

############################ THEN GENERATE APPROPRIATE D REFERENCES ############################
prototype_scenario1_2_reverse=vector("numeric",length=32)
diff_list<-list()

for(k in 1:dim(d.vec.referenceH_restrictedScenario1_2)[2]){ # d.vec.referenceCRC_restrictedScenario1_2
  
  VecToExtractMinimum=vector("numeric",length=22)
  for(j in 1:dim(d.vec.referenceCRC_restrictedScenario1_2)[2]){
    
    Diff<-as.matrix(d.vec.referenceCRC_restrictedScenario1_2[,j])-as.matrix(d.vec.referenceH_restrictedScenario1_2[,k])
    VecToExtractMinimum[j]=norm(Diff,"F")
    diff_list[[paste0(k,"_",j)]]=Diff
    
    #rm(Diff)
  }
  
  idxMin=which(VecToExtractMinimum==min(VecToExtractMinimum))
  prototype_scenario1_2_reverse[k]=idxMin 
  
}
prototype_scenario1_2_reverse
#  [1] 12 10 13  4  9  1  8  4  4  4 15  7  4  4 16 16 18  7 17  9  9 13  8  4  9 10  3 17  7 21 10 16
save(prototype_scenario1_2_reverse,file="/home/maria/deconvolve_github_persicomaria/deconvolve_FULLvignette/Data/prototype_scenario1_2_reverse_afterKOSbySPEnorm.rda")


##############################################################################################
#cvxrCall(Smat_new,dVec,l,a)
cvxrCallWrapper2 = function(Smat,wstart,wref) { # it can be also a mock community
  #### main (wrapper for cvxrCall)
  # deupMeann per patient 
  
  #the pairing between the predicted metabolome of a certain patient 
  # with its closest prototype is assumed to have already take place
  
  # letter R in string "commonSpeciesR" stands for reference
  
  # substring SC in "commonSpeciesSC" stands for starting community;
  
  # if you wish to pursue ReverseIntervention in silico, then you have to imagine 
  # your wstart community as wpatient + some zeroed probiotics entries;
  # these zeroed positions in vector wstart, constitute what you ask cvx to estimate 
  #(i.e. probiotics is a species set with initial relative abundance set to 0; some of them
  # can be selected and provided as output of function cvxcall)
  
  l=0
  a=0
  
  pathForSRC="./src/"
  
  #cvxrCall_scenario3_3constraReverseInts.R was originally developed by MP and EB Tue 6-6-23, inspired by a chat with chatGBT; 
  #EB and MP decided then to use this function for all the scenarios (sce1,sce2,sce 3)
  
  cvxcall=paste(pathForSRC,"cvxrCall_EB.R",sep="")#cvxrCall_scenario1_2_3constraints.R
  #whatpostproc=paste(pathForSRC,"wHatPostProcessing.R",sep="") #removes very small species
  
  source(cvxcall)
  #source(whatpostproc)
  
  thresWHATPostProc=10^-4
  
  output<-list()
  
  commonSpeciesR<-intersect(colnames(Smat), names(wref)) 
  commonSpeciesSC <- intersect(colnames(Smat), names(wstart)) 
  
  #dref = as.matrix(Smat[,commonSpeciesR]) %*% as.matrix(wref[which(names(wref) %in% commonSpeciesR)])
  dref = as.matrix(Smat[,commonSpeciesR]) %*% as.matrix(wref[commonSpeciesR])
  names(dref)<-rownames(Smat)
  #dstart = as.matrix(Smat[,commonSpeciesSC]) %*% as.matrix(wstart[which(names(wstart) %in% commonSpeciesSC) ])  
  dstart = as.matrix(Smat[,commonSpeciesSC]) %*% as.matrix(wstart[commonSpeciesSC])  
  names(dstart)<-rownames(Smat)
  
  #cvx call
  wHat_ReverseORReverseInt<-cvxrCall(Smat[,commonSpeciesSC],dref,l,a) #cvxrCall(Smat[,commonSpeciesSC],dref,"yes") #cvxrCall(Smat_new,dVec,l,a)
  #result=list()   
  
  #Smat<-as.matrix(SmatHealthyIndSpeciesPlusReverseIntervention[,intersect(colnames(Smat), names(wstart_alternative))])
  #p=dim(Smat)[2]
  #p is 80 length()
  dVec=as.matrix(dref)
  #betahat <- Variable(p) 
  #objective <- Minimize(norm(Smat %*% betahat-dVec,"F")) 
  #constraReverseInt1<- betahat >= 0   
  #constraReverseInt2<- sum(abs(betahat))<=100
  #problem <- Problem(objective, constraReverseInts = list(constraReverseInt1, constraReverseInt2))  #
  #result <- solve(problem)
  #whatRaw=result$getValue(betahat)
  
  names(wHat_ReverseORReverseInt)<-commonSpeciesSC
  
  dHat_ReverseORReverseInt = as.matrix(Smat[,commonSpeciesSC]) %*% as.matrix(wHat_ReverseORReverseInt) 
  names(dHat_ReverseORReverseInt)<-rownames(Smat)
  
  output[["wHat_ReverseORReverseInt"]]<-wHat_ReverseORReverseInt
  output[["wref"]]<-wref
  output[["wstart"]]<-wstart
  output[["dHat_ReverseORReverseInt"]]<-dHat_ReverseORReverseInt
  output[["dref"]]<-dref
  output[["dstart"]]<-dstart
  output[["prederr"]]<-norm(as.matrix(dHat_ReverseORReverseInt-dref),"F")/norm(as.matrix(dref),"F")  #PredErr[i]=norm(as.matrix(dHat-d),"F")/norm(as.matrix(d),"F")
  return(output)
}

################################################################################
library(CVXR)

deconvolveResultScenario1b_Reverse<-list()
#deconvolveResultScenario2_ReverseIntervention<-list()
toplotByHindScenario1b_reverse=list()

#toTableReverse=list()

for (i in 1:32){
  heaString=paste('hea',i,sep="") 
  
  keep<-which(rownames(reordered.listOfDataFramesH[[i]]) %in% colnames(S.mat) & reordered.listOfDataFramesH[[i]]$V2>0)
  
  speciesInHealthyInd=rownames(reordered.listOfDataFramesH[[i]])[keep]
  
  wstart_Reverse<-reordered.listOfDataFramesH[[i]]$V2[keep]
  names(wstart_Reverse)<-speciesInHealthyInd 
  cat(paste(i,"_",intersect(names(wstart_Reverse), colnames(Smat23))),"\n")

  SmatHealthyIndSpecies=S.mat[,names(wstart_Reverse)]

  #dim(SmatHealthyIndSpecies) #@
  # this is 1b REVERSE SO WE ADD 23 BAD GUYS....

  EXTRAS=setdiff(colnames(Smat23),names(wstart_Reverse))
  extraSpecies=rep(0,length(EXTRAS))
  names(extraSpecies)<-EXTRAS
  
  wstart_Reverse<-c(wstart_Reverse,extraSpecies) # THE EXTRAS ARE ASSIGNED THE VALUES OF ZEROS ...WILL THIS CHANGE AFTER APPLY THE PROCEDURE?
  SmatHealthyIndSpeciesPlusExtras=cbind(SmatHealthyIndSpecies,Smat23[,EXTRAS])
  #
  keepRef=which(rownames(reordered.listOfDataFramesCRC[[prototype_scenario1_2_reverse[i]]]) %in% colnames(S.mat) & reordered.listOfDataFramesCRC[[prototype_scenario1_2_reverse[i]]]$V2>0)
  speciesInDiseasedProto=rownames(reordered.listOfDataFramesCRC[[prototype_scenario1_2_reverse[i]]])[keepRef]
  wref<-reordered.listOfDataFramesCRC[[prototype_scenario1_2_reverse[i]]]$ V2[keepRef]
  names(wref)<-speciesInDiseasedProto
  
  #vedi=list()#@
  #vedi=cvxrCallWrapper2(
  #  SmatHealthyIndSpeciesPlusExtras,# the dictionary of functions for the healthy individual closest to a certain CRC individual
  #  wstart_Reverse, # the healthy individual we want to convert in diseased individual
  #  wref)# th
  #names(vedi$wstart)
  
  ### Reverse AND adding extras bad guys to appraoch the disease
  
  deconvolveResultScenario1b_Reverse[[heaString]]<-list()
  deconvolveResultScenario1b_Reverse[[heaString]]<-cvxrCallWrapper2(
    SmatHealthyIndSpeciesPlusExtras,# the dictionary of functions for the healthy individual closest to a certain CRC individual
    wstart_Reverse, # the healthy individual we want to convert in diseased individual
    wref)# the diseased metabolome
  # data structure for arrays of PCA plots
  
  toplotByHindScenario1b_reverse[[i]]=cbind(
    as.vector(deconvolveResultScenario1b_Reverse[[heaString]][["dref"]]) , #dref dHprototype.mat[,i]
    as.vector(deconvolveResultScenario1b_Reverse[[heaString]][["dstart"]]),    #dstart  d_orig.mat[,i]
    as.vector(deconvolveResultScenario1b_Reverse[[heaString]][["dHat_ReverseORReverseInt"]])#,
    
    #as.vector(toplotByHindScenario1b_reverse[[heaString]][["dHat_ReverseORReverseInt"]])
    
  )
  
  colnames(toplotByHindScenario1b_reverse[[i]] ) <- c(paste0("dref_",heaString),
                                                     paste0("dstart_",heaString),
                                                     paste0("dhat1br_",heaString)#,
                                                     #paste0("dint_",heaString)
  )
  rownames(toplotByHindScenario1b_reverse[[i]])<-rownames(SmatHealthyIndSpecies)
  
  #col.group <- c(rep("light green", times=1), # close proto
  #              rep("black", times=1),      #orig
  #             rep("dark green", times=1),  #hat1
  #            rep("orange", times=1)#,   #hat2
  
  
  
}

load("Data/NAMSandNAMSinv.updated.rda")

save(deconvolveResultScenario1b_Reverse,file="Data/deconvolveResultScenario1b_reverse.rda")

A<-sapply(deconvolveResultScenario1b_Reverse, function(x) x$wHat[colnames(Smat23)]-x$wstart[colnames(Smat23)])
A[which(A<1E-8)]<-0
rownames(A)<-newNAMS[rownames(A)]
heatmap.2(A, symbreaks = FALSE, col=colorRampPalette(c("white","red"))(100), symkey = FALSE, trace = "none", margins = c(5,20))
heatmap.2(A[,-27], symbreaks = FALSE, col=colorRampPalette(c("white","red"))(100), symkey = FALSE, trace = "none", margins = c(5,20))


#### keep only one fusobaterium ###
deconvolveResultScenario1b_ReverseOneFuso<-list()
toplotByHindScenario1b_reverseOneFuso=list()
#sel<-colnames(Smat23)%in%names(which(newNAMS[colnames(Smat23)][grepl("Fusobacterium",newNAMS[colnames(Smat23)])]!="Fusobacterium_nucleatum_subsp_animalis_D11"))
fuso<-colnames(Smat23)[grepl("Fusobacterium",newNAMS[colnames(Smat23)])]
for (f in fuso)
{
sel<-which(colnames(Smat23)%in%fuso[which(fuso!=f)])
SmatOneFuso<-Smat23[,-sel]
newNAMS[colnames(SmatOneFuso)]
#reordered.listOfDataFramesH[f]<-list()
for (i in 1:32){
  heaString=paste('hea',i,sep="") 
  keep<-which(rownames(reordered.listOfDataFramesH[[i]]) %in% colnames(S.mat) & reordered.listOfDataFramesH[[i]]$V2>0)
  speciesInHealthyInd=rownames(reordered.listOfDataFramesH[[i]])[keep]

  wstart_Reverse<-reordered.listOfDataFramesH[[i]]$V2[keep]
  names(wstart_Reverse)<-speciesInHealthyInd 
  cat(paste(i,"_",intersect(names(wstart_Reverse), colnames(SmatOneFuso))),"\n")
  
  SmatHealthyIndSpecies=S.mat[,names(wstart_Reverse)]
  
  EXTRAS=setdiff(colnames(SmatOneFuso),names(wstart_Reverse))
  extraSpecies=rep(0,length(EXTRAS))
  names(extraSpecies)<-EXTRAS
  
  wstart_Reverse<-c(wstart_Reverse,extraSpecies) # THE EXTRAS ARE ASSIGNED THE VALUES OF ZEROS ...WILL THIS CHANGE AFTER APPLY THE PROCEDURE?
  SmatHealthyIndSpeciesPlusExtras=cbind(SmatHealthyIndSpecies,SmatOneFuso[,EXTRAS])
  #
  keepRef=which(rownames(reordered.listOfDataFramesCRC[[prototype_scenario1_2_reverse[i]]]) %in% colnames(S.mat) & reordered.listOfDataFramesCRC[[prototype_scenario1_2_reverse[i]]]$V2>0)
  speciesInDiseasedProto=rownames(reordered.listOfDataFramesCRC[[prototype_scenario1_2_reverse[i]]])[keepRef]
  wref<-reordered.listOfDataFramesCRC[[prototype_scenario1_2_reverse[i]]]$V2[keepRef]
  names(wref)<-speciesInDiseasedProto
  
  
  ### Reverse AND adding extras bad guys to appraoch the disease
  
  deconvolveResultScenario1b_ReverseOneFuso[[f]][[heaString]]<-list()
  deconvolveResultScenario1b_ReverseOneFuso[[f]][[heaString]]<-cvxrCallWrapper2(
    SmatHealthyIndSpeciesPlusExtras,# the dictionary of functions for the healthy individual closest to a certain CRC individual
    wstart_Reverse, # the healthy individual we want to convert in diseased individual
    wref)# the diseased metabolome
  # data structure for arrays of PCA plots
  
  toplotByHindScenario1b_reverseOneFuso[[f]][[i]]=cbind(
    as.vector(deconvolveResultScenario1b_ReverseOneFuso[[f]][[heaString]][["dref"]]) , #dref dHprototype.mat[,i]
    as.vector(deconvolveResultScenario1b_ReverseOneFuso[[f]][[heaString]][["dstart"]]),    #dstart  d_orig.mat[,i]
    as.vector(deconvolveResultScenario1b_ReverseOneFuso[[f]][[heaString]][["dHat_ReverseORReverseInt"]])#,
    
    #as.vector(toplotByHindScenario1b_reverseOneFuso[[heaString]][["dHat_ReverseORReverseInt"]])
    
  )
  
  colnames(toplotByHindScenario1b_reverseOneFuso[[f]][[i]] ) <- c(paste0("dref_",heaString),
                                                      paste0("dstart_",heaString),
                                                      paste0("dhat1br_",heaString)
  )
  rownames(toplotByHindScenario1b_reverseOneFuso[[f]][[i]])<-rownames(SmatHealthyIndSpecies)
 
}
} 
### end for keep only one fusobacterium ###
#exploring prediction error 

PredErrFuso<-sapply(deconvolveResultScenario1b_ReverseOneFuso, function(y) sapply(y, function(x) x$prederr))
colnames(PredErrFuso)<-newNAMS[colnames(PredErrFuso)]
heatmap.2(log10(t(PredErrFuso)), symbreaks = TRUE, col=colorRampPalette(c("blue","white","red"))(100), symkey = FALSE, trace = "none", margins = c(5,20))
heatmap.2(t(PredErrFuso)[,-27], scale="col", symbreaks = FALSE, col=colorRampPalette(c("white","red"))(100), symkey = FALSE, trace = "none", margins = c(5,20))

heatmap.2(t((PredErrFuso-PredErrFuso[,1])[-27,]), symbreaks = FALSE, col=colorRampPalette(c("white","red"))(100), symkey = FALSE, trace = "none", margins = c(5,20))
heatmap.2(t((PredErrFuso-PredErrFuso[,1])), symbreaks = FALSE, col=colorRampPalette(c("white","red"))(100), symkey = FALSE, trace = "none", margins = c(5,20))

########## Now keeping only Fuso animalis D11 and russii ATCC 25533 and removing each of the species one by one ###

deconvolveResultScenario1b_ReverseOneByOne<-list()
toplotByHindScenario1b_reverseOneByOne=list()
#sel<-colnames(Smat23)%in%names(which(newNAMS[colnames(Smat23)][grepl("Fusobacterium",newNAMS[colnames(Smat23)])]!="Fusobacterium_nucleatum_subsp_animalis_D11"))
fuso<-colnames(Smat23)[grepl("Fusobacterium",newNAMS[colnames(Smat23)])]

selfin<-c(fuso[which(newNAMS[fuso]%in%c("Fusobacterium_russii_ATCC_25533","Fusobacterium_nucleatum_subsp_animalis_D11"))], colnames(Smat23)[!colnames(Smat23)%in%fuso])
SmatFin<-Smat23[,selfin]
for (f in c("orig",selfin))
{
  if(f!="orig"){sel<-which(colnames(SmatFin)%in%selfin[which(selfin!=f)])
  SmatOneByOne<-SmatFin[,sel]
  }else{SmatOneByOne<-SmatFin}
  newNAMS[colnames(SmatOneByOne)]
  #reordered.listOfDataFramesH[f]<-list()
  for (i in 1:32){
    heaString=paste('hea',i,sep="") 
    keep<-which(rownames(reordered.listOfDataFramesH[[i]]) %in% colnames(S.mat) & reordered.listOfDataFramesH[[i]]$V2>0)
    speciesInHealthyInd=rownames(reordered.listOfDataFramesH[[i]])[keep]
    
    wstart_Reverse<-reordered.listOfDataFramesH[[i]]$V2[keep]
    names(wstart_Reverse)<-speciesInHealthyInd 
    cat(paste(i,"_",intersect(names(wstart_Reverse), colnames(SmatOneByOne))),"\n")
    
    SmatHealthyIndSpecies=S.mat[,names(wstart_Reverse)]
    
    EXTRAS=setdiff(colnames(SmatOneByOne),names(wstart_Reverse))
    extraSpecies=rep(0,length(EXTRAS))
    names(extraSpecies)<-EXTRAS
    
    wstart_Reverse<-c(wstart_Reverse,extraSpecies) # THE EXTRAS ARE ASSIGNED THE VALUES OF ZEROS ...WILL THIS CHANGE AFTER APPLY THE PROCEDURE?
    SmatHealthyIndSpeciesPlusExtras=cbind(SmatHealthyIndSpecies,SmatOneByOne[,EXTRAS])
    #
    keepRef=which(rownames(reordered.listOfDataFramesCRC[[prototype_scenario1_2_reverse[i]]]) %in% colnames(S.mat) & reordered.listOfDataFramesCRC[[prototype_scenario1_2_reverse[i]]]$V2>0)
    speciesInDiseasedProto=rownames(reordered.listOfDataFramesCRC[[prototype_scenario1_2_reverse[i]]])[keepRef]
    wref<-reordered.listOfDataFramesCRC[[prototype_scenario1_2_reverse[i]]]$V2[keepRef]
    names(wref)<-speciesInDiseasedProto
    
    
    ### Reverse AND adding extras bad guys to appraoch the disease
    
    deconvolveResultScenario1b_ReverseOneByOne[[f]][[heaString]]<-list()
    deconvolveResultScenario1b_ReverseOneByOne[[f]][[heaString]]<-cvxrCallWrapper2(
      SmatHealthyIndSpeciesPlusExtras,# the dictionary of functions for the healthy individual closest to a certain CRC individual
      wstart_Reverse, # the healthy individual we want to convert in diseased individual
      wref)# the diseased metabolome
    # data structure for arrays of PCA plots
    
    toplotByHindScenario1b_reverseOneByOne[[f]][[i]]=cbind(
      as.vector(deconvolveResultScenario1b_ReverseOneByOne[[f]][[heaString]][["dref"]]) , #dref dHprototype.mat[,i]
      as.vector(deconvolveResultScenario1b_ReverseOneByOne[[f]][[heaString]][["dstart"]]),    #dstart  d_orig.mat[,i]
      as.vector(deconvolveResultScenario1b_ReverseOneByOne[[f]][[heaString]][["dHat_ReverseORReverseInt"]])#,
      
      #as.vector(toplotByHindScenario1b_reverseOneByOne[[heaString]][["dHat_ReverseORReverseInt"]])
      
    )
    
    colnames(toplotByHindScenario1b_reverseOneByOne[[f]][[i]] ) <- c(paste0("dref_",heaString),
                                                                    paste0("dstart_",heaString),
                                                                    paste0("dhat1br_",heaString)
    )
    rownames(toplotByHindScenario1b_reverseOneByOne[[f]][[i]])<-rownames(SmatHealthyIndSpecies)
    
  }
} 
### exploring prediction error ###
PredErrOneByOne<-sapply(deconvolveResultScenario1b_ReverseOneByOne, function(y) sapply(y, function(x) x$prederr))
colnames(PredErrOneByOne)<-paste0("removed ",newNAMS[colnames(PredErrOneByOne)])
heatmap.2(log10(t(PredErrOneByOne)), symbreaks = TRUE, col=colorRampPalette(c("blue","white","red"))(100), symkey = FALSE, trace = "none", margins = c(5,20))
heatmap.2(t(PredErrOneByOne[,-10]), scale="col", symbreaks = TRUE, col=colorRampPalette(c("blue","white","red"))(100), symkey = FALSE, trace = "none", margins = c(5,20))

heatmap.2(t((PredErrOneByOne-PredErrOneByOne[,10])[,-10]), symbreaks = FALSE, col=colorRampPalette(c("white","red"))(100), symkey = FALSE, trace = "none", margins = c(5,20))
heatmap.2(t((PredErrOneByOne-PredErrOneByOne[,10])[-27,-10]), symbreaks = FALSE, col=colorRampPalette(c("white","red"))(100), symkey = FALSE, trace = "none", margins = c(5,20))

## exploring coefficients - all of them ##
res<-list()
for (j in names(deconvolveResultScenario1b_ReverseOneByOne$`1278306`))
{
wHatOneByOne<-lapply(deconvolveResultScenario1b_ReverseOneByOne, function(y) y[[j]]$wHat)
tmp<-matrix(NA, nrow=length(names(wHatOneByOne$orig)), ncol=10)
rownames(tmp)<-names(wHatOneByOne$orig)
l=0
  for (k in names(wHatOneByOne))
  {
    l=l+1
  tmp[names(wHatOneByOne[[k]]),l]<-wHatOneByOne[[k]]
  }
rownames(tmp)<-newNAMS[rownames(tmp)]
colnames(tmp)<-c(paste0("removed ",newNAMS[names(wHatOneByOne)][-10]),"orig")
res[[j]]<-tmp
}

A<-res$hea2
A[A<1e-08]<-0
A<-A[-which(rowSums(A, na.rm=T)<1e-3),]

heatmap.2(t(A[-which(rownames(A)=="Faecalibacterium_prausnitzii"),]), symbreaks = FALSE, col=colorRampPalette(c("white","red"))(100), symkey = FALSE, trace = "none", margins = c(15,25))
heatmap.2(t(A[-which(rownames(A)=="Eubacterium_rectale"),]), symbreaks = FALSE, col=colorRampPalette(c("white","red"))(100), symkey = FALSE, trace = "none", margins = c(15,25))
heatmap.2(t(A), symbreaks = FALSE, col=colorRampPalette(c("white","red"))(100), symkey = FALSE, trace = "none", margins = c(15,25))
heatmap.2(A[-12,], symbreaks = FALSE, col=colorRampPalette(c("white","red"))(100), symkey = FALSE, trace = "none", margins = c(15,25))


## plotting differences wHat-wStart ##

resDiff<-list()
for (j in names(deconvolveResultScenario1b_ReverseOneByOne$`1278306`))
{
  wDiffOneByOne<-lapply(deconvolveResultScenario1b_ReverseOneByOne, function(y) {r<-y[[j]]$wHat-y[[j]]$wstart; rownames(r)<-names(y[[j]]$wHat); return(r)})
  tmp<-matrix(NA, nrow=length(names(deconvolveResultScenario1b_ReverseOneByOne$orig[[j]]$wHat_ReverseORReverseInt)), ncol=10)
  rownames(tmp)<-names(deconvolveResultScenario1b_ReverseOneByOne$orig[[j]]$wHat_ReverseORReverseInt)
  l=0
  for (k in names(wDiffOneByOne))
  {
    l=l+1
    tmp[rownames(wDiffOneByOne[[k]]),l]<-wDiffOneByOne[[k]]
  }
  rownames(tmp)<-newNAMS[rownames(tmp)]
  colnames(tmp)<-c(paste0("removed ",newNAMS[names(wDiffOneByOne)][-10]),"orig")
  resDiff[[j]]<-tmp
}

for (i in names(resDiff))
{
A<-resDiff[[i]]
pdf(paste0("Results/diff_what_wstart_leave_one_out_heatmap_",i,".pdf"), height=20, width=10)
heatmap.2(A, symbreaks = TRUE, col=colorRampPalette(c("blue","white","red"))(61), symkey = TRUE, trace = "none", margins = c(15,25))
dev.off()
}


allnams<-c()
for (i in names(resDiff))
{
allnams<-union(allnams, rownames(resDiff[[i]]))
}

orig_res_diff<-matrix(NA, length(allnams), 32)
rownames(orig_res_diff)<-allnams
l=0
for (i in names(resDiff))
{
  l=l+1
  orig_res_diff[rownames(resDiff[[i]]),l]<-resDiff[[i]][,"orig"]
}
colnames(orig_res_diff)<-names(resDiff)

orig_res_diff[which(is.na(orig_res_diff))]<-0

pdf("Results/all_diffs_origs.pdf", width=10, height=30)
heatmap.2(orig_res_diff, symbreaks = TRUE, col=colorRampPalette(c("blue","white","red"))(61), symkey = TRUE, trace = "none", margins = c(5,25))
dev.off()
pdf("Results/all_diffs_origs_reduced.pdf", width=10, height=20)
heatmap.2(orig_res_diff[-which(abs(rowSums(orig_res_diff))<1),], symbreaks = TRUE, col=colorRampPalette(c("blue","white","red"))(61), symkey = TRUE, trace = "none", margins = c(5,25))
dev.off()

########################## end for removing one by one ######################


### exploring PCA plot of fusobacteria
pcares<-prcomp(t(as.matrix(SmatPlot)))
plot(pcares$x, xlim=c(-20,40), ylim=c(-7,15))
text(pcares$x, labels = colnames(SmatPlot))

unlist(lapply(deconvolveResultScenario1b_Reverse, function(x) which(grepl("Fusobac",newNAMS[names(x$wref)]))))
unlist(lapply(deconvolveResultScenario1b_Reverse, function(x) which(grepl("Fusobacterium_nucleatum",newNAMS[names(x$wref)]))))
unlist(lapply(deconvolveResultScenario1b_Reverse, function(x) which(grepl("Fusobacterium_nucleatum",newNAMS[names(x$wstart)]))))
unlist(lapply(deconvolveResultScenario1b_Reverse, function(x) which(grepl("Fusobacterium_nucleatum",newNAMS[names(x$wHat)]))))

unlist(lapply(deconvolveResultScenario1b_Reverse, function(x) which(grepl("Gemella",newNAMS[names(x$wstart)]))))

lapply(deconvolveResultScenario1b_Reverse, function(x) intersect(colnames(Smat23),names(x$wHat)[which(x$wHat > 0.5)])) 

newNAMS[names(deconvolveResultScenario1b_Reverse[["hea32"]]$wHat_ReverseORReverseInt)[
  which(deconvolveResultScenario1b_Reverse[["hea32"]]$wHat_ReverseORReverseInt[,1] >0.5)]]


vedi=as.vector(names(deconvolveResultScenario1b_Reverse[["hea32"]]$wHat_ReverseORReverseInt)[
  which(deconvolveResultScenario1b_Reverse[["hea32"]]$wHat_ReverseORReverseInt[,1] >0.5)]
  )
intersect(vedi,colnames(Smat23))
newNAMS[intersect(vedi,colnames(Smat23))]

#1123263                                      1278306                                       556264 
#"Solobacterium_moorei"            "Fusobacterium_russii_ATCC_25533" "Fusobacterium_nucleatum_subsp_animalis_D11" 

lapply(deconvolveResultScenario1b_Reverse, function(x) intersect(colnames(Smat23),names(x$wHat)[which(x$wHat>0.5)]))
lapply(deconvolveResultScenario1b_Reverse, function(x) intersect(colnames(Smat23),names(x$wref)))
#$hea29
#character(0)

#$hea30
#[1] "1123263" "1278306" "556264" 

#$hea31
#[1] "1123263" "1278306" "556264" 

#$hea32
#[1] "1123263" "1278306" "556264" 

lapply(deconvolveResultScenario1b_Reverse, function(x) intersect(colnames(Smat23),names(x$wref)[which(x$wref > 0.5)]))
#$hea29
#character(0)

#$hea30
#character(0)

#$hea31
#character(0)

#$hea32
#character(0)

#head(toplotByHindScenario1b_reverse[[i]])
#         dref_hea32 dstart_hea32 drebal_hea32
#C00469   0.000000   0.00000000    0.0000000
#C00084   0.000000   0.01842088    0.7700717
#C00473  -2.075876  -5.58450632   -2.3837924
#C00376   0.000000   0.00000000    0.0000000
#C05577   0.000000   0.00000000    0.0000000
#C05576   0.000000   0.00000000    0.0000000

save(deconvolveResultScenario1b_Reverse,file="~/deconvolve_github_persicomaria/deconvolve_FULLvignette/Data/deconvolveResultScenario1b_Reverse.rda")

### visualize the alternative Drefs on the PCs space, then extract most contributing loadings (alias chemical compounds)
load("~/Deconvolve/Data/CHEMnamsKEGGCMPDwithGlycansWithInv.rda")
library(PCAtools)

pcatoolsRes=list()
loadingsPC1PC2=list()
loadingsPC2PC3=list()

for (i in 1:32){
  NEWdataDvectors= t(as.matrix(toplotByHindScenario1b_reverse[[i]]))  
  #NEWdataDvectors[,1:5]
  #              C00469     C00084    C00473 C00376 C05577
  #dref_hea32        0 0.00000000 -2.075876      0      0
  #dstart_hea32      0 0.01842088 -5.584506      0      0
  #drebal_hea32      0 0.77007171 -2.383792      0      0
  
  groups <-rep(0, dim(NEWdataDvectors)[1])
  
  groups[1]<-"black" # the metabolic potential for the closest diseased patient (CRC patient)
  
  groups[2]<-"lightgreen" # the metabolic potential for originally healthy individual
  
  groups[3]<-"brown" #the metabolic potential for the individual who shifted towards the disease
  
  names(groups)<-rownames(NEWdataDvectors)
  
  mymetadata=data.frame('groups'=groups)
  
  pcadata <-as.matrix(toplotByHindScenario1b_reverse[[i]]) 
  
  #-- removing the lower 10% of variables based on variance
  pcatoolsRes[[i]] <- pca(pcadata, metadata = mymetadata, removeVar = 0.1)
  rownames(pcatoolsRes[[i]]$loadings)<-rownames(pcatoolsRes[[i]]$loadings)
  
  pcatoolsRes[[i]][["plot"]]=list()
  
  minV<-ceiling(min(pcatoolsRes[[i]]$rotated[,1:2]))
  maxV<-floor(max(pcatoolsRes[[i]]$rotated[,1:2]))
  
  pl<-biplot(pcatoolsRes[[i]],
             showLoadings = T,
             labSize = 3,
             pointSize = 3,
             sizeLoadingsNames = 3,
             max.overlaps = 16,
             
             lab=c(paste0('drefPatient_',prototype_scenario1_2_reverse[i]),
                   paste0('dstart_',i),
                   paste0('dperturbed_',i)
             ), 
             colLoadingsArrows="grey", 
             colby = 'groups',
             colkey = c(black = "black", lightgreen = 'lightgreen',brown='brown'),
               ylim=c(minV-10, maxV+10),
               xlim=c(minV-10, maxV+10)
  )
  pcatoolsRes[[i]][["plot"]]<-pl
  #plot(p1)
  
  
  #loadingsPC1PC2.usetCHEMnam[[i]]=list()
  #loadingsPC1PC2.usetCHEMnam[[i]][["usetCHEMnam"]]<-
  
  #plotloadings(pcatoolsRes[[i]],  #pointSize = 3,
  #             labSize = 3,
  #             shapeSizeRange = c(1, 10),
  #             components = getComponents(pcatoolsRes[[i]], c(1,2)),
  #             rangeRetain = 0.1, absolute = FALSE,
  #             col = c('black', 'pink', 'red4'),
  #             drawConnectors = TRUE) + coord_flip()
  
  loadingsPC1PC2[[i]]<-plotloadings(pcatoolsRes[[i]],  #pointSize = 3,
                                    #labSize = 2,
                                    shapeSizeRange = c(1, 10),
                                    components = getComponents(pcatoolsRes[[i]], c(1,2)),
                                    rangeRetain = 0.1, absolute = FALSE,
                                    col = c('black', 'pink', 'red4'),
                                    drawConnectors = TRUE, labSize = 2) + coord_flip()
  
  cmpdsAsPC1PC2LdgsReverseDrefDstartDhat<-unique(loadingsPC1PC2[[i]]$data$var)
  #loadingsPC1PC2.usetCHEMnam[[i]]<-list()
  loadingsPC1PC2[[i]][["usetCHEMnam"]]<-cmpdsAsPC1PC2LdgsReverseDrefDstartDhat
  keggcmpds.tmp=as.vector(CHEMnamsKEGGCMPD[cmpdsAsPC1PC2LdgsReverseDrefDstartDhat])
  loadingsPC1PC2[[i]][["usetKEGGcmpdIDs"]]<-keggcmpds.tmp
  #cmpdsAsPC1PC2LdgsReverseDrefDstartDhat<-unique(cmpdsAsPC1PC2LdgsReverseDrefDstartDhat)
  #
  #
  #length(cmpdsAsPC1PC2LdgsReverseDrefDstartDhat)
  # 20
  #save(keggcmpds.tmp, file="cmpdsAsPC1PC2LdgsReverseDrefDstartDhat.rda")
  
  ############################### loadings from PC2 and PC3
  #plotloadings(pcatoolsRes[[i]],  #pointSize = 3,
  #             labSize = 3,
  #             shapeSizeRange = c(1, 10),
  #             components = getComponents(pcatoolsRes[[i]], c(2,3)),
  #             rangeRetain = 0.01, absolute = FALSE,
  #             col = c('black', 'pink', 'red4'),
  #             drawConnectors = TRUE) + coord_flip()
  
  loadingsPC2PC3[[i]]<-plotloadings(pcatoolsRes[[i]],  #pointSize = 3,
                                    #labSize = 2,
                                    shapeSizeRange = c(1, 10),
                                    components = getComponents(pcatoolsRes[[i]], c(2,3)),
                                    rangeRetain = 0.01, absolute = FALSE,
                                    col = c('black', 'pink', 'red4'),
                                    drawConnectors = TRUE, labSize = 2) 
  
  cmpdsAsPC2PC3LdgsReverseDrefDstartDhat<-unique(loadingsPC2PC3[[i]]$data$var)
  #loadingsPC2PC3[[i]][["usetCHEMnam"]]<-list()
  loadingsPC2PC3[[i]][["usetCHEMnam"]]<-cmpdsAsPC2PC3LdgsReverseDrefDstartDhat
  keggcmpds.tmp=as.vector(CHEMnamsKEGGCMPD[cmpdsAsPC2PC3LdgsReverseDrefDstartDhat])
  loadingsPC2PC3[[i]][["usetKEGGcmpdIDs"]]<-keggcmpds.tmp
  #cmpdsAsPC2PC3LdgsReverseDrefDstartDhat<-unique(cmpdsAsPC2PC3LdgsReverseDrefDstartDhat)
  #
  #CHEMnamsKEGGCMPD[cmpdsAsPC2PC3LdgsReverseDrefDstartDhat]
  #length(cmpdsAsPC2PC3LdgsReverseDrefDstartDhat)
  # 20
  #save(cmpdsAsPC2PC3LdgsReverseDrefDstartDhat, file="cmpdsAsPC2PC3LdgsReverseDrefDstartDhat.rda")
}

plot(pl)
CHEMnamsKEGGCMPD[cmpdsAsPC2PC3LdgsReverseDrefDstartDhat]
#C02047                            C06156 
#"L-Leucyl-tRNA" "alpha-D-Glucosamine 1-phosphate" 
#C00123                            C16239 
#"L-Leucine"                    "Lipoyl-[acp]" 
#C16236 
#"Protein N6-(octanoyl)lysine" 

i=7
plot(pcatoolsRes[[i]][["plot"]])
i=31
pcatoolsRes[[i]][["plot"]]

allcmpdfFromPCsLdgs=list()

for (i in 1:32){
  
  heaString=paste('hea',i,sep="") 
  
  
  cmpdsAsPC1PC2LdgsReverseDrefDstartDhat<-unique(loadingsPC1PC2[[i]]$data$var)
  
  cmpdsAsPC2PC3LdgsReverseDrefDstartDhat<-unique(loadingsPC2PC3[[i]]$data$var)
  
  allcmpdfFromPCsLdgs[[heaString]] <-unique(c(cmpdsAsPC1PC2LdgsReverseDrefDstartDhat,
                                            cmpdsAsPC2PC3LdgsReverseDrefDstartDhat))                         
  
}
str(allcmpdfFromPCsLdgs)
#$ hea31: chr [1:17] "C04932" "C01092" "C04631" "C03287" ...
#$ hea32: chr [1:20] "C16236" "C04851" "C05897" "C16239" ...

#pcatoolsRes[[i]][["plot"]]

loadingsPC2PC3[[i]][["usetCHEMnam"]]

loadingsPC1PC2[[i]][["usetCHEMnam"]]

loadingsPC1PC2[[i]][["usetKEGGcmpdIDs"]]
loadingsPC2PC3[[i]][["usetKEGGcmpdIDs"]]

####################################### LASAGNA PLOT healthy individual 32 ############################################
library(RColorBrewer)
library(viridisLite)
library(circlize)
library("dendextend")
#heaString is 
#[1] "hea32"
# dim(SmatHealthyIndSpecies)
#[1] 3578   73
# length( deconvolveResultScenario1b_Reverse[[heaString]][["wHat_ReverseORReverseInt"]][,1])
# [1] 73

source("./src/generateLasagnaSSTorMST.v8.afternoon.R")

nClBact=4
nClCPDS=4

for(i in 1:32){
  #i
  heaString=paste('hea',i,sep="")
  
  ### source community the healthy individual ####################
  keep=which(rownames(reordered.listOfDataFramesH[[i]]) %in% colnames(S.mat))
  
  myWstartReordered=which(reordered.listOfDataFramesH[[i]]$ V2[keep] !=0)
  
  speciesInHealthyInd=rownames(reordered.listOfDataFramesH[[i]])[keep][myWstartReordered]
  
  #wstart_Reverse<-reordered.listOfDataFramesH[[i]]$ V2[keep][myWstartReordered] 
  #names(wstart_Reverse)<-speciesInHealthyInd 
  
  #SmatHealthyIndSpecies=S.mat[,names(wstart_Reverse)]
  #dim(SmatHealthyIndSpecies) #@
  # this is 1b REVERSE SO WE ADD 23 BAD GUYS....
  extraSpecies=rep(0,23)
  names(extraSpecies)<-colnames(Smat23)
  #wstart_Reverse<-c(wstart_Reverse,extraSpecies) # THE EXTRAS ARE ASSIGNED THE VALUES OF ZEROS ...WILL THIS CHANGE AFTER APPLY THE PROCEDURE?
  #SmatHealthyIndSpeciesPlusExtras=cbind(SmatHealthyIndSpecies,Smat23)
  
  #################################################################
  
  keepRef=which(rownames(reordered.listOfDataFramesCRC[[prototype_scenario1_2_reverse[i]]]) %in% colnames(S.mat))
  
  myWrefReordered=which(reordered.listOfDataFramesCRC[[prototype_scenario1_2_reverse[i]]]$ V2[keepRef] !=0)
  
  speciesInDiseasedProto=rownames(reordered.listOfDataFramesCRC[[prototype_scenario1_2_reverse[i]]])[keepRef][myWrefReordered]
  #wref<-reordered.listOfDataFramesCRC[[prototype_scenario1_2_reverse[i]]]$ V2[keepRef][myWrefReordered] # [myWstartReordered]
  
  #names(wref)<-speciesInDiseasedProto
  # compounds clustering is done considering only the S matrix target component (used to derive our reference)
  #SmatDiseasedIndSpecies=S.mat[,names(wref)]
  #dim(SmatDiseasedIndSpecies)
  
  setA=setdiff(speciesInDiseasedProto,speciesInHealthyInd)
  length(setA)
  setB=setdiff(speciesInHealthyInd,speciesInDiseasedProto)# peculiar hea indi
  length(setB)
  setC=intersect(speciesInDiseasedProto,speciesInHealthyInd)
  length(setC)
  extras=colnames(Smat23)
  #c("562982","411465","596315","242619","1122984","706433","1123263")
  #dim(SmatHealthyIndSpeciesPlusExtras)
  #length(as.vector(deconvolveResultScenario1b_Reverse[[heaString]][["wHat_ReverseORReverseInt"]][,1]))
  
  #<->
  solutionSet=names(deconvolveResultScenario1b_Reverse[[heaString]][["wHat_ReverseORReverseInt"]])
  
  inputSW.hea=t(t(S.mat[,solutionSet]) * as.vector(deconvolveResultScenario1b_Reverse[[heaString]][["wHat_ReverseORReverseInt"]][,1]))
  dim(inputSW.hea)
  #length(as.vector(deconvolveResultScenario1b_Reverse[[heaString]][["wHat_ReverseORReverseInt"]][,1]))
  
  #<->
  refSet=names(deconvolveResultScenario1b_Reverse[[heaString]][["wref"]])
  
  inputSW.ref=t(t(S.mat[,refSet]) * as.vector(deconvolveResultScenario1b_Reverse[[heaString]][["wref"]]))
  dim(inputSW.ref)
  
  inputSW.1.hea<-inputSW.hea[,unique(setB,EXTRAS)] # set B is inside hea individual setA is inside reference (diseased individual)
  dim(inputSW.1.hea)
 
  inputSW.2.hea=inputSW.hea[,setC]
  colnames(inputSW.2.hea)<-paste0('ref_',colnames(inputSW.2.hea))
  dim(inputSW.2.hea)
 
  
  wHat=deconvolveResultScenario1b_Reverse[[heaString]][["wHat_ReverseORReverseInt"]]
  length(wHat)
  wref=deconvolveResultScenario1b_Reverse[[heaString]][["wref"]]
  length(wref)
  dref=deconvolveResultScenario1b_Reverse[[heaString]][["dref"]][,1]
  length(dref)  
  dhat=deconvolveResultScenario1b_Reverse[[heaString]][["dHat_ReverseORReverseInt"]][,1]
  length(dhat)
  
  inputdataLasagnaDisj<-cbind(inputSW.ref[,setA],inputSW.1.hea) # setA is inside reference (diseased individual)
  dim(inputdataLasagnaDisj)
  length(setA)
  length(setB)
  
  inputdataLasagnaOvl<-cbind(inputSW.ref[,setC],inputSW.2.hea)
  dim(inputdataLasagnaOvl)
  #do you have all these?
  #sSTnoOvl_nSTwithOvl,# STS single target source pair or dataset; MTS we want to generate plots representative of a cohort where #there #chances are to have individuals have bacteria set in common
  
  #indiIDstring,#
  
  #ExperimentWithExtra=extrasORnull,
  
  #WSmat,# it is generated inside main script with cbind(SmatTarget,SmatSource)
  #setA,# disjoint set for bacteria belonging to REF COMMUNITY only
  #setB,# disjoint set for bacteria belonging to SOURCE COMMUNITY only
  #setC, # NULL or overlap set of bacteria that have been detected both in REF COMMUNITY and SOURCE COMMUNITY
  #wHat,
  #wRef,
  #dref,
  #dhat,
  #cmpdsSet,
  #nClBact,
  #nClCPDS
  
  hm<-generateLasagnaFromWSmat(#sSTnoOvl_nSTwithOvl='sSTnoOvl',
    indiIDstring=heaString,#'hea32',
    EXTRAS,
    inputdataLasagnaDisj,
    inputdataLasagnaOvl,
    setA=setA,
    setB=setB,
    setC=setC,#NULL
    wHat=wHat,
    wRef=wref,
    dref=dref,
    dhat=dhat,
    cmpdsSet=allcmpdfFromPCsLdgs[[heaString]],
    4,
    4
  )

}

# lasagna plot hea 32:
CHEMnamsKEGGCMPD[c("C06124","C01120","C02047","C03090","C06156")]
#C06124                            C01120 
#"Sphingosine 1-phosphate"         "Sphinganine 1-phosphate" 
#C02047                            C03090 
#"L-Leucyl-tRNA"           "5-Phosphoribosylamine" 
#C06156 
#"alpha-D-Glucosamine 1-phosphate" 


#################################################################################################################################
################################ to be decided with Eva what to show as species shift ########################################
#################################################################################################################################

########### which are the maxes in the set of closest diseased patients ?
load("~/deconvolve_github_persicomaria/deconvolve_FULLvignette/Data/NAMSandNAMSinv.updated.rda")
#load("~/Deconvolve/Data/CHEMnamsKEGGCMPDwithGlycansWithInv.rda")

# identical(sort(names(deconvolveResultScenario1b_Reverse[["hea11"]]$wHat_ReverseORReverseInt)),sort(names(deconvolveResultScenario1b_Reverse[["hea11"]]$wstart)))
#[1] TRUE
test=c()
test<-lapply(deconvolveResultScenario1b_Reverse,function(x)

  (identical(sort(names(x$wstart)),sort(names(x$wHat_ReverseORReverseInt)) )
  )
)
which(test==F)
#hea2  hea5  hea8 hea30 
#2     5     8    30 

DIFFSsce1rev_wHats_Worig_rebal<-lapply(deconvolveResultScenario1b_Reverse,function(x)
  
{
  # this is not true for hea2
  #stopifnot(identical(sort(names(x$wstart)),sort(names(x$wHat_ReverseORReverseInt)) ));
 
  x$wHat_ReverseORReverseInt[,1] - x$wstart ;
  #names(tmp)<-names(x$wstart);
}

)

#Warning messages: this is for #hea2  hea5  hea8 hea30 ...I have checked hea2 and it works when I ask results wo for cycle !!!
#  1: In x$wHat_ReverseORReverseInt[, 1] - x$wstart :
#  longer object length is not a multiple of shorter object length
#2: In x$wHat_ReverseORReverseInt[, 1] - x$wstart :
#  longer object length is not a multiple of shorter object length
#3: In x$wHat_ReverseORReverseInt[, 1] - x$wstart :
#  longer object length is not a multiple of shorter object length
#4: In x$wHat_ReverseORReverseInt[, 1] - x$wstart :
#  longer object length is not a multiple of shorter object length

head(DIFFSsce1rev_wHats_Worig_rebal)
#$hea6
#511145        525279        537937        264199        435590        347253 
#9.870593e-03 -1.020986e-03 -1.489399e-01  2.411469e-01  1.094887e+01  1.798744e-01 
#702459        999410        411476        435591        411902        888048 
#-4.199316e-02 -5.531018e-02 -3.348744e-01 -1.588263e-01 -1.806036e-02 -1.615869e-02 

length(DIFFSsce1rev_wHats_Worig_rebal$hea2)
############### based on THRESHOLDING 0r top 5 up and down Or species of interest ####################################
################# extract species names (the species most targeted by the procedure  )
threshListUP=list()
all.threshListUP.u.vec<-vector()
for (thresh in c(0.2,1,2,5,10)){# 0.001,0.01,0.05,0.1,0.15,
  
  threshListUP[[as.character(thresh)]]=list()
  for(i in 1:32){
    heaString=paste("hea",i,sep="")
    threshListUP[[as.character(thresh)]][[heaString]]=list()
    
    #heaString=paste('pat',i,sep="")
    threshListUP[[as.character(thresh)]][[heaString]]<-names(DIFFSsce1rev_wHats_Worig_rebal[[heaString]])[DIFFSsce1rev_wHats_Worig_rebal[[heaString]]>thresh]
    # names(DIFFSsce3_wHats_Worig_rebal[["pat1"]])[DIFFSsce3_wHats_Worig_rebal[["pat1"]]>10]
    #[1] "411466"  "1203611" "717959"  "679935" 
    all.threshListUP.u.vec<-unique(c(all.threshListUP.u.vec,threshListUP[[as.character(thresh)]][[heaString]]))
  } 
  
}
head(all.threshListUP.u.vec)
length(all.threshListUP.u.vec)
str(threshListUP)
newNAMS[threshListUP[["10"]][["hea5"]]]
#657322 
#"Faecalibacterium_prausnitzii" 

newNAMS[threshListUP[["10"]][["hea22"]]]
#657322                         657317 
# "Faecalibacterium_prausnitzii"          "Eubacterium_rectale" 
newNAMS[threshListUP[["10"]][["hea11"]]]
#428128                                626939 
#"Eubacterium_siraeum" "Phascolarctobacterium_succinatutens" 

threshListDOWN=list()
all.threshListDOWN.u.vec=vector()
for (thresh in c(-0.2,-1,-2,-5,-10)){ # 0.001,0.01,0.05,0.1,0.15,
  
  threshListDOWN[[as.character(thresh)]]=list()
  for(i in 1:32){
    
    heaString=paste('hea',i,sep="")
    threshListDOWN[[as.character(thresh)]][[heaString]]<-names(DIFFSsce1rev_wHats_Worig_rebal[[heaString]])[DIFFSsce1rev_wHats_Worig_rebal[[heaString]] < thresh]
    all.threshListDOWN.u.vec<-unique(c(all.threshListDOWN.u.vec,threshListDOWN[[as.character(thresh)]][[heaString]]))
  }
}

length(all.threshListDOWN.u.vec)
head(all.threshListDOWN.u.vec) 
str(threshListDOWN)
newNAMS[threshListDOWN[["-10"]][["hea11"]]]
#657322                         451640 
#"Faecalibacterium_prausnitzii"    "Catenibacterium_mitsuokai" 

whichmaxListreverse=list()
whichmaxListreverse<-lapply(deconvolveResultScenario1b_Reverse, function(x) which.max(x$wHat_ReverseORReverseInt[,1]))
whichmaxListreverse
whichmax.wref.txid.vec<-vector()
for(i in 1:length(names(whichmaxListreverse))){
  hname=names(whichmaxListreverse)[i]
  cat(hname,"\n")
  id= which.max(as.vector(deconvolveResultScenario1b_Reverse[[hname]]$wref))
  whichmax.wref.txid.vec[i]<-names(deconvolveResultScenario1b_Reverse[[hname]]$wref)[id]
  
}


newNAMS[whichmax.wref.txid.vec]


nR=length(all.threshListDOWN.u.vec)
nC=length(names(whichmaxListreverse))
getTrajectoriesDOWN_reverseScenario1_2=matrix(0,nrow=nR, ncol=nC, dimnames = list(all.threshListDOWN.u.vec,names(whichmaxListreverse) ))
#d.vec.referenceCRC_restrictedScenario1_2=matrix(0,dim(S.mat)[1],)

thresh="-0.2"
for(i in 1:32){
  
  heaString=paste('hea',i,sep="")
  matches=rownames(getTrajectoriesDOWN_reverseScenario1_2) %in% threshListDOWN[[as.character(thresh)]][[heaString]]
  getTrajectoriesDOWN_reverseScenario1_2[,i][matches]<-1
  
}
#View(getTrajectoriesDOWN_reverseScenario1_2)
commontjDOWN.csum.vec=rowSums(getTrajectoriesDOWN_reverseScenario1_2)
head(commontjDOWN.csum.vec)
sort(commontjDOWN.csum.vec)
newNAMS[c( "657314" , "536231",  "411476")]

### a summary table 
knitr::kable(data.frame(sciNames=newNAMS[rownames(getTrajectoriesDOWN_reverseScenario1_2)][which(commontjDOWN.csum.vec>=10)],
                        counts=commontjDOWN.csum.vec[which(commontjDOWN.csum.vec>=10)]
))

wentDOWN.df<-data.frame(sciNames=newNAMS[rownames(getTrajectoriesDOWN_reverseScenario1_2)][which(commontjDOWN.csum.vec>=10)],
                        counts=commontjDOWN.csum.vec[which(commontjDOWN.csum.vec>=10)]
)
write.table(wentDOWN.df,row.names=T,col.names=T,file="wentDOWN.inAtLeast10atTHRESH02.csv")

nR=length(all.threshListUP.u.vec)
nC=length(names(whichmaxListreverse))
getTrajectoriesUP_reverseScenario1_2=matrix(0,nrow=nR, ncol=nC, dimnames = list(all.threshListUP.u.vec,names(whichmaxListreverse) ))
#d.vec.referenceCRC_restrictedScenario1_2=matrix(0,dim(S.mat)[1],)

thresh="0.2"
for(i in 1:32){
  
  heaString=paste('hea',i,sep="")
  matches=rownames(getTrajectoriesUP_reverseScenario1_2) %in% threshListUP[[as.character(thresh)]][[heaString]]
  getTrajectoriesUP_reverseScenario1_2[,i][matches]<-1
  
}
#View(getTrajectoriesUP_reverseScenario1_2)
commontjUP.csum.vec=rowSums(getTrajectoriesUP_reverseScenario1_2)
head(commontjUP.csum.vec)
sort(commontjUP.csum.vec)
newNAMS[c( "1384484" , "411901",  "657317","411479")]
#1384484                        411901                        657317                        411479 
#"Adlercreutzia_equolifaciens"          "Bacteroides_caccae"         "Eubacterium_rectale"       "Bacteroides_uniformis" 
### a summary table 
knitr::kable(data.frame(sciNames=newNAMS[rownames(getTrajectoriesUP_reverseScenario1_2)],
                        counts=commontjUP.csum.vec
))

wentUP.df<-data.frame(sciNames=newNAMS[rownames(getTrajectoriesUP_reverseScenario1_2)],
                        counts=commontjUP.csum.vec)

write.table(wentUP.df,row.names=T,col.names=T,file="wentUP.inAtLeast10atTHRESH02.csv")


########################################## attempt for outputting clustering #########################
names(hm[["hea32"]][["disj"]])
str(hm[["hea32"]][["disj"]])
#ht=draw(hm)

ht=draw(hm[["hea32"]][["disj"]])
        clusterlist = column_order(ht)    
clu_df_list=list()
for(j in 1:length(clusterlist)){
  cat(j,"\n")
  clu_df_list[[j]] <- data.frame(Bacteria = colnames(t(inputdata))[clusterlist[[j]]],
                                 Cluster = paste0("cluster", j),
                                 Type= ifelse( names(labelcolors.row)[clusterlist[[j]]]=="darkgreen","target","source"),
                                 stringsAsFactors = FALSE)
  
}


clu_df=do.call(rbind,clu_df_list )

knitr::kable(clu_df)


################################################## old code ######################################
whichmaxListreverse=list()
whichmaxListreverse<-lapply(deconvolveResultScenario1b_Reverse, function(x) which.max(x$wHat_ReverseORReverseInt[,1]))
whichmaxListreverse
whichmax.wref.txid.vec<-vector()
for(i in 1:length(names(whichmaxListreverse))){
  hname=names(whichmaxListreverse)[i]
  cat(hname,"\n")
  id= which.max(as.vector(deconvolveResultScenario1b_Reverse[[hname]]$wref))
  whichmax.wref.txid.vec[i]<-names(deconvolveResultScenario1b_Reverse[[hname]]$wref)[id]
  
}


newNAMS[whichmax.wref.txid.vec]

##########################################  which are the maxes in the set of closest PERTURBED (REBALANCED) HEALTHY IND
whichmax.what.txid.vec<-vector()
#names(whichmax.txid.vec) <-names(whichmaxListreverse)
for(i in 1:length(whichmaxListreverse)){
  hname=names(whichmaxListreverse)[i]
  id=unlist(whichmaxListreverse[[hname]])
  whichmax.what.txid.vec[i]<-names(deconvolveResultScenario1b_Reverse[[hname]]$wHat_ReverseORReverseInt)[id]
  
}

whichmax.what.txid.vec
#load("~/Deconvolve/Data/newNAMSandINVnams.updated.rda")
newNAMS[whichmax.what.txid.vec]
#1125630                          657317                          428128                          742726 
#"Klebsiella_pneumoniae"           "Eubacterium_rectale"           "Eubacterium_siraeum"  "Barnesiella_intestinihominis" 
#657322                          483216                          411479                          742726 
#"Faecalibacterium_prausnitzii"         "Bacteroides_eggerthii"         "Bacteroides_uniformis"  "Barnesiella_intestinihominis" 
#742726                          742726                          511680                          657322 
#"Barnesiella_intestinihominis"  "Barnesiella_intestinihominis"        "Butyrivibrio_crossotus"  "Faecalibacterium_prausnitzii" 
#742726                          445970                          657322                          657322 
#"Barnesiella_intestinihominis"          "Alistipes_putredinis"  "Faecalibacterium_prausnitzii"  "Faecalibacterium_prausnitzii" 
#657322                          657322                          751585                          657322 
#"Faecalibacterium_prausnitzii"  "Faecalibacterium_prausnitzii"        "Coprococcus_sp_ART55_1"  "Faecalibacterium_prausnitzii" 
#657322                          428128                          411479                          543734 
#"Faecalibacterium_prausnitzii"           "Eubacterium_siraeum"         "Bacteroides_uniformis" "Lactobacillus_casei_paracasei" 
#657322                          657317                          428127                          751585 
#"Faecalibacterium_prausnitzii"           "Eubacterium_rectale"          "Eubacterium_dolichum"        "Coprococcus_sp_ART55_1" 
#657322                          367928                          657317                          657322 
#"Faecalibacterium_prausnitzii"  "Bifidobacterium_adolescentis"           "Eubacterium_rectale"  "Faecalibacterium_prausnitzii" 

################################# HOW WAS THAT (before becoming a crc)

whichmax.wstart.txid.vec<-vector()
#names(whichmax.txid.vec) <-names(whichmaxListreverse)
for(i in 1:length(names(whichmaxListreverse))){
  hname=names(whichmaxListreverse)[i]
  id= which.max(as.vector(deconvolveResultScenario1b_Reverse[[hname]]$wstart))
  whichmax.wstart.txid.vec[i]<-names(deconvolveResultScenario1b_Reverse[[hname]]$wstart)[id]
  
}

newNAMS[whichmax.wstart.txid.vec]
#511145                         657317                         657317                        2585118 
#"Escherichia_coli"          "Eubacterium_rectale"          "Eubacterium_rectale"  "Bacteroidales_bacterium_ph8" 
#511145                         483216                         435590                         537011 
#"Escherichia_coli"        "Bacteroides_eggerthii"         "Bacteroides_vulgatus"             "Prevotella_copri" 
#537011                         411479                         511680                         657322 
#"Prevotella_copri"        "Bacteroides_uniformis"       "Butyrivibrio_crossotus" "Faecalibacterium_prausnitzii" 
#483216                         445970                         537011                         657322 
#"Bacteroides_eggerthii"         "Alistipes_putredinis"             "Prevotella_copri" "Faecalibacterium_prausnitzii" 
#657322                         657322                         537011                         428128 
#"Faecalibacterium_prausnitzii" "Faecalibacterium_prausnitzii"             "Prevotella_copri"          "Eubacterium_siraeum" 
#657322                         428128                         537011                         449673 
#"Faecalibacterium_prausnitzii"          "Eubacterium_siraeum"             "Prevotella_copri"        "Bacteroides_stercoris" 
#657317                         657322                         411477                         751585 
#"Eubacterium_rectale" "Faecalibacterium_prausnitzii"       "Parabacteroides_merdae"       "Coprococcus_sp_ART55_1" 
#657317                         367928                         657317                         657322 
#"Eubacterium_rectale" "Bifidobacterium_adolescentis"          "Eubacterium_rectale" "Faecalibacterium_prausnitzii" 
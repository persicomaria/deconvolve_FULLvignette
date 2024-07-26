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
setwd("~/deconvolve_newgithub/FULL/codechuncks/")
getwd()
load("Data/S.mat.keep.ntarget.nsou.QS.rda")
ls()
#[1] "SmatSouQSexp" "SmatTgtQSexp"
dim(SmatTgtQSexp)
#3578   15 Tanoue set

dim(SmatSouQSexp)
#[1] 3578  296

load("./Data/probiotics.10.rda")
probiotics
#[1] "316435"      "252598"      "644042"      "UP000307517" "2100482"     "1256225"     "326425"      "405566"      "1408260"    
#[10] "1042402" 

"%w/o%" <- function(x, y) x[!x %in% y] #--  x without y

bacteria.wirbel.withoutProbiotics= colnames(SmatSouQSexp) %w/o% probiotics
length(bacteria.wirbel.withoutProbiotics)
# 286
tanoueOVERLAPwirbel=c( "435591", "411479", "483217" ,"762982", "657322" ,"UP000004923" ,"UP000002861")

load("Data/S.matrix.dictionary.extras.rda")
dim(S.matrix.dictionary.extras)
intersect(bacteria.wirbel.withoutProbiotics,tanoueOVERLAPwirbel)
#character(0)
intersect(bacteria.wirbel.withoutProbiotics,"644042") # I want to add this because belongs to Wirbel's cohort (Wirbel mapped on AGORA773)
#character(0)
bacteria.exp1.expreverse1=c(bacteria.wirbel.withoutProbiotics,"644042",tanoueOVERLAPwirbel )
length(bacteria.exp1.expreverse1)
# 294 
# 294 
S.mat<-cbind(SmatSouQSexp[,c(bacteria.wirbel.withoutProbiotics,"644042")],SmatTgtQSexp[,tanoueOVERLAPwirbel])
dim(S.mat)
S.mat.294<-S.mat
dim(S.mat.294)

extras.dsjSet.groupTanoue<-colnames(SmatTgtQSexp) %w/o% tanoueOVERLAPwirbel
length(tanoueOVERLAPwirbel)
# 7
length(extras.dsjSet.groupTanoue)
# 8
extras.dsjSet.groupProbiotics<-probiotics %w/o% "644042"
intersect(colnames(S.mat.294),extras.dsjSet.groupProbiotics)
# 0
intersect(colnames(S.mat.294),extras.dsjSet.groupTanoue)
# 0
dim(S.matrix.dictionary.extras[,extras.dsjSet.groupProbiotics])
# 9
Smat2deconvolve<-cbind(S.mat.294,SmatTgtQSexp[,extras.dsjSet.groupTanoue],S.matrix.dictionary.extras[,extras.dsjSet.groupProbiotics])
dim(Smat2deconvolve)
#[1] 3578  311
save(Smat2deconvolve,file="Data/Smat2deconvolve.311col.Exp1b.rda")

load("Data/reordered.listOfDataFramesBoth.rda")
# or load("~/Deconvolve/Data/WirbelAsListOfDFwithTXNids.rda")

# this is useless because MAIN function for Deconvolve actually generates dref internally...but I can use this part of the script as test for MAIN function
d.vec.referenceH_Scenario1b=matrix(0,dim(Smat2deconvolve)[1],length(reordered.listOfDataFramesH),dimnames = list(rownames(Smat2deconvolve)))
d.vec.referenceCRC_Scenario1b=matrix(0,dim(Smat2deconvolve)[1],length(reordered.listOfDataFramesCRC))

for(l in 1:length(reordered.listOfDataFramesH)){
  #this is character 
  
  idxActiveSpeciesH=which(reordered.listOfDataFramesH[[l]]$ V2!=0) 
  
  COMMON2=intersect(colnames(Smat2deconvolve),rownames(reordered.listOfDataFramesH[[l]])[idxActiveSpeciesH] )
  #COMMONX=intersect(colnames(Smat2deconvolve),rownames(reordered.listOfDataFramesH[[l]])[idxActiveSpeciesH] )
  
  d.vec.referenceH_Scenario1b[,l] = as.matrix(Smat2deconvolve[,COMMON2])%*%as.matrix(reordered.listOfDataFramesH[[l]][COMMON2,2])#
}

rownames(d.vec.referenceH_Scenario1b)<-rownames(Smat2deconvolve)
colnames(d.vec.referenceH_Scenario1b)<-paste0('pat',1:32)
#View(d.vec.referenceH_Scenario1b[which(rowSums(d.vec.referenceH_Scenario1b) != 0),])


for(m in 1:length(reordered.listOfDataFramesCRC)){
  #this is character vector
  idxActiveSpeciesCRC=which(reordered.listOfDataFramesCRC[[m]]$ V2!=0) 
  COMMON3=intersect(colnames(Smat2deconvolve),rownames(reordered.listOfDataFramesCRC[[m]])[idxActiveSpeciesCRC] )
  
  d.vec.referenceCRC_Scenario1b[,m] = as.matrix(Smat2deconvolve[,COMMON3])%*%as.matrix(reordered.listOfDataFramesCRC[[m]][COMMON3,2])#
}
rownames(d.vec.referenceCRC_Scenario1b)<-rownames(Smat2deconvolve)
colnames(d.vec.referenceCRC_Scenario1b)<-paste0('pat',1:22)
#View(d.vec.referenceCRC_Scenario1b[which(rowSums(d.vec.referenceCRC_Scenario1b) != 0),])

dim(d.vec.referenceCRC_Scenario1b)
dim(d.vec.referenceH_Scenario1b)
#patd(d.vec.referenceH_Scenario1b)
#pat25       pat26        pat27      pat28      pat29      pat30         pat31       pat32
#C03344 -0.2117911 -0.09279831 -0.765663076 -0.3312909 -0.4855574 -0.2753724 -0.0700360245 -0.15364269
#C00011  2.1095037  1.90608610  0.000877082  1.3075127  1.9543646  1.3615540  1.8243712917  1.79850004
#C00005  0.0000000  0.00000000  0.000000000  0.0000000  0.0000000  0.0000000 -0.0009109287 -0.01004775
#C05744  6.7504118  7.66160008  0.007022632  4.4714591  6.3328109  6.0423834  5.8490766936  6.29775726
#C05753  6.7504118  7.66160008  0.007022632  4.4714591  6.3328109  6.0423834  5.8490766936  6.29775726
#C05750  6.7504118  7.66160008  0.007022632  4.4714591  6.3328109  6.0423834  5.8490766936  6.29775726

#patd(d.vec.referenceCRC_Scenario1b)
#colSums(d.vec.referenceCRC_Scenario1b)
#colSums(d.vec.referenceH_Scenario1b)
## end for generating d.vec.reference both CRC and patlthy

############################ THEN GENERATE APPROPRIATE D REFERENCES ############################
prototype_scenario1_2=vector("numeric",length=22)

diff_list<-list()

for(k in 1:dim(d.vec.referenceCRC_Scenario1b)[2]){
  
  VecToExtractMinimum=vector("numeric",length=32)
  for(j in 1:dim(d.vec.referenceH_Scenario1b)[2]){
    
    Diff<-as.matrix(d.vec.referenceH_Scenario1b[,j])-as.matrix(d.vec.referenceCRC_Scenario1b[,k])
    VecToExtractMinimum[j]=norm(Diff,"F")
    diff_list[[paste0(k,"_",j)]]=Diff
    
    #rm(Diff)
  }
  
  idxMin=which(VecToExtractMinimum==min(VecToExtractMinimum)) ############### the closest prototype is wanted !!!!
  prototype_scenario1_2[k]=idxMin
  
}
prototype_scenario1_2
#  6  8 13 21  3 12 29 10 21 26 14 21  3 14  3 16 20 17  4 21 30 30

save(prototype_scenario1_2,file="Data/prototype_scenario1b.rda")

################################## end find closest prototype ###############################################################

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
  wHat1b<-cvxrCall(Smat[,commonSpeciesSC],dref,l,a) #cvxrCall(Smat[,commonSpeciesSC],dref,"yes") #cvxrCall(Smat_new,dVec,l,a)
  #result=list()   
  
  #Smat<-as.matrix(SmatPatientSpeciesPlusReverseIntervention[,intersect(colnames(Smat), names(wstart_alternative))])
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
  
  names(wHat1b)<-commonSpeciesSC
  
  dHat1b = as.matrix(Smat[,commonSpeciesSC]) %*% as.matrix(wHat1b) 
  names(dHat1b)<-rownames(Smat)
  
  output[["wHat1b"]]<-wHat1b
  output[["wref"]]<-wref
  output[["wstart"]]<-wstart
  output[["dHat1b"]]<-dHat1b
  output[["dref"]]<-dref
  output[["dstart"]]<-dstart
  output[["prederr"]]<-norm(as.matrix(dHat1b-dref),"F")/norm(as.matrix(dref),"F")  #PredErr[i]=norm(as.matrix(dHat-d),"F")/norm(as.matrix(d),"F")
  return(output)
}

################################################################################
Smat17<-Smat2deconvolve[,c(extras.dsjSet.groupProbiotics,extras.dsjSet.groupTanoue)]
dim(Smat17)
save(Smat17,file="Data/Smat17.extras.exp1b.rda")
################################################################################
library(CVXR)

load("./Data/NAMSandNAMSinv.updated.rda")
deconvolveResultScenario1b<-list()

toPCAplotScenario1b=list()

EXTRAS.list=list()
EXTRAS.setdiffhea.list=list() # 
####

for (i in 1:22){
  
  patString=paste('pat',i,sep="") 

  
  EXTRAS.list[[patString]]=list()
  EXTRAS.setdiffhea.list[[patString]]=list()
  keep=which(rownames(reordered.listOfDataFramesCRC[[i]]) %in% colnames(Smat2deconvolve))
  #keep#@
  myWstartReordered=which(reordered.listOfDataFramesCRC[[i]]$ V2[keep] !=0)
  
  speciesInPatient=rownames(reordered.listOfDataFramesCRC[[i]])[keep][myWstartReordered]
  
  wstart1b<-reordered.listOfDataFramesCRC[[i]]$ V2[keep][myWstartReordered] 
  names(wstart1b)<-speciesInPatient 
  #speciesInPatient#@
  SmatPatientSpecies=Smat2deconvolve[,names(wstart1b)]
  dim(SmatPatientSpecies)
  EXTRAS.list[[patString]]=setdiff(colnames(Smat17),names(wstart1b))
  length(EXTRAS.list)
  extraSpecies=rep(0,length( EXTRAS.list[[patString]]))
  
  names(extraSpecies)<- EXTRAS.list[[patString]]
  cat("len of NOT overlapping extras in patlthy indiv. is: ",length( EXTRAS.list[[patString]]),"\n")
  
  cat("WHO ARE THEY? ",newNAMS[intersect(colnames(Smat17),names(wstart1b))],"\n")
  
  wstart1b<-c(wstart1b,extraSpecies) # THE EXTRAS ARE ASSIGNED THE VALUES OF ZEROS ...WILL THIS CHANGE AFTER APPLY THE PROCEDURE?
  
  SmatPatientSpeciesPlusExtras=cbind(SmatPatientSpecies,Smat17[,EXTRAS.list[[patString]]])
  dim(SmatPatientSpeciesPlusExtras)
  #
  keepRef=which(rownames(reordered.listOfDataFramesH[[prototype_scenario1_2[i]]]) %in% colnames(Smat2deconvolve))
  
  myWrefReordered=which(reordered.listOfDataFramesH[[prototype_scenario1_2[i]]]$ V2[keepRef] !=0)
  
  speciesInDiseasedProto=rownames(reordered.listOfDataFramesH[[prototype_scenario1_2[i]]])[keepRef][myWrefReordered]
  
  wref<-reordered.listOfDataFramesH[[prototype_scenario1_2[i]]]$ V2[keepRef][myWrefReordered] # [myWstartReordered]
  
  names(wref)<-speciesInDiseasedProto
  #wref#@
  EXTRAS.setdiffhea.list[[patString]]=setdiff(colnames(Smat17),names(wref))
  cat("len of NOT overlapping extras in reference healthy is: ",length( EXTRAS.setdiffhea.list[[patString]] ),"\n")
  
  cat("WHO ARE THEY? ",newNAMS[intersect(colnames(Smat17),names(wref))],"\n")
  
  ### Reverse AND adding extras bad guys to appraoch the disease
  
  deconvolveResultScenario1b[[patString]]<-list()
  deconvolveResultScenario1b[[patString]]<-cvxrCallWrapper2(
    
    SmatPatientSpeciesPlusExtras,# the dictionary of functions for the patlthy individual closest to a certain CRC individual
    wstart1b, # the patlthy individual we want to convert in diseased individual
    wref)# the diseased metabolome
  
  # data structure for arrays of PCA plots
  
  toPCAplotScenario1b[[i]]=cbind(
    as.vector(deconvolveResultScenario1b[[patString]][["dref"]]) , #dref dHprototype.mat[,i]
    as.vector(deconvolveResultScenario1b[[patString]][["dstart"]]),    #dstart  d_orig.mat[,i]
    as.vector(deconvolveResultScenario1b[[patString]][["dHat1b"]])#,
    
    #as.vector(toPCAplotScenario1b[[patString]][["dHat1b"]])
    
  )
  
  colnames(toPCAplotScenario1b[[i]] ) <- c(paste0("dref_",patString),
                                                      paste0("dstart_",patString),
                                                      paste0("dhat1b_",patString)#,
                                                      #paste0("dint_",patString)
  )
  rownames(toPCAplotScenario1b[[i]])<-rownames(SmatPatientSpecies)
  
  
  
  #col.group <- c(rep("light green", times=1), # close proto
  #              rep("black", times=1),      #orig
  #             rep("dark green", times=1),  #hat1
  #            rep("orange", times=1)#,   #hat2
  
}
toPCAplotScenario1b<-toplotByHindScenario1b


save(deconvolveResultScenario1b,file="./Data/deconvolveResultScenario1b.rda")
save(toPCAplotScenario1b,file="./Data/toPCAplotScenario1b.rda")
save(prototype_scenario1_2,file="./Data/prototype_scenario1_2.rda")
save(EXTRAS.list,file="./Data/EXTRAS.list.rda")# 
save(EXTRAS.setdiffhea.list,file="./Data/EXTRAS.setdiffhea.list.rda")# 

#####################################################################################################################################################
############### codechunck 1 ########################################################################################################################
#####################################################################################################################################################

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
setwd("~/deconvolve_github_persicomaria/FULL/codechuncks/")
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

bacteria.wirbel.withoutProbiotics = colnames(SmatSouQSexp) %w/o% probiotics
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
S.mat.wirbelInAGORA<-cbind(SmatSouQSexp[,c(bacteria.wirbel.withoutProbiotics,"644042")],SmatTgtQSexp[,tanoueOVERLAPwirbel])
dim(S.mat.wirbelInAGORA)

#### we have used the pipeline aimed at assembling the dictionary of digitalized microbes to generate a dictionary of extras species (not in Wirbel cohort) 
# to perform the experiment 1b reverse

#Smat23<-read.table("Data/Smatrix23Strain.1br.csv",header=T,sep="\t",check.names = F)
#dim(Smat23)
#length(colnames(Smat23))
#colnames(Smat23)
#rownames(Smat23)<-  Smat23[,1]
#Smat23<-Smat23[,-1]
#dim(Smat23)


S.extrasFor1br.mat=read.csv("./Data/Smatrix23Strain.1br.csv"
                            ,sep="\t",
                            header=T,
                            check.names=F) #check.names is extremely important !!!!!!!!!!!!!!!!!!!!!!!!!!!!

dim(S.extrasFor1br.mat)
rownames(S.extrasFor1br.mat)<-S.extrasFor1br.mat[,1]
S.extrasFor1br.mat<-S.extrasFor1br.mat[,-1]
dim(S.extrasFor1br.mat)
#

extras_exp1_b_reverse<-colnames(S.extrasFor1br.mat)
extras_exp1_b_reverse
save(extras_exp1_b_reverse,file="extras_exp1_b_reverse_23bacteria_segata2019_16fusobactAGORA773.rda")
save(S.extrasFor1br.mat,file="Smat_23Extras.rda")

S.mat<-cbind(S.extrasFor1br.mat,S.mat.wirbelInAGORA)
dim(S.mat)
#[1] 3578  317
head(colnames(S.mat))
save(S.mat,file="Smat_Wirbel_segata2019_16fusobac.rda")

#####################################################################################################################################################
############### codechunck 2 ########################################################################################################################
#####################################################################################################################################################
# if you want to skip the steps above do this:
# load("Smat_Wirbel_segata2019_16fusobac.rda")

###################################### pairing #######################################################################################
################################## find closest prototype ############################################################################
### extras might affect the process of pairing because sometime extras are not a disjoint set of bacteria respect to bacteria in Wirbel cohort
### is there a conflict bw columns old release (2023) and new columns???
load("./Data/reordered.listOfDataFramesBoth.rda")
# or load("~/Deconvolve/Data/WirbelAsListOfDFwithTXNids.rda")

# this is useless because MAIN function for Deconvolve actually generates dref ReverseInternally...but I can use this part of the script as test for MAIN function
d.vec.referenceH_restrictedScenario1_2=matrix(0,dim(S.mat)[1],length(reordered.listOfDataFramesH),dimnames = list(rownames(S.mat)))
d.vec.referenceCRC_restrictedScenario1_2=matrix(0,dim(S.mat)[1],length(reordered.listOfDataFramesCRC))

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
save(prototype_scenario1_2_reverse,file="prototype_scenario1_2_reverse_afterKOSbySPEnorm.rda")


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

Smat23<-S.extrasFor1br.mat


library(CVXR)
load("./Data/NAMSandNAMSinv.updated.rda")
deconvolveResultScenario1b_Reverse<-list()

toplotByHindScenario1b_reverse=list()

EXTRAS.list=list()# do we have extras in the healthy individual we want to perturb (if yes, it would mean that extras are not always a disjoint set)
EXTRAS.setdiffpat.list=list() # do we have extras in reference patients (if yes, it would mean that extras are not always a disjoint set)

colToUpdate.h<-list()
colToUpdate.p<-list()
#### DECISION : THE OVERLAP BACTERIA SET WILL STAY IN REFERENCE AND HEALTHY BUT WE WILL REFINE AND EDIT THE EXTRAS SET IN A SUCH WAY THAT IT WILL BE A DISJOINT SET

for (i in 1:32){
  
  heaString=paste('hea',i,sep="") 
  
  EXTRAS.list[[heaString]]=list()
  EXTRAS.setdiffpat.list[[heaString]]=list()
  keep=which(rownames(reordered.listOfDataFramesH[[i]]) %in% colnames(S.mat))
  
  myWstartReordered=which(reordered.listOfDataFramesH[[i]]$ V2[keep] !=0)
  
  speciesInHealthyInd=rownames(reordered.listOfDataFramesH[[i]])[keep][myWstartReordered]
  
  wstart_Reverse<-reordered.listOfDataFramesH[[i]]$ V2[keep][myWstartReordered] 
  names(wstart_Reverse)<-speciesInHealthyInd 
  
  SmatHealthyIndSpecies=S.mat[,names(wstart_Reverse)]
  
  EXTRAS.list[[heaString]]=setdiff(colnames(Smat23),names(wstart_Reverse))
  
  extraSpecies=rep(0,length( EXTRAS.list[[heaString]]))
  
  names(extraSpecies)<- EXTRAS.list[[heaString]]
  cat("len of NOT overlapping extras in healthy indiv. is: ",length( EXTRAS.list[[heaString]]),"\n")
  
  cat("WHO ARE THEY? ",newNAMS[intersect(colnames(Smat23),names(wstart_Reverse))],"\n")
  colToUpdate.h[[heaString]]<-list()
  colToUpdate.h[[heaString]]<-intersect(colnames(Smat23),names(wstart_Reverse))
  wstart_Reverse<-c(wstart_Reverse,extraSpecies) # THE EXTRAS ARE ASSIGNED THE VALUES OF ZEROS ...WILL THIS CHANGE AFTER APPLY THE PROCEDURE?
  
  SmatHealthyIndSpeciesPlusExtras=cbind(SmatHealthyIndSpecies,Smat23[,EXTRAS.list[[heaString]]])
  
  #
  keepRef=which(rownames(reordered.listOfDataFramesCRC[[prototype_scenario1_2_reverse[i]]]) %in% colnames(S.mat))
  
  myWrefReordered=which(reordered.listOfDataFramesCRC[[prototype_scenario1_2_reverse[i]]]$ V2[keepRef] !=0)
  
  speciesInDiseasedProto=rownames(reordered.listOfDataFramesCRC[[prototype_scenario1_2_reverse[i]]])[keepRef][myWrefReordered]
  
  wref<-reordered.listOfDataFramesCRC[[prototype_scenario1_2_reverse[i]]]$ V2[keepRef][myWrefReordered] # [myWstartReordered]
  
  names(wref)<-speciesInDiseasedProto
  EXTRAS.setdiffpat.list[[heaString]]=setdiff(colnames(Smat23),names(wref))
  cat("len of NOT overlapping extras in reference patient is: ",length( EXTRAS.setdiffpat.list[[heaString]] ),"\n")
  
  cat("WHO ARE THEY? ",newNAMS[intersect(colnames(Smat23),names(wref))],"\n")
  
  patString=paste('pat',prototype_scenario1_2_reverse[i],sep="")
  colToUpdate.p[[patString]]<-list()
  colToUpdate.p[[patString]]<-intersect(colnames(Smat23),names(wref))
  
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

head(str(colToUpdate.h))
head(str(colToUpdate.p))

save(deconvolveResultScenario1b_Reverse,file="deconvolveResultScenario1b_rev.rda")
save(toplotByHindScenario1b_reverse,file="toplotByHindScenario1b_rev.rda")

save(EXTRAS.list,file="EXTRAS.list.rda")# HERE YOU SEE IF SOME HEALTHY IND. CONTAINED THE BAD GUYS ALREADY 
save(EXTRAS.setdiffpat.list,file="EXTRAS.setdiffpat.list.rda")# HERE YOU SEE IF SOME PATIENTS CONTAINED THE BAD GUYS ALREADY BEFORE ASKYING CVX TO TAKE SOME BAD GUYS FROM EXTRAS
#EXTRAS.list
#EXTRAS.setdiffpat.list


# by inspecting these structure an interesting recurrent set in patients appears....in the healty part of the cohort we observe individulas having  "Solobacterium_moorei"
# whose taxon id is 1123263
newNAMS[c("1123263" ,"411465" ,"596315","469606")]
#1123263                        411465                        596315                        469606 
#"Solobacterium_moorei"            "Parvimonas_micra" "Peptostreptococcus_stomatis"     "Fusobacterium_nucleatum" 


head(toplotByHindScenario1b_reverse[[i]])
#         dref_hea32 dstart_hea32 drebal_hea32
#C00469   0.000000   0.00000000    0.0000000
#C00084   0.000000   0.01842088    0.7700717
#C00473  -2.075876  -5.58450632   -2.3837924
#C00376   0.000000   0.00000000    0.0000000
#C05577   0.000000   0.00000000    0.0000000
#C05576   0.000000   0.00000000    0.0000000

### toplotByHindScenario1b_reverse[[i]] is meant as input to pca function to visualize the alternative Ds on the PCs space, 
# then extract most contributing loadings (alias chemical compounds)

### sometime there is a small overlap bw set in references( patients in the reverse experiment ) and extras 

InPatients=unlist(lapply(EXTRAS.setdiffpat.list,function(x) length(x)))
names(InPatients)<-paste0('pat',prototype_scenario1_2_reverse)
InPatients
#pat12 pat10 pat13  pat4  pat9  pat1  pat8  pat4  pat4  pat4 pat15  pat7  pat4  pat4 pat16 pat16 pat18  pat7 pat17  pat9  pat9 pat13  pat8 
#22    22    22    22    23    20    23    22    22    22    23    23    22    22    22    22    23    23    23    23    23    22    23 
#pat4  pat9 pat10  pat3 pat17  pat7 pat21 pat10 pat16 
#22    23    22    20    23    23    20    22    22 


#load("./Data/NAMSandNAMSinv.updated.rda")

unlist(lapply(deconvolveResultScenario1b_Reverse, function(x) which(grepl("Fusobac",newNAMS[names(x$wref)]))))
unlist(lapply(deconvolveResultScenario1b_Reverse, function(x) which(grepl("Fusobacterium_nucleatum",newNAMS[names(x$wref)]))))
unlist(lapply(deconvolveResultScenario1b_Reverse, function(x) which(grepl("Fusobacterium_nucleatum",newNAMS[names(x$wstart)]))))
unlist(lapply(deconvolveResultScenario1b_Reverse, function(x) which(grepl("Fusobacterium_nucleatum",newNAMS[names(x$wHat)]))))

unlist(lapply(deconvolveResultScenario1b_Reverse, function(x) which(grepl("Gemella",newNAMS[names(x$wstart)]))))

lapply(deconvolveResultScenario1b_Reverse, function(x) intersect(EXTRAS.list[[heaString]],names(x$wHat)[which(x$wHat > 0.5)])) 
newNAMS[c("1123263" ,"1278306" ,"556264")]
#1123263                                      1278306                                       556264 
#"Solobacterium_moorei"            "Fusobacterium_russii_ATCC_25533" "Fusobacterium_nucleatum_subsp_animalis_D11" 

newNAMS[names(deconvolveResultScenario1b_Reverse[["hea32"]]$wHat_ReverseORReverseInt)[
  which(deconvolveResultScenario1b_Reverse[["hea32"]]$wHat_ReverseORReverseInt[,1] >0.5)
] 
]

idx.1= which(deconvolveResultScenario1b_Reverse[["hea32"]]$wHat_ReverseORReverseInt[,1] >9.5)
idx.2= which(names(deconvolveResultScenario1b_Reverse[["hea32"]]$wHat_ReverseORReverseInt) %in% EXTRAS.list[["hea32"]])

u.indices=union(idx.1,idx.2)
length(u.indices) #27 I have asked for union!

newNAMS[names(deconvolveResultScenario1b_Reverse[["hea32"]]$wHat_ReverseORReverseInt)[u.indices]]

vedi=as.vector(names(deconvolveResultScenario1b_Reverse[["hea32"]]$wHat_ReverseORReverseInt)[
  which(deconvolveResultScenario1b_Reverse[["hea32"]]$wHat_ReverseORReverseInt[,1] >10.5)]
)

length(vedi)
newNAMS[intersect(vedi,EXTRAS.list[["hea32"]])]
#1123263 
#"Solobacterium_moorei" 

#1123263                                      1278306                                       556264 
#"Solobacterium_moorei"            "Fusobacterium_russii_ATCC_25533" "Fusobacterium_nucleatum_subsp_animalis_D11" 

lapply(deconvolveResultScenario1b_Reverse, function(x) intersect(EXTRAS.list[[heaString]],names(x$wHat)[which(x$wHat > 0.5)]))

#results <- mapply(function(x, y) {
  #intersect( names(x$wHat)[which(x$wHat > 0.5)],EXTRAS.list[[y]]) }, deconvolveResultScenario1b_Reverse, EXTRAS.list, SIMPLIFY = FALSE)
#results

#$hea29
#character(0)

#$hea30
#[1] "1123263" "1278306" "556264" 

#$hea31
#[1] "1123263" "1278306" "556264" 

#$hea32
#[1] "1123263" "1278306" "556264" 

#vedi=list()

#for(i in 1:32){
  
  #heaString=paste0('hea',i)

#lapply(deconvolveResultScenario1b_Reverse, function(i,x) intersect(EXTRAS.list[[paste0('hea',i)]],names(x$paste0('hea',i)$wref)[which(x$wref > 0.5)]))
#}

#$hea29
#character(0)

#$hea30
#character(0)

#$hea31
#character(0)

#$hea32
#character(0)

####################################################################################################################################
####################################################################################################################################
##################### let's dive into the results associated with Solobacterium_moorei #############################################
####################################################################################################################################
#####################################################################################################################################

unlist(lapply(deconvolveResultScenario1b_Reverse, function(x) 
   x$wref[ which(grepl("Solobacterium_moorei",newNAMS[names(x$wref)]))]
   )
 )
#hea1.1123263  hea2.1123263  hea4.1123263  hea6.1123263  hea8.1123263  hea9.1123263 hea10.1123263 hea13.1123263 
#0.020063722   0.002579894   0.016558630   0.022110317   0.016558630   0.016558630   0.016558630   0.016558630 
#hea14.1123263 hea15.1123263 hea16.1123263 hea24.1123263 hea26.1123263 hea30.1123263 hea31.1123263 hea32.1123263 
#0.016558630   0.011880457   0.011880457   0.016558630   0.002579894   0.007849133   0.002579894   0.011880457 
unlist(lapply(deconvolveResultScenario1b_Reverse, function(x) 
   
   x$wHat[ which(grepl("Solobacterium_moorei",newNAMS[names(x$wHat)]))]
 )
 )
#hea1.1123263   hea1.706433  hea2.1123263   hea2.706433  hea3.1123263   hea3.706433  hea4.1123263   hea4.706433 
#1.809205e+01  5.331151e-09  5.490685e+00  4.131403e-09  1.417527e+00  1.206773e-10  4.631785e-01  3.177169e-10 
#hea5.1123263   hea5.706433  hea6.1123263   hea6.706433  hea7.1123263   hea7.706433  hea8.1123263   hea8.706433 
#3.277077e+00  5.474333e-10  2.033701e+00  7.740541e-10  1.144200e+01  9.846571e-09  8.890047e+00  1.040597e-09 
#hea9.1123263   hea9.706433 hea10.1123263  hea10.706433 hea11.1123263  hea11.706433 hea12.1123263  hea12.706433 
#3.453743e+00  3.219752e-09  6.165960e+00  9.207214e-10  5.853727e+00  3.770201e-09  3.174089e+00  1.601238e-09 
#hea13.1123263  hea13.706433 hea14.1123263  hea14.706433 hea15.1123263  hea15.706433 hea16.1123263  hea16.706433 
#4.746613e+00  3.127591e-09  8.620862e+00  5.118633e-09  7.682879e+00  4.458252e-09  8.545600e+00  1.062553e-09 
#hea17.1123263  hea17.706433 hea18.1123263  hea18.706433 hea19.1123263  hea19.706433 hea20.1123263  hea20.706433 
#7.324963e+00  4.118325e-09  3.772661e+00  5.177660e-11  2.521644e+00  3.785963e-10  1.480525e+00  5.885351e-11 
#hea21.1123263  hea21.706433 hea22.1123263  hea22.706433 hea23.1123263  hea23.706433 hea24.1123263  hea24.706433 
#1.147470e+00  1.252565e-10  1.813727e+00  6.404692e-10  5.656447e+00  6.402726e-09  1.024947e+01  2.686569e-09 
#hea25.1123263  hea25.706433 hea26.1123263  hea26.706433 hea27.1123263  hea27.706433 hea28.1123263  hea28.706433 
#1.117390e+01  3.001573e-09  2.961308e+00  2.660840e-09  3.517499e+01  1.895568e-08  2.343420e+00  7.903730e-10 
#hea29.1123263  hea29.706433 hea30.1123263  hea30.706433 hea31.1123263  hea31.706433 hea32.1123263  hea32.706433 
#3.913379e-01  9.041340e-11  9.649615e+00  2.612243e-10  4.966016e+00  1.269390e-09  1.096539e+01  9.294811e-09 
 
weightsForS.Morei=unlist(lapply(deconvolveResultScenario1b_Reverse, function(x) 
 x$wHat[ which(grepl("Solobacterium_moorei",newNAMS[names(x$wHat)]))]
 )
 )

up05=which(weightsForS.Morei >=0.5)
 weightsForS.Morei[up05]
#hea1.1123263  hea2.1123263  hea3.1123263  hea5.1123263  hea6.1123263  hea7.1123263  hea8.1123263  hea9.1123263 
#18.092045      5.490685      1.417527      3.277077      2.033701     11.442000      8.890047      3.453743 
#hea10.1123263 hea11.1123263 hea12.1123263 hea13.1123263 hea14.1123263 hea15.1123263 hea16.1123263 hea17.1123263 
#6.165960      5.853727      3.174089      4.746613      8.620862      7.682879      8.545600      7.324963 
#hea18.1123263 hea19.1123263 hea20.1123263 hea21.1123263 hea22.1123263 hea23.1123263 hea24.1123263 hea25.1123263 
#3.772661      2.521644      1.480525      1.147470      1.813727      5.656447     10.249475     11.173900 
#hea26.1123263 hea27.1123263 hea28.1123263 hea30.1123263 hea31.1123263 hea32.1123263 
#2.961308     35.174987      2.343420      9.649615      4.966016     10.965391 

unlist(lapply(deconvolveResultScenario1b_Reverse, function(x) 
 x$wref[ which(grepl("Solobacterium_moorei",newNAMS[names(x$wref)]))]
)
)
#hea1.1123263  hea2.1123263  hea4.1123263  hea6.1123263  hea8.1123263  hea9.1123263 hea10.1123263 hea13.1123263 
#0.020063722   0.002579894   0.016558630   0.022110317   0.016558630   0.016558630   0.016558630   0.016558630 
#hea14.1123263 hea15.1123263 hea16.1123263 hea24.1123263 hea26.1123263 hea30.1123263 hea31.1123263 hea32.1123263 
#0.016558630   0.011880457   0.011880457   0.016558630   0.002579894   0.007849133   0.002579894   0.011880457

load("./Data/CHEMnamsKEGGCMPDwithGlycansWithInv.rda")
library(PCAtools)

pcatoolsRes=list()
allcmpdfFromPCsLdgs=list()

for (i in 1:32){
  
  heaString=paste('hea',i,sep="") 
  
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
  
  loadings <- getLoadings(pcatoolsRes[[i]])
  
  # Extract loadings for PC1, PC2, and PC3
  PC1_loadings <- abs(loadings$PC1)
  PC2_loadings <- abs(loadings$PC2)
  PC3_loadings <- abs(loadings$PC3)
  
  # Get the indices that meet the conditions for each principal component
  indices_PC1 <- which(PC1_loadings > 0.1)
  indices_PC2 <- which(PC2_loadings > 0.1)
  indices_PC3 <- which(PC3_loadings > 0.1)
  
  # Combine the indices using union
  combined_indices <- union(indices_PC1, union(indices_PC2, indices_PC3))
  
  # Get the row names that correspond to the combined indices
  final_variables <- rownames(loadings)[combined_indices]
  allcmpdfFromPCsLdgs[[heaString]] <-final_variables
  # Print the final variables
  #print(final_variables)
 
}
str(allcmpdfFromPCsLdgs)
#$ hea1 : chr [1:29] "C16236" "C16239" "C01367" "C01368" ...
#$ hea2 : chr [1:45] "C16236" "C16239" "C01367" "C01368" ...

save(pcatoolsRes,file="pcatoolsRes_1b_rev.rda")
save(allcmpdfFromPCsLdgs,file="allcmpdfFromPCsLdgs.rda")

plot(pl)
CHEMnamsKEGGCMPD[allcmpdfFromPCsLdgs[[heaString]]]
#C16236 
#"Protein N6-(octanoyl)lysine" 
#C16239 
#"Lipoyl-[acp]" 
#C01367 
#"3'-AMP" 
#C01368 
#"3'-UMP" 
#C05822 
#"3'-CMP" 
#C06193 
#"Guanosine 3'-phosphate" 
#C17556 
#"di-trans,poly-cis-Undecaprenyl phosphate" 
#C03287 
#"L-Glutamyl 5-phosphate" 
#C04851 
#"MurAc(oyl-L-Ala-D-gamma-Glu-L-Lys-D-Ala-D-Ala)-diphospho-undecaprenol" 
#C05897 
#"Undecaprenyl-diphospho-N-acetylmuramoyl-L-alanyl-D-glutamyl-meso-2,6-diaminopimeloyl-D-alanyl-D-alanine" 
#C06124 
#"Sphingosine 1-phosphate" 
#C01120 
#"Sphinganine 1-phosphate" 

################## cmpds derived from loadings filtering may fail in representing #######################
# all the aspects of the metabolic potential of the selected from sources microbial community  ##########
# so here I am introducing another way to get list of compounds relevant ################################
# for explaining the metabolic potential of the community ###############################################
#########################################################################################################

#load("./Data/allcmpdfFromPCsLdgs.rda")
#load("./Data/Smat_Wirbel_segata2019_16fusobac.rda")
#load("./Data/reordered.listOfDataFramesBoth.rda")
#load("./Data/prototype_scenario1_2_reverse_afterKOSbySPEnorm.rda")
#load("./Data/extras_exp1_b_reverse.rda")
#load("./Data/deconvolveResultScenario1b_rev.rda")
#load("./Data/toplotByHindScenario1b_rev.rda")

############################## PREPARE INPUT FOR LASAGNA REVERSE EXP #########################

####################### LIST OF DISJ AND OVL ################################################

extras_exp1_b_reverse<-colnames(Smat23)
#EXTRAS.list<-list()
inputdataLasagnaDisj_rev=list()
inputdataLasagnaOvl_rev=list()
setA_setB_setC_setdiffEXTRAS=list()
int_extras_wstartSetBPeculiar=list()
int_extras_wstartSharedSetC=list()

toplotByHindScenario1b_reverse_digitalizedBacteria=list()

for(i in 1:32){
  
  heaString=paste('hea',i,sep="") 
  setA_setB_setC_setdiffEXTRAS[[heaString]]=list()
  #EXTRAS.list[[heaString]]<-list()
  #################################################################
  
  keepRef=which(rownames(reordered.listOfDataFramesCRC[[prototype_scenario1_2_reverse[i]]]) %in% colnames(S.mat))
  
  myWrefReordered=which(reordered.listOfDataFramesCRC[[prototype_scenario1_2_reverse[i]]]$ V2[keepRef] !=0)
  
  speciesInDiseasedProto=rownames(reordered.listOfDataFramesCRC[[prototype_scenario1_2_reverse[i]]])[keepRef][myWrefReordered]
  
  
  #################################################################
  
  keep=which(rownames(reordered.listOfDataFramesH[[i]]) %in% colnames(S.mat))
  
  myWstartReordered=which(reordered.listOfDataFramesH[[i]]$ V2[keep] !=0)
  
  speciesInHealthyInd=rownames(reordered.listOfDataFramesH[[i]])[keep][myWstartReordered]
  
  wstart_Reverse<-reordered.listOfDataFramesH[[i]]$ V2[keep][myWstartReordered] 
  names(wstart_Reverse)<-speciesInHealthyInd 
  
  SmatHealthyIndSpecies=S.mat[,names(wstart_Reverse)]
  
  #EXTRAS.list[[heaString]]<-setdiff(extras_exp1_b_reverse,names(wstart_Reverse))
  setA_setB_setC_setdiffEXTRAS[[heaString]][["EXTRAS"]]<- EXTRAS.list[[heaString]]  
  
  
  setA=setdiff(speciesInDiseasedProto,speciesInHealthyInd) # specific for diseased
  setA_setB_setC_setdiffEXTRAS[[heaString]][["setA"]]<-setA
  
  setB=setdiff(speciesInHealthyInd,speciesInDiseasedProto)# specific for healthy
  setA_setB_setC_setdiffEXTRAS[[heaString]][["setB"]]<-setB
  int_extras_wstartSetBPeculiar[[heaString]]<-intersect(extras_exp1_b_reverse,setB)
  
  setC=intersect(speciesInDiseasedProto,speciesInHealthyInd) # intersect
  int_extras_wstartSharedSetC[[heaString]]<-intersect(extras_exp1_b_reverse,setC)
  setA_setB_setC_setdiffEXTRAS[[heaString]][["setC"]]<-setC
  
  
  #<-> solutionSet INCLUDES THE SETDIFF, THE COMMON AND THE EXTRAS
  solutionSet=names(deconvolveResultScenario1b_Reverse[[heaString]]$wHat_ReverseORReverseInt)
  
  inputSW.hea=t(t(S.mat[,solutionSet]) * as.vector(deconvolveResultScenario1b_Reverse[[heaString]]$wHat_ReverseORReverseInt[,1]))
  dim(inputSW.hea)
  
  inputSW.1.solset.hea<-inputSW.hea[,unique(c(setB,setA_setB_setC_setdiffEXTRAS[[heaString]][["EXTRAS"]]))] # set B is inside hea individual setA is inside reference (diseased individual)
  dim(inputSW.1.solset.hea) # INPUT FOR DRAWING THE DISJOINT SET LASAGNA PLOT (setB plus set C plus extras)
  
  inputSW.2.solset.hea=inputSW.hea[,setC]
  dim(inputSW.2.solset.hea)
  #<-> SolutionSet INCLUDES THE SETDIFF, THE COMMON AND THE EXTRAS
  
  ## create input for pca showing shift bacteria start/estimated plus important compounds in shift #########
  
  beforeSolutionSet= names(deconvolveResultScenario1b_Reverse[[heaString]]$wstart)
  
  inputSW.start.hea=t(t(S.mat[,beforeSolutionSet]) * as.vector(deconvolveResultScenario1b_Reverse[[heaString]]$wstart))
  #head(inputSW.start.hea)
                      
   inputSW.1.start.hea<-inputSW.start.hea[,unique(c(setB,setA_setB_setC_setdiffEXTRAS[[heaString]][["EXTRAS"]]))] # set B is inside hea individual setA is inside reference (diseased individual)
   colnames(inputSW.1.start.hea)<-paste0(colnames(inputSW.1.start.hea),'_start') # INPUT FOR DRAWING THE DISJOINT SET LASAGNA PLOT (setB plus set C plus extras)
                      
   inputSW.2.start.hea=inputSW.start.hea[,setC]
   colnames(inputSW.2.start.hea)<-paste0(colnames(inputSW.2.start.hea),'_start')
    
  toplotByHindScenario1b_reverse_digitalizedBacteria[[i]]<-cbind(inputSW.1.start.hea,inputSW.2.start.hea,inputSW.1.solset.hea,inputSW.2.solset.hea)
#head(toplotByHindScenario1b_reverse_digitalizedBacteria)
################## end input gen for pca plot  
  
#<-> REFERENCE Set IN REVERSE EXPERIMENT (ALIAS BACTERIA IN PATIENT) INCLUDES THE SETDIFF AND THE "IN COMMON WITH ASSOCIATED patLTHY " 
  refSet=names(deconvolveResultScenario1b_Reverse[[heaString]][["wref"]])
  
  refSet=names(deconvolveResultScenario1b_Reverse[[heaString]][["wref"]])
  
  inputSW.ref=t(t(S.mat[,refSet]) * as.vector(deconvolveResultScenario1b_Reverse[[heaString]]$wref))
  dim(inputSW.ref)
  
  inputSW.1.pat<-inputSW.ref[,setA]
  inputSW.2.pat<-inputSW.ref[,setC]
  colnames(inputSW.2.pat)<-paste0('ref_',colnames(inputSW.2.pat))
  dim(inputSW.2.pat)
  head(colnames(inputSW.2.pat))
  
  inputdataLasagnaDisj_rev[[heaString]]<-cbind( inputSW.1.pat,inputSW.1.solset.hea)
  inputdataLasagnaOvl_rev[[heaString]]<-cbind(inputSW.2.pat,inputSW.2.solset.hea)
  
}

str(inputdataLasagnaOvl_rev)
str(inputdataLasagnaDisj_rev)
str(setA_setB_setC_setdiffEXTRAS)
str(int_extras_wstartSetBPeculiar)
str(int_extras_wstartSharedSetC)

save(toplotByHindScenario1b_reverse_digitalizedBacteria,file="toplotByHindScenario1b_reverse_digitalizedBacteria")
save(inputdataLasagnaOvl_rev,inputdataLasagnaDisj_rev,setA_setB_setC_setdiffEXTRAS,file="inputData2LASAGNAplotAllCompounds.rda")

dim(inputdataLasagnaDisj_rev[[heaString]])
#[1] 3578   98
#> 40+34+17
#[1] 91

dim(inputdataLasagnaOvl_rev[[heaString]])
# 38 + 38, two times the overlap set
##############################
library(KEGGREST)
compoundsFromModules.list=list()
KEGGModulesIDSset=read.csv("~/deconvolve_github_persicomaria/all.kegg.modules.csv",header=F)
for(j in 481:length(as.vector(KEGGModulesIDSset$V1))){
  
  keggModID<-as.vector(KEGGModulesIDSset$V1)[j]
  m.tmp=keggLink("compound",keggModID)
  
  compoundsFromModules.list[[keggModID]]<-as.vector(gsub("cpd:", "", m.tmp))
}


#for(i in 1:22){
  #patString=paste('pat',i,sep="")
  #getDataModPrior[[ScenarioLabel]][[patString]]=list()
  
  #for(j in ModulesSet){
    
    #cat(j,"\n")
    
    #keggModID<-j
    
    #m.tmp=keggLink("compound",keggModID)
    
    #compoundsFromModules.list[[keggModID]]<-as.vector(gsub("cpd:", "", m.tmp))
    
    #cat("how many cmpds in this module?",length(compoundsSubset),"\n")
    
    #}

##################################


#compoundsFromModules.list.rda
load("./Data/compoundsDefinitionInKEGGmodules.rda")
str(compoundsDefinitionInKEGGmodules)

#load("./Data/compoundsFromModules.list.rda")
#length(compoundsFromModules.list) # 482 MODULES IN KEGG, https://www.genome.jp/kegg/docs/module_statistics.html
#compoundsFromModules.list
#########

################################# KEGG MODULE INCLUSION #######################################
## DO WE HAVE OVERLAP WITH PREVIOUS FILTERING COMPOUNDS STRATEGY BASED ON LOADINGS IN PCA?

#lasagna01Toplot=list()
######################## LASAGNA WITH disj_revOINT SET ##############################################################################
##########@@@@@@@@@@@@@@@@@@@##########################@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@#######################@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@

cmpLdgsOverlapWithcmpsInKeggModule=list()

for(i in 1:32){ # 
  
  heaString=paste('hea',i,sep="") 
  
  
  for(j in 1:length(compoundsFromModules.list)){
    cat(j,"\n")  
    keggModID<-names(compoundsFromModules.list)[j]
    
    incommoncpd.2=intersect(compoundsFromModules.list[[keggModID]], allcmpdfFromPCsLdgs[[heaString]])
    cat("how many cmpds do module ", keggModID,"and cmpdsLoadings have in common?",length(incommoncpd.2),"\n")
    #
    idModuleString=paste(keggModID,'_',heaString,sep="")
    
    cmpLdgsOverlapWithcmpsInKeggModule[[idModuleString]]=list()
    cmpLdgsOverlapWithcmpsInKeggModule[[idModuleString]]<-incommoncpd.2
  }
}

length(names(cmpLdgsOverlapWithcmpsInKeggModule))
#[1] 10604

which(unlist(lapply(cmpLdgsOverlapWithcmpsInKeggModule,function(x) length(x) >2 )))
#M00060_pat4  M00060_pat5 M00019_pat14 M00060_pat14 M00060_pat16 M00019_pat17 M00060_pat19 
#1504         1986         6285         6324         7288         7731         8734 

 cmpLdgsOverlapWithcmpsInKeggModule[["M00060_hea8"]]
#[1] "C04824" "C04932" "C06251"
 names(cmpLdgsOverlapWithcmpsInKeggModule)[3432]
#[1] "M00060_hea8"

#

length(which(unlist(lapply(cmpLdgsOverlapWithcmpsInKeggModule,function(x) length(x) >1 ))))
## 85

which(unlist(lapply(cmpLdgsOverlapWithcmpsInKeggModule,function(x) length(x) ==0 )))

#########  MEASURE INFO CONTENT WITH L2 NORM ###############################################
# IN DISJ SET

N=2
l2NormMat=list()
#l2Norm.vec=c()
compoundsSubset=list()
compounds2LASAGNAdsj=list()
finalCmpdsSet=list()
topNmodule=list()
#cmpLdgsOverlapWithcmpsInKeggModule=list()
df.zeroOne.disj_rev.list=list()

moduleHits.tmp=names(which(unlist(lapply(cmpLdgsOverlapWithcmpsInKeggModule,function(x) length(x) >0 ))))
moduleHits=unique(unlist(lapply(moduleHits.tmp, function(x) strsplit(x, split = "_",fixed=T)[[1]][1])))
length(moduleHits) # 120 kegg modules having overlap == at least 1 with componds set derived from oadings analysis
#inputdataLasagnaDisj_rev
for(i in 1:32){ # length(inputdataLasagnadisj_rev)
  
  heaString=paste('hea',i,sep="") 
  
  finalCmpdsSet[[heaString]]=list()
  #
  compounds2LASAGNAdsj[[heaString]]=list()
  topNmodule[[heaString]]=list()
  
  # 
  tmp.df=inputdataLasagnaDisj_rev[[heaString]]
  #dim(tmp.df)
  #measuring the "information content" inside the union of all WS matrices
  #
  for(j in 1:length(moduleHits)){
    
    keggModID<-moduleHits[j]
    #names(compoundsFromModules.list)[1]
    
    incommoncpd=intersect(compoundsFromModules.list[[keggModID]], rownames(tmp.df))
    #cat("how many cmpds do module hit ", keggModID,"and lasagna have in common?",length(incommoncpd),"\n")
    #show(incommoncpd)
    
    if(length(incommoncpd)>0){
      compoundsSubset[[heaString]][[paste0(keggModID,'_cm')]]<-list()
      compoundsSubset[[heaString]][[paste0(keggModID,'_cm')]]<-incommoncpd
      #incommoncpdIDs=rownames(tmp.df) %in% incommoncpd
      cat(dim(tmp.df[incommoncpd,]),"\n")
      
      
      l2NormMat[[heaString]][[paste0(keggModID,'_cm')]]=list()
      
      l2NormMat[[heaString]][[paste0(keggModID,'_cm')]]<-norm(as.matrix(tmp.df[incommoncpd,]),type="F")
      
    }
    #
    
  }
  keggModID.topN=names(sort(unlist(l2NormMat[[heaString]]),decreasing=T) )[1:N]
  topNmodule[[heaString]]<-keggModID.topN
  
  cat("here we have the topN for this indi:",keggModID.topN,"\n")
  
  temp.vec=c()
  for(m in 1:N)  {
    
    #tmp=paste0(heaString,".",collapse="")
    #tmp2=sub(tmp,"",keggModID.topN[m])
    temp.vec=c(temp.vec,compoundsSubset[[heaString]][[keggModID.topN[m]]])
    
  }
  finalCmpdsSet[[heaString]]=unique(temp.vec)
  cat("len cmpds set in top N modules is ",length(finalCmpdsSet[[heaString]]) ,"\n")
  
  cat("intersection is ",length(intersect(finalCmpdsSet[[heaString]],allcmpdfFromPCsLdgs[[heaString]])) ,"\n")
  compounds2LASAGNAdsj[[heaString]]<-union(allcmpdfFromPCsLdgs[[heaString]],finalCmpdsSet[[heaString]])# compoundsSubset[[keggModID.topN]]  
  
  cat("end collecting union of cmpds for patient: " , heaString,"\n")
  #cat("end collecting union of cmpds for patient: " , heaString,"\n")
  
  df.zeroOne.disj_rev.list[[heaString]]=list()
  for(m in 1:N)  {
    df.zeroOne.disj_rev.list[[heaString]][[keggModID.topN[m]]]=list()
    
    df.zeroOne.disj_rev.list[[heaString]][[keggModID.topN[m]]]<-ifelse(compounds2LASAGNAdsj[[heaString]] %in% compoundsSubset[[heaString]][[keggModID.topN[m]]],1,0)
  }
  
  cat("end generating zero ones mat with matching cmpds for patient: " , heaString,"\n")
  cat("end for cycle for patient: " , heaString,"\n")
}


#C00085 M00345 
str(df.zeroOne.disj_rev.list)
str(compounds2LASAGNAdsj)

fNameTopNcompounds=paste('compounds2LASAGNAdsj_top',N,'exp1b_rev.rda',sep="")

save(compounds2LASAGNAdsj,file=paste("Data/",fNameTopNcompounds,sep=""))

save(compoundsSubset,file="Data/compoundsSubset.dsj.exp1b_rev.rda")

save(topNmodule,file="Data/topNmodule.dsj.exp1b_rev.rda")

save(df.zeroOne.disj_rev.list,file="Data/df.zeroOne.disj_rev.list.exp1bREV.rda")

############################################################################

## IN OVERLAP SET ###################################################################
######

N=2
l2NormMat=list()
compoundsSubset=list()
compounds2LASAGNAovl_rev=list()
finalCmpdsSet=list()
topNmoduleovl_rev=list()
df.zeroOne.ovl_rev.list=list()
#cmpLdgsOverlapWithcmpsInKeggModule=list()

#moduleHits.tmp=names(which(unlist(lapply(cmpLdgsOverlapWithcmpsInKeggModule,function(x) length(x) >0 ))))
#moduleHits=unique(unlist(lapply(moduleHits.tmp, function(x) strsplit(x, split = "_",fixed=T)[[1]][1])))

# we have already this:
#moduleHits

for(i in 1:32){ # length(inputdataLasagnaDisj)
  
  heaString=paste('hea',i,sep="") 
  
  finalCmpdsSet[[heaString]]=list()
  
  compounds2LASAGNAovl_rev[[heaString]]=list()
  topNmoduleovl_rev[[heaString]]=list()
  
  # here I am including also part of the reference to be measured as information content of the pair patlthy diseased ....
  tmp.df=inputdataLasagnaOvl_rev[[heaString]][,setA_setB_setC_setdiffEXTRAS[[heaString]][["setC"]]]
  dim(tmp.df)
  #measuring the "information content" inside the union of all WS matrices
  #l2NomrMat[[heaString]]=list()
  for(j in 1:length(moduleHits)){
    
    keggModID<-moduleHits[j]
    #names(compoundsFromModules.list)[1]
    
    incommoncpd=intersect(compoundsFromModules.list[[keggModID]], rownames(tmp.df))
    #cat("how many cmpds do module hit ", keggModID,"and lasagna have in common?",length(incommoncpd),"\n")
    #show(incommoncpd)
    
    if(length(incommoncpd)>0){
      compoundsSubset[[heaString]][[paste0(keggModID,'_cm')]]<-list()
      compoundsSubset[[heaString]][[paste0(keggModID,'_cm')]]<-incommoncpd
      #incommoncpdIDs=rownames(tmp.df) %in% incommoncpd
      cat(dim(tmp.df[incommoncpd,]),"\n")
      
      
      l2NormMat[[heaString]][[paste0(keggModID,'_cm')]]=list()
      
      l2NormMat[[heaString]][[paste0(keggModID,'_cm')]]<-norm(as.matrix(tmp.df[incommoncpd,]),type="F")
      
    }
  }
  cat("end visiting all modules for patient: " , heaString,"\n")
  
  keggModID.topN=names(sort(unlist(l2NormMat[[heaString]]),decreasing=T) )[1:N]
  topNmoduleovl_rev[[heaString]]<-keggModID.topN
  
  cat("here we have the topN for this indi:",keggModID.topN,"\n")
  
  temp.vec=c()
  for(m in 1:N)  {
    temp.vec=c(temp.vec,compoundsSubset[[heaString]][[keggModID.topN[m]]])
    
  }
  finalCmpdsSet[[heaString]]=unique(temp.vec)
  cat("len cmpds set in top N modules is ",length(finalCmpdsSet[[heaString]]) ,"\n")
  
  cat("intersection is ",length(intersect(finalCmpdsSet[[heaString]],allcmpdfFromPCsLdgs[[heaString]])) ,"\n")
  compounds2LASAGNAovl_rev[[heaString]]<-union(allcmpdfFromPCsLdgs[[heaString]],finalCmpdsSet[[heaString]])# compoundsSubset[[keggModID.topN]]  
  
  cat("end collecting union of cmpds for patient: " , heaString,"\n")
  df.zeroOne.ovl_rev.list[[heaString]]=list()
  for(m in 1:N)  {
    df.zeroOne.ovl_rev.list[[heaString]][[keggModID.topN[m]]]=list()
    
    df.zeroOne.ovl_rev.list[[heaString]][[keggModID.topN[m]]]<-ifelse(compounds2LASAGNAovl_rev[[heaString]] %in% compoundsSubset[[heaString]][[keggModID.topN[m]]],1,0)
    #rownames(df.zeroOne.ovl_rev.list[[heaString]][[keggModID.topN[m]]])<-compounds2LASAGNAovl_rev[[heaString]]
    
  }
  
  cat("end generating zero ones mat with matching cmpds for patient: " , heaString,"\n")
  
}

str(df.zeroOne.ovl_rev.list)
#C00085 M00345 
str(compounds2LASAGNAovl_rev)
fNameTopNcompounds=paste('compounds2LASAGNAovl_rev_top',N,'exp1bREV.rda',sep="")
save(compounds2LASAGNAovl_rev,file=paste("Data/",fNameTopNcompounds,sep=""))


################## ABEMUS COMPOUNDS2LASAGNA PLOT ############################################

#### zero ones matrix to see which compounds in high information content modules overlap sets #####
df2hm.ovl.rev<-list()#data.frame()
N=2

for(i in 1:32){
  
  heaString=paste('hea',i,sep="") 
  df2hm.ovl.rev[[heaString]]=list()
  
  df2hm.ovl.rev[[heaString]]<-do.call(cbind,df.zeroOne.ovl_rev.list[[heaString]] )
  
  rownames(df2hm.ovl.rev[[heaString]])<-compounds2LASAGNAovl_rev[[heaString]]
  
  #colnames(df.temp)<-keggModID.topN
  
  #df.zeroOne.Ovl.list[["pcaLdgs"]]<-ifelse(compounds2LASAGNAovl[[heaString]] %in% allcmpdfFromPCsLdgs[[heaString]],1,0)
  
  #lasagna01Toplot[[heaString]]<-data.frame(df.temp, "Ldgs"=as.vector(df.zeroOne.Ovl.list[["pcaLdgs"]]),"chemNames"=as.vector(CHEMnamsKEGGCMPD[rownames(df.temp)]) )
  #View(df.temp)
  
}

head(df2hm.ovl.rev[[heaString]])

#View(lasagna01Toplot[[heaString]]) 
save(df2hm.ovl.rev,file="df2hm.ovl.rev.rda")

#### zero ones matrix to see which compounds in high information content modules disjoint sets #####
df2hm.dsj.rev<-list()#data.frame()
for(i in 1:32){
  
  heaString=paste('hea',i,sep="") 
  df2hm.dsj.rev[[heaString]]=list()
  
  df2hm.dsj.rev[[heaString]]<-do.call(cbind,df.zeroOne.disj_rev.list[[heaString]] )
  #rownames(df2hm.ovl[[heaString]])<-compounds2LASAGNAovl[[heaString]]
  rownames(df2hm.dsj.rev[[heaString]])<-compounds2LASAGNAdsj[[heaString]]
  
  #colnames(df.temp)<-keggModID.topN
  
  #df.zeroOne.dsj.list[["pcaLdgs"]]<-ifelse(compounds2LASAGNAdsj[[heaString]] %in% allcmpdfFromPCsLdgs[[heaString]],1,0)
  
  #lasagna01Toplot[[heaString]]<-data.frame(df.temp, "Ldgs"=as.vector(df.zeroOne.dsj.list[["pcaLdgs"]]),"chemNames"=as.vector(CHEMnamsKEGGCMPD[rownames(df.temp)]) )
  #View(df.temp)
  
}

head(df2hm.dsj.rev[[heaString]])
str(df2hm.dsj.rev)
#View(lasagna01Toplot[[heaString]]) 
save(df2hm.dsj.rev,file="df2hm.dsj.rev.rda")

############################################ PCA PLOT TO UNDERSTAND THE SHIFT AND ASSOCIATIONS BETWEEN COMPOUND AND CHOSEN BACTERIA ####
#### first create a selection based on an arbitrary cutoff to filter out the species whose rel abundances did not change more than the chosen cutoff
load("./Data/CHEMnamsKEGGCMPDwithGlycansWithInv.rda")
library(PCAtools)

pcatoolsRes=list()
PCAbacteria_allcmpdFromPCsLdgs=list()

for (i in 1:32){
  #i=11
  heaString=paste('hea',i,sep="") 
  
  beforeSolutionSet= names(deconvolveResultScenario1b_Reverse[[heaString]]$wstart)
  
  ## computing absolute differences in proportions of bacteria between starting case and the adjusted microbiome
  diff.vec <- abs(deconvolveResultScenario1b_Reverse[[heaString]]$wstart-deconvolveResultScenario1b_Reverse[[heaString]]$wHat_ReverseORReverseInt[,1])

  #filtering to those that have minimally 2% difference
  sel < - names(diff.vec)[which(diff.vec > 2)] 

  # computing weightedSmat for start case
  inputSW.start.hea <- t(t(S.mat[,beforeSolutionSet]) * as.vector(deconvolveResultScenario1b_Reverse[[heaString]]$wstart))
  
  #subsetting to only specific for healthy (start case) + extras
  inputSW.1.start.hea <- inputSW.start.hea[,c(setA_setB_setC_setdiffEXTRAS[[heaString]][["setB"]], # specific for healthy
                                                   setA_setB_setC_setdiffEXTRAS[[heaString]][["EXTRAS"]] #added extras
                                            )] # set B is inside hea individual setA is inside reference (diseased individual)
  colnames(inputSW.1.start.hea)<-paste0(colnames(inputSW.1.start.hea),'_start') #here I am adding information that these are bacteria+data from starting (health) case

  #subsetting only to common cases
  inputSW.2.start.hea <- inputSW.start.hea[,setA_setB_setC_setdiffEXTRAS[[heaString]][["setC"]]] 
  colnames(inputSW.2.start.hea)<-paste0(colnames(inputSW.2.start.hea),'_start') #here I am adding information that these are bacteria+data from starting (health) case

  ## let's inspect the perturbation (rebalancing)
  solutionSet <- names(deconvolveResultScenario1b_Reverse[[heaString]]$wHat_ReverseORReverseInt) #all the names in the solution
  identical(solutionSet,beforeSolutionSet) # these should be the same as before solution
  #[1] TRUE
  
  # computing weightedSmat for rebalanced/perturbed case
  inputSW.perturbed.hea=t(t(S.mat[,solutionSet]) * as.vector(deconvolveResultScenario1b_Reverse[[heaString]]$wHat_ReverseORReverseInt[,1]))
  
  #subsetting to only specific for healthy (start case) + extras
  inputSW.1.solset.hea<-inputSW.perturbed.hea[,c(setA_setB_setC_setdiffEXTRAS[[heaString]][["setB"]],
                                setA_setB_setC_setdiffEXTRAS[[heaString]][["EXTRAS"]])
                             ]
  colnames(inputSW.1.solset.hea)<-paste0(colnames(inputSW.1.solset.hea),'_hat') #here I am adding information that these are bacteria+data from starting (health) case
  
  # set B is inside hea individual setA is inside reference (diseased individual)
  dim(inputSW.1.solset.hea) # INPUT FOR DRAWING THE DISJOINT SET LASAGNA PLOT (setB plus set C plus extras)
  
  inputSW.2.solset.hea=inputSW.perturbed.hea[,setA_setB_setC_setdiffEXTRAS[[heaString]][["setC"]]]
  colnames(inputSW.2.solset.hea)<-paste0(colnames(inputSW.2.solset.hea),'_hat') #here I am adding information that these are bacteria+data from starting (health) case
  
  dim(inputSW.2.solset.hea)
  
  BplusExtra=c(setA_setB_setC_setdiffEXTRAS[[heaString]][["setB"]], setA_setB_setC_setdiffEXTRAS[[heaString]][["EXTRAS"]])
  tmp.vec=BplusExtra  %w/o% int_extras_wstartSetBPeculiar[[heaString]]
  
  s1=intersect(sel,tmp.vec) # these are the hea specific plus extras who survived to cutoff based filter
  s1_start=paste0(s1,'_start')
  
  tmp.vec.bis=setA_setB_setC_setdiffEXTRAS[[heaString]][["setC"]] %w/o% int_extras_wstartSharedSetC[[heaString]]
  
  s2=intersect(sel,tmp.vec.bis)# these are the hea shared with patient bacteria plus extras who survived to cutoff based filter
  s2_start=paste0(s2,'_start')
  length(s2)
  
toplotByHindScenario1b_reverse_digitalizedBacteria[[i]]<-cbind(inputSW.1.start.hea[,s1_start], # specific plus extras (turquoise and grey40)
                                                                 inputSW.2.start.hea[,s2_start], # shared (darkgreen)
                                                                 inputSW.1.solset.hea[,s1], ## specific plus extras weighted  by the algorithm (blue and orange)
                                                                 inputSW.2.solset.hea[,s2]) ## shared weighted by the algorithm (lightgreen)
  dim(toplotByHindScenario1b_reverse_digitalizedBacteria[[i]])
 
  if(length(intersect( setA_setB_setC_setdiffEXTRAS[[heaString]][["EXTRAS"]],sel) )==0){
  orangegrey40=length(setA_setB_setC_setdiffEXTRAS[[heaString]][["EXTRAS"]])} 
  
  if(length(intersect( setA_setB_setC_setdiffEXTRAS[[heaString]][["EXTRAS"]],sel) )!=0){
    orangegrey40=length(intersect( setA_setB_setC_setdiffEXTRAS[[heaString]][["EXTRAS"]],sel))
  }
  
  
  groups=c(rep("turquoise", len=length(s1)-length(intersect(sel,setA_setB_setC_setdiffEXTRAS[[heaString]][["EXTRAS"]])) ) , # %w/o% setA_setB_setC_setdiffEXTRAS[[heaString]][["EXTRAS"]])),
               rep("grey40", len=orangegrey40),#length(intersect( setA_setB_setC_setdiffEXTRAS[[heaString]][["EXTRAS"]],sel)) ), 
                   rep("darkgreen",len=length(s2 %w/o% setA_setB_setC_setdiffEXTRAS[[heaString]][["EXTRAS"]] )),#  %w/o% setA_setB_setC_setdiffEXTRAS[[heaString]][["EXTRAS"]])), 
               
          rep("blue", len=length(s1)-length(intersect(sel,setA_setB_setC_setdiffEXTRAS[[heaString]][["EXTRAS"]]))), # %w/o% setA_setB_setC_setdiffEXTRAS[[heaString]][["EXTRAS"]])),
          rep("orange", len=orangegrey40),#length( intersect( setA_setB_setC_setdiffEXTRAS[[heaString]][["EXTRAS"]],sel) ) ),
          rep("lightgreen",len=length(s2  %w/o% setA_setB_setC_setdiffEXTRAS[[heaString]][["EXTRAS"]]) )#  %w/o% setA_setB_setC_setdiffEXTRAS[[heaString]][["EXTRAS"]]))  
   )
  
  NEWdataDvectors= t(as.matrix(toplotByHindScenario1b_reverse_digitalizedBacteria[[i]]))  
  dim(NEWdataDvectors)
  #NEWdataDvectors[,1:5]
  #C00469 C00084        C00473 C00376 C05577
  #1125630_start      0      0  0.000000e+00      0      0
  #411462_start       0      0  0.000000e+00      0      0
  #411487_start       0      0 -3.861008e-01      0      0
  #451640_start       0      0  0.000000e+00      0      0
  #1123263_start      0      0  0.000000e+00      0      0
  #1278306_start      0      0  0.000000e+00      0      0
  #537937_start       0      0  0.000000e+00      0      0
  #657322_start       0      0  0.000000e+00      0      0
  

  names(groups)<-rownames(NEWdataDvectors)
  
  mymetadata=data.frame('groups'=groups)
  #dim(pcadata)
  pcadata <-as.matrix(toplotByHindScenario1b_reverse_digitalizedBacteria[[i]]) 
  
  #-- removing the lower 10% of variables based on variance
  pcatoolsRes[[i]] <- pca(pcadata, metadata = mymetadata, removeVar = 0.1)
  rownames(pcatoolsRes[[i]]$loadings)<-rownames(pcatoolsRes[[i]]$loadings)
  
  pcatoolsRes[[i]][["plot"]]=list()
  
  minV<-ceiling(min(pcatoolsRes[[i]]$rotated[,1:2]))
  maxV<-floor(max(pcatoolsRes[[i]]$rotated[,1:2]))
  
  pl<-PCAtools::biplot(pcatoolsRes[[i]],
             showLoadings = T,
             labSize = 4.5,
             pointSize = 3,
             sizeLoadingsNames = 3.5,
             lengthLoadingsArrowsFactor = 0.5,
             ntopLoadings = 5,
             max.overlaps = 26,
             
             lab=c(newNAMS[ s1],
                   newNAMS[ s2],
                   newNAMS[ s1],
                   newNAMS[ s2]
             ), 
             colLoadingsArrows="grey", 
             colby = 'groups', # turquoise grey40 darkgreen blue orange lightgreen
             colkey = c(turquoise = "turquoise", grey40 = 'grey40',darkgreen='darkgreen',blue='blue',orange='orange',lightgreen='lightgreen'),
             #ylim=c(-20, 45),
             #xlim=c(-30, 50)
  )
  
  pcatoolsRes[[i]][["plot"]]<-pl
  
  loadings <- getLoadings(pcatoolsRes[[i]])
  
  # Extract loadings for PC1, PC2, and PC3
  PC1_loadings <- abs(loadings$PC1)
  PC2_loadings <- abs(loadings$PC2)
  PC3_loadings <- abs(loadings$PC3)
  
  # Get the indices that meet the conditions for each principal component
  indices_PC1 <- which(PC1_loadings > 0.1)
  indices_PC2 <- which(PC2_loadings > 0.1)
  indices_PC3 <- which(PC3_loadings > 0.1)
  
  # Combine the indices using union
  combined_indices <- union(indices_PC1, union(indices_PC2, indices_PC3))
  
  # Get the row names that correspond to the combined indices
  final_variables <- rownames(loadings)[combined_indices]
  PCAbacteria_allcmpdFromPCsLdgs[[heaString]] <-final_variables
  # Print the final variables
  #print(final_variables)
  fileName=paste('pca_SWmat_', heaString,'.pdf',sep="")
  pdf(fileName, width =20, height=26)
  #return(list( hm.disj, )
  plot(pl)
  dev.off()
}
str(allcmpdfFromPCsLdgs)

# creating weighted matrix loadings*original data matrix of samples
i=11
A1<-t(toplotByHindScenario1b_reverse_digitalizedBacteria[[i]][rownames(pcatoolsRes[[i]]$loadings),])*pcatoolsRes[[i]]$loadings[,1] # weighted by PCA1
A2<-t(toplotByHindScenario1b_reverse_digitalizedBacteria[[i]][rownames(pcatoolsRes[[i]]$loadings),])*pcatoolsRes[[i]]$loadings[,2] # weighted by PCA2
Afin<-A1+A2 #sum of PCA1+PCA2

# creating groups of trajectories based on PC1 and PC2

toplot<-as.matrix(pcatoolsRes[[i]]$rotated[,1:2])
wrefSet<-c() ### names of the rows from the reference
wstartSet<-c() ### names of the rows from the case
whatSet<-c() ### names of the rows from the what

MrefSet<-toplot[wrefSet,]
rownames(MrefSet)<-gsub("_ref","",rownames(MrefSet))
MstartSet<-toplot[wstartSet,]
rownames(MstartSet)<-gsub("_start","",rownames(MrefSet))
MhatSet<-toplot[whatSet,]
rownames(MhatSet)<-gsub("_hat","",rownames(MrefSet))

tmp<-merge(MrefSet, MstartSet, all=TRUE, by=rownames)
toplot_fin<-merge(tmp,MhatSet, all=TRUE, by=rownames)

reshclust<-hclust(dist(toplot_fin))
resvalid<-clValid(as.matrix(toplot_fin), nClust=2:8, method="ward")
bestK<-as.numeric(names(which.max(table(as.numeric(optimalScores(resvalid)[,3])))))

plot(as.dendrogram(reshclust)) #just plotting the dendrogram
table(cutree(reshclust, k=bestK))

# plotting the heatmap for each group of trajectories
impbact<-apply(Afin, 1, function(x) names(sort(abs(x), decreasing=T)[1:5]))

heatmap.2(Afin[,unique(as.vector(impbact))], col=colorRampPalette(c("blue","white","red"))(100), trace="none")


























##############################################################################################################################
library(gplots)
library(ggplot2)
library(dendextend)

a=as.data.frame(lasagna01Toplot[[heaString]])[,1:3]
rownames(a)<-as.vector(CHEMnamsKEGGCMPD[rownames(lasagna01Toplot[[heaString]])])
colnames(a)<-c(keggModules[sub('_cm$',"",colnames(lasagna01Toplot[[heaString]])[1:N])],"FromLdgs")
head(a)
#pdf("./health22.AFFECTEDkeggModules.pdf", height=28)
#a<-heatmap.2(, trace="none",  dendrogram="none",
             #col=colorRampPalette(c("pink","white","grey40"))(3), breaks=seq(0,1,by=0.5),
             
#heatmap(a, Rowv = NA, Colv = NA, col = c("white", "black"), scale = "none")           
             
              
#plot(a)
#dev.off()

#library(pheatmap)
#pdf("./health22.AFFECTEDkeggModules.pdf", width=12,height=16)
# Draw heatmap
#pheatmap(a, color = c("white", "grey40"), cluster_rows = FALSE, cluster_cols = FALSE)
#dev.off()
####################################### LASAGNA PLOT healthy individual 32 ############################################
library(RColorBrewer)
library(viridisLite)
library(circlize)
library("dendextend")
#
#load("./Data/deconvolveResultScenario1b_rev.rda")
#load("./Data/toplotByHindScenario1b_rev.rda")

source("./src/generateLasagnaSSTorMST.v15.R") 

nClBact=4
nClCPDS=4

  for(i in 1:32){
    
    #i=32
    #do you have all these?
    heaString=paste('hea',i,sep="") 
   
    wHat=deconvolveResultScenario1b_Reverse[[heaString]][["wHat_ReverseORReverseInt"]]
    #length(wHat)
    wref=deconvolveResultScenario1b_Reverse[[heaString]][["wref"]]
    #length(wref)
    dref=deconvolveResultScenario1b_Reverse[[heaString]][["dref"]][,1]
    #length(dref)  
    dhat=deconvolveResultScenario1b_Reverse[[heaString]][["dHat_ReverseORReverseInt"]][,1]
    #length(dhat)
    
  hm<-generateLasagnaFromWSmat(#sSTnoOvl_nSTwithOvl='sSTnoOvl',
    heaString,#'hea32',
    EXTRAS<-setA_setB_setC_setdiffEXTRAS[[heaString]][["EXTRAS"]],
    inputdataLasagnaDisj_rev[[heaString]],
    inputdataLasagnaOvl_rev[[heaString]],
    setA=setA_setB_setC_setdiffEXTRAS[[heaString]][["setA"]],
    setB=setA_setB_setC_setdiffEXTRAS[[heaString]][["setB"]],
    setC=setA_setB_setC_setdiffEXTRAS[[heaString]][["setC"]],# the overlap set; patient and healthy share this set
    wHat,
    wref,
    dref,
    dhat,
    compounds2LASAGNAdsj[[heaString]],
    compounds2LASAGNAovl_rev[[heaString]],
    4,
    4
  )

  }
which(grepl("Prevotella",newNAMS[names(deconvolveResultScenario1b_Reverse[[heaString]]$wHat_ReverseORReverseInt)])) 
deconvolveResultScenario1b_Reverse[[heaString]]$wHat_ReverseORReverseInt[c(43,74)]
which(grepl("Fusobac",newNAMS[names(deconvolveResultScenario1b_Reverse[[heaString]]$wHat_ReverseORReverseInt)])) 
deconvolveResultScenario1b_Reverse[[heaString]]$wHat_ReverseORReverseInt[c(76, 79, 80, 81 ,82 ,83, 84 ,85, 86, 87, 88, 89, 90, 91 ,92, 93)]



View(inputdataLasagnaDisj[[heaString]][compounds2LASAGNA[[heaString]], setA_setB_setC_setdiffEXTRAS[[heaString]][["EXTRAS"]]])
sort(colSums(inputdataLasagnaDisj[[heaString]][compounds2LASAGNA[[heaString]], setA_setB_setC_setdiffEXTRAS[[heaString]][["EXTRAS"]]]),decreasing=T)
newNAMS[names(sort(colSums(inputdataLasagnaDisj[[heaString]][compounds2LASAGNA[[heaString]], setA_setB_setC_setdiffEXTRAS[[heaString]][["EXTRAS"]]]),decreasing=T))[1:4]]
#1278306                                       556264                                      1123263 
#"Fusobacterium_russii_ATCC_25533" "Fusobacterium_nucleatum_subsp_animalis_D11"                       "Solobacterium_moorei" 
#469605 
#"Fusobacterium_gonidiaformans_3_1_5R" 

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
load("~/deconvolve_newgithub_persicomaria/deconvolve_FULLvignette/Data/NAMSandNAMSinv.updated.rda")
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
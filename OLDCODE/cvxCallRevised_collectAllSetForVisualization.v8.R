
rm(list=ls())
ls()
setwd("~/deconvolve_github_persicomaria/FULL/codechuncks/")
getwd()
load("Smat_Wirbel_segata2019_16fusobac.rda")
# then you will have in R env the r data structure Smat

load("./Data/reordered.listOfDataFramesBoth.rda")
################################################################################
load("Smat_23Extras.rda")
# then you will have in R env the r data structure S.extrasFor1br.mat
Smat23<-S.extrasFor1br.mat
load("prototype_scenario1_2_reverse_afterKOSbySPEnorm.rda")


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

library(CVXR)
load("./Data/NAMSandNAMSinv.updated.rda")
deconvolveResultScenario1b_Reverse<-list()

toplotByHindScenario1b_reverse=list()

setdiffhea.EXTRAS.list=list()# do we have extras in the healthy individual we want to perturb (if yes, it would mean that extras are not always a disjoint set)
setdiffEXTRAS.hea.list=list()

setdiffpat.EXTRAS.list=list() # do we have extras in reference patients (if yes, it would mean that extras are not always a disjoint set)
#setdiffEXTRAS.pat.list=list() I do not need to collect this

##int.case.EXTRAS.list=list()# do we have extras in the healthy individual we want to perturb (if yes, it would mean that extras are not always a disjoint set)
##int.ref.EXTRAS.list=list() # do we have

intersec.case.extras <-list()
intersec.ref.extras <-list()

shared<-list()
case.specific<-list()
ref.specific<-list()

inputdata2VisualizationFunctions<-list()
#### DECISION : THE OVERLAP BACTERIA SET WILL STAY IN REFERENCE AND HEALTHY BUT WE WILL REFINE AND EDIT THE EXTRAS SET IN A SUCH WAY THAT IT WILL BE A DISJOINT SET

for (i in 1:32){
  
  heaString=paste('hea',i,sep="") 
  patString=paste('pat',prototype_scenario1_2_reverse[i],sep="")
  
  inputdata2VisualizationFunctions[[heaString]]<-list()
  
  setdiffhea.EXTRAS.list[[heaString]]=list()
  setdiffEXTRAS.hea.list[[heaString]]=list()
  
  setdiffpat.EXTRAS.list[[heaString]]=list()
  
  shared[[heaString]]<-list()
  case.specific[[heaString]]<-list()
  
  ref.specific[[patString]]<-list()
  
  #  assembling set of species reference (for disease because this is 1 b reverse workflow)
  keepRef=which(rownames(reordered.listOfDataFramesCRC[[prototype_scenario1_2_reverse[i]]]) %in% colnames(S.mat))
  
  myWrefReordered=which(reordered.listOfDataFramesCRC[[prototype_scenario1_2_reverse[i]]]$ V2[keepRef] !=0)
  
  speciesInDiseasedProto=rownames(reordered.listOfDataFramesCRC[[prototype_scenario1_2_reverse[i]]])[keepRef][myWrefReordered]
  
  wref<-reordered.listOfDataFramesCRC[[prototype_scenario1_2_reverse[i]]]$ V2[keepRef][myWrefReordered] # [myWstartReordered]
  
  names(wref)<-speciesInDiseasedProto
  #@
  
  setdiffpat.EXTRAS.list[[patString]]=setdiff(names(wref), colnames(Smat23))
  cat("len of NOT overlapping extras in reference patient is: ",length(setdiffpat.EXTRAS.list[[patString]] ),"\n")
  # if there are extras contributing to the wref this is fine with me so I do not need to do which(names(wref) %in% setdiffpat.EXTRAS.list[[heaString]]
  # I want that the overlap with extras weightes according to data become part of the mathematical formulation of the problem as dref
  
  #  assembling set of species for healthy ind (this is 1 b reverse workflow, we want to make healthy ind an diseased ind)
  keep=which(rownames(reordered.listOfDataFramesH[[i]]) %in% colnames(S.mat))
  
  myWstartReordered=which(reordered.listOfDataFramesH[[i]]$ V2[keep] !=0)
  
  speciesInHealthyInd=rownames(reordered.listOfDataFramesH[[i]])[keep][myWstartReordered]
  
  wstart_Reverse<-reordered.listOfDataFramesH[[i]]$ V2[keep][myWstartReordered] 
  names(wstart_Reverse)<-speciesInHealthyInd 
  
  
  setdiffhea.EXTRAS.list[[heaString]]=setdiff(names(wstart_Reverse),colnames(Smat23))
  setdiffEXTRAS.hea.list[[heaString]]=setdiff(colnames(Smat23),names(wstart_Reverse))
  
  extraSpecies=rep(0,length(setdiffEXTRAS.hea.list[[heaString]]))
  
  names(extraSpecies)<-setdiffEXTRAS.hea.list[[heaString]]
  cat("len of NOT overlapping extras in healthy indiv. is: ",length( setdiffEXTRAS.hea.list[[heaString]]),"\n")
  
  cat("overlap set: ",newNAMS[intersect(colnames(Smat23),names(wstart_Reverse))],"\n")
  
  intersec.case.extras[[heaString]]<-list()
  intersec.case.extras[[heaString]]<-intersect(colnames(Smat23),names(wstart_Reverse))
  
  shared[[heaString]]<-intersect(setdiffpat.EXTRAS.list[[patString]],setdiffhea.EXTRAS.list[[heaString]])
  case.specific[[heaString]]<-setdiff(setdiffhea.EXTRAS.list[[heaString]],setdiffpat.EXTRAS.list[[patString]])
  
  ref.specific[[patString]]<-setdiff(setdiffpat.EXTRAS.list[[patString]],setdiffhea.EXTRAS.list[[heaString]])
  
  cat("overlap set in comparing ref and extra sets: ",newNAMS[intersect(colnames(Smat23),names(wref))],"\n")
  
  intersec.ref.extras[[patString]]<-list()
  intersec.ref.extras[[patString]]<-intersect(colnames(Smat23),names(wref))
  
  #@
  updated.names.wref_Reverse<- names(wref)[names(wref) %in% c(shared[[heaString]],intersec.ref.extras[[heaString]],ref.specific[[patString]])]
  wref_Reverse <- wref[names(wref) %in% updated.names.wref_Reverse]
  #@
  updated.names.wstart_Reverse<-names(wstart_Reverse)[names(wstart_Reverse) %in% c(shared[[heaString]],intersec.case.extras[[heaString]],case.specific[[heaString]])]
  wstart_Reverse <- wstart_Reverse[names(wstart_Reverse) %in% updated.names.wstart_Reverse]
  
  wstart_Reverse <- c(wstart_Reverse,extraSpecies) # THE EXTRAS ARE ASSIGNED THE VALUES OF ZEROS ...WILL THIS CHANGE AFTER APPLY THE PROCEDURE?
  
  #wstart_Reverse_fin=
  SmatHealthyIndSpecies=S.mat[,names(wstart_Reverse)]
  SmatHealthyIndSpeciesPlusExtras=cbind(SmatHealthyIndSpecies,Smat23[,names(extraSpecies)])
  
  ### Reverse AND adding extras bad guys to appraoch the disease
  
  deconvolveResultScenario1b_Reverse[[heaString]]<-list()
  deconvolveResultScenario1b_Reverse[[heaString]]<-cvxrCallWrapper2(
    
    SmatHealthyIndSpeciesPlusExtras,# the dictionary of functions for the healthy individual closest to a certain CRC individual
    wstart_Reverse, # the healthy individual we want to convert in diseased individual
    wref_Reverse)# the diseased metabolome
  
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
  
  
  #<-> solutionSet INCLUDES THE SETDIFF, THE COMMON AND THE EXTRAS
  solutionSet=names(deconvolveResultScenario1b_Reverse[[heaString]]$wHat_ReverseORReverseInt)
  SWmat.hat.hea=t(t(SmatHealthyIndSpeciesPlusExtras[,solutionSet]) * as.vector(deconvolveResultScenario1b_Reverse[[heaString]]$wHat_ReverseORReverseInt[,1]))
  colnames(SWmat.hat.hea)<-paste0(colnames(SWmat.hat.hea),'_hat',sep='')
  
  beforeSolutionSet= names(deconvolveResultScenario1b_Reverse[[heaString]]$wstart)
  SWmat.start.hea=t(t(SmatHealthyIndSpeciesPlusExtras[,beforeSolutionSet]) * as.vector(deconvolveResultScenario1b_Reverse[[heaString]]$wstart))
  colnames(SWmat.start.hea)<-paste0(colnames(SWmat.start.hea),'_start',sep='')
  
  refSet=names(deconvolveResultScenario1b_Reverse[[heaString]][["wref"]])
  SWmat.ref=t(t(S.mat[,refSet]) * as.vector(deconvolveResultScenario1b_Reverse[[heaString]]$wref))
  colnames(SWmat.ref)<-paste0(colnames(SWmat.ref),'_ref',sep='')
  
  inputdata2VisualizationFunctions[[heaString]]<-cbind(SWmat.hat.hea, SWmat.start.hea, SWmat.ref)
  
  #
  
  #col.group <- c(rep("light green", times=1), # close proto
  #              rep("black", times=1),      #orig
  #             rep("dark green", times=1),  #hat1
  #            rep("orange", times=1)#,   #hat2
  
}
save(deconvolveResultScenario1b_Reverse,file="deconvolveResultScenario1b_rev_25Sept24.rda")

save(inputdata2VisualizationFunctions,file="inputdata2VisualizationFunctions_1b_rev_25Sept24.rda")

save(toplotByHindScenario1b_reverse,file="toplotByHindScenario1b_rev_25Sept24.rda")

save(setdiffhea.EXTRAS.list,file="setdiffhea.EXTRAS.rda")# do we have extras in the healthy individual we want to perturb (if yes, it would mean that extras are not always a disjoint set)
save(setdiffEXTRAS.hea.list,file="setdiffEXTRAS.hea.list.rda")# do we have extras in the healthy individual we want to perturb (if yes, it would mean that extras are not always a disjoint set)

save(setdiffpat.EXTRAS.list ,file="setdiffpat.EXTRAS.rda")# do we have extras in reference patients (if yes, it would mean that extras are not always a disjoint set)
# I do not need extras without overlap set with ref

#save(int.ref.EXTRAS.list,file="int.ref.EXTRAS.list.rda") # do we have

save(intersec.case.extras,file="intersec.case.extras.rda")
save(intersec.ref.extras,file="intersec.ref.extras.rda")

save(shared, file="shared.rda")
save(case.specific, file="case.specific.rda")
save(ref.specific, file="ref.specific.rda")
################################################# INSPECTING THE RESULTS #########################################################################

# as you can see here, although Fusobacterium_nucleatum is not always present in the reference diseased individual , nonetheles the algorithm choose it to make worse the flora of associated healthy ind
unlist(lapply(deconvolveResultScenario1b_Reverse, function(x) which(grepl("Fusobacterium_nucleatum",newNAMS[names(x$wHat_ReverseORReverseInt)]))))
unlist(lapply(deconvolveResultScenario1b_Reverse, function(x) which(grepl("Fusobacterium_nucleatum",newNAMS[names(x$wstart)]))))
unlist(lapply(deconvolveResultScenario1b_Reverse, function(x) which(grepl("Fusobacterium_nucleatum",newNAMS[names(x$wref)]))))
#hea3 hea22 hea27 
#1     1     3 
#> prototype_scenario1_2_reverse[3]
#[1] 13
#> prototype_scenario1_2_reverse[22]
#[1] 13
#> prototype_scenario1_2_reverse[27]
#[1] 3
newNAMSinv["Fusobacterium_nucleatum"] #469606
which(names(deconvolveResultScenario1b_Reverse$hea1$wstart) == "469606")
deconvolveResultScenario1b_Reverse$hea1$wstart[84]
# 0
which(names(deconvolveResultScenario1b_Reverse$hea1$wHat_ReverseORReverseInt) == "469606")
# 0
deconvolveResultScenario1b_Reverse$hea1$wHat_ReverseORReverseInt[,1][84] # 1.370433e-09

which(names(deconvolveResultScenario1b_Reverse$hea11$wstart) == "469606")
deconvolveResultScenario1b_Reverse$hea11$wstart[67]
# 0
which(names(deconvolveResultScenario1b_Reverse$hea21$wstart) == "469606")
deconvolveResultScenario1b_Reverse$hea21$wstart[86]
# 0
which(names(deconvolveResultScenario1b_Reverse$hea19$wstart) == "469606")
deconvolveResultScenario1b_Reverse$hea19$wstart[76]
# 0

#unlist(lapply(deconvolveResultScenario1b_Reverse, function(x) x$wref[which(grepl("Fusobacterium_nucleatum",newNAMS[names(x$wref)]))]))

#unlist(lapply(deconvolveResultScenario1b_Reverse, function(x) x$wstart[which(grepl("Fusobacterium_nucleatum",newNAMS[names(x$wstart)]))]))

unlist(lapply(deconvolveResultScenario1b_Reverse, function(x) which(grepl("Gemella",newNAMS[names(x$wstart)]))))

head(str(intersec.case.extras))
head(str(intersec.ref.extras))


head(str(shared))
head(str(case.specific))
head(str(ref.specific))

#setdiffhea.EXTRAS.list,file="setdiffhea.EXTRAS.list.rda")# HERE YOU SEE IF SOME HEALTHY IND. CONTAINED THE BAD GUYS ALREADY 
#save(EXTRAS.setdiffpat.list,file="EXTRAS.setdiffpat.list.rda")# HERE YOU SEE IF SOME PATIENTS CONTAINED THE BAD GUYS ALREADY BEFORE ASKYING CVX TO TAKE SOME BAD GUYS FROM EXTRAS
#setdiffhea.EXTRAS.list
#EXTRAS.setdiffpat.list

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

InPatients=unlist(lapply(setdiffpat.EXTRAS.list,function(x) length(x))) # I did pruning of extras 
names(InPatients)<-paste0('pat',prototype_scenario1_2_reverse)
InPatients

#View(inputdata2VisualizationFunctions$"hea31")
str( inputdata2VisualizationFunctions)
################################################# END FOR INSPECTING THE RESULTS #########################################################################

############################## VISUALIZE BY PCA ON SWMAT #################################################################################################
############################################ PCA PLOT TO UNDERSTAND THE SHIFT AND ASSOCIATIONS BETWEEN COMPOUND AND CHOSEN BACTERIA ######################
##########################################################################################################################################################
load("deconvolveResultScenario1b_rev_25Sept24.rda")
#### first create a selection based on an arbitrary cutoff to filter out the species whose rel abundances did not change more than the chosen cutoff
#load("C:\\Users\\user\\Desktop\\deconvolve_OnGithub_persicomaria\\FULL\\chunksOfCode\\Data\\CHEMnamsKEGGCMPDwithGlycansWithInv.rda")
library(PCAtools)

pcatoolsRes=list()
PCAbacteria_allcmpdFromPCsLdgs=list()
toplotByHindScenario1b_reverse_digitalizedBacteria<-list()
for (i in 1:32){
  #i=11
  toplotByHindScenario1b_reverse_digitalizedBacteria[[i]]<-list()
  heaString=paste('hea',i,sep="") 
  patString=paste('pat',prototype_scenario1_2_reverse[i],sep="")
  
  #inputdata2VisualizationFunctions[[heaString]]<-cbind(SWmat.hat.hea, SWmat.start.hea, SWmat.ref)
  
  toplotByHindScenario1b_reverse_digitalizedBacteria[[i]]<-inputdata2VisualizationFunctions[[heaString]]
  groups<-c(rep('hat',len=length(grep('_hat' ,colnames(inputdata2VisualizationFunctions[[heaString]])) ) ),
            rep('start',len=length(grep('_start', colnames(inputdata2VisualizationFunctions[[heaString ]]))) ),
            rep('ref',len=length(grep('_ref', colnames(inputdata2VisualizationFunctions[[heaString]]))) )
  )
  cat(length(groups),"\n")
  subgroups<-c( rep('hat_shrd',len=length(shared[[heaString]]) ) ,
               rep('hat_intxtrs',len=length(intersec.case.extras[[heaString]]) ) ,
               rep('hat_spcfc',len=length(case.specific[[heaString]]) ) ,
               #rep('hat_xtrs',len=length(setdiffEXTRAS.hea.list[[heaString]])),
               rep('start_shrd',len=length(shared[[heaString]]) ) ,
               rep('start_intxtrs',len=length(intersec.case.extras[[heaString]]) ) ,
               rep('start_spcfc',len=length(case.specific[[heaString]]) ) ,
               #rep('start_xtrs',len=length(setdiffEXTRAS.hea.list[[heaString]])),#remember thaT wstart_Reverse <- c(wstart_Reverse,extraSpecies)
               rep('ref_shrd',len=length(shared[[heaString]]))  ,
               rep('ref_intxtrs',len=length(intersec.ref.extras[[patString]]) ) ,
               rep('ref_spcfc',len=length(ref.specific[[patString]]) ) 
               
            #rep('ref',len=length(grep('_ref', colnames(inputdata2VisualizationFunctions[[heaString]]))) )
  )
  
  cat(length(subgroups),"\n")
  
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
  
  # this must hold: rownames(metadata) identical to colnames(pcadata)
  mymetadata=data.frame('groups'=groups,'subgroups'=subgroups)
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
                       
                       #lab=c(newNAMS[ s1],
                        #     newNAMS[ s2],
                         #    newNAMS[ s1],
                          #   newNAMS[ s2]
                       #), 
                       colLoadingsArrows="grey", 
                       colby = 'groups', # turquoise grey40 darkgreen blue orange lightgreen
                       #colkey = c(hat_shrd = "darkolivegreen3", hat_intxtrs = 'orange',hat_spcfc='blue',blue='blue',orange='orange',lightgreen='lightgreen'),
                       
                       colkey = c(hat = "darkolivegreen3", start = 'darkgreen',ref='lightgreen'),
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
  fileName=paste('pca_SWmat_Wed25Sept24_', heaString,'.pdf',sep="")
  pdf(fileName, width =20, height=26)
  #return(list( hm.disj, )
  plot(pl)
  dev.off()
}
str(allcmpdfFromPCsLdgs)

save("pcatoolsRes",file = "pcatoolsResWed25Sept24.rda")
#############################################################################################################################
#############################################################################################################################
#@

# creating weighted matrix loadings*original data matrix of samples
i=1

heaString=paste('hea',i,sep="") 
patString=paste('pat',prototype_scenario1_2_reverse[i],sep="")

A1<-t(toplotByHindScenario1b_reverse_digitalizedBacteria[[i]][rownames(pcatoolsRes[[i]]$loadings),])*pcatoolsRes[[i]]$loadings[,1] # weighted by PCA1
A2<-t(toplotByHindScenario1b_reverse_digitalizedBacteria[[i]][rownames(pcatoolsRes[[i]]$loadings),])*pcatoolsRes[[i]]$loadings[,2] # weighted by PCA2
Afin<-A1+A2 #sum of PCA1+PCA2
dim(Afin)

# creating groups of trajectories based on PC1 and PC2
# should I evaluate also intersect(intersec.ref.extras[[patString]],intersec.case.extras[[heaString]] ) ?!

toplot<-as.matrix(pcatoolsRes[[i]]$rotated[,1:2])
wrefSet<-c(ref.specific[[patString]],shared[[heaString]],intersec.ref.extras[[patString]]) ### names of the rows from the reference
wrefSet<-paste0(wrefSet,"_ref",sep="")

wstartSet<-c(case.specific[[heaString]],shared[[heaString]],intersec.case.extras[[patString]]) ### names of the rows from the case
wstartSet<-paste0(wstartSet,"_start",sep="")

whatSet<-c(case.specific[[heaString]],shared[[heaString]],intersec.case.extras[[patString]]) ### names of the rows from the what
whatSet<-paste0(whatSet,"_hat",sep="")

MrefSet<-toplot[wrefSet,]
rownames(MrefSet)<-gsub("_ref","",rownames(MrefSet))

MstartSet<-toplot[wstartSet,]
rownames(MstartSet)<-gsub("_start","",rownames(MstartSet))

MhatSet<-toplot[whatSet,]
rownames(MhatSet)<-gsub("_hat","",rownames(MhatSet))

tmp<-merge(MrefSet, MstartSet,  by = 'row.names', all = TRUE)
rownames(tmp)<-tmp$Row.names
tmp=tmp[,-1]
toplot_fin<-merge(tmp, MhatSet, by = 'row.names', all = TRUE)
toplot_fin[is.na(toplot_fin)] <- 0 
library("clValid")
reshclust<-hclust(dist(toplot_fin))
resvalid<-clValid(as.matrix(toplot_fin), nClust=2:8, method="ward.D")
bestK<-as.numeric(names(which.max(table(as.numeric(optimalScores(resvalid)[,3])))))

plot(as.dendrogram(reshclust)) #just plotting the dendrogram
table(cutree(reshclust, k=bestK))

# plotting the heatmap for each group of trajectories
impbact<-apply(Afin, 1, function(x) names(sort(abs(x), decreasing=T)[1:5]))

heatmap.2(Afin[,unique(as.vector(impbact))], col=colorRampPalette(c("blue","white","red"))(100), trace="none")
#@

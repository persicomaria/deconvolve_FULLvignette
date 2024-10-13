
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

load("~/deconvolve_github_persicomaria/FULL/codechuncks/Smat_Wirbel_segata2019_16fusobac.rda")
dim(S.mat)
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
#################################################################################################################################
###############################   wrapper for CVX BASED ROUTINE #################################################################
############################### EXP 1B REVERSE ##################################################################################
library(CVXR)
load("./Data/NAMSandNAMSinv.updated.rda")
deconvolveResultScenario1b_Reverse<-list()

toplotByHindScenario1b_reverse=list()

#here we want to create the conditions to pass to cvx a real extra set (no overlap WITH CASE's set)
#extras must be a disjoint set in our software design that we provide to the algorithm set with weights = 0
#...if there is overlap with ref set, that is fine, if there is an overlap with case's set the original weight is kept
# then this overlap is further evaluated: it can be labelled as shared (with ref) or specific (case specific)

#setdiffhea.EXTRAS.list=list()
setdiffEXTRAS.hea.list=list()

setdiffpat.EXTRAS.list=list() # do we have extras in reference patients (if yes, it would mean that extras are not always a disjoint set)
#setdiffEXTRAS.pat.list=list() I do not need to collect this

# we want just to record this information for access later
intersec.case.extras <-list()
intersec.ref.extras <-list()

shared<-list()
case.specific<-list()
ref.specific<-list()
speciesZerosInDiseasedProto.update<-list()
speciesZerosInHealthyInd.update <-list()

inputdata2VisualFxPCAtraj<-list()
#### THE OVERLAP BACTERIA SET WILL STAY IN REFERENCE AND HEALTHY BUT WE WILL REFINE AND EDIT THE EXTRAS SET IN A SUCH WAY THAT IT WILL BE A DISJOINT SET
"%w/o%" <- function(x, y) x[!x %in% y] #--  x without y
for (i in 1:32){
  
  heaString=paste('hea',i,sep="") 
  patString=paste('pat',prototype_scenario1_2_reverse[i],sep="")
  
  inputdata2VisualFxPCAtraj[[heaString]]<-list()
  
  #setdiffhea.EXTRAS.list[[heaString]]=list()
  setdiffEXTRAS.hea.list[[heaString]]=list()
  
  #setdiffpat.EXTRAS.list[[heaString]]=list()
  
  shared[[heaString]]<-list()
  case.specific[[heaString]]<-list()
  
  ref.specific[[patString]]<-list()
  
  speciesZerosInDiseasedProto.update[[heaString]]<-list()
  speciesZerosInHealthyInd.update[[heaString]] <-list()
  #  assembling set of species reference (for disease because this is 1 b reverse workflow)
  keepRef = which(rownames(reordered.listOfDataFramesCRC[[prototype_scenario1_2_reverse[i]]]) %in% colnames(S.mat))
  
  myWrefReordered=which(reordered.listOfDataFramesCRC[[prototype_scenario1_2_reverse[i]]]$ V2[keepRef] !=0)
  myWrefReordered.complementar=which(reordered.listOfDataFramesCRC[[prototype_scenario1_2_reverse[i]]]$ V2[keepRef] ==0)
  
  speciesInDiseasedProto = rownames(reordered.listOfDataFramesCRC[[prototype_scenario1_2_reverse[i]]])[keepRef][myWrefReordered]
  speciesZerosInDiseasedProto = rownames(reordered.listOfDataFramesCRC[[prototype_scenario1_2_reverse[i]]])[keepRef][myWrefReordered.complementar]
  
  wref <- reordered.listOfDataFramesCRC[[prototype_scenario1_2_reverse[i]]]$ V2[keepRef][myWrefReordered] # [myWstartReordered]
  
  names(wref) <- speciesInDiseasedProto
  #@
  cat("overlap set in comparing ref and extra sets: ",newNAMS[intersect(colnames(Smat23),names(wref))],"\n")
  # I want that the overlap with extras weightes according to data become part of the mathematical formulation of the problem as dref
  
  intersec.ref.extras[[patString]]<-list()
  intersec.ref.extras[[patString]]<-intersect(colnames(Smat23),names(wref))
  
  # not interested in this
  #setdiffpat.EXTRAS.list[[patString]]=setdiff(names(wref), colnames(Smat23))
 
  #  assembling set of species for healthy ind (this is 1 b reverse workflow, we want to make healthy ind an diseased ind)
  keep=which(rownames(reordered.listOfDataFramesH[[i]]) %in% colnames(S.mat))
  
  myWstartReordered=which(reordered.listOfDataFramesH[[i]]$ V2[keep] !=0)
  myWstartReordered.complementar=which(reordered.listOfDataFramesH[[i]]$ V2[keep] ==0)
  
  speciesInHealthyInd=rownames(reordered.listOfDataFramesH[[i]])[keep][myWstartReordered]
  speciesZerosInHealthyInd=rownames(reordered.listOfDataFramesH[[i]])[keep][myWstartReordered.complementar]
  
  wstart_Reverse<-reordered.listOfDataFramesH[[i]]$ V2[keep][myWstartReordered] 
  names(wstart_Reverse)<-speciesInHealthyInd 
  
  #setdiffhea.EXTRAS.list[[heaString]]=setdiff(names(wstart_Reverse),colnames(Smat23))
  setdiffEXTRAS.hea.list[[heaString]]=setdiff(colnames(Smat23),names(wstart_Reverse))
  
  extraSpecies=rep(0,length(setdiffEXTRAS.hea.list[[heaString]]))
  
  names(extraSpecies)<-setdiffEXTRAS.hea.list[[heaString]]
  cat("len of NOT overlapping extras in healthy indiv. is: ",length( setdiffEXTRAS.hea.list[[heaString]]),"\n")
  
  cat("overlap set: ",newNAMS[intersect(colnames(Smat23),names(wstart_Reverse))],"\n")
  
  intersec.case.extras[[heaString]]<-list()
  intersec.case.extras[[heaString]]<-intersect(colnames(Smat23),names(wstart_Reverse))
  
  #shared[[heaString]]<-intersect(setdiffpat.EXTRAS.list[[patString]],setdiffhea.EXTRAS.list[[heaString]])
  shared[[heaString]]<-intersect(names(wstart_Reverse),names(wref))
  
  case.specific[[heaString]] <- names(wstart_Reverse) %w/o% shared[[heaString]] #setdiff(setdiffhea.EXTRAS.list[[heaString]],setdiffpat.EXTRAS.list[[patString]])
  
  ref.specific[[patString]]<- names(wref) %w/o% shared[[heaString]] #,setdiffhea.EXTRAS.list[[heaString]])
  
  cat("intersection with zeros set\n")
  cat(intersect(speciesZerosInHealthyInd,shared[[heaString]]),"\n")
  cat(intersect(speciesZerosInDiseasedProto,shared[[heaString]]),"\n")
  
  speciesZerosInDiseasedProto.update[[heaString]] <- speciesZerosInDiseasedProto[speciesZerosInDiseasedProto %in% shared[[heaString]]]
  speciesZerosInHealthyInd.update[[heaString]] <- speciesZerosInHealthyInd[speciesZerosInHealthyInd %in% shared[[heaString]]]
  
  #@
  #updated.names.wref_Reverse<- names(wref)[names(wref) %in% c(shared[[heaString]],intersec.ref.extras[[patString]],ref.specific[[patString]])]
  #updated.names.wref_Reverse <- c(shared[[heaString]],intersec.ref.extras[[patString]],ref.specific[[patString]])
  #wref_Reverse <- wref[updated.names.wref_Reverse]
  #@
  #updated.names.wstart_Reverse<-names(wstart_Reverse)[names(wstart_Reverse) %in% c(shared[[heaString]],intersec.case.extras[[heaString]],case.specific[[heaString]])]
  #wstart_Reverse <- wstart_Reverse[names(wstart_Reverse) %in% updated.names.wstart_Reverse]
  
  wstart_Reverse <- c(wstart_Reverse,extraSpecies) # THE EXTRAS ARE ASSIGNED THE VALUES OF ZEROS ...WILL THIS CHANGE AFTER APPLY THE PROCEDURE?
  
  #wstart_Reverse_fin=
  SmatHealthyIndSpecies=S.mat[,names(wstart_Reverse)]
  SmatHealthyIndSpeciesPlusExtras=cbind(SmatHealthyIndSpecies,Smat23[,names(extraSpecies)])
  
  ### Reverse AND adding extras bad guys to appraoch the disease
  
  deconvolveResultScenario1b_Reverse[[heaString]]<-list()
  deconvolveResultScenario1b_Reverse[[heaString]]<-cvxrCallWrapper2(
    
    SmatHealthyIndSpeciesPlusExtras,# the dictionary of functions for the healthy individual closest to a certain CRC individual
    wstart_Reverse, # the healthy individual we want to convert in diseased individual
    wref)# the diseased metabolome, this is the wrapper for reverse experiment
  
  # data structure for arrays of PCA plots
  cat("create toplot\n")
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

#############################################################################################  
  cat("create data structure for SWmat\n")
  cat("SWmat will be input for PCA trajectory visualization\n")
  #<-> solutionSet INCLUDES THE case Specific, THE COMMON AND THE EXTRAS
  
  solutionSet=names(deconvolveResultScenario1b_Reverse[[heaString]]$wHat_ReverseORReverseInt)
  SWmat.hat.case=t(t(SmatHealthyIndSpeciesPlusExtras[,solutionSet]) * as.vector(deconvolveResultScenario1b_Reverse[[heaString]]$wHat_ReverseORReverseInt[,1]))
  colnames(SWmat.hat.case)<-paste0(colnames(SWmat.hat.case),'_hat',sep='')
  #SWmat.hat.case=SWmat.hat.case[,unique(colnames(SWmat.hat.case))]
  
  hat_shrd<-paste0(shared[[heaString]],'_hat',sep='')
  SWmat.hat.case.shrd<-SWmat.hat.case[,hat_shrd]
  
  #hat_intxtrs<-paste0(intersec.case.extras[[heaString]],'_hat',sep='')
  #if(length(hat_intxtrs) ==1 && hat_intxtrs=='_hat'){SWmat.hat.case.intxtrs<-NULL}else if(length(hat_intxtrs) > 1){
    #SWmat.hat.case.intxtrs<-SWmat.hat.case[,hat_intxtrs]
  #}else if(length(hat_intxtrs) == 1){
    #SWmat.hat.case.intxtrs<-data.frame(tmp=SWmat.hat.case[,hat_intxtrs])
    #colnames(SWmat.hat.case.intxtrs)<-hat_intxtrs
  #}
  
  hat_spcfc<-paste0(case.specific[[heaString]],'_hat',sep='')
  SWmat.hat.case.spcfc<-SWmat.hat.case[,hat_spcfc]
  
  hat_xtrs<-paste0(setdiffEXTRAS.hea.list[[heaString]],'_hat',sep='')
  SWmat.hat.case.xtrs<-SWmat.hat.case[,hat_xtrs]
  
  #<-> original weights before calling the algorithm
  beforeSolutionSet= names(deconvolveResultScenario1b_Reverse[[heaString]]$wstart)
  SWmat.start.case=t(t(SmatHealthyIndSpeciesPlusExtras[,beforeSolutionSet]) * as.vector(deconvolveResultScenario1b_Reverse[[heaString]]$wstart))
  colnames(SWmat.start.case)<-paste0(colnames(SWmat.start.case),'_start',sep='')
  #SWmat.start.case=SWmat.start.case[,unique(colnames(SWmat.start.case))]
  
  #Wed9-10
  start_shrd.0<-paste0(shared[[heaString]],'_start',sep='')
  
  if(length(speciesZerosInHealthyInd.update[[heaString]]) >=1){
  start_shrd.1<-paste0(shared[[heaString]],'_start',sep='')
  SWmat.start.case.shrd.1<-SWmat.start.case[,start_shrd.1]
  
  start_shrd.2<-paste0(speciesZerosInHealthyInd.update[[heaString]],'_start',sep='')
  SWmat.start.case.2<- matrix(0,nrow = length(rownames(SWmat.start.case.shrd.1)), ncol = length(speciesZerosInHealthyInd.update[[heaString]]), dimnames = list(rownames(SWmat.start.case.shrd.1), speciesZerosInHealthyInd.update[[heaString]]))
  SWmat.start.case.shrd<-cbind(SWmat.start.case[,start_shrd.1],SWmat.start.case[,start_shrd.2])
  
  }else{
    
    SWmat.start.case.shrd<-SWmat.start.case[,start_shrd.0]
  }
  
  #start_intxtrs<-paste0(intersec.case.extras[[heaString]],'_start',sep='')
  #if(length(start_intxtrs)==1 && start_intxtrs == '_start'){SWmat.start.case.intxtrs<-NULL}else if(length(start_intxtrs) > 1){
    #SWmat.start.case.intxtrs<-SWmat.start.case[,start_intxtrs] 
  #}else if(length(start_intxtrs) == 1){
    #SWmat.start.case.intxtrs<-data.frame(tmp=SWmat.start.case[,start_intxtrs])
    #colnames(SWmat.start.case.intxtrs)<-start_intxtrs
  #}
  
  start_spcfc<-paste0(case.specific[[heaString]],'_start',sep='')
  SWmat.start.case.spcfc<-SWmat.start.case[,start_spcfc]
  
  start_xtrs<-paste0(setdiffEXTRAS.hea.list[[heaString]],'_start',sep='')
  SWmat.start.case.xtrs<-SWmat.start.case[,start_xtrs]
  
  refSet=names(deconvolveResultScenario1b_Reverse[[heaString]][["wref"]])
  SWmat.ref=t(t(S.mat[,refSet]) * as.vector(deconvolveResultScenario1b_Reverse[[heaString]]$wref))
  colnames(SWmat.ref)<-paste0(colnames(SWmat.ref),'_ref',sep='')
  #SWmat.ref=SWmat.ref[,unique(colnames(SWmat.ref))]
  
  #Wed9-10
  ref_shrd.0<-paste0(shared[[heaString]],'_ref',sep='')
  if(length(speciesZerosInDiseasedProto.update[[heaString]]) >=1){
    ref_shrd.1<-paste0(shared[[heaString]],'_ref',sep='')
   
    ref_shrd.2<-paste0(speciesZerosInDiseasedProto.update[[heaString]],'_ref',sep='')
    SWmat.ref.shrd.1<-SWmat.ref[,ref_shrd.1]
    #SWmat.ref.shrd.2<-SWmat.ref[,ref_shrd.2]
    SWmat.ref.shrd.2<- matrix(0,nrow = length(rownames(SWmat.ref.shrd.1)), ncol = length(speciesZerosInDiseasedProto.update[[heaString]]), dimnames = list(rownames(SWmat.ref.shrd.1), speciesZerosInDiseasedProto.update[[heaString]]))
    SWmat.ref.shrd<-cbind(SWmat.ref[,ref_shrd.1],SWmat.ref[,ref_shrd.2]) 
  }else{
    
    SWmat.ref.shrd<-SWmat.ref[,ref_shrd.0]
  }
  
  
  #ref_intxtrs=paste0(intersec.ref.extras[[patString]] ,'_ref',sep='') 
  #if(length(ref_intxtrs) == 1 && ref_intxtrs == '_ref' ){SWmat.ref.intxtrs<-NULL}else if(length(ref_intxtrs) > 1){
    #SWmat.ref.intxtrs<-SWmat.ref[,ref_intxtrs]
  #}else if(length(ref_intxtrs) == 1){
    #SWmat.ref.intxtrs<-data.frame(tmp=SWmat.ref[,ref_intxtrs])
    #colnames(SWmat.ref.intxtrs)<-ref_intxtrs
  #}
  
  ref_spcfc=paste0(ref.specific[[patString]],'_ref',sep='') 
  SWmat.ref.spcfc<-SWmat.ref[,ref_spcfc]
  
  #estimated community
  inputdata2VisualFxPCAtraj[[heaString]][["hat.hea.shrd"]]=list()
  inputdata2VisualFxPCAtraj[[heaString]][["hat.hea.shrd"]]<-SWmat.hat.case.shrd
  
  #inputdata2VisualFxPCAtraj[[heaString]][["hat.hea.intxtrs"]]=list()
  #inputdata2VisualFxPCAtraj[[heaString]][["hat.hea.intxtrs"]]<-SWmat.hat.case.intxtrs
                                                       
  inputdata2VisualFxPCAtraj[[heaString]][["hat.hea.spcfc"]]=list()                                                     
  inputdata2VisualFxPCAtraj[[heaString]][["hat.hea.spcfc"]] <-SWmat.hat.case.spcfc
  
  inputdata2VisualFxPCAtraj[[heaString]][["hat.hea.xtrs"]]=list()                                                     
  inputdata2VisualFxPCAtraj[[heaString]][["hat.hea.xtrs"]] <-SWmat.hat.case.xtrs
                                                       
  #start community
  inputdata2VisualFxPCAtraj[[heaString]][["start.hea.shrd"]]=list()
  inputdata2VisualFxPCAtraj[[heaString]][["start.hea.shrd"]] <- SWmat.start.case.shrd
  
  #inputdata2VisualFxPCAtraj[[heaString]][["start.hea.intxtrs"]]=list()
  #inputdata2VisualFxPCAtraj[[heaString]][["start.hea.intxtrs"]] <- SWmat.start.case.intxtrs
  
  inputdata2VisualFxPCAtraj[[heaString]][["start.hea.spcfc"]]=list()                                                     
  inputdata2VisualFxPCAtraj[[heaString]][["start.hea.spcfc"]] <- SWmat.start.case.spcfc
  
  inputdata2VisualFxPCAtraj[[heaString]][["start.hea.xtrs"]]=list()                                                     
  inputdata2VisualFxPCAtraj[[heaString]][["start.hea.xtrs"]] <- SWmat.start.case.xtrs   # set to 0 zeros                                                 
  
  #reference
  inputdata2VisualFxPCAtraj[[heaString]][["ref.shrd"]]=list()   
  inputdata2VisualFxPCAtraj[[heaString]][["ref.shrd"]]<-SWmat.ref.shrd
  
  #inputdata2VisualFxPCAtraj[[heaString]][["ref.intxtrs"]]=list()
  #inputdata2VisualFxPCAtraj[[heaString]][["ref.intxtrs"]]<-SWmat.ref.intxtrs
  
  inputdata2VisualFxPCAtraj[[heaString]][["ref.spcfc"]]=list()
  inputdata2VisualFxPCAtraj[[heaString]][["ref.spcfc"]]<-SWmat.ref.spcfc
  #
  
  #col.group <- c(rep("light green", times=1), # close proto
  #              rep("black", times=1),      #orig
  #             rep("dark green", times=1),  #hat1
  #            rep("orange", times=1)#,   #hat2
  
}
save(deconvolveResultScenario1b_Reverse,file="deconvolveResultScenario1b_rev_9Oct24.rda")

save(inputdata2VisualFxPCAtraj,file="inputdata2VisualFxPCAtraj_1b_rev_9Oct24.rda")

save(toplotByHindScenario1b_reverse,file="toplotByHindScenario1b_rev_9Oct24.rda")

#save(setdiffhea.EXTRAS.list,file="setdiffhea.EXTRAS.rda")# do we have extras in the healthy individual we want to perturb (if yes, it would mean that extras are not always a disjoint set)
save(setdiffEXTRAS.hea.list,file="setdiffEXTRAS.hea.list_9Oct24.rda")# do we have extras in the healthy individual we want to perturb (if yes, it would mean that extras are not always a disjoint set)

#save(setdiffpat.EXTRAS.list ,file="setdiffpat.EXTRAS.rda")# do we have extras in reference patients (if yes, it would mean that extras are not always a disjoint set)
# I do not need extras without overlap set with ref

#save(int.ref.EXTRAS.list,file="int.ref.EXTRAS.list.rda") # do we have

save(intersec.case.extras,file="intersec.case.extras_9Oct24.rda")
save(intersec.ref.extras,file="intersec.ref.extras_9Oct24.rda")

save(shared, file="shared_9Oct24.rda")
save(case.specific, file="case.specific_9Oct24.rda")
save(ref.specific, file="ref.specific_9Oct24.rda")
#save(setdiffEXTRAS.hea.list,file="setdiffEXTRAS.hea.list.rda")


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

head(str(speciesZerosInDiseasedProto.update))
head(str(speciesZerosInHealthyInd.update))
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

#InPatients=unlist(lapply(setdiffpat.EXTRAS.list,function(x) length(x))) # I did pruning of extras 
#names(InPatients)<-paste0('pat',prototype_scenario1_2_reverse)
#InPatients

#View(inputdata2VisualFxPCAtraj$"hea31")
str( inputdata2VisualFxPCAtraj)
#$ hea32:List of 9
#..$ hat.hea.shrd   : num [1:3578, 1:38] 0 0 0 0 0 0 0 0 0 0 ...
#.. ..- attr(*, "dimnames")=List of 2
#.. .. ..$ : chr [1:3578] "C00469" "C00084" "C00473" "C00376" ...
#.. .. ..$ : chr [1:38] "457424_hat" "537937_hat" "264199_hat" "435590_hat" ...
#..$ hat.hea.spcfc  : num [1:3578, 1:35] 0 0.2531 -0.0422 0 0 ...
#.. ..- attr(*, "dimnames")=List of 2
#.. .. ..$ : chr [1:3578] "C00469" "C00084" "C00473" "C00376" ...
#.. .. ..$ : chr [1:35] "559292_hat" "326426_hat" "388919_hat" "347253_hat" ...
#..$ hat.hea.xtrs   : num [1:3578, 1:23] 0 0 0 0 0 0 0 0 0 0 ...
#.. ..- attr(*, "dimnames")=List of 2
#.. .. ..$ : chr [1:3578] "C00469" "C00084" "C00473" "C00376" ...
#.. .. ..$ : chr [1:23] "1122984_hat" "1123263_hat" "1278306_hat" "242619_hat" ...
#..$ start.hea.shrd : num [1:3578, 1:38] 0 0 0 0 0 0 0 0 0 0 ...
#.. ..- attr(*, "dimnames")=List of 2
#.. .. ..$ : chr [1:3578] "C00469" "C00084" "C00473" "C00376" ...
#.. .. ..$ : chr [1:38] "457424_start" "537937_start" "264199_start" "435590_start" ...
#..$ start.hea.spcfc: num [1:3578, 1:35] 0 0.01842 -0.00307 0 0 ...
#.. ..- attr(*, "dimnames")=List of 2
#.. .. ..$ : chr [1:3578] "C00469" "C00084" "C00473" "C00376" ...
#.. .. ..$ : chr [1:35] "559292_start" "326426_start" "388919_start" "347253_start" ...
#..$ start.hea.xtrs : num [1:3578, 1:23] 0 0 0 0 0 0 0 0 0 0 ...
#.. ..- attr(*, "dimnames")=List of 2
#.. .. ..$ : chr [1:3578] "C00469" "C00084" "C00473" "C00376" ...
#.. .. ..$ : chr [1:23] "1122984_start" "1123263_start" "1278306_start" "242619_start" ...
#..$ ref.shrd       : num [1:3578, 1:38] 0 0 0 0 0 0 0 0 0 0 ...
#.. ..- attr(*, "dimnames")=List of 2
#.. .. ..$ : chr [1:3578] "C00469" "C00084" "C00473" "C00376" ...
#.. .. ..$ : chr [1:38] "457424_ref" "537937_ref" "264199_ref" "435590_ref" ...
#..$ ref.intxtrs    : Named num [1:3578] 0 0 0 0 0 0 0 0 0 0 ...
#.. ..- attr(*, "names")= chr [1:3578] "C00469" "C00084" "C00473" "C00376" ...
#..$ ref.spcfc      : num [1:3578, 1:39] 0 0 0 0 0 0 0 0 0 0 ...
#.. ..- attr(*, "dimnames")=List of 2
#.. .. ..$ : chr [1:3578] "C00469" "C00084" "C00473" "C00376" ...
#.. .. ..$ : chr [1:39] "511145_ref" "192222_ref" "716541_ref" "1295826_ref" ...


################################################# END FOR INSPECTING THE RESULTS #########################################################################


############################################# CREATING THRESHOLDING LIST TO ENABLE INSPECTION OF BACTERIA WHOSE RELATIVE ABUNDANCE CHANGED
############################################# UP OR DOWN THRESHOLD #############################################################
diff.vec=list()

for (i in 1:32){
  heaString=paste('hea',i,sep="") 
  diff.vec[[heaString]]=list()
  for (thresh in c(0.02,0.05,0.1)){
  cat("this is the threshold: ",thresh,"\n")
  
  #patString=paste('pat',prototype_scenario1_2_reverse[i],sep="")
  
  diff.vec[[heaString]][[as.character(thresh)]]=list()
  
 diff.vec.tmp=abs(deconvolveResultScenario1b_Reverse[[heaString]]$wHat_ReverseORReverseInt - deconvolveResultScenario1b_Reverse[[heaString]]$wstart)
  
 diff.vec[[heaString]][[as.character(thresh)]]=names(deconvolveResultScenario1b_Reverse[[heaString]]$wHat_ReverseORReverseInt)[diff.vec.tmp >= thresh]
}
}

str(diff.vec)

############################## VISUALIZE BY PCA ON SWMAT #################################################################################################
############################################ PCA PLOT TO UNDERSTAND THE SHIFT AND ASSOCIATIONS BETWEEN COMPOUND AND CHOSEN BACTERIA ######################
##########################################################################################################################################################
#load("deconvolveResultScenario1b_rev_25Sept24.rda")
#### first create a selection based on an arbitrary cutoff to filter out the species whose rel abundances did not change more than the chosen cutoff

#load("C:\\Users\\user\\Desktop\\deconvolve_OnGithub_persicomaria\\FULL\\chunksOfCode\\Data\\CHEMnamsKEGGCMPDwithGlycansWithInv.rda")
#load("./Data/deconvolveResultScenario1b_rev_7Oct24.rda")

#load("./Data/inputdata2VisualFxPCAtraj_1b_rev_7Oct24.rda")

#load("./Data/toplotByHindScenario1b_rev_7Oct24.rda")

#load("./Data/prototype_scenario1_2_reverse_afterKOSbySPEnorm.rda")

#load("./Data/intersec.case.extras.rda")
#load("./Data/intersec.ref.extras.rda")

#load("./Data/shared.rda")

#load("./Data/case.specific.rda")
#load("./Data/ref.specific.rda")

#load("./Data/setdiffEXTRAS.hea.list.rda")

ls()
library(PCAtools)

pcatoolsRes=list()
PCAbacteria_allcmpdFromPCsLdgs=list()
toplotByHindScenario1b_reverse_digitalizedBacteria<-list()
for (i in 1:32){
  
  toplotByHindScenario1b_reverse_digitalizedBacteria[[i]]<-list()
  heaString=paste('hea',i,sep="") 
  patString=paste('pat',prototype_scenario1_2_reverse[i],sep="")
  
########## ESTIMATED COMMUNITY
  hat_len<-sum(
    dim(inputdata2VisualFxPCAtraj[[heaString]][["hat.hea.shrd"]])[2],
               #dim(inputdata2VisualFxPCAtraj[[heaString]][["hat.hea.intxtrs"]])[2],
    dim(inputdata2VisualFxPCAtraj[[heaString]][["hat.hea.spcfc"]])[2], 
    dim(inputdata2VisualFxPCAtraj[[heaString]][["hat.hea.xtrs"]])[2]
              )
  estimated.swmat.df=cbind(inputdata2VisualFxPCAtraj[[heaString]][["hat.hea.shrd"]],
  #inputdata2VisualFxPCAtraj[[heaString]][["hat.hea.intxtrs"]],
  inputdata2VisualFxPCAtraj[[heaString]][["hat.hea.spcfc"]], 
  inputdata2VisualFxPCAtraj[[heaString]][["hat.hea.xtrs"]]
  )

  cat("estimated:",hat_len,"\n")
  
  cat("dim df of estimated:",dim(estimated.swmat.df),"\n")
  cat("estimated, component shrd:",length(colnames(inputdata2VisualFxPCAtraj[[heaString]][["hat.hea.shrd"]])),"\n")
  #cat("estimated, component int with extras:",length(colnames(inputdata2VisualFxPCAtraj[[heaString]][["hat.hea.intxtrs"]])),"\n")
  cat("estimated, component specific:",length(colnames(inputdata2VisualFxPCAtraj[[heaString]][["hat.hea.spcfc"]])),"\n")
  cat("estimated, component extras w/o intersection:",length(colnames(inputdata2VisualFxPCAtraj[[heaString]][["hat.hea.xtrs"]])),"\n")
  
########## ORIGINAL COMMUNITY
  start_len<-sum(
  dim(inputdata2VisualFxPCAtraj[[heaString]][["start.hea.shrd"]])[2],
  #dim(inputdata2VisualFxPCAtraj[[heaString]][["start.hea.intxtrs"]])[2] ,
  dim(inputdata2VisualFxPCAtraj[[heaString]][["start.hea.spcfc"]])[2] ,
  dim(inputdata2VisualFxPCAtraj[[heaString]][["start.hea.xtrs"]])[2]
  )

  start.swmat.df=cbind(
  inputdata2VisualFxPCAtraj[[heaString]][["start.hea.shrd"]],
  #inputdata2VisualFxPCAtraj[[heaString]][["start.hea.intxtrs"]] ,
  inputdata2VisualFxPCAtraj[[heaString]][["start.hea.spcfc"]] ,
  inputdata2VisualFxPCAtraj[[heaString]][["start.hea.xtrs"]]
)

cat("start:",start_len,"\n")

cat("dim df of start:",dim(start.swmat.df),"\n")
cat("start, component shrd:",length(colnames(inputdata2VisualFxPCAtraj[[heaString]][["start.hea.shrd"]])),"\n")
#cat("start, component int with extras:",length(colnames(inputdata2VisualFxPCAtraj[[heaString]][["start.hea.intxtrs"]])),"\n")
cat("start, component specific:",length(colnames(inputdata2VisualFxPCAtraj[[heaString]][["start.hea.spcfc"]])),"\n")
cat("start, component extras w/o intersection:",length(colnames(inputdata2VisualFxPCAtraj[[heaString]][["start.hea.xtrs"]])),"\n")

stopifnot(start_len == hat_len)
##########    REFERENCE COMMUNITY
ref_len<-sum(
dim(inputdata2VisualFxPCAtraj[[heaString]][["ref.shrd"]])[2] , 
  #dim(inputdata2VisualFxPCAtraj[[heaString]][["ref.intxtrs"]])[2] ,
  dim(inputdata2VisualFxPCAtraj[[heaString]][["ref.spcfc"]])[2]
  )

cat("reference community had total number of bacteria equal to:",ref_len,"\n")
ref.swmat.df=cbind(
  inputdata2VisualFxPCAtraj[[heaString]][["ref.shrd"]] , 
  #inputdata2VisualFxPCAtraj[[heaString]][["ref.intxtrs"]] ,
  inputdata2VisualFxPCAtraj[[heaString]][["ref.spcfc"]]
)
cat("ref community had total number of bacteria equal to:",ref_len,"\n")

cat("dim df of ref:",dim(ref.swmat.df),"\n")
cat("ref, component shrd:",length(colnames(inputdata2VisualFxPCAtraj[[heaString]][["ref.shrd"]])),"\n")
#cat("ref, component intxtrs:",length(colnames(inputdata2VisualFxPCAtraj[[heaString]][["ref.intxtrs"]])),"\n")
cat("ref, component spcfc:",length(colnames(inputdata2VisualFxPCAtraj[[heaString]][["ref.spcfc"]])),"\n")
#cat("ref, component shrd:",length(colnames(inputdata2VisualFxPCAtraj[[heaString]][["ref.xtrs"]])),"\n")

############################### FILTERING BY A THRESHOLD ###################################################################
thresh=0.05
ChoosenThreshold=as.character(thresh)

spe.ss.hat.ChoosenThreshold<-paste0(c(
      shared[[heaString]][ shared[[heaString]] %in% diff.vec[[heaString]][[ChoosenThreshold]]],
      case.specific[[heaString]][case.specific[[heaString]] %in% diff.vec[[heaString]][[ChoosenThreshold]]],
      setdiffEXTRAS.hea.list[[heaString]][setdiffEXTRAS.hea.list[[heaString]] %in%  diff.vec[[heaString]][[ChoosenThreshold]] ]
      ),
      '_hat',sep="" )

spe.ss.start.ChoosenThreshold<-paste0(c(
  shared[[heaString]][ shared[[heaString]] %in% diff.vec[[heaString]][[ChoosenThreshold]]],
  case.specific[[heaString]][case.specific[[heaString]] %in% diff.vec[[heaString]][[ChoosenThreshold]]],
  setdiffEXTRAS.hea.list[[heaString]][setdiffEXTRAS.hea.list[[heaString]] %in%  diff.vec[[heaString]][[ChoosenThreshold]] ]
),
'_start',sep="" )


############################ UPDATE THE SIZE OF BACTERIAL SET INPUT FOR PCA SWMAT #############################################
ref.shared=shared[[heaString]][ shared[[heaString]] %in% diff.vec[[heaString]][[ChoosenThreshold]]]
reducedByThres.ref.shared=paste(ref.shared,'_ref',sep="")
ref.remaining=colnames(inputdata2VisualFxPCAtraj[[heaString]][["ref.spcfc"]]) #colnames(ref.swmat.df) %w/o% ref.shared
#ref.zeros=
toplotByHindScenario1b_reverse_digitalizedBacteria[[i]]<-cbind(estimated.swmat.df[,spe.ss.hat.ChoosenThreshold],
                                                               start.swmat.df[,spe.ss.start.ChoosenThreshold],
                                                               ref.swmat.df[,c(reducedByThres.ref.shared,ref.remaining)])
dim(toplotByHindScenario1b_reverse_digitalizedBacteria[[i]])  
cat("size of each GROUPS\n")
cat("start\n")
cat(length(spe.ss.start.ChoosenThreshold ),"\n")
cat("hat\n")
cat(length(spe.ss.hat.ChoosenThreshold ),"\n")
cat("ref\n")
cat(length(c(reducedByThres.ref.shared,ref.remaining)),"\n")

groups<-c(
    rep('hat',len=length(spe.ss.hat.ChoosenThreshold )),
    
    #rep('hat',len=hat_len ) ,    # sum of dim()[2]  
    rep('start',len=length(spe.ss.start.ChoosenThreshold )),
    #rep('start',len=start_len ) , 
    rep('ref',len=length(c(reducedByThres.ref.shared,ref.remaining))) 
    #rep('ref',len=ref_len )
  )

cat("GROUPS hat len \n")
cat(length(spe.ss.hat.ChoosenThreshold ),"\n")

cat("GROUPS start len \n")
cat(length(spe.ss.start.ChoosenThreshold ),"\n")

cat("GROUPS ref len \n")
cat(length(spe.ss.start.ChoosenThreshold ),"\n")

cat("GROUPS total len \n")
cat(length(groups),"\n")

cat("now the size of each SUBGROUPS\n")

cat("hat_shrd\n")
shared.thresh=shared[[heaString]][ shared[[heaString]] %in% diff.vec[[heaString]][[ChoosenThreshold]]]
cat(length(shared.thresh),"\n") 


specific.thres=case.specific[[heaString]][ case.specific[[heaString]] %in% diff.vec[[heaString]][[ChoosenThreshold]]]
cat("hat_spcfc\n")
cat(length(specific.thres),"\n") 

xtrs.thres=setdiffEXTRAS.hea.list[[heaString]][setdiffEXTRAS.hea.list[[heaString]] %in%  diff.vec[[heaString]][[ChoosenThreshold]] ]
cat("hat_xtrs\n")
cat(length(xtrs.thres),"\n") 

cat("ref_shrd\n")
cat(length(reducedByThres.ref.shared),"\n")
cat("ref_spcfc\n")
cat(length(ref.remaining),"\n")


cat("SUBGROUPS total len \n")
tot=2*(length(shared.thresh)+length(specific.thres)+length(xtrs.thres))+(length(reducedByThres.ref.shared)+length(ref.remaining))#colnames(ref.specific[[patString]])
cat(tot,"\n")

subgroups<-c( rep('hat_shrd',len=length(shared.thresh )) ,
                
               rep('hat_spcfc',len=length(specific.thres) ) ,
               
               rep('hat_xtrs',len=length(xtrs.thres)),
               
               rep('start_shrd',len=length(shared.thresh)) ,
              
               rep('start_spcfc',len=length(specific.thres))  ,
               
               rep('start_xtrs',len=length(xtrs.thres)),#remember thaT wstart_Reverse <- c(wstart_Reverse,extraSpecies)
               
               rep('ref_shrd',len=length(reducedByThres.ref.shared))  ,
            
               rep('ref_spcfc',len=length(ref.remaining) ) # here threshold does not hold
               
           
  )
  cat("SUBGROUPS\n")
  cat(length(subgroups),"\n")
  
  #NEWdataDvectors= t(as.matrix(toplotByHindScenario1b_reverse_digitalizedBacteria[[i]]))  
  #dim(NEWdataDvectors)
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
  
  
  #names(groups)<-rownames(NEWdataDvectors)
  
  # this must hold: rownames(metadata) identical to colnames(pcadata)
  
  mymetadata=data.frame('groups'=groups,'subgroups'=subgroups)
  rownames(mymetadata)<-colnames((toplotByHindScenario1b_reverse_digitalizedBacteria[[i]])) #rownames(NEWdataDvectors)
  #head(mymetadata)
  #groups subgroups
  #537937_hat    hat  hat_shrd
  #435590_hat    hat  hat_shrd
  #435591_hat    hat  hat_shrd
  #411479_hat    hat  hat_shrd
  #367928_hat    hat  hat_shrd
  #483217_hat    hat  hat_shrd
  
  pcadata <-as.matrix(toplotByHindScenario1b_reverse_digitalizedBacteria[[i]]) 
  
  #-- removing the lower 10% of variables based on variance
  pcatoolsRes[[i]] <- pca(pcadata, metadata = mymetadata, removeVar = 0.1)
  #rownames(pcatoolsRes[[i]]$loadings)<-rownames(pcatoolsRes[[i]]$loadings)
  
  pcatoolsRes[[i]][["plot"]]=list()
  
  minV<-ceiling(min(pcatoolsRes[[i]]$rotated[,1:2]))
  maxV<-floor(max(pcatoolsRes[[i]]$rotated[,1:2]))
  #i=2
  pl<-PCAtools::biplot(pcatoolsRes[[i]],
                       showLoadings = T,
                       labSize = 4.5,
                       pointSize = 3,
                       sizeLoadingsNames = 3.5,
                       lengthLoadingsArrowsFactor = 0.5,
                       ntopLoadings = 5,
                       max.overlaps = 60,
                       
                       #lab=c(newNAMS[ s1],
                        #     newNAMS[ s2],
                         #    newNAMS[ s1],
                          #   newNAMS[ s2]
                       #), 
                       colLoadingsArrows="grey", 
                       colby = 'subgroups', # turquoise grey40 darkgreen blue orange lightgreen
                       colkey = c(
                       hat_shrd = "darkolivegreen3",
                       #hat_intxtrs = 'gold3',
                       hat_spcfc='blue',
                       hat_xtrs= 'orange',
                       
                       start_shrd='darkgreen',
                       #start_intxtrs='salmon',
                       start_spcfc='navy',
                       start_xtrs='gray40', #they were zeros
                       
                       ref_shrd='lightgreen',
                       #ref_intxtrs='gold',
                       ref_spcfc='violet')#,
                       
                       #colkey = c(hat = "darkolivegreen3", start = 'darkgreen',ref='lightgreen'),
                       #ylim=c(-4, 2.5),
                       #xlim=c(-15, 15)
  )
  
  pcatoolsRes[[i]][["plot"]]<-pl
  #heaString=paste('hea',i,sep="") 
  #fileName=paste('pca_SWmat_Wed9stOct24xylimZoomIn_', heaString,'.bis.pdf',sep="")
  #pdf(fileName, width =20, height=26)
  
  #plot(pl)
  #dev.off()
  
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
  fileName=paste('pca_SWmat_xylimDefault_ChoosenThreshold005', heaString,'.pdf',sep="")
  pdf(fileName, width =20, height=26)
  #return(list( hm.disj, )
  plot(pl)
  dev.off()
}

str(PCAbacteria_allcmpdFromPCsLdgs)
save(PCAbacteria_allcmpdFromPCsLdgs,file="./Data/PCA_SWmat_bacteria_cmpdFromPCsLdgsThresh01_ChoosenThreshold005.rda")
save(toplotByHindScenario1b_reverse_digitalizedBacteria,file = "./Data/toplotByHindScenario1b_reverse_digitalizedBacteria_ChoosenThreshold005.rda")
save(pcatoolsRes,file = "./Data/pcatoolsRes.ChoosenThreshold005.rda")
#############################################################################################################################
#############################################################################################################################
#@
#setwd("~/deconvolve_github_persicomaria/FULL/codechuncks/")
#getwd()
#load("pcatoolsResFri27Sept24.rda")
#load("inputdata2VisualFxPCAtraj_1b_rev_26Sept24.rda")
#load("prototype_scenario1_2_reverse_afterKOSbySPEnorm.rda")
#@ open question: should I evaluate also intersect(intersec.ref.extras[[patString]],intersec.case.extras[[heaString]] ) ?!
########### GENERATE INPUT FOR CLUSTERING PROCEDURE AIMED AT IDENTIFY PATTERNS OF POSSIBLE TRAJECTORIES ################################################
toplot_FIN<-list()
thresh=0.05
ChoosenThreshold=as.character(thresh)

for (i in 1:32){
  
  toplot_FIN[[i]]<-list()
  heaString=paste('hea',i,sep="") 
  patString=paste('pat',prototype_scenario1_2_reverse[i],sep="")
  
  toplot<-as.matrix(pcatoolsRes[[i]]$rotated[,1:2])
  
  ref.shared=shared[[heaString]][ shared[[heaString]] %in% diff.vec[[heaString]][[ChoosenThreshold]]]
  reducedByThres.ref.shared=paste(ref.shared,'_ref',sep="")
  ref.remaining=colnames(inputdata2VisualFxPCAtraj[[heaString]][["ref.spcfc"]]) #colnames(ref.swmat.df) %w/o% ref.shared

  wrefSet<-c(reducedByThres.ref.shared,ref.remaining)
    #c(colnames(inputdata2VisualFxPCAtraj[[heaString]][["ref.shrd"]])  ,
     #        colnames(inputdata2VisualFxPCAtraj[[heaString]][["ref.intxtrs"]]) ,
      #       colnames(inputdata2VisualFxPCAtraj[[heaString]][["ref.spcfc"]])
  #)
 
  
  spe.ss.start.ChoosenThreshold<-paste0(c(
    shared[[heaString]][ shared[[heaString]] %in% diff.vec[[heaString]][[ChoosenThreshold]]],
    case.specific[[heaString]][case.specific[[heaString]] %in% diff.vec[[heaString]][[ChoosenThreshold]]],
    setdiffEXTRAS.hea.list[[heaString]][setdiffEXTRAS.hea.list[[heaString]] %in%  diff.vec[[heaString]][[ChoosenThreshold]] ]
  ),
  '_start',sep="" )
  wstartSet<-spe.ss.start.ChoosenThreshold
    #c(colnames(inputdata2VisualFxPCAtraj[[heaString]][["start.hea.shrd"]]) ,
     #          colnames(inputdata2VisualFxPCAtraj[[heaString]][["start.hea.intxtrs"]]) ,
      #         colnames(inputdata2VisualFxPCAtraj[[heaString]][["start.hea.spcfc"]]) ,
       #        colnames(inputdata2VisualFxPCAtraj[[heaString]][["start.hea.xtrs"]])
  #)
  
  spe.ss.hat.ChoosenThreshold<-paste0(c(
    shared[[heaString]][ shared[[heaString]] %in% diff.vec[[heaString]][[ChoosenThreshold]]],
    case.specific[[heaString]][case.specific[[heaString]] %in% diff.vec[[heaString]][[ChoosenThreshold]]],
    setdiffEXTRAS.hea.list[[heaString]][setdiffEXTRAS.hea.list[[heaString]] %in%  diff.vec[[heaString]][[ChoosenThreshold]] ]
  ),
  '_hat',sep="" )
  whatSet<-spe.ss.hat.ChoosenThreshold
    #c(colnames(inputdata2VisualFxPCAtraj[[heaString]][["hat.hea.shrd"]]),
     #        colnames(inputdata2VisualFxPCAtraj[[heaString]][["hat.hea.intxtrs"]]),
      #       colnames(inputdata2VisualFxPCAtraj[[heaString]][["hat.hea.spcfc"]]),
       #      colnames(inputdata2VisualFxPCAtraj[[heaString]][["hat.hea.xtrs"]])
  #)
 
  MrefSet<-toplot[wrefSet,] #intersect(wrefSet,rownames(toplot))
  rownames(MrefSet)<-gsub("_ref","",rownames(MrefSet))
  
  MstartSet<-toplot[wstartSet,]#intersect(wstartSet,rownames(toplot))
  rownames(MstartSet)<-gsub("_start","",rownames(MstartSet))
  
  MhatSet<-toplot[whatSet,]#intersect(whatSet,rownames(toplot))
  rownames(MhatSet)<-gsub("_hat","",rownames(MhatSet))
  
  tmp<-merge(MrefSet, MstartSet,  by = 'row.names', all = TRUE)
  rownames(tmp)<-tmp$Row.names
  tmp=tmp[,-1]
  
  toplot_fin<-merge(tmp, MhatSet, by = 'row.names', all = TRUE)
  toplot_fin[is.na(toplot_fin)] <- 0 
 
  rownames(toplot_fin)<-toplot_fin[,1]
  toplot_FIN[[i]]<-toplot_fin[,-1]
  
}

str(toplot_FIN)
save(toplot_FIN,file="toplot_FIN_Wed9Oct2024.rda") #paste('toplot_fin_',heaString,'.rda',sep=""))
############################ end for creating cluster input 

###################################################################################################################
#@@@@@@  feed  CLUSTERING procedure (hclust) with previously generated TRAJECTORIES  (toplot_FIN) @@@####
### identify and store bestK, memberships and numerousness of each cluster ########################################
###################################################################################################################
library("clValid")

clValidTrajectories=list()
for (i in 1:32){
  
  heaString=paste('hea',i,sep="") 
  clValidTrajectories[[heaString]]<-list()
  clValidTrajectories[[heaString]][["bestK"]]<-list()
  clValidTrajectories[[heaString]][["memberships"]]<-list()
  clValidTrajectories[[heaString]][["num"]]<-list()

reshclust<-hclust(dist(toplot_FIN[[i]]))
resvalid<-clValid(as.matrix(toplot_FIN[[i]]), nClust=2:30, method="ward")

bestK<-as.numeric(names(which.max(table(as.numeric(optimalScores(resvalid)[,3])))))
clValidTrajectories[[heaString]][["bestK"]]<-bestK
clValidTrajectories[[heaString]][["memberships"]]<-cutree(reshclust, k=bestK)
#plot(as.dendrogram(reshclust)) #just plotting the dendrogram
clValidTrajectories[[heaString]][["num"]]<-table(cutree(reshclust, k=bestK))

}

str(clValidTrajectories)
save(clValidTrajectories,file="clValidTrajectories_Wed9Oct2024.rda")
###################################################################################################################
#@@@@@@  visualize bacteria having cluster membership = bestK[i] , i= 1...bestK @@@################################
###################################################################################################################
###################################################################################################################
library(PCAtools)
getwd()
# we are visualizing results for indi 2
#load("pcatoolsResTuesday1stOct24xylimDefault.rda")
#load("toplot_FIN.rda")
#load("clValidTrajectories.rda")
ls()
#####################################################################################################################################
######################################################################################################################################
### let's visualize CLUSTER OF CHOICE  hea 2 individual both pcaSWMAT LABELS RESTRICTED TO ONLY CL MEMBERS and heatmap LDGS CONTRIBS
#####################################################################################################################################
#####################################################################################################################################

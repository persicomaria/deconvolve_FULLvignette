rm(list=ls())
ls()
setwd("~/deconvolve_github_persicomaria/FULL/")
getwd()

load("./Data/newNAMSandINVnams.updated.rda")
load("./Data/prototype_scenario1_2_reverse_afterKOSbySPEnorm.rda")

load("deconvolveResultScenario_reverseA.rda")
load("inputdata2VisualFxPCAtraj_reverseA.rda")

load("shared_reverseA.rda")
load("case.specific_reverseA.rda")
load("ref.specific_reverseA.rda")
load("setdiffEXTRAS.hea.list_reverseA.rda")

str(deconvolveResultScenario_ReverseA)
str(inputdata2VisualFxPCAtraj)

deconvolveResultScenario1b_Reverse<-deconvolveResultScenario_ReverseA

unlist(lapply(deconvolveResultScenario1b_Reverse, function(x) which(grepl("Fusobacterium_nucleatum",newNAMS[names(x$wHat_ReverseORReverseInt)]))))
# 0 because I am in reverse A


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
save(PCAbacteria_allcmpdFromPCsLdgs,file="./Data/PCA_SWmat_ReverseA_cmpdFromPCsLdgsThresh01_ChoosenThresholShiftInBactCompd005.rda")
save(toplotByHindScenario1b_reverse_digitalizedBacteria,file = "./Data/toplotByHindScenario_reverseA_ChoosenThresholdShiftInBactComp005.rda")
save(pcatoolsRes,file = "./Data/pcatoolsRes.ChoosenThreshold005.reverseA.rda")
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
save(toplot_FIN,file="toplot_FIN_reverseA_Wed23Oct2024.rda") #paste('toplot_fin_',heaString,'.rda',sep=""))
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
save(clValidTrajectories,file="clValidTrajectories_reverseA_Wed23Oct2024.rda")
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
### let's visualize CLUSTER OF CHOICE  hea 8 individual both pcaSWMAT LABELS RESTRICTED TO ONLY CL MEMBERS and heatmap LDGS CONTRIBS
#####################################################################################################################################
#####################################################################################################################################

#library(PCAtools)

# Load tidyr package
library(tidyr)
library(dplyr)

library(ggplot2)

library(grid)  # Needed for the arrow function

source("mybiplotdebug1bis.R")
i=8
str(pcatoolsRes[[i]])
ls()

heaString=paste('hea',i,sep="") 
heaString

A<-as.matrix(pcatoolsRes[[i]]$rotated[,1:2])
dim(A)
#205 2 Wd 23 Oct 2024
length(grep("_ref", rownames(A))) #85
length(grep("_hat", rownames(A))) #62
length(grep("_start", rownames(A))) #62

newnams<-gsub("_hat","",gsub("_ref","",gsub("_start","",rownames(A)) ) )

clValidTrajectories[[heaString]]$num
# 1  2  3  4  5  6  7  8  9 10 11 12 13 14 15 16 17 18 19 20 21 22 23 24 25 26 27 28 29 30 
#36 10  2  1  4  1 15  1  1  3  4  3  2  2  1  1  1  1  2  1  1  1  1  1  1  1  1  1  1  1

################################## CLUSTER 7 ##############################################################################
cl_id= 7 #15 members
cl_id
names( which(clValidTrajectories[[heaString]]$memberships == cl_id ))
# are there 15 names? yes there are 
#[1] "264199" "411461" "471870" "483217" "511145" "521095" "537937" "556269" "61171"  "622312" "658087" "702447" "717962"
#[14] "742725" "862965"


mysel_clX=paste('mysel_',cl_id,sep="")
mysel_clX=which(newnams %in% names( which(clValidTrajectories[[heaString]]$memberships == cl_id )))
rownames(A)[mysel_clX]
mysel_clX=paste('mysel_',cl_id,sep="")
mysel_clX=which(newnams %in% names( which(clValidTrajectories[[heaString]]$memberships == cl_id )))
rownames(A)[mysel_clX]
cl_id
i
dim(toplot_FIN[[i]])# 102, there are NA because of ref missing in hat&start and hat&start missing in ref

View(toplot_FIN[[i]][names( which(clValidTrajectories[[heaString]]$memberships ==cl_id )), ])
plt<-mybiplotdebug( pcatoolsRes[[i]],
                    mysel_clX,#vector of indices
                    showLoadings = T,
                    labSize = 3.5,
                    pointSize = 3,
                    sizeLoadingsNames = 2.5,
                    lengthLoadingsArrowsFactor = 0.5,
                    ntopLoadings = 5,
                    max.overlaps = 100,
                    
                    lab = rownames(pcatoolsRes[[i]]$rotated),
                    selectLab=rownames(pcatoolsRes[[i]]$rotated)[mysel_clX],#rownames(pcatoolsRes[[i]]$rotated)[ which(newnams %in% names(which(hclusgrp==cl_id)))],
                    #c(newNAMS[ s1],
                    #     newNAMS[ s2],
                    #    newNAMS[ s1],
                    #   newNAMS[ s2]
                    #), 
                    colLoadingsArrows="grey", 
                    colby = 'subgroups',#pcatoolsRes[[i]]$metadata$subgroups[which(newnams %in% names(which(hclusgrp==cl_id)))], # turquoise grey40 darkgreen blue orange lightgreen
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
                      ref_spcfc='violet'),
                    
                    #colkey = c(hat = "darkolivegreen3", start = 'darkgreen',ref='lightgreen'),
                    ylim=c(-5, 2.5),
                    xlim=c(-15, 0)
)

clID=paste('cl',cl_id,sep = "")
clID
pcatoolsRes[[i]][[clID]]<-plt

fileName=paste('pca_SWmat_reverseA_Wed23Oct24_', clID,'_',heaString,'.pdf',sep="")
pdf(fileName, width =20, height=26)
#return(list( hm.disj, )
plot(pcatoolsRes[[i]][[clID]])
dev.off()

# faceting with ggplot
LastC=dim(toplot_FIN[[i]])[2]
colnames(toplot_FIN[[i]])[LastC]<-"PC1.z";colnames(toplot_FIN[[i]])[LastC-1]<-"PC2.z"

df<-data.frame(id=rownames(toplot_FIN[[i]]),
               clIDS=as.vector(clValidTrajectories[[heaString]]$memberships),
               toplot_FIN[[i]])


# Reshape from wide to long, ensuring the id column is retained
df_long <- pivot_longer(
  df,
  cols = starts_with("PC"),  # Columns to reshape
  names_to = c(".value", "status"),  # Split column names into value and status
  names_pattern = "PC(\\d)\\.(.*)",  # Extract PC number and status
  values_drop_na = TRUE  # In case there are any missing values
)

df_long$status <- recode(df_long$status, x = "reference", y = "start", z = "hat")
# Ensure that the original `id` column is retained during the reshaping process


# Print the reshaped data
print(df_long)
# Load required libraries

fileName=paste('trajectories_SWmat_Wed23Oct24_allClusters_',heaString,'.pdf',sep="")

pdf(fileName, width =20, height=36)
# Plot the trajectories with arrows using geom_segment
ggplot(df_long, aes(x = `1`, y = `2`, color = status, group = id)) +
  geom_point(size = 3) +  # Plot points for each status
  # Add arrows between the statuses (start -> hat -> reference)
  geom_segment(aes(xend = lead(`1`), yend = lead(`2`)), 
               arrow = arrow(length = unit(0.3, "cm")),  # Add arrowhead
               show.legend = FALSE) +                   # Hide line legend
  theme_minimal() +                                     # Apply a minimal theme
  labs(title = "Item Trajectories with Arrows",
       x = "PC1",
       y = "PC2") +
  scale_color_manual(values = c("start" = "blue", "intermediate" = "orange", "reference" = "green", "hat" = "red")) +
  facet_wrap(~ clIDS, nrow = 15, ncol = 2) +  # Arrange facets in a grid with M rows and N columns
  theme(legend.position = "right")           # Position the legend to the right
dev.off()

# Plot the trajectories using ggplot2 with faceting
ggplot(df_long, aes(x = `1`, y = `2`, color = status, group = id)) +
  geom_point(size = 3) +                       # Plot points for each status
  geom_line() +                                # Connect the points with lines to show trajectories
  theme_minimal() +                            # Apply a minimal theme
  labs(title = "Item Trajectories Faceted by Cluster IDs",
       x = "PC1",
       y = "PC2") +
  scale_color_manual(values = c("start" = "blue", "intermediate" = "orange", "reference" = "green", "hat" = "red")) +
  facet_wrap(~ clIDS, nrow = 1) +              # Facet by clIDS, with 1 row of facets
  theme(legend.position = "right")             # Position the legend to the right

ggplot(df_long, aes(x = `1`, y = `2`, color = status, group = id)) +
  geom_point(size = 3) +                       # Plot points for each status
  geom_line() +                                # Connect the points with lines to show trajectories
  theme_minimal() +                            # Apply a minimal theme
  labs(title = "Item Trajectories Faceted by Cluster IDs",
       x = "PC1",
       y = "PC2") +
  scale_color_manual(values = c("start" = "blue", "intermediate" = "orange", "reference" = "green", "hat" = "red")) +
  facet_wrap(~ clIDS, nrow = 20, ncol = 3) +    # Arrange facets in 6 rows and 5 columns
  theme(legend.position = "right")             # Position the legend to the right

#toplot_FIN_longF[[i]]<-df_long

# Plot the trajectories using ggplot2
ggplot(df_long, aes(x = `1`, y = `2`, color = status, group = id)) +
  geom_point(size = 3) +   # Plot points for each status
  geom_line() +            # Connect the points with lines to show trajectories
  facet_wrap(~ clIDS, nrow = 1) +  # Facet by cluster
  theme_minimal() +        # Apply a minimal theme
  labs(title = "Item Trajectories Across Different Statuses",
       x = "PC1",
       y = "PC2") +
  scale_color_manual(values = c("start" = "blue", "hat" = "orange", "reference" = "green")) +
  
  
  ggplot(df_long, aes(x = x, y = y, color = status, group = item)) +
  geom_point(size = 3) +
  geom_line() +  # Connect the points (trajectories)
  facet_wrap(~ cluster, nrow = 1) +  # Facet by cluster #facet_grid
  theme_minimal() +
  labs(title = "Item Trajectories by Cluster", x = "X Coordinate", y = "Y Coordinate")

####
##################################### heatmap showing association compounds bacteria, which compounds contributed more in a specific cluster
######################### heatmap showing association bw compounds and bacteria in cluster bestK[i] ##########################################################
######################### in individual hea2 , compounds most contributing for trajectory bestK[i] ##########################################################
#### inspired by http://

#load("toplotByHindScenario1b_reverse_digitalizedBacteria_Wed9Oct24.rda")

A1<-t(toplotByHindScenario1b_reverse_digitalizedBacteria[[i]][rownames(pcatoolsRes[[i]]$loadings),])*pcatoolsRes[[i]]$loadings[,1] # weighted by PCA1
A2<-t(toplotByHindScenario1b_reverse_digitalizedBacteria[[i]][rownames(pcatoolsRes[[i]]$loadings),])*pcatoolsRes[[i]]$loadings[,2] # weighted by PCA2
Afin<-A1+A2 #sum of PCA1+PCA2
dim(Afin)
# 273 3220 
Afin[1:5,1:5]
#C01050        C00123        C02047        C02554        C02992
#457424_hat  2.182412e-02 -7.538256e-02  1.076169e-02  1.552674e-03 -1.733993e-05
#537937_hat -4.743942e-09 -1.102936e-09 -4.776210e-10  1.718587e-10 -3.427824e-13
#264199_hat  0.000000e+00 -2.695596e-09 -1.940796e-09 -6.300799e-11  8.101431e-13
#435590_hat -1.537371e-01 -3.005062e-02 -1.570144e-02  1.288300e-03  2.495246e-05
#702459_hat  5.784152e-02  1.353430e-02  1.851163e-03 -8.833028e-04 -9.385741e-06
Afin[160:165,1:5]
#C01050        C00123        C02047        C02554        C02992
#1034346_start 0.0000000000 -9.583666e-05 -4.817985e-05  2.011727e-08  8.360813e-16
#658086_start  0.0001651343  6.671309e-04 -5.564728e-05 -1.196923e-07 -5.820065e-15
#552398_start  0.0001091824 -1.440689e-05 -1.992877e-05 -7.942189e-08 -3.611582e-16
#658657_start  0.0003965344 -2.170211e-04 -1.547469e-04  6.167110e-07 -2.804394e-15
#469610_start  0.0035190101 -9.840392e-04 -7.018913e-04  2.455797e-06  1.271999e-14
#1118060_start 0.0000000000  1.568620e-03 -1.253619e-03 -4.386199e-06 -1.588009e-14

# plotting the heatmap for each group of trajectories
impbact<-apply(Afin, 1, function(x) names(sort(abs(x), decreasing=T)[1:5]))
dim(impbact)
impbact[,1:6]
#      457424_hat 537937_hat 264199_hat 435590_hat 702459_hat
#[1,] "C06032"   "C01050"   "C06032"   "C01050"   "C01050"  
#[2,] "C16146"   "C01944"   "C03680"   "C08620"   "C06032"  
#[3,] "C06240"   "C06032"   "C15812"   "C06240"   "C07277"  
#[4,] "C00123"   "C15812"   "C00123"   "C06032"   "C06250"  
#[5,] "C03511"   "C02504"   "C05539"   "C00582"   "C00618"

head( unique(as.vector(impbact)))
#[1] "C06032" "C16146" "C06240" "C00123" "C03511" "C01050"
length( unique(as.vector(impbact)))
#
cl_id=1
clID=paste('cl',cl_id,sep = "")

df<-Afin[which(clValidTrajectories[[heaString]]$memberships ==cl_id ),unique(as.vector(impbact))]
threshold=0.05
df_filtered <- df[apply(df, 1, function(row) all(abs(row) >= threshold)), ]

# Step 1: Zero out values below the threshold (in absolute value)
df[df < threshold & df > -threshold] <- 0

# Step 2: Remove rows where all values are zero
df_filtered1 <- df[rowSums(df != 0) > 0, ]
dim(df_filtered1)

df_filtered2 <- df_filtered1[,colSums(df_filtered1) > 0 ]
dim(df_filtered2)

# Print the filtered data frame
str(df_filtered2)
load("./Data/CHEMnamsKEGGCMPDwithGlycansWithInv.rda")
load("./Data/NAMSandNAMSinv.updated.rda")
colnames(df_filtered2)<-CHEMnamsKEGGCMPD[colnames(df_filtered2)]
row2_labels<-gsub("_hat","",gsub("_ref","",gsub("_start","",rownames(df_filtered2)) ) )
newNAMS[row2_labels]
rownames(df_filtered2)<-paste(newNAMS[row2_labels],'_',rownames(df_filtered2),sep="")

library(gplots)

fileName=paste('heatmap_SWmat_filtered_Wed23Oct24_', clID,'_',heaString,'.pdf',sep="")
pdf(fileName, width =8, height=4)
heatmap.2(df_filtered2, col=colorRampPalette(c("blue","white","red"))(100), trace="none",Rowv = FALSE,dendrogram = "column", # Only column dendrogram
          cexRow = 0.45,          # Reduce the size of row labels
          cexCol = 0.45,
          srtCol = 45,           # Set column labels at 45-degree angle
          adjCol = c(1, 1),
          margins = c(10, 10),
          lhei=c(3,10), keysize=0.8, #key.par = list(cex=0.5),
          #keysize = 0.8,           # Reduce the size of the color key
          #lwid=c(1,9),
          key.par = list(cex = 0.5))
#mtext(side = 2, at = seq(from = 0.5, to = 3.5, length.out = length(row2_labels)),
#text =as.vector(newNAMS[row2_labels]), las = 1, cex = 0.8, adj = 1,line=-2)

dev.off()
#

################################## CLUSTER 5 ##############################################################################
clValidTrajectories[[heaString]]$num

 #1  2  3  4  5  6  7  8  9 10 11 12 13 14 15 16 17 18 19 20 21 22 23 24 25 26 27 28 29 30 
#36 10  2  1  4  1 15  1  1  3  4  3  2  2  1  1  1  1  2  1  1  1  1  1  1  1  1  1  1  1 

cl_id= 5 #4 members
cl_id
names( which(clValidTrajectories[[heaString]]$memberships == cl_id ))
# are there 4 names? yes there are 
#[1] "204516" "226186" "28118"  "451640"
# YES THERE ARE

mysel_clX=paste('mysel_',cl_id,sep="")
mysel_clX=which(newnams %in% names( which(clValidTrajectories[[heaString]]$memberships == cl_id )))
rownames(A)[mysel_clX]# 4*3=12 BUT i SEE 10
#[1] "226186_hat"   "28118_hat"    "204516_hat"   "451640_hat"   "226186_start" "28118_start"  "204516_start" "451640_start"
#[9] "226186_ref"   "28118_ref"  

cl_id
i
dim(toplot_FIN[[i]])# 102, there are NA because of ref missing in hat&start and hat&start missing in ref

View(toplot_FIN[[i]][names( which(clValidTrajectories[[heaString]]$memberships ==cl_id )), ])
plt<-mybiplotdebug( pcatoolsRes[[i]],
                    mysel_clX,#vector of indices
                    showLoadings = T,
                    labSize = 3.5,
                    pointSize = 3,
                    sizeLoadingsNames = 2.5,
                    lengthLoadingsArrowsFactor = 0.5,
                    ntopLoadings = 5,
                    max.overlaps = 100,
                    
                    lab = rownames(pcatoolsRes[[i]]$rotated),
                    selectLab=rownames(pcatoolsRes[[i]]$rotated)[mysel_clX],#rownames(pcatoolsRes[[i]]$rotated)[ which(newnams %in% names(which(hclusgrp==cl_id)))],
                    #c(newNAMS[ s1],
                    #     newNAMS[ s2],
                    #    newNAMS[ s1],
                    #   newNAMS[ s2]
                    #), 
                    colLoadingsArrows="grey", 
                    colby = 'subgroups',#pcatoolsRes[[i]]$metadata$subgroups[which(newnams %in% names(which(hclusgrp==cl_id)))], # turquoise grey40 darkgreen blue orange lightgreen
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
                      ref_spcfc='violet'),
                    
                    #colkey = c(hat = "darkolivegreen3", start = 'darkgreen',ref='lightgreen'),
                    ylim=c(-5, 2.5),
                    xlim=c(-15, 0)
)

clID=paste('cl',cl_id,sep = "")
clID
pcatoolsRes[[i]][[clID]]<-plt

fileName=paste('pca_SWmat_reverseA_Wed23Oct24_', clID,'_',heaString,'.pdf',sep="")
pdf(fileName, width =20, height=26)
#return(list( hm.disj, )
plot(pcatoolsRes[[i]][[clID]])
dev.off()

# faceting with ggplot
LastC=dim(toplot_FIN[[i]])[2]
colnames(toplot_FIN[[i]])[LastC]<-"PC1.z";colnames(toplot_FIN[[i]])[LastC-1]<-"PC2.z"

df<-data.frame(id=rownames(toplot_FIN[[i]]),
               clIDS=as.vector(clValidTrajectories[[heaString]]$memberships),
               toplot_FIN[[i]])


# Reshape from wide to long, ensuring the id column is retained
df_long <- pivot_longer(
  df,
  cols = starts_with("PC"),  # Columns to reshape
  names_to = c(".value", "status"),  # Split column names into value and status
  names_pattern = "PC(\\d)\\.(.*)",  # Extract PC number and status
  values_drop_na = TRUE  # In case there are any missing values
)

df_long$status <- recode(df_long$status, x = "reference", y = "start", z = "hat")
# Ensure that the original `id` column is retained during the reshaping process


# Print the reshaped data
print(df_long)
# Load required libraries

fileName=paste('trajectories_SWmat_Wed23Oct24_allClusters_',heaString,'.pdf',sep="")

pdf(fileName, width =20, height=36)
# Plot the trajectories with arrows using geom_segment
ggplot(df_long, aes(x = `1`, y = `2`, color = status, group = id)) +
  geom_point(size = 3) +  # Plot points for each status
  # Add arrows between the statuses (start -> hat -> reference)
  geom_segment(aes(xend = lead(`1`), yend = lead(`2`)), 
               arrow = arrow(length = unit(0.3, "cm")),  # Add arrowhead
               show.legend = FALSE) +                   # Hide line legend
  theme_minimal() +                                     # Apply a minimal theme
  labs(title = "Item Trajectories with Arrows",
       x = "PC1",
       y = "PC2") +
  scale_color_manual(values = c("start" = "blue", "intermediate" = "orange", "reference" = "green", "hat" = "red")) +
  facet_wrap(~ clIDS, nrow = 15, ncol = 2) +  # Arrange facets in a grid with M rows and N columns
  theme(legend.position = "right")           # Position the legend to the right
dev.off()


##################################### heatmap showing association compounds bacteria, which compounds contributed more in a specific cluster
######################### heatmap showing association bw compounds and bacteria in cluster bestK[i] ##########################################################
######################### in individual hea2 , compounds most contributing for trajectory bestK[i] ##########################################################
#### inspired by http://
# we have already Afin and impbact

# cl_id is 5
#clID=paste('cl',cl_id,sep = "")
clID
df<-Afin[which(clValidTrajectories[[heaString]]$memberships ==cl_id ),unique(as.vector(impbact))]
df<-as.data.frame(df)
View(df[2,])
View(df)
threshold=0.02
#df_filtered <- df[apply(df, 1, function(row) all(abs(row) >= threshold)), ]
#dim(df_filtered)
# Step 1: Zero out values below the threshold (in absolute value)
df[df < threshold & df > -threshold] <- 0
View(df)
# Step 2: Remove rows where all values are zero
rowSums(df) != 0
idx=as.numeric(which(rowSums(df) !=0))

df_filtered1 <- df[idx, ]
dim(df_filtered1)

df_filtered2 <- df_filtered1[,colSums(df_filtered1) > 0 ]
dim(df_filtered2)

# Print the filtered data frame
str(df_filtered2)
load("./Data/CHEMnamsKEGGCMPDwithGlycansWithInv.rda")
load("./Data/NAMSandNAMSinv.updated.rda")
colnames(df_filtered2)<-CHEMnamsKEGGCMPD[colnames(df_filtered2)]
row2_labels<-gsub("_hat","",gsub("_ref","",gsub("_start","",rownames(df_filtered2)) ) )
newNAMS[row2_labels]
rownames(df_filtered2)<-paste(newNAMS[row2_labels],'_',rownames(df_filtered2),sep="")

library(gplots)

fileName=paste('heatmap_SWmat_filtered_Wed23Oct24_', clID,'_',heaString,'.pdf',sep="")
pdf(fileName, width =8, height=4)
heatmap.2(as.matrix(df_filtered2), col=colorRampPalette(c("blue","white","red"))(100), trace="none",Rowv = FALSE,dendrogram = "column", # Only column dendrogram
          cexRow = 0.45,          # Reduce the size of row labels
          cexCol = 0.45,
          srtCol = 45,           # Set column labels at 45-degree angle
          adjCol = c(1, 1),
          margins = c(10, 10),
          lhei=c(3,10), keysize=0.8, #key.par = list(cex=0.5),
          #keysize = 0.8,           # Reduce the size of the color key
          #lwid=c(1,9),
          key.par = list(cex = 0.5))
#mtext(side = 2, at = seq(from = 0.5, to = 3.5, length.out = length(row2_labels)),
#text =as.vector(newNAMS[row2_labels]), las = 1, cex = 0.8, adj = 1,line=-2)

dev.off()
#
################################## CLUSTER 2 ##############################################################################
clValidTrajectories[[heaString]]$num

#1  2  3  4  5  6  7  8  9 10 11 12 13 14 15 16 17 18 19 20 21 22 23 24 25 26 27 28 29 30 
#36 10  2  1  4  1 15  1  1  3  4  3  2  2  1  1  1  1  2  1  1  1  1  1  1  1  1  1  1  1 

cl_id= 2 #10 members
cl_id
names( which(clValidTrajectories[[heaString]]$memberships == cl_id ))
# are there 10 names? yes there are 

# YES THERE ARE

mysel_clX=paste('mysel_',cl_id,sep="")
mysel_clX=which(newnams %in% names( which(clValidTrajectories[[heaString]]$memberships == cl_id )))
rownames(A)[mysel_clX]# 10*3=30 BUT i SEE 22
#[1] "657314_hat"    "649757_hat"    "1295826_hat"   "518635_hat"    "537006_hat"    "471875_hat"   
#[7] "1121101_hat"   "411474_hat"    "762966_hat"    "457412_hat"    "657314_start"  "649757_start" 
#[13] "1295826_start" "518635_start"  "537006_start"  "471875_start"  "1121101_start" "411474_start" 
#[19] "762966_start"  "457412_start"  "657314_ref"    "649757_ref"   

cl_id
i
dim(toplot_FIN[[i]])# 102, there are NA because of ref missing in hat&start and hat&start missing in ref

View(toplot_FIN[[i]][names( which(clValidTrajectories[[heaString]]$memberships ==cl_id )), ])
plt<-mybiplotdebug( pcatoolsRes[[i]],
                    mysel_clX,#vector of indices
                    showLoadings = T,
                    labSize = 3.5,
                    pointSize = 3,
                    sizeLoadingsNames = 2.5,
                    lengthLoadingsArrowsFactor = 0.5,
                    ntopLoadings = 5,
                    max.overlaps = 100,
                    
                    lab = rownames(pcatoolsRes[[i]]$rotated),
                    selectLab=rownames(pcatoolsRes[[i]]$rotated)[mysel_clX],#rownames(pcatoolsRes[[i]]$rotated)[ which(newnams %in% names(which(hclusgrp==cl_id)))],
                    #c(newNAMS[ s1],
                    #     newNAMS[ s2],
                    #    newNAMS[ s1],
                    #   newNAMS[ s2]
                    #), 
                    colLoadingsArrows="grey", 
                    colby = 'subgroups',#pcatoolsRes[[i]]$metadata$subgroups[which(newnams %in% names(which(hclusgrp==cl_id)))], # turquoise grey40 darkgreen blue orange lightgreen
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
                      ref_spcfc='violet'),
                 
                    ylim=c(-12.5, 12.5),
                    xlim=c(-12.5, 12.5)
)

clID=paste('cl',cl_id,sep = "")
clID
pcatoolsRes[[i]][[clID]]<-plt

fileName=paste('pca_SWmat_reverseA_Wed23Oct24_zoominVersion', clID,'_',heaString,'.pdf',sep="")
pdf(fileName, width =20, height=26)
#return(list( hm.disj, )
plot(pcatoolsRes[[i]][[clID]])
dev.off()

#this was already done for previous clusters
# faceting with ggplot
#LastC=dim(toplot_FIN[[i]])[2]
#colnames(toplot_FIN[[i]])[LastC]<-"PC1.z";colnames(toplot_FIN[[i]])[LastC-1]<-"PC2.z"

#df<-data.frame(id=rownames(toplot_FIN[[i]]),
#               clIDS=as.vector(clValidTrajectories[[heaString]]$memberships),
#               toplot_FIN[[i]])


# Reshape from wide to long, ensuring the id column is retained
#df_long <- pivot_longer(
#  df,
#  cols = starts_with("PC"),  # Columns to reshape
#  names_to = c(".value", "status"),  # Split column names into value and status
#  names_pattern = "PC(\\d)\\.(.*)",  # Extract PC number and status
#  values_drop_na = TRUE  # In case there are any missing values
#)

#df_long$status <- recode(df_long$status, x = "reference", y = "start", z = "hat")
# Ensure that the original `id` column is retained during the reshaping process


# Print the reshaped data
#print(df_long)
# Load required libraries

#fileName=paste('trajectories_SWmat_Wed23Oct24_allClusters_',heaString,'.pdf',sep="")

#pdf(fileName, width =20, height=36)
# Plot the trajectories with arrows using geom_segment
#ggplot(df_long, aes(x = `1`, y = `2`, color = status, group = id)) +
 # geom_point(size = 3) +  # Plot points for each status
  # Add arrows between the statuses (start -> hat -> reference)
#  geom_segment(aes(xend = lead(`1`), yend = lead(`2`)), 
 #              arrow = arrow(length = unit(0.3, "cm")),  # Add arrowhead
  #             show.legend = FALSE) +                   # Hide line legend
  #theme_minimal() +                                     # Apply a minimal theme
  #labs(title = "Item Trajectories with Arrows",
   #    x = "PC1",
  #     y = "PC2") +
  #scale_color_manual(values = c("start" = "blue", "intermediate" = "orange", "reference" = "green", "hat" = "red")) +
  #facet_wrap(~ clIDS, nrow = 15, ncol = 2) +  # Arrange facets in a grid with M rows and N columns
  #theme(legend.position = "right")           # Position the legend to the right
#dev.off()
View(pcatoolsRes[[i]]$rotated[mysel_clX,])

##################################### heatmap showing association compounds bacteria, which compounds contributed more in a specific cluster
######################### heatmap showing association bw compounds and bacteria in cluster bestK[i] ##########################################################
######################### in individual hea2 , compounds most contributing for trajectory bestK[i] ##########################################################
#### inspired by http://
# we have already Afin and impbact
rownames(Afin)
newnamsAfin<-gsub("_hat","",gsub("_ref","",gsub("_start","",rownames(Afin)) ) )
Afin.copy<-Afin

rownames(Afin.copy)<-newnamsAfin
idxOfClX=which(rownames(Afin.copy) %in% names(which(clValidTrajectories[[heaString]]$memberships ==cl_id )))
# cl_id is 2
#clID=paste('cl',cl_id,sep = "")
idxOfClX
df2hm<-Afin[idxOfClX,unique(as.vector(impbact))]
df2hm<-as.data.frame(df2hm)
#View(df2hm[2,])
View(df2hm)
threshold=0.02
#df2hm_filtered <- df2hm[apply(df2hm, 1, function(row) all(abs(row) >= threshold)), ]
#dim(df2hm_filtered)
# Step 1: Zero out values below the threshold (in absolute value)
df2hm[df2hm < threshold & df2hm > -threshold] <- 0
View(df2hm)
# Step 2: Remove rows where all values are zero
rowSums(df2hm) != 0
idx=as.numeric(which(rowSums(df2hm) !=0))
idx
df2hm_filtered1 <- df2hm[idx, ]
View(df2hm_filtered1)

df2hm_filtered2 <- df2hm_filtered1[,colSums(df2hm_filtered1) > 0 ]
View(df2hm_filtered2)

# Print the filtered data frame
str(df2hm_filtered2)
load("./Data/CHEMnamsKEGGCMPDwithGlycansWithInv.rda")
load("./Data/NAMSandNAMSinv.updated.rda")
colnames(df2hm_filtered2)<-CHEMnamsKEGGCMPD[colnames(df2hm_filtered2)]
row2_labels<-gsub("_hat","",gsub("_ref","",gsub("_start","",rownames(df2hm_filtered2)) ) )
newNAMS[row2_labels]
rownames(df2hm_filtered2)<-paste(newNAMS[row2_labels],'_',rownames(df2hm_filtered2),sep="")

library(gplots)

fileName=paste('heatmap_SWmat_filtered_Wed23Oct24_', clID,'_',heaString,'.pdf',sep="")
pdf(fileName, width =8, height=4)
heatmap.2(as.matrix(df2hm_filtered2), col=colorRampPalette(c("blue","white","red"))(100), trace="none",Rowv = FALSE,dendrogram = "column", # Only column dendrogram
          cexRow = 0.45,          # Reduce the size of row labels
          cexCol = 0.45,
          srtCol = 45,           # Set column labels at 45-degree angle
          adjCol = c(1, 1),
          margins = c(10, 10),
          lhei=c(3,10), keysize=0.8, #key.par = list(cex=0.5),
          #keysize = 0.8,           # Reduce the size of the color key
          #lwid=c(1,9),
          key.par = list(cex = 0.5))
#mtext(side = 2, at = seq(from = 0.5, to = 3.5, length.out = length(row2_labels)),
#text =as.vector(newNAMS[row2_labels]), las = 1, cex = 0.8, adj = 1,line=-2)

dev.off()
#
################################## CLUSTER 1 ##############################################################################
clValidTrajectories[[heaString]]$num

#1  2  3  4  5  6  7  8  9 10 11 12 13 14 15 16 17 18 19 20 21 22 23 24 25 26 27 28 29 30 
#36 10  2  1  4  1 15  1  1  3  4  3  2  2  1  1  1  1  2  1  1  1  1  1  1  1  1  1  1  1 

cl_id= 1 #36 members
cl_id
names( which(clValidTrajectories[[heaString]]$memberships == cl_id ))
# are there 10 names? yes there are 

# YES THERE ARE

mysel_clX=paste('mysel_',cl_id,sep="")
mysel_clX=which(newnams %in% names( which(clValidTrajectories[[heaString]]$memberships == cl_id )))
rownames(A)[mysel_clX]# 10*3=30 BUT i SEE 22
#[1] "657314_hat"    "649757_hat"    "1295826_hat"   "518635_hat"    "537006_hat"    "471875_hat"   
#[7] "1121101_hat"   "411474_hat"    "762966_hat"    "457412_hat"    "657314_start"  "649757_start" 
#[13] "1295826_start" "518635_start"  "537006_start"  "471875_start"  "1121101_start" "411474_start" 
#[19] "762966_start"  "457412_start"  "657314_ref"    "649757_ref"   

cl_id
i
dim(toplot_FIN[[i]])# 102, there are NA because of ref missing in hat&start and hat&start missing in ref

View(toplot_FIN[[i]][names( which(clValidTrajectories[[heaString]]$memberships ==cl_id )), ])
plt<-mybiplotdebug( pcatoolsRes[[i]],
                    mysel_clX,#vector of indices
                    showLoadings = T,
                    labSize = 3.5,
                    pointSize = 3,
                    sizeLoadingsNames = 2.5,
                    lengthLoadingsArrowsFactor = 0.5,
                    ntopLoadings = 5,
                    max.overlaps = 100,
                    
                    lab = rownames(pcatoolsRes[[i]]$rotated),
                    selectLab=rownames(pcatoolsRes[[i]]$rotated)[mysel_clX],#rownames(pcatoolsRes[[i]]$rotated)[ which(newnams %in% names(which(hclusgrp==cl_id)))],
                    #c(newNAMS[ s1],
                    #     newNAMS[ s2],
                    #    newNAMS[ s1],
                    #   newNAMS[ s2]
                    #), 
                    colLoadingsArrows="grey", 
                    colby = 'subgroups',#pcatoolsRes[[i]]$metadata$subgroups[which(newnams %in% names(which(hclusgrp==cl_id)))], # turquoise grey40 darkgreen blue orange lightgreen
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
                    #ylim=c(-5, 2.5),
                    #xlim=c(-15, 0)
)

clID=paste('cl',cl_id,sep = "")
clID
pcatoolsRes[[i]][[clID]]<-plt

fileName=paste('pca_SWmat_reverseA_Wed23Oct24_', clID,'_',heaString,'.pdf',sep="")
pdf(fileName, width =20, height=26)
#return(list( hm.disj, )
plot(pcatoolsRes[[i]][[clID]])
dev.off()

#this was already done for previous clusters
# faceting with ggplot
#LastC=dim(toplot_FIN[[i]])[2]
#colnames(toplot_FIN[[i]])[LastC]<-"PC1.z";colnames(toplot_FIN[[i]])[LastC-1]<-"PC2.z"

#df<-data.frame(id=rownames(toplot_FIN[[i]]),
#               clIDS=as.vector(clValidTrajectories[[heaString]]$memberships),
#               toplot_FIN[[i]])


# Reshape from wide to long, ensuring the id column is retained
#df_long <- pivot_longer(
#  df,
#  cols = starts_with("PC"),  # Columns to reshape
#  names_to = c(".value", "status"),  # Split column names into value and status
#  names_pattern = "PC(\\d)\\.(.*)",  # Extract PC number and status
#  values_drop_na = TRUE  # In case there are any missing values
#)

#df_long$status <- recode(df_long$status, x = "reference", y = "start", z = "hat")
# Ensure that the original `id` column is retained during the reshaping process


# Print the reshaped data
#print(df_long)
# Load required libraries

#fileName=paste('trajectories_SWmat_Wed23Oct24_allClusters_',heaString,'.pdf',sep="")

#pdf(fileName, width =20, height=36)
# Plot the trajectories with arrows using geom_segment
#ggplot(df_long, aes(x = `1`, y = `2`, color = status, group = id)) +
# geom_point(size = 3) +  # Plot points for each status
# Add arrows between the statuses (start -> hat -> reference)
#  geom_segment(aes(xend = lead(`1`), yend = lead(`2`)), 
#              arrow = arrow(length = unit(0.3, "cm")),  # Add arrowhead
#             show.legend = FALSE) +                   # Hide line legend
#theme_minimal() +                                     # Apply a minimal theme
#labs(title = "Item Trajectories with Arrows",
#    x = "PC1",
#     y = "PC2") +
#scale_color_manual(values = c("start" = "blue", "intermediate" = "orange", "reference" = "green", "hat" = "red")) +
#facet_wrap(~ clIDS, nrow = 15, ncol = 2) +  # Arrange facets in a grid with M rows and N columns
#theme(legend.position = "right")           # Position the legend to the right
#dev.off()


##################################### heatmap showing association compounds bacteria, which compounds contributed more in a specific cluster
######################### heatmap showing association bw compounds and bacteria in cluster bestK[i] ##########################################################
######################### in individual hea2 , compounds most contributing for trajectory bestK[i] ##########################################################
#### inspired by http://
# we have already Afin and impbact

# cl_id is 2
#clID=paste('cl',cl_id,sep = "")
clID
df<-Afin[which(clValidTrajectories[[heaString]]$memberships ==cl_id ),unique(as.vector(impbact))]
df<-as.data.frame(df)
#View(df[2,])
View(df)
threshold=0.02
#df_filtered <- df[apply(df, 1, function(row) all(abs(row) >= threshold)), ]
#dim(df_filtered)
# Step 1: Zero out values below the threshold (in absolute value)
df[df < threshold & df > -threshold] <- 0
View(df)
# Step 2: Remove rows where all values are zero
rowSums(df) != 0
idx=as.numeric(which(rowSums(df) !=0))
idx
df_filtered1 <- df[idx, ]
dim(df_filtered1)

df_filtered2 <- df_filtered1[,colSums(df_filtered1) > 0 ]
dim(df_filtered2)

# Print the filtered data frame
str(df_filtered2)
load("./Data/CHEMnamsKEGGCMPDwithGlycansWithInv.rda")
load("./Data/NAMSandNAMSinv.updated.rda")
colnames(df_filtered2)<-CHEMnamsKEGGCMPD[colnames(df_filtered2)]
row2_labels<-gsub("_hat","",gsub("_ref","",gsub("_start","",rownames(df_filtered2)) ) )
newNAMS[row2_labels]
rownames(df_filtered2)<-paste(newNAMS[row2_labels],'_',rownames(df_filtered2),sep="")

library(gplots)

fileName=paste('heatmap_SWmat_filtered_Wed23Oct24_', clID,'_',heaString,'.pdf',sep="")
pdf(fileName, width =8, height=4)
heatmap.2(as.matrix(df_filtered2), col=colorRampPalette(c("blue","white","red"))(100), trace="none",Rowv = FALSE,dendrogram = "column", # Only column dendrogram
          cexRow = 0.45,          # Reduce the size of row labels
          cexCol = 0.45,
          srtCol = 45,           # Set column labels at 45-degree angle
          adjCol = c(1, 1),
          margins = c(10, 10),
          lhei=c(3,10), keysize=0.8, #key.par = list(cex=0.5),
          #keysize = 0.8,           # Reduce the size of the color key
          #lwid=c(1,9),
          key.par = list(cex = 0.5))
#mtext(side = 2, at = seq(from = 0.5, to = 3.5, length.out = length(row2_labels)),
#text =as.vector(newNAMS[row2_labels]), las = 1, cex = 0.8, adj = 1,line=-2)

dev.off()
#

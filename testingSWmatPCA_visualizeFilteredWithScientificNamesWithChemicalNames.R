setwd("~/deconvolve_github_persicomaria/FULL/codechuncks/")
load("./deconvoluteMAINResultScenario_ReverseB_checkStochasticBis.rdata")

load("./Data/CHEMnamsKEGGCMPDwithGlycansWithInv.rda")
load("./Data/NAMSandNAMSinv.updated.rda")

#inputdata2VisualFxPCAtraj<-inputdata2VisualFxPCAtraj
load("./Data/prototype_scenario1_2_reverse_afterKOSbySPEnorm.rda")
load("./Data/Smat_reverseB.rda")
Smat<-S_reverseB
#load("./Data/Smat23.rda")

library(PCAtools)

pcatoolsRes=list()
PCAbacteria_allcmpdFromPCsLdgs=list()
toplotByHindScenario1b_reverse_digitalizedBacteria<-list()
inputdata2VisualFxPCAtraj<-list()

source("mybiplotdebug1bis.R")

#for (i in 1:32){
  i=32
  
  heaString=paste('hea',i,sep="") 
  patString=paste('pat',prototype_scenario1_2_reverse[i],sep="")
  toplotByHindScenario1b_reverse_digitalizedBacteria[[i]]<-list()
  
  ExtraSpeciesSet=deconvoluteMAINResultScenario_ReverseB_checkStochasticBis[[heaString]]$resOMP$xtrs
  
  subgroups<-c( rep('hat_shrd',len=length( deconvoluteMAINResultScenario_ReverseB_checkStochasticBis[[heaString]]$resOMP$shrd )) ,
                
                rep('hat_spcfc',len=length(deconvoluteMAINResultScenario_ReverseB_checkStochasticBis[[heaString]]$resOMP$case.spcfc )) ,
                
                rep('hat_xtrs',len=length(deconvoluteMAINResultScenario_ReverseB_checkStochasticBis[[heaString]]$resOMP$xtrs)),
                
                rep('start_shrd',len=length(deconvoluteMAINResultScenario_ReverseB_checkStochasticBis[[heaString]]$resOMP$shrd)) ,
                
                rep('start_spcfc',len=length( deconvoluteMAINResultScenario_ReverseB_checkStochasticBis[[heaString]]$resOMP$case.spcfc ))  ,
                
                rep('start_xtrs',len=length(deconvoluteMAINResultScenario_ReverseB_checkStochasticBis[[heaString]]$resOMP$xtrs )),#remember thaT wstart_Reverse <- c(wstart_Reverse,extraSpecies)
                
                rep('ref_shrd',len=length(deconvoluteMAINResultScenario_ReverseB_checkStochasticBis[[heaString]]$resOMP$shrd))  ,
                
                rep('ref_spcfc',len=length(deconvoluteMAINResultScenario_ReverseB_checkStochasticBis[[heaString]]$resOMP$ref.spcfc ) ) # here threshold does not hold
                
                
  )
  cat("SUBGROUPS\n")
  cat(length(subgroups),"\n")
  
  cat("create data structure for SWmat\n")
  cat("SWmat will be input for PCA trajectory visualization\n")
  
  inputdata2VisualFxPCAtraj[[heaString]]<-list()
  #### THE OVERLAP BACTERIA SET WILL STAY IN REFERENCE AND HEALTHY BUT WE WILL REFINE AND EDIT THE EXTRAS SET IN A SUCH WAY THAT IT WILL BE A DISJOINT SET
  "%w/o%" <- function(x, y) x[!x %in% y] #--  x without y
  #############################################################################################  
  cat("create data structure for SWmat\n")
  cat("SWmat will be input for PCA trajectory visualization\n")
  
  #<-> solutionSet INCLUDES THE case Specific, THE COMMON AND THE EXTRAS
  
  #GROUP as category "hat"
  solutionSet=names(deconvoluteMAINResultScenario_ReverseB_checkStochasticBis[[heaString]]$resOMP$wHat)
  
  SWmat.hat.case=t(t(Smat[,solutionSet]) * as.vector(deconvoluteMAINResultScenario_ReverseB_checkStochasticBis[[heaString]]$resOMP$wHat))
  
  colnames(SWmat.hat.case)<-paste0(colnames(SWmat.hat.case),'_hat',sep='')
  
  #SUBGROUPS in the category "hat"
  
  hat_shrd<-paste0(deconvoluteMAINResultScenario_ReverseB_checkStochasticBis[[heaString]]$resOMP$shrd,'_hat',sep='')
  SWmat.hat.case.shrd<-SWmat.hat.case[,hat_shrd]
  
  hat_spcfc<-paste0(deconvoluteMAINResultScenario_ReverseB_checkStochasticBis[[heaString]]$resOMP$case.spcfc,'_hat',sep='')
  SWmat.hat.case.spcfc<-SWmat.hat.case[,hat_spcfc]
  
  if(length(deconvoluteMAINResultScenario_ReverseB_checkStochasticBis[[heaString]]$resOMP$xtrs) == 0){
    SWmat.hat.case.xtrs<-NULL
  }else if(length(deconvoluteMAINResultScenario_ReverseB_checkStochasticBis[[heaString]]$resOMP$xtrs) != 0){
    hat_xtrs<-paste0(ExtraSpeciesSet,'_hat',sep='')
    SWmat.hat.case.xtrs<-SWmat.hat.case[,hat_xtrs]
  }
  #dim(SWmat.hat.case.xtrs);dim(SWmat.hat.case.spcfc);dim(SWmat.hat.case.shrd);dim(SWmat.hat.case)
  #head(SWmat.hat.case.spcfc)
  
  #CREATING COMPONENT SWSTART, the category "START" CORRESPONDING TO original weights before calling the algorithm
  
  beforeSolutionSet= names(deconvoluteMAINResultScenario_ReverseB_checkStochasticBis[[heaString]]$resOMP$wStart)
  SWmat.start.case=t(t(Smat[,beforeSolutionSet]) * as.vector(deconvoluteMAINResultScenario_ReverseB_checkStochasticBis[[heaString]]$resOMP$wStart))
  #head(SWmat.start.case)
  colnames(SWmat.start.case)<-paste0(colnames(SWmat.start.case),'_start',sep='')
  #
  
  ##SUBGROUPS in the category "START",WHERE WSTART VECTOR STORES original weights before calling the algorithm
  
  
  start_shrd<-paste0(deconvoluteMAINResultScenario_ReverseB_checkStochasticBis[[heaString]]$resOMP$shrd,'_start',sep='')
  SWmat.start.case.shrd<-SWmat.start.case[,start_shrd]
  
  start_spcfc<-paste0(deconvoluteMAINResultScenario_ReverseB_checkStochasticBis[[heaString]]$resOMP$case.spcfc,'_start',sep='')
  SWmat.start.case.spcfc<-SWmat.start.case[,start_spcfc]
  
  if(length(deconvoluteMAINResultScenario_ReverseB_checkStochasticBis[[heaString]]$resOMP$xtrs) == 0){
    SWmat.start.case.xtrs<-NULL
  }else if(length(deconvoluteMAINResultScenario_ReverseB_checkStochasticBis[[heaString]]$resOMP$xtrs) != 0){
    start_xtrs<-paste0(deconvoluteMAINResultScenario_ReverseB_checkStochasticBis[[heaString]]$resOMP$xtrs,'_start',sep='')
    #SWmat.start.case.xtrs<-SWmat.start.case[,start_xtrs]
    
    #this?
    fakeSWmat=matrix(0,nrow=dim(SWmat.hat.case)[1],ncol=length(start_xtrs),dimnames = list(rownames(SWmat.hat.case),start_xtrs))
    SWmat.start.case.xtrs<-fakeSWmat
    # OR this ?
    #SWmat.start.case.xtrs<-NULL
  }
  #dim(SWmat.start.case.xtrs);dim(SWmat.start.case.spcfc);dim(SWmat.start.case.shrd);dim(SWmat.start.case)
  
  #GROUP as category "ref"
  
  refSet=names(deconvoluteMAINResultScenario_ReverseB_checkStochasticBis[[heaString]]$resOMP$wRef)
  SWmat.ref=t(t(Smat[,refSet]) * as.vector(deconvoluteMAINResultScenario_ReverseB_checkStochasticBis[[heaString]]$resOMP$wRef))
  colnames(SWmat.ref)<-paste0(colnames(SWmat.ref),'_ref',sep='')
  #
  
  ##SUBGROUPS in the category "ref"
  ref_shrd<-paste0(deconvoluteMAINResultScenario_ReverseB_checkStochasticBis[[heaString]]$resOMP$shrd,'_ref',sep='')
  SWmat.ref.shrd<-SWmat.ref[,ref_shrd]
  
  
  ref_spcfc=paste0(deconvoluteMAINResultScenario_ReverseB_checkStochasticBis[[heaString]]$resOMP$ref.spcfc,'_ref',sep='') 
  SWmat.ref.spcfc<-SWmat.ref[,ref_spcfc]
  
  #ASSEMBLING FINAL LIST STORING ALL WEIGHTED VALUES FOR ALL SUBGROUPS IN SW MATRIX
  #estimated community
  inputdata2VisualFxPCAtraj[[heaString]][["hat.case.shrd"]]=list()
  inputdata2VisualFxPCAtraj[[heaString]][["hat.case.shrd"]]<-SWmat.hat.case.shrd
  
  
  inputdata2VisualFxPCAtraj[[heaString]][["hat.case.spcfc"]]=list()                                                  
  inputdata2VisualFxPCAtraj[[heaString]][["hat.case.spcfc"]] <-SWmat.hat.case.spcfc
  
  inputdata2VisualFxPCAtraj[[heaString]][["hat.case.xtrs"]]=list()                                                   
  inputdata2VisualFxPCAtraj[[heaString]][["hat.case.xtrs"]] <-SWmat.hat.case.xtrs
  
  #start community
  inputdata2VisualFxPCAtraj[[heaString]][["start.case.shrd"]]=list()
  inputdata2VisualFxPCAtraj[[heaString]][["start.case.shrd"]] <- SWmat.start.case.shrd
  
  inputdata2VisualFxPCAtraj[[heaString]][["start.case.spcfc"]]=list()                                               
  inputdata2VisualFxPCAtraj[[heaString]][["start.case.spcfc"]] <- SWmat.start.case.spcfc
  
  inputdata2VisualFxPCAtraj[[heaString]][["start.case.xtrs"]]=list()                                                 
  inputdata2VisualFxPCAtraj[[heaString]][["start.case.xtrs"]] <- SWmat.start.case.xtrs   # set to 0 zeros                                                 
  
  #reference
  inputdata2VisualFxPCAtraj[[heaString]][["ref.shrd"]]=list()   
  inputdata2VisualFxPCAtraj[[heaString]][["ref.shrd"]]<-SWmat.ref.shrd
  
  
  inputdata2VisualFxPCAtraj[[heaString]][["ref.spcfc"]]=list()
  inputdata2VisualFxPCAtraj[[heaString]][["ref.spcfc"]]<-SWmat.ref.spcfc
  #
  
  
  estimated.swmat.df=cbind(inputdata2VisualFxPCAtraj[[heaString]][["hat.case.shrd"]],
                           #inputdata2VisualFxPCAtraj[[heaString]][["hat.case.xtrs"]],
                           inputdata2VisualFxPCAtraj[[heaString]][["hat.case.spcfc"]], 
                           inputdata2VisualFxPCAtraj[[heaString]][["hat.case.xtrs"]]
  )
  
  
  start.swmat.df=cbind(
    inputdata2VisualFxPCAtraj[[heaString]][["start.case.shrd"]],
    #inputdata2VisualFxPCAtraj[[heaString]][["start.case.xtrs"]] ,
    inputdata2VisualFxPCAtraj[[heaString]][["start.case.spcfc"]] ,
    inputdata2VisualFxPCAtraj[[heaString]][["start.case.xtrs"]]
  )
  
  
  ref.swmat.df=cbind(
    inputdata2VisualFxPCAtraj[[heaString]][["ref.shrd"]] , 
    #inputdata2VisualFxPCAtraj[[heaString]][["ref.xtrs"]] ,
    inputdata2VisualFxPCAtraj[[heaString]][["ref.spcfc"]]
  )
  
  toplotByHindScenario1b_reverse_digitalizedBacteria[[i]]<-cbind(estimated.swmat.df,
                                                                 start.swmat.df,
                                                                 ref.swmat.df)
  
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
  
  mymetadata=data.frame('subgroups'=subgroups)
  rownames(mymetadata)<-colnames((toplotByHindScenario1b_reverse_digitalizedBacteria[[i]])) #rownames(NEWdataDvectors)
  head(mymetadata)
  #groups subgroups
  #537937_hat    hat  hat_shrd
  #435590_hat    hat  hat_shrd
  #435591_hat    hat  hat_shrd
  #411479_hat    hat  hat_shrd
  #367928_hat    hat  hat_shrd
  #483217_hat    hat  hat_shrd
  
  pcadata <-as.matrix(toplotByHindScenario1b_reverse_digitalizedBacteria[[i]]) 
  pcadata <- pcadata[which(rowSums(pcadata)!=0),]
  #-- removing the lower 10% of variables based on variance
  
  pcatoolsRes[[i]] <- PCAtools::pca(pcadata, metadata = mymetadata, removeVar = 0.1)
  #rownames(pcatoolsRes[[i]]$loadings)<-rownames(pcatoolsRes[[i]]$loadings)
  
  # do I want this ? it is notreadable !!!
  #pcatoolsRes[[i]][["plot"]]=list()
  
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
  
  
  #minV<-ceiling(min(pcatoolsRes[[i]]$rotated[,1:2]))
  #maxV<-floor(max(pcatoolsRes[[i]]$rotated[,1:2]))
  #i=2
  
  y=pcatoolsRes[[i]]$rotated
  minmaxes=data.frame(c(min(y[,1]),min(y[,2]),max(y[,1]),max(y[,2])))
  rownames(minmaxes)<-c("minPC1","minPC2","maxPC1","maxPC2")
  
  #minmaxes<-data.frame(lapply( y,function(y) c(min(y[,1]),min(y[,2]),max(y[,1]),max(y[,2]))))
  rownames(minmaxes)<-c("minPC1","minPC2","maxPC1","maxPC2")
  
  mins=apply(as.data.frame(minmaxes[c(1,2),1]),1,min)
  mins
  
  maxes=apply(as.data.frame(minmaxes[c(3,4),]),1,max)
  maxes
  xlims<-c(mins[1],maxes[1])
  ylims<-c(mins[2],maxes[2])
  
  thresh=2.5
  #@@@@@@
  diff.vec=list()
  diff.vec[[as.character(thresh)]]=list()
  wstart= deconvoluteMAINResultScenario_ReverseB_checkStochasticBis[[heaString]]$resOMP$wStart
  wstart.updated=c(as.vector(wstart),rep(0,len=length(ExtraSpeciesSet)))
  names(wstart.updated)<-c(names(wstart),ExtraSpeciesSet)
  
  
  diff.vec.tmp=abs(deconvoluteMAINResultScenario_ReverseB_checkStochasticBis[[heaString]]$resOMP$wHat - wstart.updated)
  
  diff.vec[[as.character(thresh)]]=names(deconvoluteMAINResultScenario_ReverseB_checkStochasticBis[[heaString]]$resOMP$wHat)[diff.vec.tmp >= thresh]
  
  selectedSpeciesByRelAbuChangeStartHat<-diff.vec[[as.character(thresh)]]
  
  startWithString=paste(selectedSpeciesByRelAbuChangeStartHat,'_start',sep="")
  cat(startWithString,"\n")
  hatWithString=paste(selectedSpeciesByRelAbuChangeStartHat,'_hat',sep="")
  cat(hatWithString,"\n")
  
  A=pcatoolsRes[[i]]$rotated
  
  myRefs.idx=grep('_ref',rownames(A))
  
  tmpVec.ref=rownames(A)[myRefs.idx]
  
  
  idx.ref=grep('_ref',colnames(toplotByHindScenario1b_reverse_digitalizedBacteria[[i]]))
  refComponent=toplotByHindScenario1b_reverse_digitalizedBacteria[[i]][ ,idx.ref] 
  
  sel<-which(abs(colSums(refComponent))>20)
  #sel
  selbactNamsRef<-unique(stringr::str_split_fixed(colnames(refComponent)[sel],"_",2)[,1])
  #selbactNamsRef
  selbactNamsRefstring<-colnames(refComponent)[which(stringr::str_split_fixed(colnames(refComponent),"_",2)[,1]%in%selbactNamsRef)]
  selectedSpeciesByColSumsThreshRef <- selbactNamsRefstring  
  
  iid.ref=which(tmpVec.ref%in%selectedSpeciesByColSumsThreshRef)
  refSetRestricted=rownames(A)[myRefs.idx][iid.ref]
  
  finalSelection=c(refSetRestricted,c(startWithString,hatWithString))
  mysel=which(rownames(A) %in% finalSelection)
  
  #@@@@@@@@@@ stringr::str_split_fixed(colnames(refComponent)[sel],"_",2)[,1])
  #selecting only those bacteria whose profile is variable enough
  #sel<-which(abs(colSums(pcadata))>30)
  #selbactNams<-unique(stringr::str_split_fixed(colnames(pcadata)[sel],"_",2)[,1])
  
  selbactNamsAll<-colnames(pcadata)[which(stringr::str_split_fixed(colnames(pcadata),"_",2)[,1]%in%finalSelection)]
  
  #pcadata_sel<-pcadata[,selbactNamsAll]
  rownames(A)[mysel]<-paste(newNAMS[stringr::str_split_fixed(rownames(A)[mysel], "_", 2)[,1]],stringr::str_split_fixed(rownames(A)[mysel], "_", 2)[,2], sep="_")
  #mymetadata_sel<-mymetadata[selbactNamsAll,]
  #rownames(mymetadata_sel)<-colnames(pcadata_sel)
  
  #-- removing the lower 10% of variables based on variance
  #pcatoolsRes[[i]] <- pca(pcadata_sel, metadata = mymetadata_sel, removeVar = 0.1)
  
  #pca_metabo <- pca(t(pcadata_sel), removeVar = 0.1)
  #rownames(pcatoolsRes[[i]]$loadings)<-rownames(pcatoolsRes[[i]]$loadings)
  #selmetabo<-rownames(pca_metabo$rotated[which(abs(pca_metabo$rotated[,1])>50),])
  
  #pcadata_sel_metabo<-pcadata_sel[selmetabo,]
  #rownames(pcadata_sel_metabo)<-  CHEMnamsKEGGCMPD[selmetabo]
  
  #pca_metabo2 <- pca(t(pcadata_sel_metabo), removeVar = 0.1)
  
  pl<-mybiplotdebug(pcatoolsRes[[i]],
                    mysel,#vector of indices
                    showLoadings = T,
                    labSize = 4.5,
                    pointSize = 3,
                    sizeLoadingsNames = 2.5,
                    lengthLoadingsArrowsFactor = 0.5,
                    ntopLoadings = 5,
                    max.overlaps = 300,
                    lab = rownames(A),#pcatoolsRes[[i]]$rotated
                    selectLab=rownames(A),#newNAMS[rownames(pcatoolsRes[[i]]$rotated)[ mysel]]
                    #lab=c(newNAMS[ s1],
                    #     newNAMS[ s2],
                    #    newNAMS[ s1],
                    #   newNAMS[ s2]
                    #), 
                    colLoadingsArrows="grey", 
                    colby = 'subgroups', # turquoise grey40 darkgreen blue orange lightgreen
                    colkey = c(
                      hat_shrd = "darkolivegreen3",
                      #hat_xtrs = 'gold3',
                      hat_spcfc='blue',
                      hat_xtrs= 'orange',
                      
                      start_shrd='darkgreen',
                      #start_xtrs='salmon',
                      start_spcfc='navy',
                      start_xtrs='gray40', #they were zeros
                      
                      ref_shrd='lightgreen',
                      #ref_xtrs='gold',
                      ref_spcfc='violet'),
                    
                    #colkey = c(hat = "darkolivegreen3", start = 'darkgreen',ref='lightgreen'),
                    ylim=ylims,#c(-4, 2.5),
                    xlim=xlims#c(-15, 15)
  )
  
  
  
  
  fileName=paste('./PDFs_pca_SWmat/pca_SWmat_ReverseB_ompYes_FilteredDataset_', heaString,'.pdf',sep="")
  pdf(fileName, width =20, height=26)
  #
  plot(pl)
  dev.off()
  
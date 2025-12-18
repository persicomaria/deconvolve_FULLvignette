# inspecting bacterial contribution to metabolic profile

# deconvoluteRes - a result of the deconvoluteMAIN function
# Smat           - the S matrix used in the deconvoluteMAIN function
# chemNams       - a named vector of chemical names, with vector names representing the codes of chemicals
# bactNams       - a named vector of bacterial names, with vector names representing the codes of chemicals
# bact           - the ID of the bacterium of interest

#load("./Data/Smat_reverseA.rda")
#deconvoluteRes= deconvoluteMAINResultScenario_ReverseA_checkStochastic[[heaString]]

inspectBactContr<-function(bact, deconvoluteRes, Smat, bactNams, chemNams)
{
  dRef  <- deconvoluteRes$dRef
  dHat  <- deconvoluteRes$dHat
  wHat  <- deconvoluteRes$wHat
  
  if(length(setdiff(names(wHat), colnames(Smat)))>0){stop("S matrix does not comprise all the bacteria used in the estimated wHat. This happens if S matrix does not correspond to the one that was used in the deconvoluteMAIN function!")}
  
  # creaging Smat weighted by wHat
  SmatWhat<-t(t(Smat[,names(wHat)])*wHat)
  #names(SmatWhat)<-paste0(names(wHat),"_hat")
  Sweighted_cats<-t(apply(SmatWhat,1,function(x) tapply(x, factor(as.character(sign(x)), levels=c("-1","0","1")), sum)))[,c(1,3)]
  Sweighted_cats[which(is.na(Sweighted_cats))]<-0

  Sweighted_cats<-cbind(Sweighted_cats, cbind(SmatWhat[,bact]))
  bact_wD<-cbind(SmatWhat[,bact]) #individual bacterial contribution in wHat
  prop_diff<-bact_wD[rownames(dHat),]/apply(Sweighted_cats[rownames(dHat),],1,function(x) x[as.character(sign(x[3]))])

  colnames(Sweighted_cats)<-c("consumed_in_wHat","produced_in_wHat", "bact_contribution")
  
  diff_fin_tab<-data.frame(cmpds=rownames(dHat), 
                           nams=chemNams[rownames(dHat)], 
                           Sweighted_cats[rownames(dHat),],
                           type=c("consumed","none","produced")[sign(bact_wD[rownames(dHat),])+2], 
                           prop_diff=prop_diff)
  
  return(diff_fin_tab)
}

# this function performs processing of the results of the deconvoluteMAIN function and prepares the necessary objects that are used in many subsequent functions for visualization or analysis
# individual level
 
processResults<-function(deconvoluteRes, Smat, bactNams=NULL, chemNams=NULL)
{
  wHat=as.vector(deconvoluteRes$wHat)
  names(wHat)<-names(deconvoluteRes$wHat)
  wStart=deconvoluteRes$wStart
  wRef=deconvoluteRes$wRef
  
  dRef=deconvoluteRes$dRef
  dHat=deconvoluteRes$dHat
  dStart=deconvoluteRes$dStart
  
  start_shrd=deconvoluteRes$shrd
  start_spcfc=deconvoluteRes$case.spcfc
  
  hat_shrd=deconvoluteRes$shrd
  hat_spcfc=deconvoluteRes$case.spcfc
  hat_xtrs=deconvoluteRes$xtrs
  
  ref_shrd=deconvoluteRes$shrd
  ref_spcfc=deconvoluteRes$ref.spcfc

  if(!is.matrix(Smat)){Smat<-as.matrix(Smat)}
  
  # check if the Smatrix provided is th one that was used for deconvolution
  
  if(sum(round(as.numeric(Smat[,names(wHat)]%*%wHat))==round(dHat))!=length(dHat)){stop("The S matrix you provided is not identical to the one you used for deconvolveMAIN!")}
  if(sum(round(as.numeric(Smat[,names(wStart)]%*%wStart))==round(dStart))!=length(dStart)){stop("The S matrix you provided is not identical to the one you used for deconvolveMAIN!")}
  if(sum(round(as.numeric(Smat[,names(wRef)]%*%wRef),5)==round(dRef,5))!=length(dRef)){stop("The S matrix you provided is not identical to the one you used for deconvolveMAIN!")}
  
  # computing SmatW matrix
  SmatWhat<-t(t(Smat[,names(wHat)])*wHat)
  colnames(SmatWhat)<-paste0(names(wHat),"_hat")
  
  SmatStart<-t(t(Smat[,names(wStart)])*wStart)
  colnames(SmatStart)<-paste0(names(wStart),"_start")
  
  SmatRef<-t(t(Smat[,names(wRef)])*wRef)
  colnames(SmatRef)<-paste0(names(wRef),"_ref")

  wSmatTmp<-cbind(SmatStart, SmatWhat, SmatRef)
  
  subgroups<-c(rep('hat_shrd',len=length(hat_shrd)),
               rep('hat_spcfc',len=length(hat_spcfc)),
               rep('start_shrd',len=length(start_shrd)),
               rep('start_spcfc',len=length(start_spcfc)),
               rep('ref_shrd',len=length(ref_shrd)),
               rep('ref_spcfc',len=length(ref_spcfc)))
  
  names(subgroups)<-c(paste0(hat_shrd,"_hat"),
                      paste0(hat_spcfc,"_hat"),
                      paste0(start_shrd,"_start"),
                      paste0(start_spcfc,"_start"),
                      paste0(ref_shrd,"_ref"),
                      paste0(ref_spcfc,"_ref"))
  
  if(length(hat_xtrs)>0){
    tmp<-c(subgroups,rep('hat_xtrs',len=length(hat_xtrs))); 
    names(tmp)<-paste0(hat_xtrs,"_hat");
    subgroups<-c(subgroups,tmp)}
  
  wSmat<-wSmatTmp[,names(subgroups)]
  rm(wSmatTmp)
  
  
  bactContr<-list()
  for (i in names(wHat))
  {
    bactContr[[paste0("ID_",i)]]<-inspectBactContr(bact=i, deconvoluteRes, Smat, bactNams, chemNams)
  } 
  
  #### RAW PCA ###
  
  return(list(wSmat=wSmat, bactContr=bactContr))
}

heaString<-"hea3"
load("./Data/Smat_reverseA.rda")
load("deconvoluteMAINResultScenario_ReverseA.rdata")
deconvoluteRes <- deconvoluteMAINResultScenario_ReverseA[[heaString]]$resnoOMP
Smat <- S_reverseA
load("./Data/CHEMnamsKEGGCMPDwithGlycansWithInv.rda")
chemNams <- CHEMnamsKEGGCMPD
load("./Data/newNAMSandINVnams.updated.rda")
bactNams <- newNAMS

res<- processResults(deconvoluteRes, Smat, bactNams, chemNams)
bactContr_tab<-data.frame(lapply(res$bactContr, function(x) x$prop_diff))
rownames(bactContr_tab)<-rownames(res$bactContr[[1]])

save(res, file="./Data/result_processResults_hea3.rdata")

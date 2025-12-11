
######################################## PROCESS_RESULTS FUNCTION MY VERSION ##########################################################################À
# this function performs processing of the results of the deconvoluteMAIN function and prepares the necessary objects that are used in many subsequent functions for visualization or analysis
# individual level

processResults<-function(deconvoluteRes, Smat, bactNams=NULL, chemNams=NULL, bactSel=c("PCA","thresh"), cmpdSel=c("PCA","thresh"),bactThresh=0.1, cmpdThresh=5, bactPCAthresh=0.1, cmpdPCAthresh=0.1)
{ 
  
  #if(ShrdSpcfcYesOrNo=="no"){
   # wHat=as.vector(deconvoluteRes$wHat)
    #names(wHat)<-names(deconvoluteRes$wHat)
    #wStart=deconvoluteRes$wStart
    #wRef=deconvoluteRes$wRef
    
    #dRef=deconvoluteRes$dRef
    #dHat=deconvoluteRes$dHat
    #dStart=deconvoluteRes$dStart
    
    #if(!is.matrix(Smat)){Smat<-as.matrix(Smat)}
    
    # check if the Smatrix provided is th one that was used for deconvolution
    
    #if(sum(round(as.numeric(Smat[,names(wHat)]%*%wHat))==round(dHat))!=length(dHat)){stop("The S matrix you provided is not identical to the one you used for deconvolveMAIN!")}
    #if(sum(round(as.numeric(Smat[,names(wStart)]%*%wStart))==round(dStart))!=length(dStart)){stop("The S matrix you provided is not identical to the one you used for deconvolveMAIN!")}
    #if(sum(round(as.numeric(Smat[,names(wRef)]%*%wRef),5)==round(dRef,5))!=length(dRef)){stop("The S matrix you provided is not identical to the one you used for deconvolveMAIN!")}
    #cat("check done\n")
    # computing SmatW matrix
    #SmatWhat<-t(t(Smat[,names(wHat)])*as.vector(wHat))
    ##SmatWhat<-t(t(Smat[,names(wHat)])*wHat)
    #colnames(SmatWhat)<-paste0(names(wHat),"_hat")
    
    #SmatStart<-t(t(Smat[,names(wStart)])*as.vector(wStart))
    #colnames(SmatStart)<-paste0(names(wStart),"_start")
    
    #SmatRef<-t(t(Smat[,names(wRef)])*as.vector(wRef))
    #colnames(SmatRef)<-paste0(names(wRef),"_ref")
    
    #wSmatTmp<-cbind(SmatStart, SmatWhat, SmatRef)
    
    #groups<-c(rep('start_',len=length(names(wStart))),
    #rep('hat_',len=length(names(wHat))),
    #rep('ref_',len=length(names(wRef))))
    
#names(groups)<-c(paste0(names(wStart),"_start"),
 #               paste0(names(wHat),"_hat"),
  #              paste0(names(wRef),"_ref"))

#wSmat<-wSmatTmp[,names(groups)]
##colnames(wSmat)[which(duplicated(colnames(wSmat)))]
##grep("1123263_hat",colnames(wSmat))
##dim(SmatStart)
##dim(SmatWhat)
##dim(SmatRef)
#rm(wSmatTmp)  

#if(cmpdSel == "thresh"){
 # diff.tmp.cmpds<-dHat -dStart
#  cmpdSelBasedOnThresh<-names(dHat)[abs(diff.tmp.cmpds)> cmpdThresh]  
  
#}

    #1 do pca on swmat and store res in pcaRes
    cat("do pca\n")
    mymetadata=data.frame('subgroups'=as.vector(subgroups))
    rownames(mymetadata)<-colnames(wSmat) #rownames(NEWdataDvectors)
    #head(mymetadata)
    pcadata <-as.matrix(wSmat) 
    #pcadata <- pcadata[which(rowSums(pcadata)!=0),]
    #-- removing the lower 10% of variables based on variance
    
    pcatoolsRes<- PCAtools::pca(pcadata, metadata = mymetadata, removeVar = cmpdPCAthresh) 
    
    loadings <- getLoadings(pcatoolsRes)
    
    # Extract loadings for PC1, PC2, and PC3
    PC1_loadings <- abs(loadings$PC1)
    PC2_loadings <- abs(loadings$PC2)
    PC3_loadings <- abs(loadings$PC3)
    
    # Get the indices that meet the conditions for each principal component
    indices_PC1 <- which(PC1_loadings > cmpdPCAthresh)
    indices_PC2 <- which(PC2_loadings > cmpdPCAthresh)
    indices_PC3 <- which(PC3_loadings > cmpdPCAthresh)
    
    # Combine the indices using union
    combined_indices <- union(indices_PC1, union(indices_PC2, indices_PC3))
    
    # Get the row names that correspond to the combined indices
    cat("get final_variables_cmpds from pca ldgfs\n")
    
    cmpdSelBasedOnPCAldgs <- rownames(loadings)[combined_indices]
    #defining bacteria exceeding threshold and in the bactList
    
    thresh<-bactThresh
    
    bactList=NULL # a while ago was meant for selecting among the ref, then it was user based sel, then based on PC1 change
    
    cat("this is the union of two filters one based on changes in pc1 scores, the other based on filtering out not changing enough bacteria in start community of case, thres is: ",thresh,"\n")
    #bactList<-my_sel
    
    wstart.updated<-wStart
    
    finalBactList=union(names(wHat)[abs(wHat - wstart.updated) >= thresh],bactList)
    #length(finalBactList)
    
    #MANAGING THE GROUP LIST FOR HEATMAP ROW LABELS COLORING ACCORDING TO COLOR CODE
    hat_diff<-setdiff(names(wHat),finalBactList)
    hatString_diff =  paste(hat_diff,'_hat',sep="")
   
    start_diff <-setdiff(names(wStart),finalBactList)
    startString_diff =  paste(start_diff,'_start',sep="")
    
   #selectedSpeciesByColSumsThreshRef.withoutStringRef=stringr::str_split_fixed(selectedSpeciesByColSumsThreshRef, "_", 2)[,1]
    
    ref_diff <-setdiff(names(wRef),finalBactList) # meaningless in ImmuneBooster experiment because ref is disjoint set from bact set in WStart and wHat 
    refString_diff = paste(ref_diff,'_ref',sep="")
    cat("get final_bact_sel based on thresh\n")
    finalSelection=c(finalBactList,ref_diff)
    #c(hatString_diff,startString_diff,startString_spcfc,refString_shrd,refString_spcfc)
    cat(sort(finalSelection),"\n")
    
    params<-list(bactThresh=bactThresh, cmpThresh=cmpdThresh, bactSel=bactSel,cmpdSel=cmpdSel) # what parameters were used for running the function - to be finalized
    #
    return(list(params=params,
                wSmat=wSmat,
                subgroups=subgroups,
                bactSelList=finalSelection,
                pcatoolsRes=pcatoolsRes,
                cmpdSelList=final_variables_cmpds))
    
  }else if(ShrdSpcfcYesOrNo=="yes"){
  
  
  #deconvoluteRes <-deconvoluteMAINResultScenario_IMMUNEBOOSTERrevDstartCisHeaInd[[heaString]]$resnoOMP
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
  cat("check done\n")
  # computing SmatW matrix
  SmatWhat<-t(t(Smat[,names(wHat)])*as.vector(wHat))
  #SmatWhat<-t(t(Smat[,names(wHat)])*wHat)
  colnames(SmatWhat)<-paste0(names(wHat),"_hat")
  
  SmatStart<-t(t(Smat[,names(wStart)])*as.vector(wStart))
  colnames(SmatStart)<-paste0(names(wStart),"_start")
  
  SmatRef<-t(t(Smat[,names(wRef)])*as.vector(wRef))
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
    tmp<-c(rep('hat_xtrs',len=length(hat_xtrs))); 
    names(tmp)<-paste0(hat_xtrs,"_hat");
    subgroups<-c(subgroups,tmp)}
  
  wSmat<-wSmatTmp[,names(subgroups)]
  rm(wSmatTmp)
  
  #1 do pca on swmat and store res in pcaRes
  cat("do pca\n")
  mymetadata=data.frame('subgroups'=as.vector(subgroups))
  rownames(mymetadata)<-colnames(wSmat) #rownames(NEWdataDvectors)
  #head(mymetadata)
  pcadata <-as.matrix(wSmat) 
  #pcadata <- pcadata[which(rowSums(pcadata)!=0),]
  #-- removing the lower 10% of variables based on variance
  
  pcatoolsRes<- PCAtools::pca(pcadata, metadata = mymetadata, removeVar = 0.1)
  
  loadings <- getLoadings(pcatoolsRes)
  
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
  final_variables_cmpds <- rownames(loadings)[combined_indices]
  #PCAbacteria_allcmpdFromPCsLdgs[[heaString]] <-final_variables
  #2 define bactList(based on changes in pc1 scores )
  
  #3 defining bacteria exceeding threshold 
  
  #bactContr<-list()
  #for (i in names(wHat))
  #{
  # bactContr[[paste0("ID_",i)]]<-inspectBactContr(bact=i, deconvoluteRes, Smat, bactNams, chemNams)
  #} 
  
  
  
  # THIS IS REQUIRED BECAUSE EXTRAS WERE NOT IN WSTART BY DEFINITION OF EXTRAS
  if(!is.null(hat_xtrs)){
    wstart.updated=c(as.vector(wStart),rep(0,len=length(hat_xtrs)))
    names(wstart.updated)<-c(names(wStart),hat_xtrs)
  }else{wstart.updated<-wStart}
  
  #defining bacteria exceeding threshold and in the bactList
  thresh=2.5
  
  #length(names(wHat)[abs(wHat - wstart.updated) >= thresh])
  #11
  #intersect(names(wHat)[abs(wHat - wstart.updated) >= thresh],as.vector(newNAMSinv[my_sel]))
  # 10 in hea11
  bactList=NULL
  cat("this is the union of two filters one based on changes in pc1 scores, the other based on filtering out not changing enough bacteria in start community of case, thres is: ",thresh,"\n")
  #bactList<-my_sel
  finalBactList=union(names(wHat)[abs(wHat - wstart.updated) >= thresh],bactList)
  #length(finalBactList)
  
  #MANAGING THE SUBGROUP LIST FOR HEATMAP ROW LABELS COLORING ACCORDING TO COLOR CODE
  
  hat_shrd_diff =  hat_shrd[hat_shrd %in% finalBactList]
  hat_spcfc_diff = hat_spcfc[hat_spcfc %in% finalBactList]
  hat_xtrs_diff = hat_xtrs[hat_xtrs %in% finalBactList] #Eva added
  
  # this set is managed at row 315
  #hat_xtrs, # NULL or overlap set of bacteria that have been detected both in REF COMMUNITY and SOURCE COMMUNITY
  
  start_shrd_diff =  start_shrd[start_shrd %in% finalBactList]
  start_spcfc_diff = start_spcfc[start_spcfc %in% finalBactList]
  
  #selectedSpeciesByColSumsThreshRef.withoutStringRef=stringr::str_split_fixed(selectedSpeciesByColSumsThreshRef, "_", 2)[,1]
  
  ref_shrd_diff = ref_shrd[ref_shrd%in%finalBactList]
  ref_spcfc_diff = ref_spcfc[ref_spcfc%in%finalBactList]
  
  ## making correct strings 
  hatString_shrd =  paste(hat_shrd_diff,'_hat',sep="")
  hatString_spcfc = paste(hat_spcfc_diff,'_hat',sep="")
  if(length(hat_xtrs_diff)==0){hatString_xtrs = hat_xtrs_diff}else{hatString_xtrs = paste(hat_xtrs_diff,'_hat',sep="")}
  
  startString_shrd =  paste(start_shrd_diff,'_start',sep="")
  startString_spcfc = paste(start_spcfc_diff,'_start',sep="")
  
  refString_shrd = paste(ref_shrd_diff,'_ref',sep="")
  #refString_spcfc = paste(ref_spcfc_diff,'_ref',sep="") 
  if(length(ref_spcfc_diff)==0){refString_spcfc = ref_spcfc_diff}else{refString_spcfc = paste(ref_spcfc_diff,'_ref',sep="")}
  
  finalSelection=c(hatString_shrd,hatString_spcfc,hatString_xtrs,startString_shrd,startString_spcfc,refString_shrd,refString_spcfc)
  cat(sort(finalSelection),"\n")
  
 #} #@
  
  return(list(wSmat=wSmat, 
              subgroups=subgroups,
              finalSelection=finalSelection,
              pcatoolsRes=pcatoolsRes,
              final_variables_cmpds=final_variables_cmpds))
  # bactContr=bactContr finalSelectionIndiList
  #return(wSmat=wSmat)
}

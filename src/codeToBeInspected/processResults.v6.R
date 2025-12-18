
######################################## PROCESS_RESULTS FUNCTION MY VERSION ##########################################################################À
# this function performs processing of the results of the deconvoluteMAIN function and prepares the necessary objects that are used in many subsequent functions for visualization or analysis
# individual level

processResults<-function(deconvoluteRes, Smat, bactNams=NULL, chemNams=NULL, bactSel=c("PCA","thresh"), cmpdSel=c("PCA","thresh"),bactThresh=0.1, cmpdThresh=5, bactPCAthresh=0.1, cmpdPCAthresh=0.1)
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
  
  namsSbg<-c()
  
  for (i in unique(subgroups))
  {namsSbg<-c(namsSbg, paste0(get(i), "_",strsplit(i,"_")[[1]][1]))}

  names(subgroups)<-namsSbg
  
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
  
  ## selecting cmpds of interest
  if (cmpdSel=="PCA")
  {
   loadings <- getLoadings(pcatoolsRes)
  
  # Extract loadings for PC1, PC2, and PC3
  PC1_loadings <- abs(loadings$PC1)
  PC2_loadings <- abs(loadings$PC2)
  PC3_loadings <- abs(loadings$PC3)
  
  # Get the cmpds that meet the conditions for each principal component
  indices_PC1 <- which(PC1_loadings > cmpdPCAthresh)
  indices_PC2 <- which(PC2_loadings > cmpdPCAthresh)
  indices_PC3 <- which(PC3_loadings > cmpdPCAthresh)
  
  # Combine the indices using union
  combined_indices <- union(indices_PC1, union(indices_PC2, indices_PC3))
  
  # Get the row names that correspond to the combined indices
  final_variables_cmpds <- rownames(loadings)[combined_indices]
  }
  if(cmpdSel=="thresh"){
    final_variables_cmpds <- rownames(dHat)[which(abs(dHat-dStart))>cmpdThresh]
  }
  
  # THIS IS REQUIRED BECAUSE EXTRAS WERE NOT IN WSTART BY DEFINITION OF EXTRAS
  if(!is.null(hat_xtrs)){
    wstart.updated=c(as.vector(wStart),rep(0,len=length(hat_xtrs)))
    names(wstart.updated)<-c(names(wStart),hat_xtrs)
  }else{wstart.updated<-wStart}
  

  bactList=NULL
  cat("this is the union of two filters one based on changes in pc1 scores, the other based on filtering out not changing enough bacteria in start community of case, thres is: ",bactThresh,"\n")
  
  if (bactThresh="thresh"){finalBactList<-union(names(wHat)[abs(wHat - wstart.updated) >= bactThresh],bactList)}
  if (bactThresh="PCA"){finalBactList<-#YOUR FUNCTION#
    } #####
  
  #MANAGING THE SUBGROUP LIST FOR HEATMAP ROW LABELS COLORING ACCORDING TO COLOR CODE
  
  hat_shrd_diff =  hat_shrd[hat_shrd %in% finalBactList]
  hat_spcfc_diff = hat_spcfc[hat_spcfc %in% finalBactList]
  hat_xtrs_diff = hat_xtrs[hat_xtrs %in% finalBactList] #Eva added

  start_shrd_diff =  start_shrd[start_shrd %in% finalBactList]
  start_spcfc_diff = start_spcfc[start_spcfc %in% finalBactList]
  

  ref_shrd_diff = ref_shrd[ref_shrd%in%finalBactList]
  ref_spcfc_diff = ref_spcfc[ref_spcfc%in%finalBactList]
  
  ## making correct strings 
  hatString_shrd =  paste(hat_shrd_diff,'_hat',sep="")
  hatString_spcfc = paste(hat_spcfc_diff,'_hat',sep="")
  
  if(length(hat_xtrs_diff)==0){hatString_xtrs = hat_xtrs_diff}else{hatString_xtrs = paste(hat_xtrs_diff,'_hat',sep="")}
  
  startString_shrd =  paste(start_shrd_diff,'_start',sep="")
  startString_spcfc = paste(start_spcfc_diff,'_start',sep="")
  
  refString_shrd = paste(ref_shrd_diff,'_ref',sep="")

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
}


######################################## PROCESS_RESULTS FUNCTION MY VERSION ##########################################################################À
# this function performs processing of the results of the deconvoluteMAIN function and prepares the necessary objects that are used in many subsequent functions for visualization or analysis
# individual level

processResultsv11<-function(deconvoluteRes, Smat, bactNams=NULL, chemNams=NULL, bactSel=c("PCA","thresh"), cmpdSel=c("PCA","thresh"),bactThresh=0.1, cmpdThresh=5, bactPCAthresh=5, cmpdPCAthresh=0.1)
{ 
  
  classify_transition <- function(a, b) {
    if (a==b){return("No change")
    } else if (a < 0 & b < 0) {
      return(ifelse(b > a, "NeglessNeg", "NegmoreNeg"))
    } else if (a < 0 & b >= 0) {
      return(ifelse(b > 0, "NegPos", "Neg0"))
    } else if (a == 0 & b!=0) {
      return(ifelse(b > 0, "0Pos", "0Neg"))
    } else if (a > 0 & b <= 0) {
      return(ifelse(b < 0, "PosNeg", "Pos0"))
    } else if (a > 0 & b > 0) {
      return(ifelse(b >= a, "PosmorePos", "PoslessPos"))
    } else {
      return("Unknown")
    }
  }  

  wHat=as.vector(deconvoluteRes$wHat)
  names(wHat)<-names(deconvoluteRes$wHat)
  wStart=deconvoluteRes$wStart
  wRef=deconvoluteRes$wRef
  
  dRef=deconvoluteRes$dRef
  dHat=deconvoluteRes$dHat
  
  if (is.matrix(dHat) == TRUE ){
    dHat.temp<-as.vector(dHat)
    names(dHat.temp)<-rownames(dHat)
    dHat<-dHat.temp
  }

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

  
  # THIS IS REQUIRED BECAUSE EXTRAS WERE NOT IN WSTART BY DEFINITION OF EXTRAS
  if(!is.null(hat_xtrs)){
    wstart.updated=c(as.vector(wStart),rep(0,len=length(hat_xtrs)))
    names(wstart.updated)<-c(names(wStart),hat_xtrs)
  }else{wstart.updated<-wStart}
  
  
    cat("check done\n")
    
  # computing SmatW matrices
  wSmatHat<-t(t(Smat[,names(wHat)])*as.vector(wHat))
  wSmatStart<-t(t(Smat[,names(wstart.updated)])*as.vector(wstart.updated))
  wSmatRef<-t(t(Smat[,names(wRef)])*as.vector(wRef))
  
  wSmatTmp<-cbind(wSmatStart, wSmatHat, wSmatRef)
  colnames(wSmatTmp)<-c(paste0(names(wHat),"_hat"), paste0(names(wstart.updated),"_start"),paste0(names(wRef),"_ref"))
  
  wSmatDiffCateg <- matrix(mapply(classify_transition, wSmatStart, wSmatHat), nrow = nrow(wSmatStart), ncol = ncol(wSmatHat))   # Print result
  #dim(categorical_matrix)
  
  rownames(wSmatDiffCateg)<-rownames(wSmatHat)
  colnames(wSmatDiffCateg)<-colnames(wSmatHat)
  
  
  #dim(wSmatTmp)
  subgroups<-c(rep('hat_shrd',len=length(hat_shrd)),
               rep('hat_spcfc',len=length(hat_spcfc)),
               rep('start_shrd',len=length(start_shrd)),
               rep('start_spcfc',len=length(start_spcfc)),
               rep('ref_shrd',len=length(ref_shrd)),
               rep('ref_spcfc',len=length(ref_spcfc)))
  
  #names(subgroups)<-c(paste0(hat_shrd,"_hat"),
                     # paste0(hat_spcfc,"_hat"),
                      #paste0(start_shrd,"_start"),
                      #paste0(start_spcfc,"_start"),
                      #paste0(ref_shrd,"_ref"),
                      #paste0(ref_spcfc,"_ref"))
  
  if(length(hat_xtrs)>0){
    tmp<-c(rep('hat_xtrs',len=length(hat_xtrs))); 
    names(tmp)<-paste0(hat_xtrs,"_hat");
    subgroups<-c(subgroups,tmp)}
  
  #subgroups
  #subgroups2plot <- subgroups
  namsSbg<-c()
  
  for (i in unique(subgroups  ))
  {namsSbg<-c(namsSbg, paste0(get(i), "_",strsplit(i,"_")[[1]][1]))}
  #namsSbg
  names(subgroups)<-namsSbg
  # subgroups
  
  wSmat<-wSmatTmp[,names(subgroups)]
  rm(wSmatTmp)
  #abemus wSmat
  
  #1 do pca on swmat and store res in pcaRes
  cat("do pca\n")
  mymetadata=data.frame('subgroups'=as.vector(subgroups))
  rownames(mymetadata)<-colnames(wSmat) #rownames(NEWdataDvectors)
  #head(mymetadata)
  pcadata <-as.matrix(wSmat) 
  #pcadata <- pcadata[which(rowSums(pcadata)!=0),]
  #-- removing the lower 10% of variables based on variance
  
  pcatoolsRes<-PCAtools::pca(pcadata, metadata = mymetadata, removeVar = 0.1)
  
  ## selecting cmpds of interest
  if ( cmpdSel=="PCA" )
  {
   loadings <- getLoadings(pcatoolsRes)
  
  # Extract loadings for PC1, PC2, and PC3
  PC1_loadings <- abs(loadings$PC1)
  PC2_loadings <- abs(loadings$PC2)
  PC3_loadings <- abs(loadings$PC3)
  #cmpdPCAthresh=0.1
  # Get the cmpds that meet the conditions for each principal component
  indices_PC1 <- which(PC1_loadings > cmpdPCAthresh)
  indices_PC2 <- which(PC2_loadings > cmpdPCAthresh)
  indices_PC3 <- which(PC3_loadings > cmpdPCAthresh)
  
  # Combine the indices using union
  combined_indices <- union(indices_PC1, union(indices_PC2, indices_PC3))
  
  # Get the row names that correspond to the combined indices
  final_variables_cmpds <- rownames(loadings)[combined_indices]
  }
  #cmpdThresh=5
  if(cmpdSel=="thresh"){
    final_variables_cmpds <- names(dHat)[which(abs(dHat-dStart)>cmpdThresh)]
  }
  
  #bactList=NULL
  finalBactList=c()
  cat("this is the union of two filters one based on changes in pc1 scores, the other based on filtering out not changing enough bacteria in start community of case, thres is: ",bactThresh,"\n")
  #bactThresh=2.5
  if (bactSel=="thresh"){
    finalBactList<-union(names(wHat)[which(abs(wHat - wstart.updated) >= bactThresh)],bactList)
    }
  
  if ( bactSel=="PCA" ){#YOUR FUNCTION#
    #bactPCAthresh=5
    pcNum=1
  cats<-as.character(stringr::str_split_fixed(subgroups,"_",2)[,1])
  #stringr::str_split_fixed(procDcvltImmuneBoosterStCommFullSmatSTCRC[["hea1"]][[2]],"_",2)[,1]
  #names(subgroupsListIndi)
  names(cats)<-names(subgroups)
  bactN<-stringr::str_split_fixed(rownames(pcatoolsRes$rotated[names(cats),]),"_",2)[,1]
  #names(cats)
  #pcatoolsRes<-procDcvltImmuneBoosterStCommFullSmatSTCRC[["hea1"]][[4]]
  #pcNum=1
  pcX_start<-pcatoolsRes$rotated[names(cats),][which(cats=="start"),pcNum]
 
  names(pcX_start)<-bactN[which(cats=="start")]
  pcX_hat<-pcatoolsRes$rotated[names(cats),][which(cats=="hat"),pcNum]
  names(pcX_hat)<-bactN[which(cats=="hat")]
  pcX_ref<-pcatoolsRes$rotated[names(cats),][which(cats=="ref"),pcNum]
  names(pcX_ref)<-bactN[which(cats=="ref")]
  all_bact<-union(union(names(pcX_ref), names(pcX_start)), names(pcX_hat))
  #cat(all_bact,"\n")
  pcX_start<-pcX_start[all_bact]
  pcX_hat<-pcX_hat[all_bact]
  pcX_ref<-pcX_ref[all_bact]
  pcX_start[which(is.na(pcX_start))]<-0
  pcX_hat[which(is.na(pcX_hat))]<-0
  pcX_ref[which(is.na(pcX_ref))]<-0
  names(pcX_start)<-names(pcX_hat)<-names(pcX_ref)<-all_bact
  pc_all<-data.frame(pcX_start, pcX_hat, pcX_ref)
  cat(dim(pc_all),"\n")
  #merge(as.data.frame(pc1_ref), as.data.frame(pc1_start))
  #   head(pc_all)
  #          pcX_start    pcX_hat   pcX_ref
  #435591   5.34034552 -121.73663 -64.44341
  #411479  -3.75679901  -54.73607 -61.37229
  #483217   3.96880970  -56.55367 -57.71620
  #657322   0.07061337  -25.31847 -20.93082
  #1033732  9.57817350  -37.99545 -42.95032
  #762982   0.00000000    0.00000 -37.61050
  diff_bact<-pc_all[,2]-pc_all[,1] #hat minus start
  names(diff_bact)<-rownames(pc_all)
  cat(sort(abs(diff_bact)),"\n")
  #bactPCAthresh
  my_sel<-names(which(abs(diff_bact)>bactPCAthresh))
  finalBactList<-my_sel
    
    } ##### my_sel is set of bacteria that changed up a threshold in their pc1 scores compared to pc1 scores in start bacteria
  
  #MANAGING THE SUBGROUP LIST FOR HEATMAP ROW LABELS COLORING ACCORDING TO COLOR CODE
  
  hat_shrd_diff =  hat_shrd[hat_shrd %in% finalBactList]
  hat_spcfc_diff = hat_spcfc[hat_spcfc %in% finalBactList]
  hat_xtrs_diff = hat_xtrs[hat_xtrs %in% finalBactList] #Eva added

  start_shrd_diff =  start_shrd[start_shrd %in% finalBactList]
  start_spcfc_diff = start_spcfc[start_spcfc %in% finalBactList]
  

  ref_shrd_diff = ref_shrd[ref_shrd%in%finalBactList]
  ref_spcfc_diff = ref_spcfc[ref_spcfc%in%finalBactList]
  
  ## making correct strings 
  #hatString_shrd =  paste(hat_shrd_diff,'_hat',sep="")
  #hatString_spcfc = paste(hat_spcfc_diff,'_hat',sep="")
  
  if(length(hat_xtrs_diff)==0){hatString_xtrs = hat_xtrs_diff}else{hatString_xtrs = paste(hat_xtrs_diff,'_hat',sep="")}
  
  #startString_shrd =  paste(start_shrd_diff,'_start',sep="")
  #startString_spcfc = paste(start_spcfc_diff,'_start',sep="")
  
  if(length(ref_shrd_diff)==0){
    refString_shrd <-ref_shrd_diff
  }else if(length(ref_shrd_diff)!=0){
    refString_shrd = paste(ref_shrd_diff,'_ref',sep="") 
  }
  
  if(length(start_shrd_diff)==0){
    startString_shrd<-start_shrd_diff 
  }else if(length(start_shrd_diff)!=0){
    startString_shrd = paste(start_shrd_diff,'_start',sep="") 
  }
  if(length(hat_shrd_diff)==0){
    hatString_shrd = hat_shrd_diff 
  }else if(length(hat_shrd_diff)!=0){
    hatString_shrd = paste(hat_shrd_diff,'_hat',sep="") 
  }
  
  
  if(length(start_spcfc_diff)==0){startString_spcfc = start_spcfc_diff}else{startString_spcfc = paste(start_spcfc_diff,'_start',sep="")}
  if(length(ref_spcfc_diff)==0){refString_spcfc = ref_spcfc_diff}else{refString_spcfc = paste(ref_spcfc_diff,'_ref',sep="")}
  if(length(hat_spcfc_diff)==0){hatString_spcfc = hat_spcfc_diff}else{hatString_spcfc = paste(hat_spcfc_diff,'_hat',sep="")}
  
  finalSelectionOfBacteria=c(hatString_shrd,
                             hatString_spcfc,
                             hatString_xtrs,
                             startString_shrd,
                             startString_spcfc,
                             refString_shrd,
                             refString_spcfc)
  cat(sort(finalSelectionOfBacteria),"\n")
  
 #} #@
  
  return(list(wSmatStart=wSmatStart,
              wSmatHat=wSmatHat,
              wSmatRef=wSmatRef,
              wSmatDiffCateg=wSmatDiffCateg, 
              wStart=wstart.updated,
              wHat=wHat,
              wRef=wRef,#
              subgroups=subgroups,
              finalSelectionOfBacteria=finalSelectionOfBacteria,
              pcatoolsRes=pcatoolsRes,
              final_variables_cmpds=final_variables_cmpds))
}

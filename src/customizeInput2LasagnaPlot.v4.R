customizeInput2LasagnaPlot<-function(wSmat,#<-wSmat2lasagnaplot$hea27_pat6
                                     deconvoluteRes,#= deconvoluteMAINResultScenario_ReverseB_checkStochasticBis[[heaString]]$resOMP,
                                     cmpds,#=PCAbacteria_allcmpdFromPCsLdgs[[heaString]] #rename to cmpds
                                     zoomInMetabs,
                                     #nClBact,#=8#nClBact
                                     #nClCPDS,#=8#nClCPDS
                                     thresh,#=NULL,#=2.5
                                     bactList=NULL,#=bactList
                                     labelText=" "){
  
  if(is.null(bactList) && is.null(thresh)) {
      stop("you have to define bactList or threshold")
    }
    #LOOK HERE ROW 66: finalBactList=union(names(wHat)[abs(wHat - wstart.updated) >= thresh],bactList)
    
    #if(!is.null(bactList)){
    #stopifnot(nClBact<=length(bactList))
    #}
  
  cmpds<-union(cmpds,zoomInMetabs)
  
  stopifnot(length(cmpds)>=4)
    
    ########### extract relevant info from RESULTS OF DECONVOLUTION PROCEDURE  ##################################################################
    
    wHat=as.vector(deconvoluteRes$wHat)
    names(wHat)<-names(deconvoluteRes$wHat)
    #which(names(wHat)== "411")
    
    wstart=deconvoluteRes$wStart
    wref=deconvoluteRes$wRef
    
    #dref=deconvoluteRes$dRef
    #dHat=deconvoluteRes$dHat
    #str(dHat)
    #dstart=deconvoluteRes$dStart
    
    start_shrd=deconvoluteRes$shrd
    start_spcfc=deconvoluteRes$case.spcfc
    
    hat_shrd=deconvoluteRes$shrd
    hat_spcfc=deconvoluteRes$case.spcfc
    hat_xtrs=deconvoluteRes$xtrs
    
    ref_shrd=deconvoluteRes$shrd
    ref_spcfc=deconvoluteRes$ref.spcfc
    
    predErr=round(deconvoluteRes$predErr,2)
    
    ####################################################################################################################################################
    ############# start management of species filtering, a lasagna plot of reduced dataset is wanted ################################################################################################
    ####################################################################################################################################################
    # here I am generating the updated in size inputData: the user is interested in visualizing ONLY a reduced dataset by threshold
    
    # THIS IS REQUIRED BECAUSE EXTRAS WERE NOT IN WSTART BY DEFINITION OF EXTRAS
    
    if(!is.null(hat_xtrs)){
      wstart.updated=c(as.vector(wstart),rep(0,len=length(hat_xtrs)))
      names(wstart.updated)<-c(names(wstart),hat_xtrs)
    }else{wstart.updated<-wstart}
    
    
    #defining bacteria exceeding threshold and in the bactList
    cat("this is the threshold to filter out not changing enough bacteria in start community of case: ",thresh,"\n")
    
    finalBactList=union(names(wHat)[abs(wHat - wstart.updated) >= thresh],bactList)
    
    #finalBactList<-union(finalBactList, names(wVecExtras[[ele]]))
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
    if(length(hat_shrd_diff)==0){hatString_shrd = hat_shrd_diff}else{hatString_shrd = paste(hat_shrd_diff,'_hat',sep="")}
    
    hatString_spcfc = paste(hat_spcfc_diff,'_hat',sep="")
    
    if(length(hat_spcfc_diff)==0){hatString_spcfc = hat_spcfc_diff}else{hatString_spcfc = paste(hat_spcfc_diff,'_hat',sep="")}
    
    if(length(hat_xtrs_diff)==0){hatString_xtrs = hat_xtrs_diff}else{hatString_xtrs = paste(hat_xtrs_diff,'_hat',sep="")}
    
    startString_shrd =  paste(start_shrd_diff,'_start',sep="")
    startString_spcfc = paste(start_spcfc_diff,'_start',sep="")
    
    if(length(start_spcfc_diff)==0){startString_spcfc = start_spcfc_diff}else{startString_spcfc = paste(start_spcfc_diff,'_start',sep="")}
    if(length(start_shrd_diff)==0){startString_shrd = start_shrd_diff}else{startString_shrd = paste(start_shrd_diff,'_start',sep="")}
    
    refString_shrd = paste(ref_shrd_diff,'_ref',sep="")
    if(length(ref_shrd_diff)==0){refString_shrd = ref_shrd_diff}else{refString_shrd = paste(ref_shrd_diff,'_ref',sep="")}
    
    refString_spcfc = paste(ref_spcfc_diff,'_ref',sep="")
    if(length(ref_spcfc_diff)==0){refString_spcfc = ref_spcfc_diff}else{refString_spcfc = paste(ref_spcfc_diff,'_ref',sep="")}
    finalSelectionOfBactCategories<-list()
    finalSelectionOfBactCategories[["hatString_shrd"]]<-hatString_shrd
    finalSelectionOfBactCategories[["hatString_spcfc"]]<-hatString_spcfc
    finalSelectionOfBactCategories[["hatString_xtrs"]]<-hatString_xtrs
    finalSelectionOfBactCategories[["startString_shrd"]]<-startString_shrd
    finalSelectionOfBactCategories[["startString_spcfc"]]<-startString_spcfc
    finalSelectionOfBactCategories[["refString_shrd"]]<-refString_shrd
    finalSelectionOfBactCategories[["refString_spcfc"]]<-refString_spcfc

    #updateBactSetsAddColorRed(finalSelectionOfBactCategories, bactList)  
        
    finalSelection=c(hatString_shrd,hatString_spcfc,hatString_xtrs,startString_shrd,startString_spcfc,refString_shrd,refString_spcfc)
    
    
    cat("this is the sorted final selection of bacteria\n")
    cat(sort(finalSelection),"\n")
    
    cat("is there a setdiff?\n")
    cat(length(setdiff(rownames(t(as.matrix(wSmat))),finalSelection)),"\n")
    cat(length(setdiff(finalSelection,rownames(t(as.matrix(wSmat))))),"\n")
    cat(setdiff(finalSelection,rownames(t(as.matrix(wSmat)))),"\n")
    inputData<- t(as.matrix(wSmat))[finalSelection,cmpds]
    #rm(wSmat)
    #inputData[1:5,1:5]
    # DO I NEED THIS ?
    #wstart_diff=wstart[which(names(wstart) %in% finalBactList)]
    #wHat_diff=wHat[which(names(wHat) %in% finalBactList)]
    #wref_diff=wref[which(names(wref) %in% finalBactList)]
    
    cat("now the size for swmat is:\n")
    cat(dim(inputData),"\n")
    cat("before the size for swmat was:\n")
    cat(dim(t(wSmat)),"\n")
    
    return(list(inputData,finalSelectionOfBactCategories))
    
    
  
  
  }
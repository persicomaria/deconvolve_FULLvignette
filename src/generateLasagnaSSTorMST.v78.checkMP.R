generateLasagnaFromWSmat = function(

# visualization of the results for cvx based algoritmic procedure
# the user can visualize the results by inspecting lateral and bottom barplots accompanying the core central heatmap where WS values are color coded
# this enables to evaluate how good are the weights provided by cvx based algoritmic procedure in approaching the d reference vector (bar at bottom)
# with a zooming on the values for PRMT metabolite scores at the level of single selected specis
# (lateral bar plot and color coded values inside the cell of the heatmap)
# STS (single pair target source datasets); in workflow MST (multiple pairs target source datasets), we want to generate plots representative of a cohort where
#chances are to have individuals have bacteria set in common;also in case of STS (single pair target source datasets)
                                 indiID,#=heaString
                                    WSmat1,#=tolasagnaplot
                                    deconvoluteRes,#= deconvoluteMAINResultScenario_ReverseB_checkStochasticBis[[heaString]]$resOMP
                                    ExtraSpeciesSet,#=deconvoluteMAINResultScenario_ReverseB_checkStochasticBis[[heaString]]$resOMP$xtrs
                                    cmpdsSetLdgs01,#=PCAbacteria_allcmpdFromPCsLdgs[[heaString]]
                                    nClBact,#=8#nClBact 
                                    nClCPDS,#=8#nClCPDS
                                   thresh,#=2.5
                                 bactList#=bactList
                                 
                                    ){
  #deconvoluteRes<-deconvoluteMAINResultScenario_ReverseA[[heaString]]
  #thresh =2.5
                                      
  # library to derive cosine sim based dist obj and then perform clustering   
                                      #library(proxy)  #install.packages("proxy")
                                      # library(tm)    #install.packages("tm")
                                      
  library(lsa)
  library(circlize)
                                                                          
  out.list=list()
  diff.vec=list()
  "%w/o%" <- function(x, y) x[!x %in% y] #--  x without y
  
  
  source("./src/chmCore.R") 
  source("./src/colorRampEVA.R")
  
  load("./Data/NAMSandNAMSinv.updated.rda")
  load("./Data/CHEMnamsKEGGCMPDwithGlycansWithInv.rda")
  
  
  if(is.null(bactList) && is.null(thresh)) {
    stop("you have to define bactList or threshold")
  }
  
  if(!is.null(bactList)){
    stopifnot(nClBact<=length(bactList))
  }
  
  stopifnot(length(cmpdsSetLdgs01)>=4)
  
  colorsFun=colorRampPalette( c("navy","blue","aquamarine","green","grey50","grey80","white","white","white","yellow","gold","orange","violetred1","magenta","brown"))
  
  #define color functions
  define_colFun<-function(x)
  {
    refN<-ceiling(max(abs(range(x))))
    breakN=seq.int(-refN, refN, length.out=52)
    col_fun = colorRampEVA(breakN,colorsFun(51))
    return(col_fun)
  }
  
########### extract relevant info from RESULTS OF DECONVOLUTION PROCEDURE  ##################################################################
  
  wHat=as.vector(deconvoluteRes$wHat)
  names(wHat)<-names(deconvoluteRes$wHat)
  wstart=deconvoluteRes$wStart
  wref=deconvoluteRes$wRef
  
  dref=deconvoluteRes$dHat
  dHat=deconvoluteRes$dRef
  dstart=deconvoluteRes$dStart
  
  start_shrd=deconvoluteRes$shrd
  start_spcfc=deconvoluteRes$case.spcfc
  
  
  hat_shrd=deconvoluteRes$shrd
  hat_spcfc=deconvoluteRes$case.spcfc
  hat_xtrs=deconvoluteRes$xtrs
  
  ref_shrd=deconvoluteRes$shrd
  ref_spcfc=deconvoluteRes$ref.spcfc
  predErr=deconvoluteRes$predErr#round(deconvoluteRes$predErr,2)

  #WSmat1<-tolasagnaplot
  #inputData.1<-t(as.matrix(tolasagnaplot))
#############################################   TRANSPOSE SWMAT ##########################################################ÀÀ  
inputData.1<-t(as.matrix(WSmat1))
dim(inputData.1)
#tail(inputData.1[1:33,1:55])

####################################################################################################################################################
############# start management of species filtering, a lasagna plot of reduced dataset is wanted ################################################################################################ 
####################################################################################################################################################
# here I am generating the updated in size inputData.1: the user is interested in visualizing ONLY a reduced dataset by threshold

if(is.null(bactList) &&  !is.null(thresh)){ 
  if(!is.null(ExtraSpeciesSet)){
    cat("this is the threshold to filter out not changing enough bacteria in start community of case: ",thresh,"\n")
    cat("should I include also the extras species?len of size of extras set is: ",length(ExtraSpeciesSet),"\n")  
    
    cat("this are extras bacteria: ",ExtraSpeciesSet,"\n")
    
    diff.vec[[as.character(thresh)]]=list()
    
    # THIS IS REQUIRED BECAUSE EXTRAS WERE NOT IN WSTART BY DEFINITION OF EXTRAS
    wstart.updated=c(as.vector(wstart),rep(0,len=length(ExtraSpeciesSet)))
    names(wstart.updated)<-c(names(wstart),ExtraSpeciesSet)
    
    cat(length(as.vector(wstart)),"\n")
    cat(length(as.vector(wHat)),"\n")
    cat(length(as.vector(wstart.updated)),"\n")
    
    cat("intersection is\n")
    cat(length(intersect(ExtraSpeciesSet,names(wstart.updated))))#NOW, AFTER UPDATING,  NOT NULL
    
    diff.vec.tmp=abs(wHat - wstart.updated)
    
    diff.vec[[as.character(thresh)]]=names(deconvoluteRes$wHat)[diff.vec.tmp >= thresh]
    
    selectedSpeciesByRelAbuChangeStartHat<-diff.vec[[as.character(thresh)]]
    
    startWithString=paste(names(wstart),'_start',sep="")#startWithString
    cat(startWithString,"\n")
    
    hatWithString=paste(selectedSpeciesByRelAbuChangeStartHat,'_hat',sep="")
    cat(hatWithString,"\n")
    
  }else if(is.null(ExtraSpeciesSet)){
    cat("this is the threshold to filter out not changing enough bacteria: ",thresh,"\n")
    cat("WE DO NOT HAVE EXTRAS SPECIES IN THIS COMPUTATIONAL EXPERIMENT\n")
    
    diff.vec[[as.character(thresh)]]=list()
    #wstart.updated=c(wstart,rep(0,len=length(ExtraSpeciesSet)))
    #names(wstart.updated)<-c(names(wstart),ExtraSpeciesSet)
    diff.vec.tmp=abs(wHat - wstart)
    
    diff.vec[[as.character(thresh)]]=names(deconvoluteRes$wHat)[diff.vec.tmp >= thresh]
    
    selectedSpeciesByRelAbuChangeStartHat<-diff.vec[[as.character(thresh)]]
    
    startWithString=paste(selectedSpeciesByRelAbuChangeStartHat,'_start',sep="")
    cat(startWithString,"\n")
    hatWithString=paste(selectedSpeciesByRelAbuChangeStartHat,'_hat',sep="")
    cat(hatWithString,"\n")
    
  } 
  
#@ filter for category (or group ) ref: HARDCODED,colSums(refComponent))>20 
  cat("fixed threshold to filter out not changing enough bacteria in ref community, colSums 20 \n")
  idx.ref=grep('_ref',colnames(WSmat1))
  refComponent=WSmat1[,idx.ref] 
  
  sel<-which(abs(colSums(refComponent))>20)
  #sel
  selbactNamsRef<-unique(stringr::str_split_fixed(colnames(refComponent)[sel],"_",2)[,1])
  #selbactNamsRef
  selbactNamsRefstring<-colnames(refComponent)[which(stringr::str_split_fixed(colnames(refComponent),"_",2)[,1]%in%selbactNamsRef)]
  selectedSpeciesByColSumsThreshRef <- selbactNamsRefstring  
  #@
  
  myRefs.idx=grep('_ref',rownames(inputData.1))
  
  tmpVec.ref=rownames(inputData.1)[myRefs.idx]
  iid.ref=which(tmpVec.ref%in%selectedSpeciesByColSumsThreshRef)
  refSetRestricted=rownames(inputData.1)[myRefs.idx][iid.ref]
  
  
  selectedSpeciesByColSumsThreshRef.withoutStringRef=stringr::str_split_fixed(selectedSpeciesByColSumsThreshRef, "_", 2)[,1]
  
  
  finalSelection=c(refSetRestricted,c(startWithString,hatWithString))
  
  inputData.1<- inputData.1[finalSelection,]
  # for debug purpose
  save( inputData.1,file="inputData.1.BactListNullThreshNotNull.reducedForDebug.rda")
  
  #MANAGING THE SUBGROUP LIST FOR HEATMAP ROW LABELS COLORING ACCORDING TO COLOR CODE
  
  hat_shrd =  hat_shrd[hat_shrd %in% selectedSpeciesByRelAbuChangeStartHat]
  hat_spcfc = hat_spcfc[hat_spcfc %in% selectedSpeciesByRelAbuChangeStartHat]
  
  # this set is managed at row 315
  #hat_xtrs, # NULL or overlap set of bacteria that have been detected both in REF COMMUNITY and SOURCE COMMUNITY
  
  start_shrd =  start_shrd[start_shrd %in% selectedSpeciesByRelAbuChangeStartHat]
  start_spcfc = start_spcfc[start_spcfc %in% selectedSpeciesByRelAbuChangeStartHat]
  
  selectedSpeciesByColSumsThreshRef.withoutStringRef=stringr::str_split_fixed(selectedSpeciesByColSumsThreshRef, "_", 2)[,1]
  
  ref_shrd = ref_shrd[ref_shrd%in%selectedSpeciesByColSumsThreshRef.withoutStringRef]
  ref_spcfc = ref_spcfc[ref_spcfc%in%selectedSpeciesByColSumsThreshRef.withoutStringRef]
  
  hatString_shrd =  paste(hat_shrd,'_hat',sep="")
  hatString_spcfc = paste(hat_spcfc,'_hat',sep="")
  hatString_xtrs = paste(hat_xtrs,'_hat',sep="") #deconvoluteRes$xtrs
  
  startString_shrd =  paste(start_shrd,'_start',sep="")
  startString_spcfc = paste(start_spcfc,'_start',sep="")
  
  refString_shrd = paste(ref_shrd,'_ref',sep="")
  refString_spcfc = paste(ref_spcfc,'_ref',sep="")
  
  # DO I NEED THIS ?
  wstart=wstart[which(names(wstart) %in% selectedSpeciesByRelAbuChangeStartHat)]
  wHat=wHat[which(names(wHat) %in% selectedSpeciesByRelAbuChangeStartHat)]
  
  temp.ref=stringr::str_split_fixed(selectedSpeciesByColSumsThreshRef, "_", 2)[,1]
  
  wref=wref[which(names(wref) %in% temp.ref)]
  
  } 

# here I am generating the updated in size inputData.1: the user is interested in visualizing a reduced dataset by threshold PLUS (including also ) some bacteria of interest
if(!is.null(bactList) &&  !is.null(thresh) ){ 
  # user scenarios where thresh yes plus bactList of interest; switch for xtrs species (yes or no)
  cat("BOTH BACTLIST and reduced set by threshold WANTED\n")
  
  #bactSS2reduce.match=match( stringr::str_split_fixed(rownames(inputData.1), "_", 2)[,1],bactList)
  #bactSS2reduce.match.updated=bactSS2reduce.match[-which(is.na(bactSS2reduce.match))]
  
  idx.bactListMappedOnData=which( stringr::str_split_fixed(rownames(inputData.1), "_", 2)[,1] %in% bactList)
  
  bactListMappedOnDataset=rownames(inputData.1)[idx.bactListMappedOnData]
  #bactSS2reduce.match.ALL2=bactListMappedOnDataset
  cat("DO WE HAVE BACTLIST? \n")
  cat(bactListMappedOnDataset,"\n")
  #inputData.1.tmp<- inputData.1[bactListMappedOnDataset,]
  
  #identical(rownames(inputData.1),bactListMappedOnDataset)
  #save( inputData.1,file="inputData.1.OnlyBactListNotNull.reducedForDebug.rda") 
  
  
  if(!is.null(ExtraSpeciesSet)){
    cat("this is the threshold to filter out not changing enough bacteria in start community of case: ",thresh,"\n")
    cat("should I include also the extras species?len of size of extras set is: ",length(ExtraSpeciesSet),"\n")  
   
    diff.vec[[as.character(thresh)]]=list()
    
    # THIS IS REQUIRED BECAUSE EXTRAS WERE NOT IN WSTART BY DEFINITION OF EXTRAS
    wstart.updated=c(as.vector(wstart),rep(0,len=length(ExtraSpeciesSet)))
    names(wstart.updated)<-c(names(wstart),ExtraSpeciesSet)
    
    cat(length(as.vector(wstart)),"\n")
    cat(length(as.vector(wHat)),"\n")
    cat(length(as.vector(wstart.updated)),"\n")
    
    cat("intersection is\n")
    cat(length(intersect(ExtraSpeciesSet,names(wstart.updated))))#NOW, AFTER UPDATING,  NOT NULL
    
    diff.vec.tmp=abs(wHat - wstart.updated)
    
    diff.vec[[as.character(thresh)]]=names(deconvoluteRes$wHat)[diff.vec.tmp >= thresh]
    
    selectedSpeciesByRelAbuChangeStartHat<-diff.vec[[as.character(thresh)]]
    
    startWithString=paste(names(wstart),'_start',sep="")#startWithString
    cat(startWithString,"\n")
    
    hatWithString=paste(selectedSpeciesByRelAbuChangeStartHat,'_hat',sep="")
    cat(hatWithString,"\n")
    
    
    #@ filter for category (or group ) ref: HARDCODED,colSums(refComponent))>20 
    cat("fixed threshold to filter out not changing enough bacteria in ref community, colSums 20 \n")
    idx.ref=grep('_ref',colnames(WSmat1))
    refComponent=WSmat1[,idx.ref] 
    
    sel<-which(abs(colSums(refComponent))>20)
    #
    selbactNamsRef<-unique(stringr::str_split_fixed(colnames(refComponent)[sel],"_",2)[,1])
    #selbactNamsRef
    selbactNamsRefstring<-colnames(refComponent)[which(stringr::str_split_fixed(colnames(refComponent),"_",2)[,1]%in%selbactNamsRef)]
    selectedSpeciesByColSumsThreshRef <- selbactNamsRefstring  
    #@
    
    myRefs.idx=grep('_ref',rownames(inputData.1))
    
    tmpVec.ref=rownames(inputData.1)[myRefs.idx]
    iid.ref=which(tmpVec.ref %in% selectedSpeciesByColSumsThreshRef)
    refSetRestricted=rownames(inputData.1)[myRefs.idx][iid.ref]
    # [1] "537937_ref" "435590_ref" "411479_ref" 
  
    
    TEMPSelection=c(refSetRestricted,c(startWithString,hatWithString))
    
    #start MANAGING bactList (HERE NOT NULL)
    #bactSS2reduce.match=match(bactList, stringr::str_split_fixed(rownames(inputData.1), "_", 2)[,1])
    #tmp.bactNam=rownames(inputData.1)[bactSS2reduce.match]
    #[1] "562982_hat"      "469604_hat"      "469602_hat"      "537012_start"    "751585_start"    "411464_start"    "411487_start"    "411473_start"   
    #[9] "411476_start"    "457421_ref"      "UP000008960_ref" "61171_ref" 
   
    
    
    finalSelection=union(bactListMappedOnDataset,TEMPSelection) #finalSelection=union(tmp.bactNam,TEMPSelection)
    cat("important check final sel\n")
    cat(finalSelection,"\n")
   
    inputData.1<- inputData.1[finalSelection,]
    dim(inputData.1)
    save( inputData.1,file="inputData.1.BothNotNull.reducedForDebug.rda")
    
    
    ###################################### UPDATING SUBGROUPS #################################################################################
    tmp2.bactNam=stringr::str_split_fixed( tmp.bactNam, "_", 2)[,1]
    
    selectedSpeciesByColSumsThreshRef.withoutStringRef=stringr::str_split_fixed(selectedSpeciesByColSumsThreshRef, "_", 2)[,1]
    
    selectedSpeciesByColSumsThreshRef.withoutStringRef.updated=union(selectedSpeciesByColSumsThreshRef.withoutStringRef,tmp2.bactNam)
    selectedSpeciesByRelAbuChangeStartHat.updated=union(selectedSpeciesByRelAbuChangeStartHat,tmp2.bactNam)
    
    hat_shrd =  hat_shrd[hat_shrd %in% selectedSpeciesByRelAbuChangeStartHat.updated]
    hat_spcfc = hat_spcfc[hat_spcfc %in% selectedSpeciesByRelAbuChangeStartHat.updated]
    
    # here we are in the reverse B scenario
    hat_xtrs= hat_xtrs[hat_xtrs %in% selectedSpeciesByRelAbuChangeStartHat.updated]#, # 
    
    
    #cat("EVAL SETDIFF WITH XTRS SPECIES: ",length(ExtraSpeciesSet),"\n")
    
    #ExtraSpeciesSet=setdiff(ExtraSpeciesSet,bactList)
    
    #cat("this are updated extras bacteria: ",ExtraSpeciesSet,"\n")
    
    
    
    start_shrd =  start_shrd[start_shrd %in% selectedSpeciesByRelAbuChangeStartHat.updated]
    start_spcfc = start_spcfc[start_spcfc %in% selectedSpeciesByRelAbuChangeStartHat.updated]
    
    #selectedSpeciesByColSumsThreshRef.withoutStringRef=stringr::str_split_fixed(selectedSpeciesByColSumsThreshRef, "_", 2)[,1]
    
    cat("before\n")
    cat(length(ref_shrd),"\n")
    ref_shrd = ref_shrd[ref_shrd %in% selectedSpeciesByColSumsThreshRef.withoutStringRef.updated]
    cat("after\n")
    cat(length(ref_shrd),"\n")
    
    cat("before\n")
    cat(length(ref_spcfc),"\n")
    ref_spcfc = ref_spcfc[ref_spcfc %in% selectedSpeciesByColSumsThreshRef.withoutStringRef.updated]
    cat("after\n")
    cat(length(ref_spcfc),"\n")
    
    hatString_shrd =  paste(hat_shrd,'_hat',sep="")
    hatString_spcfc = paste(hat_spcfc,'_hat',sep="")
    hatString_xtrs = paste(hat_xtrs,'_hat',sep="") #deconvoluteRes$xtrs
    
    startString_shrd =  paste(start_shrd,'_start',sep="")
    startString_spcfc = paste(start_spcfc,'_start',sep="")
    
    refString_shrd = paste(ref_shrd,'_ref',sep="")
    refString_spcfc = paste(ref_spcfc,'_ref',sep="")
    
    # DO I NEED THIS ?
    temp.ref=stringr::str_split_fixed(selectedSpeciesByColSumsThreshRef.withoutStringRef.updated, "_", 2)[,1]
    reducedSet1 = stringr::str_split_fixed(finalSelection, "_", 2)[,1] %w/o% temp.ref
    
    wstart=wstart[which(names(wstart) %in% reducedSet1) ]#stringr::str_split_fixed(finalSelection, "_", 2)[,1])] #   reverseA (no extraSpecies)
    wHat=wHat[which(names(wHat) %in% reducedSet1)]#stringr::str_split_fixed(finalSelection, "_", 2)[,1])]
    
    
    wref=wref[which(names(wref) %in% temp.ref)]
    
  }else if(is.null(ExtraSpeciesSet)){
    cat("this is the threshold to filter out not changing enough bacteria: ",thresh,"\n")
    cat("WE DO NOT HAVE EXTRAS SPECIES IN THIS COMPUTATIONAL EXPERIMENT\n")
    
    diff.vec[[as.character(thresh)]]=list()
    #wstart.updated=c(wstart,rep(0,len=length(ExtraSpeciesSet)))
    #names(wstart.updated)<-c(names(wstart),ExtraSpeciesSet)
    diff.vec.tmp=abs(wHat - wstart)
    
    diff.vec[[as.character(thresh)]]=names(deconvoluteRes$wHat)[diff.vec.tmp >= thresh]
    
    selectedSpeciesByRelAbuChangeStartHat<-diff.vec[[as.character(thresh)]]
    
    startWithString=paste(selectedSpeciesByRelAbuChangeStartHat,'_start',sep="")
    cat(startWithString,"\n")
    hatWithString=paste(selectedSpeciesByRelAbuChangeStartHat,'_hat',sep="")
    cat(hatWithString,"\n")
    
    
    #@ filter for category (or group ) ref: HARDCODED,colSums(refComponent))>20 
    cat("fixed threshold to filter out not changing enough bacteria in ref community, colSums 20 \n")
    idx.ref=grep('_ref',colnames(WSmat1))
    refComponent=WSmat1[,idx.ref] 
    
    sel<-which(abs(colSums(refComponent))>20)
    #sel
    selbactNamsRef<-unique(stringr::str_split_fixed(colnames(refComponent)[sel],"_",2)[,1])
    #selbactNamsRef
    selbactNamsRefstring<-colnames(refComponent)[which(stringr::str_split_fixed(colnames(refComponent),"_",2)[,1]%in%selbactNamsRef)]
    selectedSpeciesByColSumsThreshRef <- selbactNamsRefstring  
    #@
    
    myRefs.idx=grep('_ref',rownames(inputData.1))
    
    tmpVec.ref=rownames(inputData.1)[myRefs.idx]
    iid.ref=which(tmpVec.ref%in%selectedSpeciesByColSumsThreshRef)
    refSetRestricted=rownames(inputData.1)[myRefs.idx][iid.ref]
    
    selectedSpeciesByColSumsThreshRef.withoutStringRef=stringr::str_split_fixed(selectedSpeciesByColSumsThreshRef, "_", 2)[,1]
    
    #start MANAGING bactList (HERE NOT NULL)
    bactSS2reduce.match=match(bactList, stringr::str_split_fixed(rownames(inputData.1), "_", 2)[,1])
    
    tmp.bactNam=rownames(inputData.1)[bactSS2reduce.match]
    #[1] "562982_hat"      "469604_hat"      "469602_hat"      "537012_start"    "751585_start"    "411464_start"    "411487_start"    "411473_start"   
    #[9] "411476_start"    "457421_ref"      "UP000008960_ref" "61171_ref" 
    
    
    TEMPSelection=c(refSetRestricted,c(startWithString,hatWithString))
    
    #start MANAGING bactList (HERE NOT NULL)
    bactSS2reduce.match=match(bactList, stringr::str_split_fixed(rownames(inputData.1), "_", 2)[,1])
    tmp.bactNam=rownames(inputData.1)[bactSS2reduce.match]
    #[1] "562982_hat"      "469604_hat"      "469602_hat"      "537012_start"    "751585_start"    "411464_start"    "411487_start"    "411473_start"   
    #[9] "411476_start"    "457421_ref"      "UP000008960_ref" "61171_ref" 
    
    finalSelection=union(tmp.bactNam,TEMPSelection)
    cat("important check final sel\n")
    cat(finalSelection,"\n")
    
    inputData.1<- inputData.1[finalSelection,]
    dim(inputData.1)
    save( inputData.1,file="inputData.1.BothNotNull.reducedForDebug.rda")
    
    tmp2.bactNam=stringr::str_split_fixed( tmp.bactNam, "_", 2)[,1]
    
    selectedSpeciesByColSumsThreshRef.withoutStringRef.updated=union(selectedSpeciesByColSumsThreshRef.withoutStringRef,tmp2.bactNam)
    selectedSpeciesByRelAbuChangeStartHat.updated=union(selectedSpeciesByRelAbuChangeStartHat,tmp2.bactNam)
    
    hat_shrd =  hat_shrd[hat_shrd %in% selectedSpeciesByRelAbuChangeStartHat.updated]
    hat_spcfc = hat_spcfc[hat_spcfc %in% selectedSpeciesByRelAbuChangeStartHat.updated]
    
    
    start_shrd =  start_shrd[start_shrd %in% selectedSpeciesByRelAbuChangeStartHat.updated]
    start_spcfc = start_spcfc[start_spcfc %in% selectedSpeciesByRelAbuChangeStartHat.updated]
    
    cat("before\n")
    cat(length(ref_shrd),"\n")
    ref_shrd = ref_shrd[ref_shrd %in% selectedSpeciesByColSumsThreshRef.withoutStringRef.updated]
    cat("after\n")
    cat(length(ref_shrd),"\n")
    
    cat("before\n")
    cat(length(ref_spcfc),"\n")
    ref_spcfc = ref_spcfc[ref_spcfc %in% selectedSpeciesByColSumsThreshRef.withoutStringRef.updated]
    cat("after\n")
    cat(length(ref_spcfc),"\n")
    
    hatString_shrd =  paste(hat_shrd,'_hat',sep="")
    hatString_spcfc = paste(hat_spcfc,'_hat',sep="")
    #hatString_xtrs = paste(hat_xtrs,'_hat',sep="") #deconvoluteRes$xtrs
    
    startString_shrd =  paste(start_shrd,'_start',sep="")
    startString_spcfc = paste(start_spcfc,'_start',sep="")
    
    
    refString_shrd = paste(ref_shrd,'_ref',sep="")
    refString_spcfc = paste(ref_spcfc,'_ref',sep="")
    
    
    # DO I NEED THIS ?
    temp.ref=stringr::str_split_fixed(selectedSpeciesByColSumsThreshRef.withoutStringRef.updated, "_", 2)[,1]
    reducedSet1 = stringr::str_split_fixed(finalSelection, "_", 2)[,1] %w/o% temp.ref
    
    wstart=wstart[which(names(wstart) %in% reducedSet1) ]#stringr::str_split_fixed(finalSelection, "_", 2)[,1])] #   reverseA (no extraSpecies)
    wHat=wHat[which(names(wHat) %in% reducedSet1)]#stringr::str_split_fixed(finalSelection, "_", 2)[,1])]
    
    wref=wref[which(names(wref) %in% temp.ref)]
  }
}

# here I am generating the updated in size inputData.1: the user is interested in visualizing ONLY a list of bacteria of interest (attention not too small for clustering)
if(!is.null(bactList) &&  is.null(thresh)){ 
  cat("ONLY BACTLIST WANTED\n")
  
  #bactSS2reduce.match=match( stringr::str_split_fixed(rownames(inputData.1), "_", 2)[,1],bactList)
  #bactSS2reduce.match.updated=bactSS2reduce.match[-which(is.na(bactSS2reduce.match))]
  
  idx.bactListMappedOnData=which( stringr::str_split_fixed(rownames(inputData.1), "_", 2)[,1] %in% bactList)
  
  bactListMappedOnDataset=rownames(inputData.1)[idx.bactListMappedOnData]
  #bactSS2reduce.match.ALL2=bactListMappedOnDataset
  cat("DO WE HAVE BACTLIST? \n")
  cat(bactListMappedOnDataset,"\n")
  inputData.1<- inputData.1[bactListMappedOnDataset,]
  #identical(rownames(inputData.1),bactListMappedOnDataset)
  save( inputData.1,file="inputData.1.OnlyBactListNotNull.reducedForDebug.rda") 
  if(!is.null(ExtraSpeciesSet)){
    cat("EVAL SETDIFF WITH XTRS SPECIES: ",length(ExtraSpeciesSet),"\n")
    
    ExtraSpeciesSet=setdiff(ExtraSpeciesSet,bactList)
    
    cat("this are updated extras bacteria: ",ExtraSpeciesSet,"\n")
    
    #finalSelection=rownames(inputData.1)
    #inputData.1<- inputData.1[finalSelection,]
    
    idx.hat=grep("_hat",bactListMappedOnDataset)
    cat("CHECK HERE hat group \n")
    cat(bactListMappedOnDataset[idx.hat],"\n")
    
    idx.hat.shrd=which(bactListMappedOnDataset[idx.hat] %in%  paste(hat_shrd, '_hat',sep = ""))
    hatString_shrd =  bactListMappedOnDataset[idx.hat][idx.hat.shrd]#hat_shrd[match(hat_shrd,bactListMappedOnDataset[idx.hat])]
    
    idx.hat.spcfc=which(bactListMappedOnDataset[idx.hat] %in%  paste(hat_spcfc, '_hat',sep = ""))
    hatString_spcfc =  bactListMappedOnDataset[idx.hat][idx.hat.spcfc]
    
    idx.hat.xtrs=which(bactListMappedOnDataset[idx.hat] %in%  paste(hat_xtrs, '_hat',sep = ""))
    hatString_xtrs = bactListMappedOnDataset[idx.hat][idx.hat.xtrs]#deconvoluteRes$xtrs
    
    idx.start=grep("_start",bactListMappedOnDataset)
    cat("CHECK HERE subset for start group \n")
    cat(bactListMappedOnDataset[idx.start],"\n")
    
    idx.start.shrd=which(bactListMappedOnDataset[idx.start] %in%  paste(start_shrd, '_start',sep = ""))
    startString_shrd =  bactListMappedOnDataset[idx.start][idx.start.shrd] #start_shrd[match(start_shrd,bactListMappedOnDataset[idx.start])]
    cat("start_shrd: ",startString_shrd,"\n")
    
    idx.start.spcfc=which(bactListMappedOnDataset[idx.start] %in%  paste(start_spcfc, '_start',sep = ""))
    cat("start_idx_spcfc: ",idx.start.spcfc,"\n")
    
    startString_spcfc = bactListMappedOnDataset[idx.start][idx.start.spcfc] #start_spcfc[match(start_spcfc,bactListMappedOnDataset[idx.start])]
    cat("start_spcfc: ",startString_spcfc,"\n")
    
    idx.ref=grep("_ref",bactListMappedOnDataset)
    cat("CHECK HERE subset for ref group \n")
    cat(bactListMappedOnDataset[idx.ref],"\n")
    
    idx.ref.shrd=which(bactListMappedOnDataset[idx.ref] %in% paste(ref_shrd, '_ref',sep = ""))
    cat("IMPORTAnT CHECK HERE for ref shrd subgroup \n")
    refString_shrd = bactListMappedOnDataset[idx.ref][idx.ref.shrd]#ref_shrd[match(ref_shrd,bactListMappedOnDataset[idx.ref])]
    cat(refString_shrd,"\n")
    
    idx.ref.spcfc=which(bactListMappedOnDataset[idx.ref] %in% paste(ref_spcfc, '_ref',sep = ""))
    cat("IMPORTAnT CHECK HERE for ref spcfc subgroup \n")
    refString_spcfc = bactListMappedOnDataset[idx.ref][idx.ref.spcfc]#ref_spcfc[match(ref_spcfc,bactListMappedOnDataset[idx.ref])]
    cat(refString_spcfc,"\n")
    
    # DO I NEED THIS ?
    #wstart=wstart
   # wHat=wHat
    #wref=wref
    wstart=wstart[which(names(wstart) %in%  stringr::str_split_fixed(bactListMappedOnDataset, "_", 2)[,1])] #  BACTlIST 
    wHat=wHat[which(names(wHat) %in% union(ExtraSpeciesSet,stringr::str_split_fixed(bactListMappedOnDataset, "_", 2)[,1]) )]# UNION SEDIFF EXTRAS AND BACTlIST
    
    
    temp.ref=stringr::str_split_fixed(selectedSpeciesByColSumsThreshRef.withoutStringRef.updated, "_", 2)[,1]
    
    wref=wref[which(names(wref) %in% temp.ref)]
    
  }else if (is.null(ExtraSpeciesSet)) {
    
    idx.hat=grep("_hat",bactListMappedOnDataset)
    cat("CHECK HERE hat group \n")
    cat(bactListMappedOnDataset[idx.hat],"\n")
    
    idx.hat.shrd=which(bactListMappedOnDataset[idx.hat] %in%  paste(hat_shrd, '_hat',sep = ""))
    hatString_shrd =  bactListMappedOnDataset[idx.hat][idx.hat.shrd]#hat_shrd[match(hat_shrd,bactListMappedOnDataset[idx.hat])]
    
    idx.hat.spcfc=which(bactListMappedOnDataset[idx.hat] %in%  paste(hat_spcfc, '_hat',sep = ""))
    hatString_spcfc =  bactListMappedOnDataset[idx.hat][idx.hat.spcfc]
    
    #idx.hat.xtrs=which(bactListMappedOnDataset[idx.hat] %in%  paste(hat_xtrs, '_hat',sep = ""))
    #hatString_xtrs = bactListMappedOnDataset[idx.hat][idx.hat.xtrs]#deconvoluteRes$xtrs
    
    idx.start=grep("_start",bactListMappedOnDataset)
    cat("CHECK HERE subset for start group \n")
    cat(bactListMappedOnDataset[idx.start],"\n")
    
    idx.start.shrd=which(bactListMappedOnDataset[idx.start] %in%  paste(start_shrd, '_start',sep = ""))
    startString_shrd =  bactListMappedOnDataset[idx.start][idx.start.shrd] #start_shrd[match(start_shrd,bactListMappedOnDataset[idx.start])]
    cat("start_shrd: ",startString_shrd,"\n")
    
    idx.start.spcfc=which(bactListMappedOnDataset[idx.start] %in%  paste(start_spcfc, '_start',sep = ""))
    cat("start_idx_spcfc: ",idx.start.spcfc,"\n")
    
    startString_spcfc = bactListMappedOnDataset[idx.start][idx.start.spcfc] #start_spcfc[match(start_spcfc,bactListMappedOnDataset[idx.start])]
    cat("start_spcfc: ",startString_spcfc,"\n")
    
    idx.ref=grep("_ref",bactListMappedOnDataset)
    cat("CHECK HERE subset for ref group \n")
    cat(bactListMappedOnDataset[idx.ref],"\n")
    
    idx.ref.shrd=which(bactListMappedOnDataset[idx.ref] %in% paste(ref_shrd, '_ref',sep = ""))
    cat("IMPORTAnT CHECK HERE for ref shrd subgroup \n")
    refString_shrd = bactListMappedOnDataset[idx.ref][idx.ref.shrd]#ref_shrd[match(ref_shrd,bactListMappedOnDataset[idx.ref])]
    cat(refString_shrd,"\n")
    
    idx.ref.spcfc=which(bactListMappedOnDataset[idx.ref] %in% paste(ref_spcfc, '_ref',sep = ""))
    cat("IMPORTAnT CHECK HERE for ref spcfc subgroup \n")
    refString_spcfc = bactListMappedOnDataset[idx.ref][idx.ref.spcfc]#ref_spcfc[match(ref_spcfc,bactListMappedOnDataset[idx.ref])]
    cat(refString_spcfc,"\n")
    
    # DO I NEED THIS ?
    #wstart=wstart
    # wHat=wHat
    #wref=wref
    
    
  }
  }

  ####################################################################################################################################################
  ############# extreme case management of species filtering, no filter at all ################################################################################################ 
  ####################################################################################################################################################
  #  gigantic heatmap !!!
  if(is.null(bactList) &&  is.null(thresh)){ 
    # cat("to be implemented\n")
    if(!is.null(ExtraSpeciesSet)){
      cat("this are extras bacteria: ",ExtraSpeciesSet,"\n")
      
      
      #finalSelection=rownames(inputData.1)
      inputData.1<- inputData.1#[finalSelection,]
      
      # paste(hat_shrd,'_hat',sep="")
      hatString_shrd =  paste(hat_shrd,'_hat',sep="")
      hatString_spcfc = paste(hat_spcfc,'_hat',sep="")
      hatString_xtrs = paste(hat_xtrs,'_hat',sep="") #deconvoluteRes$xtrs
      
      startString_shrd =  paste(start_shrd,'_start',sep="")
      startString_spcfc = paste(start_spcfc,'_start',sep="")
      
      
      refString_shrd = paste(ref_shrd,'_ref',sep="")
      refString_spcfc = paste(ref_spcfc,'_ref',sep="")
      
      # DO I NEED THIS ?
      wstart=wstart
      wHat=wHat
      wref=wref
      
      
    }else if (is.null(ExtraSpeciesSet)) {
      inputData.1<- inputData.1
      #finalSelection=rownames(inputData.1)
      #inputData.1<- inputData.1[finalSelection,]
      
      # paste(hat_shrd,'_hat',sep="")
      hatString_shrd =  paste(hat_shrd,'_hat',sep="")
      hatString_spcfc = paste(hat_spcfc,'_hat',sep="")
      #hatString_xtrs = paste(hat_xtrs,'_hat',sep="") #deconvoluteRes$xtrs
      
      startString_shrd =  paste(start_shrd,'_start',sep="")
      startString_spcfc = paste(start_spcfc,'_start',sep="")
      
      
      refString_shrd = paste(ref_shrd,'_ref',sep="")
      refString_spcfc = paste(ref_spcfc,'_ref',sep="")
      # DO I NEED THIS ?
      wstart=wstart
      wHat=wHat
      wref=wref
      
    }
  }  
############## cosine based dist CLUSTERING ..############

# Function to compute cosine similarity
#cosine_similarity <- function(x) {
#  sim <- tcrossprod(x) / (sqrt(rowSums(x^2) %*% t(rowSums(x^2))))
#  return(sim)
#}

#cosine_similarity <- function(x) {
 # norm <- sqrt(rowSums(x^2))
  #sim <- tcrossprod(x) / (norm %*% t(norm))
  #sim[is.na(sim)] <- 0  # Replace NaN with 0 (no similarity if magnitude is 0)
   
  #return(sim)
#}
# Transpose data to have documents as rows and terms as columns
#data_t <- t(data)

# Compute cosine similarity matrix

#print(cosine_similarity)

  cat("now the size for swmat is:\n")
  cat(dim(inputData.1),"\n")
 #View(inputData.1) 
  datareduced2plot=inputData.1[,cmpdsSetLdgs01]
  cat(dim(datareduced2plot),"\n")
 #View(datareduced2plot)# which()
  before=rownames(datareduced2plot)
  datareduced2plot <- datareduced2plot[apply(datareduced2plot, 1, function(row) !all(row == 0)), ]
  #View(datareduced2plot)
  cat("again:",dim(datareduced2plot),"\n")
  after=rownames(datareduced2plot)
  cat("removing following bacteria because they provide always zero prmt scores for cmpds of choice: ", setdiff(before,after),"\n")
  #datareduced2plot <- datareduced2plot[apply(datareduced2plot, 1, function(row) !all(row == 0)), ]
  #head(datareduced2plot)
  #datareduced2plot[is.infinite(datareduced2plot)] <- max(datareduced2plot[is.finite(datareduced2plot)], na.rm = TRUE)
  
  # Step 1: Compute cosine similarity matrix
  #library(lsa)
  cosine_similarity_mat <- cosine(t(datareduced2plot))
 # View(cosine_similarity_mat)
  #similarity_matrix <- cosine_similarity()
  
  # Step 2: Convert similarity to distance
  # Distance = 1 - similarity
  distance_matrix <- as.dist(1 - cosine_similarity_mat)
 # View(distance_matrix)
  bacteria.clust=hclust(distance_matrix)# dist(datareduced2plot)
 
  cat("clustering from full swmat\n")
  dend = as.dendrogram(bacteria.clust)
  dend = color_branches(dend, k = nClBact)  
  
  cmpds.clust=hclust(dist(t(datareduced2plot)))
  #@nClCPDS=4
  dendcpd = as.dendrogram(cmpds.clust)
  dendcpd = color_branches(dendcpd, k = nClCPDS)
  ######################################################## barplots alias rows annotations ##################################
  #### attempt to tackle the barplot ordering error Tue 12-11-24 using match function
  # values of the start community to be visualized in the rows-barplot
  
  tmpVec2wStartBARPLOT.full=rep(0,len=dim(datareduced2plot)[1]) #length(all.uni)) 
  
  names(tmpVec2wStartBARPLOT.full)<-rownames(datareduced2plot)#
  new.names.wstart<-paste(names(wstart),'_start',sep="")
  tmp.names2startBarplot=paste(names(wstart)[match(names(tmpVec2wStartBARPLOT.full),new.names.wstart)],'_start',sep="")
  tmpVec2wStartBARPLOT.full[tmp.names2startBarplot]<-as.vector(wstart[match(names(tmpVec2wStartBARPLOT.full),new.names.wstart)])
  
  tmpVec2wStartBARPLOT.full=tmpVec2wStartBARPLOT.full[-which(is.na( tmpVec2wStartBARPLOT.full))]
  #tail(tmpVec2wStartBARPLOT.full)
 
  
  # estimated values to be visualized in the rows-barplot
  tmpVec2wHatBARPLOT.full = rep(0,len=dim(datareduced2plot)[1]) #length(all.uni)) #
  names(tmpVec2wHatBARPLOT.full)<-rownames(datareduced2plot)#[as.hclust(dend)[3]$order]
  
  new.names.wHat<-paste(names(wHat),'_hat',sep="")
  tmp.names2hatBarplot=paste(names(wHat)[match(names(tmpVec2wHatBARPLOT.full),new.names.wHat)],'_hat',sep="")
  tmpVec2wHatBARPLOT.full[tmp.names2hatBarplot]<-as.vector(wHat[match(names(tmpVec2wHatBARPLOT.full),new.names.wHat)])
  
  tmpVec2wHatBARPLOT.full=tmpVec2wHatBARPLOT.full[-which(is.na( tmpVec2wHatBARPLOT.full))]
  
  cat(length(tmpVec2wHatBARPLOT.full),"\n")
  
  # values of ref community to be visualized in the rows-barplot
  tmpVec2wRefBARPLOT.full = rep(0,len=dim(datareduced2plot)[1]) # remeber that in this code the ref is the PATIENT
  names(tmpVec2wRefBARPLOT.full)<-rownames(datareduced2plot)#[as.hclust(dend)[3]$order]
  
  new.names.wRef<-paste(names(wref),'_ref',sep="")
  tmp.names2refBarplot=paste(names(wref)[match(names(tmpVec2wRefBARPLOT.full),new.names.wRef)],'_ref',sep="")
  tmpVec2wRefBARPLOT.full[tmp.names2refBarplot]<-as.vector(wref[match(names(tmpVec2wRefBARPLOT.full),new.names.wRef)])
  
  tmpVec2wRefBARPLOT.full=tmpVec2wRefBARPLOT.full[-which(is.na( tmpVec2wRefBARPLOT.full))]
  
  cat("info for barplot wref \n")
  cat(tmpVec2wRefBARPLOT.full,"\n")

  cat("info for barplot wHat \n")
  cat(tmpVec2wHatBARPLOT.full,"\n")
  
  #length(tmpVec2wHatBARPLOT.full)
  row_ha = rowAnnotation(foo = anno_empty(border = TRUE),
                         "wR" = anno_barplot(tmpVec2wRefBARPLOT.full,
                                                  which = "row",
                                                  height = 10, 
                                                  gp=gpar(fill=rep("grey80",len=length(tmpVec2wRefBARPLOT.full)))
                         ),
                         "wH" = anno_barplot( tmpVec2wHatBARPLOT.full, which = "row",
                                                       height = 10,
                                                       gp=gpar(fill=rep("grey40",len=length(tmpVec2wHatBARPLOT.full)))
                         ),"wS" = anno_barplot( tmpVec2wStartBARPLOT.full, which = "row",
                                                       height = 10,
                                                       gp=gpar(fill=rep("grey30",len=length(tmpVec2wStartBARPLOT.full)))
                         )
  )
  ##################### associating Dref values to colors ###################################################################
  # check if compounds names are associated to PRMT scores
  
  log10forPlot<-function(x)
  {
  x[which(abs(x)<1e-4)]<-0
  tmp<-log10(abs(x*10^4))
  tmp[which(tmp=="-Inf")]<-0
  res<-tmp*sign(x)
  #res<-tmp
  return(res)
  }
  
  myDstart<-dstart[cmpdsSetLdgs01]
  myDhat<-dHat[cmpdsSetLdgs01]
  
  myDref<-as.vector(dref)
  names(myDref)<-dimnames(dref)[[1]]
  
  myDref<-myDref[cmpdsSetLdgs01]
#idx= which(dimnames(dref)[[1]] %in% cmpdsSetLdgs01)
#names(myDref)[idx]<-dimnames(dref)[[1]][idx]

  log10_myDstart<-log10forPlot(myDstart)
  log10_myDhat<-log10forPlot(myDhat)
  log10_myDref<-log10forPlot(myDref)

  log10_datareduced2plot<-log10forPlot(datareduced2plot)
  
  col_fun<-define_colFun(x=as.vector(log10_datareduced2plot))
  col_fun_Dboth<-define_colFun(x=c(as.vector(log10_myDstart),as.vector(log10_myDhat),as.vector(log10_myDref)))
  
  ############################## generate COL ANNOTATION (METABOLITES OF THE METABOLIC POTENTIAL OF TWO MICROBIAL CONSORTIA, THE SOLUTION CONSORTIUM AND THE REFERENCE CONSORTIUM )
  column_ha_bottom=columnAnnotation("Dstart"=log10_myDstart,
                                    "Dhat"=log10_myDhat,
                                    "Dref"=log10_myDref,
                                    col = list("Dstart"= col_fun_Dboth,
                                               "Dhat" = col_fun_Dboth,
                                               "Dref" = col_fun_Dboth,
                                               simple_anno_size = unit(0.5, "cm"),
                                               annotation_legend_param = list(legend_direction = "vertical",
                                                                              legend_width = unit(2,   "cm") )
                                    )
  )
  #@ExtraSpeciesSet=NULL
  if (is.null(ExtraSpeciesSet)) {
    
    cat("creating labelcolor vector only case set no extras \n")
    
    labelcolors.row<-rownames(log10_datareduced2plot)
    cat("here we have updated dimension of matrix\n")
    cat(dim(log10_datareduced2plot),"\n")
    cat(labelcolors.row,"\n")
   
    idx.ForHatSHRD=which(rownames(log10_datareduced2plot) %in% hatString_shrd)
    names(labelcolors.row)[idx.ForHatSHRD]<- "darkolivegreen3"
    
    cat(names(labelcolors.row),"\n")
   
    idx.ForHatSPCFC = which(rownames(log10_datareduced2plot) %in% hatString_spcfc)
    
    names(labelcolors.row)[idx.ForHatSPCFC]<- "blue"
    
    cat(names(labelcolors.row),"\n")
    
    idx.ForStartSHRD = which(rownames(log10_datareduced2plot) %in% startString_shrd)
    

    names(labelcolors.row)[idx.ForStartSHRD] <- 'darkgreen'
    #start_intxtrs='salmon',
    cat(names(labelcolors.row),"\n")
    
   
    idx.ForStartSPCFC = which(rownames(log10_datareduced2plot) %in% startString_spcfc)
    names(labelcolors.row)[idx.ForStartSPCFC] <- 'navy'
    cat(names(labelcolors.row),"\n")
    
    idx.ForRefSHRD = which(rownames(log10_datareduced2plot) %in% refString_shrd)
    
    names(labelcolors.row)[idx.ForRefSHRD] <- 'limegreen'
    
    cat(which(rownames(log10_datareduced2plot) %in% refString_shrd),"\n")
    cat(names(labelcolors.row),"\n")
    
    #@ref_spcfc=colnames(inputdata2VisualFxPCAtraj[[heaString]][["ref.spcfc"]])
    names(labelcolors.row)[which(rownames(log10_datareduced2plot) %in% refString_spcfc)] <- 'violet'
    #
    cat("here we aaaaaaaaare\n")
    cat(which(rownames(log10_datareduced2plot) %in% refString_spcfc),"\n")
    cat(names(labelcolors.row),"\n")
    
    labelcolors.row.nullExtraSpeciesSet<-rownames(log10_datareduced2plot)
    names(labelcolors.row.nullExtraSpeciesSet)<-names(labelcolors.row)
    
    cat(length(labelcolors.row.nullExtraSpeciesSet),"\n")
    cat(names(labelcolors.row.nullExtraSpeciesSet),"\n")
    cat("end generating labelcolors\n")
    
    # clustering 
    #datareduced2plot=inputData.1[,cmpdsSetLdgs01]
    #bact_dist_obj<- as.dist((1-cor(t(log10_datareduced2plot)))/2) # pearson based correlation
    #bacteria.clust<- hclust(bact_dist_obj)
    #nClBact=4
    #cat("clustering from full swmat\n")
    #memb <- cutree(bacteria.clust, k = 10)
    #cat(memb,"\n")
    #dend = as.dendrogram(bacteria.clust)
    #dend = color_branches(dend, k = nClBact)  
    
    
    #cmpds_dist_obj<- as.dist((1-cor(log10_datareduced2plot))/2) # pearson based correlation
    #cmpds.clust=hclust(cmpds_dist_obj)
    #nClCPDS=4
    #dendcpd = as.dendrogram(cmpds.clust)
    #dendcpd = color_branches(dendcpd, k = nClCPDS)
    
    
    datareduced3plot<-log10_datareduced2plot
    
   rownames(datareduced3plot)<- paste0(as.vector(newNAMS[stringr::str_split_fixed(rownames(datareduced3plot), "_", 2)[,1]]),"_", stringr::str_split_fixed(rownames(datareduced3plot), "_", 2)[,2])
    #cat("calling hm function for disjoint set\n")
    #cat(rownames( datareduced3plot),"\n")
    #cat(labelcolors.row.nullExtraSpeciesSet,"\n")
    colnames(datareduced3plot)<-  CHEMnamsKEGGCMPD[colnames(datareduced3plot)]
    
   # hm.fullORreduced<-heatmapDisjointBacteriaSet(
    #  datareduced3plot,
     # col_fun=col_fun,
      #dend=dend,
      #dendcpd=dendcpd,
      #labelcolors.row.nullExtraSpeciesSet,
      #row_ha,
      #column_ha_bottom,
      #nClBact=6,
      #nClCPDS=4#,
      #show_rD=TRUE,
      #show_cD=TRUE
    #) 
    
    hmD<-Heatmap(
                   datareduced3plot,
                   name="SWmat values",
                   col=col_fun,
                   #na_col = "black",
                   column_title = paste0(indiID,'_predErr',predErr,sep=""),
                   column_title_gp = gpar(fontsize = 20, fontface = "bold"),
                   cluster_rows=dend,#we use the order provided by hclust
                   row_split = nClBact,
                   show_row_dend=TRUE,
                   row_dend_side = "left",
                   row_dend_width = unit(6, "cm"),
                   
                   row_dend_reorder = F,
                   
                   show_column_dend=TRUE,
                   cluster_columns=dendcpd,
                   column_split = nClCPDS,
                   row_gap = unit(3, "mm"), column_gap = unit(3, "mm"), border = TRUE,
                   column_dend_reorder = FALSE,
                   row_names_gp = gpar( fontfamily="sans",#
                                        fontsize = 9.1,    #
                                        col = as.vector(names(labelcolors.row))#,
                                        #fontface=names(ffaces.row)
                   ),
                   
                   column_names_gp = gpar(#
                     fontsize = 8,
                     col = 'black'
                   ),
                   
                   rect_gp = gpar(col = "black",lw=0.1),
                   na_col = "grey70",
                   
                   
                   show_row_names = TRUE,
                   
                   row_names_side="left",
                   
                   show_heatmap_legend = TRUE ,
                   
                   column_names_rot = 45,
                   
                   left_annotation = row_ha,
                   
                   bottom_annotation  = column_ha_bottom,
                   
                   heatmap_height = unit(33, "cm") ,
                   
                   heatmap_legend_param = list(
                     
                     legend_direction = "vertical",
                     
                     legend_width = unit(6, "cm"))
                   
)
    
    
  } else if(!is.null(ExtraSpeciesSet)){
    cat("creating labelcolor vector case set + extras set \n")
#extras set is a set of bacteria that the user wants to provide to the algorithm as 
#a set disjoint respect start community (small overlap with start community are managed)
    
    labelcolors.row<-rownames(log10_datareduced2plot)
    cat("here we have updated dimension of matrix\n")
    cat(dim(log10_datareduced2plot),"\n")
    cat("here we have rownames of the matrix2hm\n")
    cat(labelcolors.row,"\n")
    #names(labelcolors.row)[which(rownames(datareduced2plot) %in% hat_shrd)]<- "darkolivegreen3"
    cat("here we have hatString_shrd \n")
    cat(hatString_shrd,"\n")
    cat("here we have hatString_xtrs \n")
    cat(hatString_xtrs,"\n")
    
    
    idx.ForHatSHRD=which(rownames(log10_datareduced2plot) %in% hatString_shrd)
    
    names(labelcolors.row)[idx.ForHatSHRD]<- "darkolivegreen3"
    cat("check for shrd HAT\n")
    cat(paste(hat_shrd,'_hat',sep=""),"\n")
    cat(idx.ForHatSHRD,"\n")
    cat(names(labelcolors.row),"\n")
    
    idx.ForHatSPCFC = which(rownames(log10_datareduced2plot) %in% hatString_spcfc)
    
    names(labelcolors.row)[idx.ForHatSPCFC]<- "blue"
    
    
    idx.ForHatXTRS = which(rownames(log10_datareduced2plot) %in% hatString_xtrs)
    
    names(labelcolors.row)[idx.ForHatXTRS]<- "orange"
    
    cat(names(labelcolors.row),"\n")
    
    idx.ForStartSHRD = which(rownames(log10_datareduced2plot) %in% startString_shrd)
    
    
    names(labelcolors.row)[idx.ForStartSHRD] <- 'darkgreen'
    #start_intxtrs='salmon',
    cat(names(labelcolors.row),"\n")
    
    
    idx.ForStartSPCFC = which(rownames(log10_datareduced2plot) %in% startString_spcfc)
    names(labelcolors.row)[idx.ForStartSPCFC] <- 'navy'
    
    #start_xtrs=sub('hat','start',hat_xtrs)
    #idx.ForStartXTRS = which(rownames(log10_datareduced2plot) %in% paste(start_xtrs,'_start',sep = ""))
    #names(labelcolors.row)[idx.ForStartXTRS] <- 'grey40'
    
    cat(names(labelcolors.row),"\n")
    idx.ForRefSHRD=which(rownames(log10_datareduced2plot) %in% refString_shrd)
    names(labelcolors.row)[idx.ForRefSHRD] <- 'limegreen'
    
    cat("here we aaaaaaaaare shrd ref\n")
    cat(paste(ref_shrd,'_ref',sep = ""),"\n")
    cat(idx.ForRefSHRD,"\n")
    cat(names(labelcolors.row),"\n")
    
    #@ref_spcfc=colnames(inputdata2VisualFxPCAtraj[[heaString]][["ref.spcfc"]])
   
    idx.ForRefSPCFC=which(rownames(log10_datareduced2plot) %in% refString_spcfc)
    names(labelcolors.row)[idx.ForRefSPCFC] <- 'violet'
    #
   
    cat("here we have extraspecies and this is ref spcf \n")
    cat(paste(ref_spcfc,'_ref',sep = ""),"\n")
    cat(idx.ForRefSPCFC,"\n")
    cat(names(labelcolors.row),"\n")
    
    
    labelcolors.row.ExtraSpeciesSet<-rownames(log10_datareduced2plot)
    names(labelcolors.row.ExtraSpeciesSet)<-names(labelcolors.row)
    
    cat(length(labelcolors.row.ExtraSpeciesSet),"\n")
    cat(which(is.na(labelcolors.row.ExtraSpeciesSet)),"\n")
    cat(names(labelcolors.row.ExtraSpeciesSet),"\n")
    cat(labelcolors.row.ExtraSpeciesSet[which(is.na(labelcolors.row.ExtraSpeciesSet))],"\n")
    cat("end generating labelcolors\n")
    
    # clustering 
    #datareduced2plot=inputData.1[,cmpdsSetLdgs01]
    #bact_dist_obj<- as.dist((1-cor(t(log10_datareduced2plot)))/2) # pearson based correlation
    #bacteria.clust<- hclust(bact_dist_obj)
    #nClBact=4
    #cat("clustering from full swmat\n")
    #memb <- cutree(bacteria.clust, k = 10)
    #cat(memb,"\n")
    #dend = as.dendrogram(bacteria.clust)
    #dend = color_branches(dend, k = nClBact)  
    
    
    #cmpds_dist_obj<- as.dist((1-cor(log10_datareduced2plot))/2) # pearson based correlation
    #cmpds.clust=hclust(cmpds_dist_obj)
    #nClCPDS=4
    #dendcpd = as.dendrogram(cmpds.clust)
    #dendcpd = color_branches(dendcpd, k = nClCPDS)
    
    datareduced3plot<-log10_datareduced2plot
    
    rownames(datareduced3plot)<- paste0(as.vector(newNAMS[stringr::str_split_fixed(rownames(datareduced3plot), "_", 2)[,1]]),"_", stringr::str_split_fixed(rownames(datareduced3plot), "_", 2)[,2])
    #cat("calling hm function for disjoint set\n")
    #cat(rownames( datareduced3plot),"\n")
    #cat(labelcolors.row.nullExtraSpeciesSet,"\n")
    newBothLabelsChemicals=paste(colnames(datareduced3plot),CHEMnamsKEGGCMPD[colnames(datareduced3plot)],sep = '_')
    colnames(datareduced3plot)<-newBothLabelsChemicals  
    
    # hm.fullORreduced<-heatmapDisjointBacteriaSet(
    #  datareduced3plot,
    # col_fun=col_fun,
    #dend=dend,
    #dendcpd=dendcpd,
    #labelcolors.row.nullExtraSpeciesSet,
    #row_ha,
    #column_ha_bottom,
    #nClBact=6,
    #nClCPDS=4#,
    #show_rD=TRUE,
    #show_cD=TRUE
    #) 
    
    hmD<-Heatmap(
      datareduced3plot,
      name="SWmat values",
      col=col_fun,
      #na_col = "black",
      column_title = paste0(indiID,'_predErr',predErr,sep=""),
      column_title_gp = gpar(fontsize = 20, fontface = "bold"),
      cluster_rows=dend,#we use the order provided by hclust
      row_split = nClBact,
      show_row_dend=TRUE,
      row_dend_side = "left",
      row_dend_width = unit(6, "cm"),
      
      row_dend_reorder = F,
      
      show_column_dend=TRUE,
      cluster_columns=dendcpd,
      column_split = nClCPDS,
      row_gap = unit(3, "mm"), column_gap = unit(3, "mm"), border = TRUE,
      column_dend_reorder = FALSE,
      row_names_gp = gpar( fontfamily="sans",#
                           fontsize = 9.5,    #
                           col =as.vector(names(labelcolors.row))#labelcolors.row#,
                           #fontface=names(ffaces.row)
      ),
      
      column_names_gp = gpar(#
        fontsize = 8,
        col = 'black'
      ),
      
      rect_gp = gpar(col = "black",lw=0.1),
      na_col = "grey70",
      
      
      show_row_names = TRUE,
      
      row_names_side="left",
      
      show_heatmap_legend = TRUE ,
      
      column_names_rot = 45,
      
      left_annotation = row_ha,
      
      bottom_annotation  = column_ha_bottom,
      
      heatmap_height = unit(33, "cm") ,
      
      heatmap_legend_param = list(
        
        legend_direction = "vertical",
        
        legend_width = unit(6, "cm"))
      
    )
  }
  
  
#fileName=paste('/home/maria/deconvolve_github_persicomaria/FULL/codechuncks/',heaString,'lasagnaplotBactListNullThresh2.5.pdf',sep="")
  
#pdf(fileName, width =22, height=26)
  
# plot(hmD)
#dev.off()
######################## LASAGNA PLOT AIMED AT EXPLORING THE GOODNESS OF ALGORITHMIC SOLUTION FOR DISJOINT SETS OF BACTERIA, ONE SET BEING SUBSET OF REFERENCE COMMUNITY, THE OTHER BEING THE ALGORITHMIC SOLUTION OF DECONVOLVE PROCEDURE; THE CODE IN THIS R SCRIPT GENERATE A COMPLEX HEATMAP WITH CENTRAL HEATMAP, LATERAL BARPLOTS AND BOTTOM BARPLOTS; AT THE BOTTOM OF THE HEATMAP THERE ARE TWO BARPLOTS SHOWING ESTIMATED METABOLOME DERIVED FROM ALGORITHMIC SELECTION OF DIGITAL BACTERIA IN PROVIDED DICTIONARY BACTERIA SELECTION CAN BE INSPECT TOGETHER WITH BACTERIA BELONGING TO SET OF REFERENCE MICROBIAL COMMUNITY SO THAT THE USER CAN COMPARE HOW CLOSE OR FAR IS THE OUTPUTTED COMMUNITY RESPECT THE REFERENCE; IN THIS VISUALIZATION OUTPUTTE BACTERIA SET IS A disjoint BACTERIA SET RESPECT MICROBIAL SET CONSTITUTING THE REFERENCE COMMUNITY; THE VALUES OF THE HEATMAP ARE DERIVED FROM PRMT METABOLITE SCORES  MULTIPLIED BY PROCEDURE OUTPUTTED weights; PRMT SCORES ARE AN ENCODING USED TO DERIVE DIGITAL MICROBES AS DICTIONARY OF SINGLE MICROBE METABOLIC POTENTIAL COLLECTION

############################## ROW LABELS COLOR AND FONT#####################################################

  out.list<-hmD#hm.fullORreduced
  
  
  return(out.list)
  
}


#draw(hm.disj)
#hm.dsj2rda<- grid.grabExpr(draw(hm.disj,
 #                              heatmap_legend_side="bottom",
  #                             annotation_legend_side="bottom",
   #                            legend_grouping = "original")
    #                      )

# I have as output of proc_res this slot
# proc_res$cat.matrix.list
generate_hash<-function(procres_catMatrix.listOfIndi, MetabSelection){
library(stringr)
library(xtable)
library(hash)
  myRes<-list()
  list2xtable<-list()
  #@@
 #procres_catMatrix.listOfIndi<- proc_res
 #MetabSelection<-metabMappedInModX
    
  hAll<-hash()
  hNegmoreNeg<-hash()
  hNeglessNeg<-hash()
  h0Neg<-hash()
  hNeg0<-hash()
  hPosNeg<-hash()
  hPos0<-hash()
  h0Pos<-hash()
  hNegPos<-hash()
  hPoslessPos<-hash()
  hPosmorePos<-hash()
  hUnknown<-hash()
  hNoChange<-hash()
  hAll<-hash()
  
  listOfH<-list()
  listOfH[["hNegmoreNeg"]]<-list()
  listOfH[["hNeglessNeg"]]<-list()
  listOfH[["h0Neg"]]<-list()   
  listOfH[["hNeg0"]]<-list()
  listOfH[["hPosNeg"]]<-list() 
  listOfH[["hPos0"]]<-list() 
  
  listOfH[["h0Pos"]]<-list() #
  listOfH[["hNegPos"]]<-list() #
  
  listOfH[["hPoslessPos"]]<-list() 
  listOfH[["hPosmorePos"]]<-list() #
  
  listOfH[["hUnknown"]]<-list() 
  listOfH[["hNoChange"]]<-list() #"No change"
  
 
  #@MetabSelection<-c("C00463","C00445","C00439")
  
 for(i in 1:length(procres_catMatrix.listOfIndi)){
    #@@@
    heaString<-names(procres_catMatrix.listOfIndi)[i]#paste('hea',i,sep = "")
    procres_catMatrix.listOfIndi<-list()
    procres_catMatrix.listOfIndi[[heaString]]<-list()
    heaString<-"hea32"
    procres_catMatrix.listOfIndi[[heaString]]<-procres_dcvt[[heaString]]
procres_catMatrix<-procres_catMatrix.listOfIndi[[heaString]]$wSmatDiffCateg

wHat.tmp<-procres_catMatrix.listOfIndi[[heaString]]$wHat  
wStart.tmp<-procres_catMatrix.listOfIndi[[heaString]]$wStart
wShift.tmp<-wHat.tmp-wStart.tmp

#wStart.tmp[which(is.na(wStart.tmp))]

  #1 "navyblue",
  mat.neg.moreneg<-which(procres_catMatrix == "NegmoreNeg", arr.ind = TRUE)
  # col.idx.neg.moreneg<-unique(mat.neg.moreneg[,"col"])
  
  #procres_catMatrix[20:27,1:6]
  
  #mat.neg.moreneg
  #row col
  #C00263   26   6
  #C00029   53   6
  
  #2 "royalblue2"
  mat.neg.lessneg<-which(procres_catMatrix == "NeglessNeg", arr.ind = TRUE)
  # col.idx.neg.lessneg<-unique(mat.neg.lessneg[,"col"])
  
  #3  "turquoise"
  mat.0neg<-which(procres_catMatrix == "0Neg", arr.ind = TRUE)
  # col.idx.0neg<-unique(mat.0neg[,"col"])
  #4 "light blue"
  mat.neg0<-which(procres_catMatrix == "Neg0", arr.ind = TRUE)
  # col.idx.neg0<-unique(mat.neg0[,"col"])
  #5 "light grey"
  mat.pos.neg<-which(procres_catMatrix == "PosNeg", arr.ind = TRUE)
  # col.idx.pos.neg<-unique(mat.pos.neg[,"col"])
  #6 "light yellow"
  mat.pos0<-which(procres_catMatrix == "Pos0", arr.ind = TRUE)
  # col.idx.pos0<-unique(mat.pos0[,"col"])
  #7 "pink"
  mat.0pos<-which(procres_catMatrix == "0Pos", arr.ind = TRUE)
  # col.idx.0pos<-unique(mat.0pos[,"col"])
  
  #8 "dark grey"
  mat.neg.pos<-which(procres_catMatrix == "NegPos", arr.ind = TRUE)
  # col.idx.neg.pos<-unique(mat.neg.pos[,"col"])
  
  #9 "tomato2"
  mat.pos.lesspos<-which(procres_catMatrix == "PoslessPos", arr.ind = TRUE)
  # col.idx.pos.lesspos<-unique(mat.pos.lesspos[,"col"])
  #10 "darkred"
  mat.pos.morepos<-which(procres_catMatrix == "PosmorePos", arr.ind = TRUE)
  # col.idx.pos.morepos<-unique(mat.pos.morepos[,"col"])
  #11 green till we debug then "white"
  mat.unknown<-which(procres_catMatrix == "Unknown", arr.ind = TRUE)
  # col.idx.unknown<-unique(mat.unknown[,"col"])
  #12 "white"
  mat.nochange<-which(procres_catMatrix == "No change", arr.ind = TRUE)
  # col.idx.nochange<-unique(mat.nochange[,"col"])
  #mat.all<-which(procres_catMatrix , arr.ind = TRUE)
  
  mat.all<-which(procres_catMatrix != 0, arr.ind = TRUE)
  #dim(mat.all)
  #[1] 343488      2
  
  #for( key in procres_dcvt[[heaString]]$final_variables_cmpds){
  keys_to_remove_NegmoreNeg<-c()
  keys_to_remove_NeglessNeg<-c()
  keys_to_remove_0Neg<-c()
  keys_to_remove_Neg0<-c()
  keys_to_remove_PosNeg<-c()
  keys_to_remove_Pos0<-c()
  keys_to_remove_0Pos<-c()
  keys_to_remove_NegPos<-c()
  keys_to_remove_PoslessPos<-c()
  keys_to_remove_PosmorePos<-c()
  keys_to_remove_Unknown<-c()
  keys_to_remove_NoChange<-c()
  keys_to_remove_All<-c()
  
  for( key in MetabSelection){ 
    #listOfH<-list()
  #@@@  
    key="C00463"
    complex_key=paste(key, heaString,sep='_')
    
    cat("fill hNegmoreNeg \n")
    hNegmoreNeg[[complex_key]]<- colnames(procres_catMatrix)[mat.neg.moreneg[rownames(mat.neg.moreneg)%in%key,"col"]] #1
    mybactSel<-as.vector(hNegmoreNeg[[complex_key]])
    
    if(length(mybactSel)>0){UpOrDownInfo=sign(wShift.tmp)[mybactSel]
    hNegmoreNeg[[complex_key]]<-paste0(as.vector(hNegmoreNeg[[complex_key]]),'_',as.vector(UpOrDownInfo))}
    
    
    if (  length(hNegmoreNeg[[complex_key]]) == 0) {
      keys_to_remove_NegmoreNeg <- c(keys_to_remove_NegmoreNeg, complex_key)
    }
    
    cat("fill hNeglessNeg \n")
    hNeglessNeg[[complex_key]]<- colnames(procres_catMatrix)[mat.neg.lessneg[rownames(mat.neg.lessneg)%in%key,"col"]] #2 
    mybactSel<-as.vector(hNeglessNeg[[complex_key]])
    
    if(length(mybactSel)>0){UpOrDownInfo=sign(wShift.tmp)[mybactSel]
    hNeglessNeg[[complex_key]]<-paste0(as.vector(hNeglessNeg[[complex_key]]),'_',as.vector(UpOrDownInfo))}
    
    if (  length(hNeglessNeg[[complex_key]]) == 0) {
      keys_to_remove_NeglessNeg <- c(keys_to_remove_NeglessNeg, complex_key)
    }
    cat("fill h0Neg \n")
   
    h0Neg[[complex_key]]<- colnames(procres_catMatrix)[mat.0neg[rownames(mat.0neg)%in%key,"col"]] #3
    mybactSel<-as.vector(h0Neg[[complex_key]])
    
    if(length(mybactSel)>0){UpOrDownInfo=sign(wShift.tmp)[mybactSel]
    h0Neg[[complex_key]]<-paste0(as.vector(h0Neg[[complex_key]]),'_',as.vector(UpOrDownInfo))}
    
    if (  length(h0Neg[[complex_key]]) == 0) {
      keys_to_remove_0Neg <- c(keys_to_remove_0Neg, complex_key)
    }
    
    cat("fill hNeg0 \n")
    hNeg0[[complex_key]]<- colnames(procres_catMatrix)[mat.neg0[rownames(mat.neg0)%in%key,"col"]] # 4
    mybactSel<-as.vector(hNeg0[[complex_key]])
    
    if(length(mybactSel)>0){UpOrDownInfo=sign(wShift.tmp)[mybactSel]
    hNeg0[[complex_key]]<-paste0(as.vector(hNeg0[[complex_key]]),'_',as.vector(UpOrDownInfo))}
    
    if (  length(hNeg0[[complex_key]]) == 0) {
      keys_to_remove_Neg0 <- c(keys_to_remove_Neg0, complex_key)
    }
    
    cat("fill hPosNeg \n")
    hPosNeg[[complex_key]]<- colnames(procres_catMatrix)[mat.pos.neg[rownames(mat.pos.neg)%in%key,"col"]] # 5
    mybactSel<-as.vector(hPosNeg[[complex_key]])
    
    if(length(mybactSel)>0){UpOrDownInfo=sign(wShift.tmp)[mybactSel]
    hPosNeg[[complex_key]]<-paste0(as.vector(hPosNeg[[complex_key]]),'_',as.vector(UpOrDownInfo))}
    
    if (  length(hPosNeg[[complex_key]]) == 0) {
      keys_to_remove_PosNeg <- c(keys_to_remove_PosNeg, complex_key)
    }
    
    cat("fill hPos0 \n")
    hPos0[[complex_key]]<- colnames(procres_catMatrix)[mat.pos0[rownames(mat.pos0)%in%key,"col"]]# 6
    mybactSel<-as.vector(hPos0[[complex_key]])
    
    if(length(mybactSel)>0){UpOrDownInfo=sign(wShift.tmp)[mybactSel]
    hPos0[[complex_key]]<-paste0(as.vector(hPos0[[complex_key]]),'_',as.vector(UpOrDownInfo))}
    
    if (  length(hPos0[[complex_key]]) == 0) {
      keys_to_remove_Pos0 <- c(keys_to_remove_Pos0, complex_key)
    }
    
    #@
    cat("fill h0Pos \n")
    h0Pos[[complex_key]] <- colnames(procres_catMatrix)[mat.0pos[rownames(mat.0pos)%in%key,"col"]] # 7
    mybactSel<-as.vector(h0Pos[[complex_key]])
    
    if(length(mybactSel)>0){UpOrDownInfo=sign(wShift.tmp)[mybactSel]
    h0Pos[[complex_key]]<-paste0(as.vector(h0Pos[[complex_key]]),'_',as.vector(UpOrDownInfo))}
    
    if (  length(h0Pos[[complex_key]]) == 0) {
      keys_to_remove_0Pos <- c(keys_to_remove_0Pos, complex_key)
    }
    
    cat("fill hNegPos \n")
    hNegPos[[complex_key]] <- colnames(procres_catMatrix)[mat.neg.pos[rownames(mat.neg.pos)%in%key,"col"]]# 8
    mybactSel<-as.vector(hNegPos[[complex_key]])
    
    if(length(mybactSel)>0){UpOrDownInfo=sign(wShift.tmp)[mybactSel]
    hNegPos[[complex_key]]<-paste0(as.vector(hNegPos[[complex_key]]),'_',as.vector(UpOrDownInfo))}
    
    if (  length(hNegPos[[complex_key]]) == 0) {
      keys_to_remove_NegPos <- c(keys_to_remove_NegPos, complex_key)
    }
    
    cat("fill hPoslessPos \n")
    hPoslessPos[[complex_key]]<- colnames(procres_catMatrix)[mat.pos.lesspos[rownames(mat.pos.lesspos)%in%key,"col"]]# 9
    mybactSel<-as.vector(hPoslessPos[[complex_key]])
    
    if(length(mybactSel)>0){UpOrDownInfo=sign(wShift.tmp)[mybactSel]
    hPoslessPos[[complex_key]]<-paste0(as.vector(hPoslessPos[[complex_key]]),'_',as.vector(UpOrDownInfo))}
    
    if (  length(hPoslessPos[[complex_key]]) == 0) {
      keys_to_remove_PoslessPos <- c(keys_to_remove_PoslessPos, complex_key)
    }
    cat("fill hPosmorePos \n")
    hPosmorePos[[complex_key]]<- colnames(procres_catMatrix)[mat.pos.morepos[rownames(mat.pos.morepos)%in%key,"col"]]# 10
    mybactSel<-as.vector(hPosmorePos[[complex_key]])
    
    if(length(mybactSel)>0){UpOrDownInfo=sign(wShift.tmp)[mybactSel]
    hPosmorePos[[complex_key]]<-paste0(as.vector(hPosmorePos[[complex_key]]),'_',as.vector(UpOrDownInfo))}
    
    if (  length(hPosmorePos[[complex_key]]) == 0) {
      keys_to_remove_PosmorePos <- c(keys_to_remove_PosmorePos, complex_key)
    }
    
    cat("fill hUnknown \n")
    hUnknown[[complex_key]]<- colnames(procres_catMatrix)[mat.unknown[rownames(mat.unknown)%in%key,"col"]]# 11
    mybactSel<-as.vector(hUnknown[[complex_key]])
    
    if(length(mybactSel)>0){UpOrDownInfo=sign(wShift.tmp)[mybactSel]
    hUnknown[[complex_key]]<-paste0(as.vector(hUnknown[[complex_key]]),'_',as.vector(UpOrDownInfo))}
    
    if (  length(hUnknown[[complex_key]]) == 0) {
      keys_to_remove_Unknown <- c(keys_to_remove_Unknown, complex_key)
    }
    
    cat("fill hNoChange \n")
    hNoChange[[complex_key]]<- colnames(procres_catMatrix)[mat.nochange[rownames(mat.nochange)%in%key,"col"]]# No change 12 
    mybactSel<-as.vector(hNoChange[[complex_key]])
    
    if(length(mybactSel)>0){UpOrDownInfo=sign(wShift.tmp)[mybactSel]
    hNoChange[[complex_key]]<-paste0(as.vector(hNoChange[[complex_key]]),'_',UpOrDownInfo)}
    
    
    if (  length(hNoChange[[complex_key]]) == 0) {
      keys_to_remove_NoChange <- c(keys_to_remove_NoChange, complex_key)
    }
    
    #colnames(procres_catMatrix)[mat.all[rownames(mat.all)%in%key,"col"]]
    cat("fill hAll \n")
    hAll[[complex_key]]<- colnames(procres_catMatrix)# union of all previous transition categories 
    mybactSel<-as.vector(hAll[[complex_key]])
    
    if(length(mybactSel)>0){UpOrDownInfo=sign(wShift.tmp)[mybactSel]
    hAll[[complex_key]]<-paste0(as.vector(hAll[[complex_key]]),'_',as.vector(UpOrDownInfo))}
    if (  length(hAll[[complex_key]]) == 0) {
      keys_to_remove_All <- c(keys_to_remove_All, complex_key)
    }  
    
  } # end for loop on key-> metab in $final_variables_cmpds
  
  cat("Remove entries where value is empty\n")
  cat("Adding UpOrDownInfo as component of hash values\n")
  ####################################################### 1
  cat("updating hNegmoreNeg\n")
  cat("before\n")
  cat(length(keys(hNegmoreNeg)),"\n") 
  if(is.null(keys_to_remove_NegmoreNeg)){
    #mybactSel<-as.vector(values(hNegmoreNeg))
    
    #if(length(mybactSel)>0){UpOrDownInfo=sign(wShift.tmp)[mybactSel]
    #values(hNegmoreNeg)<-paste0(as.vector(values(hNegmoreNeg)),'_',as.vector(UpOrDownInfo))}
    
    listOfH[["hNegmoreNeg"]]<-hNegmoreNeg}else{
  del(keys_to_remove_NegmoreNeg, hNegmoreNeg)
  cat("after\n")
  cat(length(keys(hNegmoreNeg)),"\n") 
  
  
  listOfH[["hNegmoreNeg"]]<-hNegmoreNeg
  
  }
  
#}
  
  cat("updating hNeglessNeg\n")####################################################### 2
  cat(length(keys(hNeglessNeg)),"\n") 
  if(is.null(keys_to_remove_NeglessNeg)){
  #mybactSel<-as.vector(values(hNeglessNeg))
  
  #if(length(mybactSel)>0){UpOrDownInfo=sign(wShift.tmp)[mybactSel]
  #values(hNeglessNeg)<-paste0(as.vector(values(hNeglessNeg)),'_',as.vector(UpOrDownInfo))}
  listOfH[["hNeglessNeg"]]<-hNeglessNeg
  }else{
  del(keys_to_remove_NeglessNeg, hNeglessNeg)
    cat("after\n")
    cat(length(keys(hNeglessNeg)),"\n") 
   
  listOfH[["hNeglessNeg"]]<-hNeglessNeg
  
  }
  
  cat("updating h0Neg\n")####################################################### 3
  cat(length(keys(h0Neg)),"\n") 
  if(is.null(keys_to_remove_0Neg)){
    
    #mybactSel<-as.vector(values(h0Neg))
    
    #if(length(mybactSel)>0){UpOrDownInfo=sign(wShift.tmp)[mybactSel]
    #values(h0Neg)<-paste0(as.vector(values(h0Neg)),'_',as.vector(UpOrDownInfo))}
    
    listOfH[["h0Neg"]]<-h0Neg
 
  }else{
  del(keys_to_remove_0Neg, h0Neg)
    cat("after\n")
    cat(length(keys(h0Neg)),"\n")
    
    
  listOfH[["h0Neg"]]<-h0Neg
  }
  
  cat("updating hNeg0\n")####################################################### 4
  cat(length(keys(hNeg0)),"\n") 
  if(is.null(keys_to_remove_Neg0)){
    #mybactSel<-as.vector(values(hNeg0))
    
    #if(length(mybactSel)>0){UpOrDownInfo=sign(wShift.tmp)[mybactSel]
    #values(hNeg0)<-paste0(as.vector(values(hNeg0)),'_',as.vector(UpOrDownInfo))}
    
    listOfH[["hNeg0"]]<-hNeg0
  
  
  }else{
  del(keys_to_remove_Neg0, hNeg0)
    cat("after\n")
    cat(length(keys(hNeg0)),"\n") 
    
   
    
  listOfH[["hNeg0"]]<-hNeg0
  }
  
  cat("updating hPosNeg\n")####################################################### 5
  cat(length(keys(hPosNeg)),"\n") 
  if(is.null(keys_to_remove_PosNeg)){
    #mybactSel<-as.vector(values(hPosNeg))
    
    #if(length(mybactSel)>0){UpOrDownInfo=sign(wShift.tmp)[mybactSel]
    #values(hPosNeg)<-paste0(as.vector(values(hPosNeg)),'_',as.vector(UpOrDownInfo))}
    
    listOfH[["hPosNeg"]]<-hPosNeg
  }else{
  del(keys_to_remove_PosNeg, hPosNeg)
    cat("after\n")
    cat(length(keys(hPosNeg)),"\n")
  #[names(hPosNeg) %in% keys_to_remove] <- NULL
    
    
  listOfH[["hPosNeg"]]<-hPosNeg
  
  }
  
  cat("updating hPos0\n")####################################################### 6
  cat(length(keys(hPos0)),"\n") 
  if(is.null(keys_to_remove_Pos0)){
    
   # mybactSel<-as.vector(values(hPos0))
    
  #  if(length(mybactSel)>0){UpOrDownInfo=sign(wShift.tmp)[mybactSel]
  #  values(hPos0)<-paste0(as.vector(values(hPos0)),'_',as.vector(UpOrDownInfo))}
    
    listOfH[["hPos0"]]<-hPos0
  
 }else{
  del(keys_to_remove_Pos0, hPos0)
   cat("after\n")
    cat(length(keys(hPos0)),"\n") 
   
  listOfH[["hPos0"]]<-hPos0
  }
  
  cat("updating h0Pos\nbefore is ")####################################################### 7
  cat(length(keys(h0Pos)),"\n") 
  if(is.null(keys_to_remove_0Pos)){
    #mybactSel<-as.vector(values(h0Pos))
    
    #if(length(mybactSel)>0){UpOrDownInfo=sign(wShift.tmp)[mybactSel]
    #values(h0Pos)<-paste0(as.vector(values(h0Pos)),'_',as.vector(UpOrDownInfo))}
    
    listOfH[["h0Pos"]]<-h0Pos
 
  }else{
  del(keys_to_remove_0Pos, h0Pos)
    cat("after\n")
    cat(length(keys(h0Pos)),"\n") 
   
  listOfH[["h0Pos"]]<-h0Pos
  
  }
  
  #cat("after\n")
  #cat(length(keys(h0Pos)),"\n") 
  
  cat("updating hNegPos\n")####################################################### 8
  cat(length(keys(hNegPos)),"\n") 
  if(is.null(keys_to_remove_NegPos)){
    #mybactSel<-as.vector(values(hNegPos))
    
    #if(length(mybactSel)>0){UpOrDownInfo=sign(wShift.tmp)[mybactSel]
    #values(hNegPos)<-paste0(as.vector(values(hNegPos)),'_',as.vector(UpOrDownInfo))}
    
    listOfH[["hNegPos"]]<-hNegPos}else{
  del(keys_to_remove_NegPos, hNegPos)
    cat(length(keys(hNegPos)),"\n")
    
    
  listOfH[["hNegPos"]]<-hNegPos
  }
  
  cat("updating hPoslessPos\n")####################################################### 9
  cat(length(keys(hPoslessPos)),"\n") 
  if(is.null(keys_to_remove_PoslessPos)){
    #mybactSel<-as.vector(values(hPoslessPos))
    
    #if(length(mybactSel)>0){UpOrDownInfo=sign(wShift.tmp)[mybactSel]
    #values(hPoslessPos)<-paste0(as.vector(values(hPoslessPos)),'_',as.vector(UpOrDownInfo))}
    
    listOfH[["hPoslessPos"]]<-hPoslessPos}else{
    del(keys_to_remove_PoslessPos, hPoslessPos)
    cat(length(keys(hPoslessPos)),"\n") 
   
    listOfH[["hPoslessPos"]]<-hPoslessPos  
  }
  
  
  cat("updating hPosmorePos\n")####################################################### 10
  cat(length(keys(hPosmorePos)),"\n") 
  if(is.null(keys_to_remove_PosmorePos)){
    #mybactSel<-as.vector(values(hPosmorePos))
    
    #if(length(mybactSel)>0){UpOrDownInfo=sign(wShift.tmp)[mybactSel]
    #values(hPosmorePos)<-paste0(as.vector(values(hPosmorePos)),'_',as.vector(UpOrDownInfo))}
    
    listOfH[["hPosmorePos"]]<-hPosmorePos}else{
  del(keys_to_remove_PosmorePos, hPosmorePos)
    cat(length(keys(hPosmorePos)),"\n") 
    
  listOfH[["hPosmorePos"]]<-hPosmorePos
  }
  
  cat("updating hUnknown\n")####################################################### 11
  cat(length(keys(hUnknown)),"\n") 
  if(is.null(keys_to_remove_Unknown)){
    
    #mybactSel<-as.vector(values(hUnknown))
    
    #if(length(mybactSel)>0){UpOrDownInfo=sign(wShift.tmp)[mybactSel]
    #values(hUnknown)<-paste0(as.vector(values(hUnknown)),'_',as.vector(UpOrDownInfo))}
    
    listOfH[["hUnknown"]]<-hUnknown}else{
  del(keys_to_remove_Unknown, hUnknown)
    cat(length(keys(hUnknown)),"\n") 
    
  listOfH[["hUnknown"]]<-hUnknown
  }
  
  cat("updating hNoChange\n")####################################################### 12
  cat(length(keys(hNoChange)),"\n") 
  if(is.null(keys_to_remove_NoChange)){
    #mybactSel<-as.vector(values(hNoChange))
    
    #if(length(mybactSel)>0){UpOrDownInfo=sign(wShift.tmp)[mybactSel]
    #values(hNoChange)<-paste0(as.vector(values(hNoChange)),'_',as.vector(UpOrDownInfo))}
    
    listOfH[["hNoChange"]]<-hNoChange}else{
  del(keys_to_remove_NoChange, hNoChange)
    cat(length(keys(hNoChange)),"\n") 
    
  listOfH[["hNoChange"]]<-hNoChange
  }
  
  cat("updating hAll\n")####################################################### 13
  cat(length(keys(hAll)),"\n") 
  if(is.null(keys_to_remove_All)){
    #mybactSel<-as.vector(values(hAll))
    
    #if(length(mybactSel)>0){UpOrDownInfo=sign(wShift.tmp)[mybactSel]
    #values(hAll)<-paste0(as.vector(values(hAll)),'_',as.vector(UpOrDownInfo))}
    
    listOfH[["hAll"]]<-hAll}else{
  del(keys_to_remove_All, hAll)
    cat(length(keys(hAll)),"\n")
    
  listOfH[["hAll"]]<-hAll
  }
  
}# end of loop for individuals
  
 source("./src/hash_to_latex_table.R") 
  
  #@@
  #list2xtable<-list()
  for(ele in names(listOfH)){
    cat("start deriving raw data for transition category:",ele,"\n")
    list2xtable[[ele]]<-list()
    #df.tmp <- hash_to_latex_table(listOfH[[ele]], return_xtable = FALSE)
    #head(df)
    #@@
    df.tmp <- hash_to_latex_table(listOfH[[ele]], return_xtable = FALSE)
    
    
    list2xtable[[ele]]<-df.tmp 
    cat("end deriving raw data for transition category:",ele,"\n")
  }
  
  
  # To get a data.frame instead
  #df1 <- hash_to_latex_table(listOfH[["hNegmoreNeg"]], return_xtable = FALSE)
  #head(df)
  #list2xtable[["hNegmoreNeg"]]<-df1
  
  # To get a data.frame instead
  #df2 <- hash_to_latex_table(listOfH[["hNeglessNeg"]], return_xtable = FALSE)
  #head(df)
  #list2xtable[["hNeglessNeg"]]<-df2
  
  #df2 <- hash_to_latex_table(listOfH[["hPoslessPos"]], return_xtable = FALSE)
  #head(df)
  #list2xtable[["hPoslessPos"]]<-df2
  
  myRes[["listOfH"]]<-list()
  myRes[["list2xtable"]]<-list()
  
  myRes[["listOfH"]]<-listOfH
  myRes[["list2xtable"]]<-list2xtable
  
  return(myRes)
  #keys(listOfH[["h0Pos"]])
}


#values(h0Neg)

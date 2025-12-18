# I have as output of proc_res this slot
# proc_res$cat.matrix.list
generate_hash<-function(procres_catMatrix.listAllIndi, L, MetabSelection){
 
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
  
  for(i in 1:L){
    heaString<-paste('hea',i,sep = "")
  
procres_catMatrix<-procres_catMatrix.listAllIndi[[heaString]]
  

  #1 "navyblue",
  mat.neg.moreneg<-which(procres_catMatrix == "NegmoreNeg", arr.ind = TRUE)
  # col.idx.neg.moreneg<-unique(mat.neg.moreneg[,"col"])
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
  
  #for( key in procres_dcvt[[heaString]]$final_variables_cmpds){
  for( key in MetabSelection){ 
    #listOfH<-list()
    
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
    
    complex_key=paste(key, heaString,sep='_')
    
    #hNegmoreNeg<-hash()
    hNegmoreNeg[[complex_key]]<- colnames(procres_catMatrix)[mat.neg.moreneg[rownames(mat.neg.moreneg)%in%key,"col"]] #1
    listOfH[["hNegmoreNeg"]]<-hNegmoreNeg[[complex_key]]
    
    #hNeglessNeg<-hash()
    hNeglessNeg[[complex_key]]<- colnames(procres_catMatrix)[mat.neg.lessneg[rownames(mat.neg.lessneg)%in%key,"col"]] #2 
    listOfH[["hNeglessNeg"]]<-hNeglessNeg[[complex_key]]
    
    #h0Neg<-hash()
    h0Neg[[complex_key]]<- colnames(procres_catMatrix)[mat.0neg[rownames(mat.0neg)%in%key,"col"]] #3
    listOfH[["h0Neg"]]<-h0Neg[[complex_key]]
    
    #hNeg0<-hash()
    hNeg0[[complex_key]]<- colnames(procres_catMatrix)[mat.neg0[rownames(mat.neg0)%in%key,"col"]] # 4
    listOfH[["hNeg0"]]<-hNeg0[[complex_key]]
    
    #hPosNeg<-hash()
    hPosNeg[[complex_key]]<- colnames(procres_catMatrix)[mat.pos.neg[rownames(mat.pos.neg)%in%key,"col"]] # 5
    listOfH[["hPosNeg"]]<-hPosNeg[[complex_key]]
    
    #hPos0<-hash()
    hPos0[[complex_key]]<- colnames(procres_catMatrix)[mat.pos0[rownames(mat.pos0)%in%key,"col"]]# 6
    listOfH[["hPos0"]]<-hPos0[[complex_key]]
    
    #@
    #h0Pos<-hash()
    h0Pos[[complex_key]] <- colnames(procres_catMatrix)[mat.0pos[rownames(mat.0pos)%in%key,"col"]] # 7
    listOfH[["h0Pos"]]<-h0Pos[[complex_key]]
    
    #hNegPos<-hash()
    hNegPos[[complex_key]] <- colnames(procres_catMatrix)[mat.neg.pos[rownames(mat.neg.pos)%in%key,"col"]]# 8
    listOfH[["hNegPos"]]<-hNegPos[[complex_key]]
    
    #hPoslessPos<-hash()
    hPoslessPos[[complex_key]]<- colnames(procres_catMatrix)[mat.pos.lesspos[rownames(mat.pos.lesspos)%in%key,"col"]]# 9
    listOfH[["hPoslessPos"]]<-hPoslessPos[[complex_key]]
    
    #hPosmorePos<-hash()
    hPosmorePos[[complex_key]]<- colnames(procres_catMatrix)[mat.pos.morepos[rownames(mat.pos.morepos)%in%key,"col"]]# 10
    listOfH[["hPosmorePos"]]<-hPosmorePos[[complex_key]]
    
    #hUnknown<-hash()
    hUnknown[[complex_key]]<- colnames(procres_catMatrix)[mat.unknown[rownames(mat.unknown)%in%key,"col"]]# 11
    listOfH[["hUnknown"]]<-hUnknown[[complex_key]]
    #hNoChange<-hash()
    hNoChange[[complex_key]]<- colnames(procres_catMatrix)[mat.nochange[rownames(mat.nochange)%in%key,"col"]]# No change 12 
    listOfH[["hNoChange"]]<-hNoChange[[complex_key]]
    
    
    #hAll<-hash()
    hAll[[complex_key]]<- colnames(procres_catMatrix)# union of all previous transition categories 
    listOfH[["hAll"]]<-hAll[[complex_key]]     
    
  } # end for loop on key-> metab in $final_variables_cmpds
  
  } 
  
  return(listOfH)
}


#values(h0Neg)

# I have as output of proc_res this slot
# proc_res$cat.matrix.list
generate_hash<-function(procres_catMatrix,MetabSelection){
  
  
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
  
  
  
  #1 "navyblue",
  mat.neg.moreneg<-which(proc_res$wSmatDiffCateg == "NegmoreNeg", arr.ind = TRUE)
  # col.idx.neg.moreneg<-unique(mat.neg.moreneg[,"col"])
  #2 "royalblue2"
  mat.neg.lessneg<-which(proc_res$wSmatDiffCateg == "NeglessNeg", arr.ind = TRUE)
  # col.idx.neg.lessneg<-unique(mat.neg.lessneg[,"col"])
  
  #3  "turquoise"
  mat.0neg<-which(proc_res$wSmatDiffCateg == "0Neg", arr.ind = TRUE)
  # col.idx.0neg<-unique(mat.0neg[,"col"])
  #4 "light blue"
  mat.neg0<-which(proc_res$wSmatDiffCateg == "Neg0", arr.ind = TRUE)
  # col.idx.neg0<-unique(mat.neg0[,"col"])
  #5 "light grey"
  mat.pos.neg<-which(proc_res$wSmatDiffCateg == "PosNeg", arr.ind = TRUE)
  # col.idx.pos.neg<-unique(mat.pos.neg[,"col"])
  #6 "light yellow"
  mat.pos0<-which(proc_res$wSmatDiffCateg == "Pos0", arr.ind = TRUE)
  # col.idx.pos0<-unique(mat.pos0[,"col"])
  #7 "pink"
  mat.0pos<-which(proc_res$wSmatDiffCateg == "0Pos", arr.ind = TRUE)
  # col.idx.0pos<-unique(mat.0pos[,"col"])
  
  #8 "dark grey"
  mat.neg.pos<-which(proc_res$wSmatDiffCateg == "NegPos", arr.ind = TRUE)
  # col.idx.neg.pos<-unique(mat.neg.pos[,"col"])
  
  #9 "tomato2"
  mat.pos.lesspos<-which(proc_res$wSmatDiffCateg == "PoslessPos", arr.ind = TRUE)
  # col.idx.pos.lesspos<-unique(mat.pos.lesspos[,"col"])
  #10 "darkred"
  mat.pos.morepos<-which(proc_res$wSmatDiffCateg == "PosmorePos", arr.ind = TRUE)
  # col.idx.pos.morepos<-unique(mat.pos.morepos[,"col"])
  #11 green till we debug then "white"
  mat.unknown<-which(proc_res$wSmatDiffCateg == "Unknown", arr.ind = TRUE)
  # col.idx.unknown<-unique(mat.unknown[,"col"])
  #12 "white"
  mat.nochange<-which(proc_res$wSmatDiffCateg == "No change", arr.ind = TRUE)
  # col.idx.nochange<-unique(mat.nochange[,"col"])
  
  #for( key in procres_dcvt[[heaString]]$final_variables_cmpds){
  for( key in MetabSelection){ 
    listOfH[[heaString]][[key]]<-list()
    
    listOfH[[heaString]][[key]][["hNegmoreNeg"]]<-list()
    listOfH[[heaString]][[key]][["hNeglessNeg"]]<-list()
    listOfH[[heaString]][[key]][["h0Neg"]]<-list()   
    listOfH[[heaString]][[key]][["hNeg0"]]<-list()
    listOfH[[heaString]][[key]][["hPosNeg"]]<-list() 
    listOfH[[heaString]][[key]][["hPos0"]]<-list() 
    
    listOfH[[heaString]][[key]][["h0Pos"]]<-list() #
    listOfH[[heaString]][[key]][["hNegPos"]]<-list() #
    
    listOfH[[heaString]][[key]][["hPoslessPos"]]<-list() 
    listOfH[[heaString]][[key]][["hPosmorePos"]]<-list() #
    
    listOfH[[heaString]][[key]][["hUnknown"]]<-list() 
    listOfH[[heaString]][[key]][["hNoChange"]]<-list() #"No change"
    
    complex_key=paste(key, heaString,sep='_')
    
    #hNegmoreNeg<-hash()
    hNegmoreNeg[[complex_key]]<- colnames(proc_res$wSmatDiffCateg)[mat.neg.moreneg[rownames(mat.neg.moreneg)%in%key,"col"]] #1
    listOfH[[heaString]][[key]][["hNegmoreNeg"]]<-hNegmoreNeg[[complex_key]]
    
    #hNeglessNeg<-hash()
    hNeglessNeg[[complex_key]]<- colnames(proc_res$wSmatDiffCateg)[mat.neg.lessneg[rownames(mat.neg.lessneg)%in%key,"col"]] #2 
    listOfH[[heaString]][[key]][["hNeglessNeg"]]<-hNeglessNeg[[complex_key]]
    
    #h0Neg<-hash()
    h0Neg[[complex_key]]<- colnames(proc_res$wSmatDiffCateg)[mat.0neg[rownames(mat.0neg)%in%key,"col"]] #3
    listOfH[[heaString]][[key]][["h0Neg"]]<-h0Neg[[complex_key]]
    
    #hNeg0<-hash()
    hNeg0[[complex_key]]<- colnames(proc_res$wSmatDiffCateg)[mat.neg0[rownames(mat.neg0)%in%key,"col"]] # 4
    listOfH[[heaString]][[key]][["hNeg0"]]<-hNeg0[[complex_key]]
    
    #hPosNeg<-hash()
    hPosNeg[[complex_key]]<- colnames(proc_res$wSmatDiffCateg)[mat.pos.neg[rownames(mat.pos.neg)%in%key,"col"]] # 5
    listOfH[[heaString]][[key]][["hPosNeg"]]<-hPosNeg[[complex_key]]
    
    #hPos0<-hash()
    hPos0[[complex_key]]<- colnames(proc_res$wSmatDiffCateg)[mat.pos0[rownames(mat.pos0)%in%key,"col"]]# 6
    listOfH[[heaString]][[key]][["hPos0"]]<-hPos0[[complex_key]]
    
    #@
    #h0Pos<-hash()
    h0Pos[[complex_key]]<- colnames(proc_res$wSmatDiffCateg)[mat.0pos[rownames(mat.0pos)%in%key,"col"]] # 7
    listOfH[[heaString]][[key]][["h0Pos"]]<-h0Pos[[complex_key]]
    
    #hNegPos<-hash()
    hNegPos[[complex_key]]<- colnames(proc_res$wSmatDiffCateg)[mat.neg.pos[rownames(mat.neg.pos)%in%key,"col"]]# 8
    listOfH[[heaString]][[key]][["hNegPos"]]<-hNegPos[[complex_key]]
    
    #hPoslessPos<-hash()
    hPoslessPos[[complex_key]]<- colnames(proc_res$wSmatDiffCateg)[mat.pos.lesspos[rownames(mat.pos.lesspos)%in%key,"col"]]# 9
    listOfH[[heaString]][[key]][["hPoslessPos"]]<-hPoslessPos[[complex_key]]
    
    #hPosmorePos<-hash()
    hPosmorePos[[complex_key]]<- colnames(proc_res$wSmatDiffCateg)[mat.pos.morepos[rownames(mat.pos.morepos)%in%key,"col"]]# 10
    listOfH[[heaString]][[key]][["hPosmorePos"]]<-hPosmorePos[[complex_key]]
    
    #hUnknown<-hash()
    hUnknown[[complex_key]]<- colnames(proc_res$wSmatDiffCateg)[mat.unknown[rownames(mat.unknown)%in%key,"col"]]# 11
    listOfH[[heaString]][[key]][["hUnknown"]]<-hUnknown[[complex_key]]
    #hNoChange<-hash()
    hNoChange[[complex_key]]<- colnames(proc_res$wSmatDiffCateg)[mat.nochange[rownames(mat.nochange)%in%key,"col"]]# No change 12 
    listOfH[[heaString]][[key]][["hNoChange"]]<-hNoChange[[complex_key]]
    
    
    #hAll<-hash()
    hAll[[complex_key]]<- colnames(proc_res$wSmatDiffCateg)# union of all previous transition categories 
    listOfH[[heaString]][[key]][["hAll"]]<-hAll[[complex_key]]     
    
  } # end for loop on key-> metab in $final_variables_cmpds
  
  
  
  
}
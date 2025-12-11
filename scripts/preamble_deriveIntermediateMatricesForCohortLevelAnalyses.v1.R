
matlist.tmp<-list()
cat.matrix.list<-list()
#matlist.toy<-list()
wSmat.restricted.flatten<-list()

indiTargetedBactList<-list() # from this you can get the union of all bact targeted by the procedure in all cohort in the designed comp. exp.

dShift<-list()
dShift.cat<-list()

dShift.tmp<-list()
dShift.cat.tmp<-list()

# wShift.tmp<-list() # this has been commented because required deconvolute results ...it will be put again after re-adapting proc_res function

dStart<-list()
dHat<-list()

listOfH<-list()

for(i in 1:32){
  heaString<-paste('hea',i,sep = "")
  
  indiTargetedBactList[[heaString]]<-list()
  
  dShift[[heaString]]<-list()
  dShift.tmp[[heaString]]<-list()
  dShift.cat.tmp[[heaString]]<-list()
  
  matlist.tmp[[heaString]]<-list()
  #matlist.toy[[heaString]]<-list()
  
  listOfH[[heaString]]<-list()
  
  proc_res<-procres_deconvolute_Traj2Disease_OMPno[[heaString]]
  
  idx.hats<-grep("_hat" ,proc_res$finalSelectionOfBacteria)
  
  indiTargetedBactList[[heaString]]<-proc_res$finalSelectionOfBacteria[idx.hats]
  
  idx.start<-grep("_start" ,colnames(proc_res$wSmat))
  bactStart<-colnames(proc_res$wSmat)[idx.start]
  
  idx.xrts<-grep("_xtrs" ,proc_res$subgroups)
  
  bactXrts<-colnames(proc_res$wSmat)[idx.xrts]
  toBeExcludedBactXrts<-setdiff(bactXrts,indiTargetedBactList[[heaString]])
  
  cat("are there extras not targeted by the algorithm?\n")
  cat(length(toBeExcludedBactXrts),"\n")
  
  XtrsWithoutSetDiff<-bactXrts %w/o% toBeExcludedBactXrts
  fakeForWSmatStart<-matrix(0, nrow=length(union.targeted.cmpds), ncol=length(XtrsWithoutSetDiff),dimnames = list(union.targeted.cmpds,gsub("_hat","_start",XtrsWithoutSetDiff)))
  
  # not all the start....only the ones corresponding to the hats after applying the filter.... 
  mystarts.idx<-which(stringr::str_split_fixed(bactStart,"_",2)[,1] %in% stringr::str_split_fixed(indiTargetedBactList[[heaString]],"_",2)[,1])
  
  bactStartFiltered<-bactStart[mystarts.idx]
  cat(length(bactStartFiltered),"\n")
  
  matlist.tmp[[heaString]][["wSmatHat"]]<-list()
  matlist.tmp[[heaString]][["wSmatStart"]]<-list()
  
  wSmat.restricted.flatten[[heaString]]<-list()
  
  #matlist.toy[[heaString]][["wSmatHat"]]<-list()
  #matlist.toy[[heaString]][["wSmatStart"]]<-list()
  
  wSmat.restricted.tmp<-proc_res$wSmat[union.targeted.cmpds, indiTargetedBactList[[heaString]]]
  cat("dim of wSmat.restricted.tmp \n")
  cat(dim(wSmat.restricted.tmp),"\n")
  
  matlist.tmp[[heaString]][["wSmatHat"]]<-wSmat.restricted.tmp
  
  wSmatStart.restricted.tmp<-cbind(proc_res$wSmat[union.targeted.cmpds, bactStartFiltered], fakeForWSmatStart)
  cat(dim(wSmatStart.restricted.tmp),"\n")
  
  matlist.tmp[[heaString]][["wSmatStart"]]<-wSmatStart.restricted.tmp
  
  wSmat.restricted.flatten[[heaString]]<-as.vector(wSmat.restricted.tmp)
  
  #wSmat.restricted2counts<-wSmat.restricted.tmp
  #wSmat.restricted2counts<-(wSmat.restricted2counts>0)+0 #lets normalize in a way to end up with only zeros and one values
  
  #wSmat.restricted2counts.pos<-(wSmat.restricted2counts>0)+0 #lets normalize in a way to end up with only zeros and one values
  #wSmat.restricted2counts.neg<-(wSmat.restricted2counts<0)+0
  #aBactSampling<-c()
  
  # this will be taken from proc_res
  #commonbact<-gsub("_start","",colnames(matlist.tmp[[heaString]][["wSmatStart"]]))
  #wHat<-deconvoluteMAINResultScenario_ReverseB[[heaString]]$resnoOMP$wHat[commonbact]
  #wStart<-deconvoluteMAINResultScenario_ReverseB[[heaString]]$resnoOMP$wStart[commonbact]
  #names(wStart)<-commonbact
  #wStart[which(is.na(wStart))]<-0
  
  #wShift.tmp[[heaString]]<-wHat-wStart
  
  B<-matlist.tmp[[heaString]][["wSmatHat"]]<-wSmat.restricted.tmp#[,aBactSampling]
  A<-matlist.tmp[[heaString]][["wSmatStart"]]<-wSmatStart.restricted.tmp#[,aBactSampling]
  
  categorical_matrix <- matrix(mapply(classify_transition, A, B), nrow = nrow(A), ncol = ncol(A))   # Print result
  #dim(categorical_matrix)
  
  rownames(categorical_matrix)<-rownames(B)
  colnames(categorical_matrix)<-colnames(B)
  
  cat.matrix.list[[heaString]]<-categorical_matrix
  
  # c("","","","","","","","","Unknown","No change")
  
  #1 "navyblue",
  mat.neg.moreneg<-which(categorical_matrix == "NegmoreNeg", arr.ind = TRUE)
  # col.idx.neg.moreneg<-unique(mat.neg.moreneg[,"col"])
  #2 "royalblue2"
  mat.neg.lessneg<-which(categorical_matrix == "NeglessNeg", arr.ind = TRUE)
  # col.idx.neg.lessneg<-unique(mat.neg.lessneg[,"col"])
  
  #3  "turquoise"
  mat.0neg<-which(categorical_matrix == "0Neg", arr.ind = TRUE)
  # col.idx.0neg<-unique(mat.0neg[,"col"])
  #4 "light blue"
  mat.neg0<-which(categorical_matrix == "Neg0", arr.ind = TRUE)
  # col.idx.neg0<-unique(mat.neg0[,"col"])
  #5 "light grey"
  mat.pos.neg<-which(categorical_matrix == "PosNeg", arr.ind = TRUE)
  # col.idx.pos.neg<-unique(mat.pos.neg[,"col"])
  #6 "light yellow"
  mat.pos0<-which(categorical_matrix == "Pos0", arr.ind = TRUE)
  # col.idx.pos0<-unique(mat.pos0[,"col"])
  #7 "pink"
  mat.0pos<-which(categorical_matrix == "0Pos", arr.ind = TRUE)
  # col.idx.0pos<-unique(mat.0pos[,"col"])
  
  #8 "dark grey"
  mat.neg.pos<-which(categorical_matrix == "NegPos", arr.ind = TRUE)
  # col.idx.neg.pos<-unique(mat.neg.pos[,"col"])
  
  #9 "tomato2"
  mat.pos.lesspos<-which(categorical_matrix == "PoslessPos", arr.ind = TRUE)
  # col.idx.pos.lesspos<-unique(mat.pos.lesspos[,"col"])
  #10 "darkred"
  mat.pos.morepos<-which(categorical_matrix == "PosmorePos", arr.ind = TRUE)
  # col.idx.pos.morepos<-unique(mat.pos.morepos[,"col"])
  #11 green till we debug then "white"
  mat.unknown<-which(categorical_matrix == "Unknown", arr.ind = TRUE)
  # col.idx.unknown<-unique(mat.unknown[,"col"])
  #12 "white"
  mat.nochange<-which(categorical_matrix == "No change", arr.ind = TRUE)
  # col.idx.nochange<-unique(mat.nochange[,"col"])
  
  #for( key in procres_deconvolute_Traj2Disease_OMPno[[heaString]]$final_variables_cmpds){
  for( key in union.targeted.cmpds){ 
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
    
    hNegmoreNeg<-hash()
    hNegmoreNeg[[key]]<- colnames(categorical_matrix)[mat.neg.moreneg[rownames(mat.neg.moreneg)%in%key,"col"]] #1
    listOfH[[heaString]][[key]][["hNegmoreNeg"]]<-hNegmoreNeg[[key]]
    
    hNeglessNeg<-hash()
    hNeglessNeg[[key]]<- colnames(categorical_matrix)[mat.neg.lessneg[rownames(mat.neg.lessneg)%in%key,"col"]] #2 
    listOfH[[heaString]][[key]][["hNeglessNeg"]]<-hNeglessNeg[[key]]
    
    h0Neg<-hash()
    h0Neg[[key]]<- colnames(categorical_matrix)[mat.0neg[rownames(mat.0neg)%in%key,"col"]] #3
    listOfH[[heaString]][[key]][["h0Neg"]]<-h0Neg[[key]]
    
    hNeg0<-hash()
    hNeg0[[key]]<- colnames(categorical_matrix)[mat.neg0[rownames(mat.neg0)%in%key,"col"]] # 4
    listOfH[[heaString]][[key]][["hNeg0"]]<-hNeg0[[key]]
    
    hPosNeg<-hash()
    hPosNeg[[key]]<- colnames(categorical_matrix)[mat.pos.neg[rownames(mat.pos.neg)%in%key,"col"]] # 5
    listOfH[[heaString]][[key]][["hPosNeg"]]<-hPosNeg[[key]]
    
    hPos0<-hash()
    hPos0[[key]]<- colnames(categorical_matrix)[mat.pos0[rownames(mat.pos0)%in%key,"col"]]# 6
    listOfH[[heaString]][[key]][["hPos0"]]<-hPos0[[key]]
    
    #@
    h0Pos<-hash()
    h0Pos[[key]]<- colnames(categorical_matrix)[mat.0pos[rownames(mat.0pos)%in%key,"col"]] # 7
    listOfH[[heaString]][[key]][["h0Pos"]]<-h0Pos[[key]]
    
    hNegPos<-hash()
    hNegPos[[key]]<- colnames(categorical_matrix)[mat.neg.pos[rownames(mat.neg.pos)%in%key,"col"]]# 8
    listOfH[[heaString]][[key]][["hNegPos"]]<-hNegPos[[key]]
    
    hPoslessPos<-hash()
    hPoslessPos[[key]]<- colnames(categorical_matrix)[mat.pos.lesspos[rownames(mat.pos.lesspos)%in%key,"col"]]# 9
    listOfH[[heaString]][[key]][["hPoslessPos"]]<-hPoslessPos[[key]]
    
    hPosmorePos<-hash()
    hPosmorePos[[key]]<- colnames(categorical_matrix)[mat.pos.morepos[rownames(mat.pos.morepos)%in%key,"col"]]# 10
    listOfH[[heaString]][[key]][["hPosmorePos"]]<-hPosmorePos[[key]]
    
    hUnknown<-hash()
    hUnknown[[key]]<- colnames(categorical_matrix)[mat.unknown[rownames(mat.unknown)%in%key,"col"]]# 11
    listOfH[[heaString]][[key]][["hUnknown"]]<-hUnknown[[key]]
    hNoChange<-hash()
    hNoChange[[key]]<- colnames(categorical_matrix)[mat.nochange[rownames(mat.nochange)%in%key,"col"]]# No change 12 
    listOfH[[heaString]][[key]][["hNoChange"]]<-hNoChange[[key]]
    
    
    hAll<-hash()
    hAll[[key]]<- colnames(categorical_matrix)# union of all previous transition categories 
    listOfH[[heaString]][[key]][["hAll"]]<-hAll[[key]]     
    
  } # end for loop on key-> metab in $final_variables_cmpds
  
  ## also the dVecs, same selection for bact and cmpds (see up) 
  dHat.restricted<-rowSums(wSmat.restricted.tmp)
  dStart.restricted<-rowSums(wSmatStart.restricted.tmp)
  
  dShift.tmp[[heaString]]<-dHat.restricted-dStart.restricted
  
  dShift.cat.tmp[[heaString]]<-mapply(classify_transition, cbind(dStart.restricted), cbind(dHat.restricted))
  # Print result
  names(dShift.cat.tmp[[heaString]])<-names(dShift.tmp[[heaString]])
  
  dshiftvec.tmp<-rep(0,length(union.targeted.cmpds))
  dshiftvec.cat.tmp<-rep("Unknown",length(union.targeted.cmpds))
  names(dshiftvec.cat.tmp)<-names(dshiftvec.tmp)<-union.targeted.cmpds
  
  dshiftvec.tmp[names(dshiftvec.tmp) %in% names(dShift.tmp[[heaString]])]<-dShift.tmp[[heaString]]
  dshiftvec.cat.tmp[names(dshiftvec.cat.tmp) %in% names(dShift.cat.tmp[[heaString]])]<-dShift.cat.tmp[[heaString]]
  
  dShift[[heaString]]<-dshiftvec.tmp
  dShift.cat[[heaString]]<-dshiftvec.cat.tmp
  
  dHat[[heaString]]<-dHat.restricted
  dStart[[heaString]]<-dStart.restricted
  
}# end of for loop


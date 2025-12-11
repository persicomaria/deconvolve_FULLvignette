matrix2InspectTransitionPatterns <- function(category=c("hNoChange",
                                                        "hUnknown",
                                                        "hPos.morePos",
                                                        "hPos.lessPos",
                                                        "hNeg.Pos",
                                                        "h0Pos",
                                                        "hPos0",
                                                        "hPos.Neg",
                                                        "hNeg0",
                                                        "h0Neg",
                                                        "hNeg.lessNeg",
                                                        "hNeg.moreNeg",
                                                        "hAll"),
                                             metaboliteSet,
                                             numIndiInCohort, #=cluster_within_group()
                                             listOfHashes,
                                             proc_res,
                                             indiIDX) {
  
  #category="h6"
  #metaboliteSet<-ToLasagninePlot
  #numIndiInCohort<-32
  #listOfHashes<-listOfH
  #indiIDX<-27
  #proc_res<-procres_deconvolute_Traj2Disease_OMPno
    
  bact.collection.list<-list()
  bact.collection<-c()
  
  # accessing the data for metab-bact associations
  for(j in 1:length(metaboliteSet)){
    bact.collection.list[[metaboliteSet[j]]]<-list()
    
    # are there metab_J to bact associations set to NULL ?
    logi.vec<-c()
    
    logi.vec.fin<-lapply(1:numIndiInCohort, function(i) {#
      heaString<-paste('hea', i,sep="");
      logi.vec<-c(logi.vec,!is.null(listOfHashes[[heaString]][[metaboliteSet[j]]]));
      return(unlist(logi.vec))
    }
    )
    myIDXtoImmediateCheck=which(logi.vec.fin ==F)
    
   if(any(myIDXtoImmediateCheck == indiIDX)){cat("for ", metaboliteSet[j], "no associated bacteria in hash data structure
                                              corresponding to the transition ",category,"\n")
      next;#return(NULL)
      
      }
    
    # if there are metab_J to bact associations ....let's collect the union of bact in all the cohort
    myIDX=which(logi.vec.fin ==T)
    heaStr<-paste0('hea', myIDX,sep="") # all the individual for whom metabolite j (in metabSet) is associated with some bact
    #
    for(hea in heaStr){
      #category<-"h6"
      bact.tmp<-listOfHashes[[hea]][[metaboliteSet[j]]][[category]]  ########## hash 3 contains category Neg→Pos
      
      cat("found association bw ", metaboliteSet[j], "and bacteria in hash data structure
                                              corresponding to the transition ",category,"\n")
      
      bact.collection<-c(bact.collection,bact.tmp)
     
  }
    bact.collection.list[[metaboliteSet[j]]]<- bact.collection
  }
  #str(bact.collection.list)
  bactunion2sparsifyMatrix<-unique(unlist(bact.collection.list))
  
  heaString<-paste('hea',indiIDX,sep = "")
  
  proc_res<-proc_res[[heaString]]
  #A=matrix(0, nrow=length(metaboliteSet), ncol=length(bactunion2sparsifyMatrix),dimnames = list(metaboliteSet,
                                                                                               # bactunion2sparsifyMatrix))
  Lsetdiff<-length(setdiff(bactunion2sparsifyMatrix,colnames(proc_res$wSmat)[grep('_hat',colnames(proc_res$wSmat))]))
  namesSetDiff<-setdiff(bactunion2sparsifyMatrix,colnames(proc_res$wSmat)[grep('_hat',colnames(proc_res$wSmat))])
  namesCommon<-intersect(bactunion2sparsifyMatrix,colnames(proc_res$wSmat)[grep('_hat',colnames(proc_res$wSmat))])
  
  if(Lsetdiff==0){
    A<-proc_res$wSmat[ToLasagninePlot, bactunion2sparsifyMatrix] 
  }else if(Lsetdiff>0){
    
    fakeForWSmatSetdiff<-matrix(0, nrow=length(metaboliteSet), ncol=Lsetdiff,dimnames = list(metaboliteSet,namesSetDiff))
    tempoMat<-cbind(proc_res$wSmat[ToLasagninePlot,namesCommon],fakeForWSmatSetdiff)
    tempoMat<-tempoMat[,bactunion2sparsifyMatrix]
    A<-tempoMat
    
  }
  
 return(A)
 
}


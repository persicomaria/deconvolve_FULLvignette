matrix2InspectTransitionPatterns <- function(category,metaboliteSet,numIndiInCohort,listOfHashes,proc_res,indiIDX) {
  
  #category="h6"
  #metaboliteSet<-ToLasagninePlot
  #numIndiInCohort<-32
  #listOfHashes<-listOfH
  #indiIDX<-27
  #proc_res<-procres_deconvolute_Traj2Disease_OMPno
    
  bact.collection.list<-list()
  bact.collection<-c()
  for(j in 1:length(metaboliteSet)){
    bact.collection.list[[metaboliteSet[j]]]<-list()
    logi.vec<-c()
    
    logi.vec.fin<-lapply(1:numIndiInCohort, function(i) {#
      heaString<-paste('hea', i,sep="");
      logi.vec<-c(logi.vec,!is.null(listOfHashes[[heaString]][[metaboliteSet[j]]]));
      return(unlist(logi.vec))
    }
    )
    myIDXtoImmediateCheck=which(logi.vec.fin ==F)
    
    t.categories<-c("NegmoreNeg","NeglessNeg","Neg0","PosNeg","Pos0","NegPos","PoslessPos","PosmorePos","Unknown","No change")
    names(t.categories)<-paste0('h',1:10)
    
    asWarningMessage<-as.character(t.categories[which(names(t.categories)==category)])
    
    if(any(myIDXtoImmediateCheck == indiIDX)){cat("no associated bacteria in hash data structure \n",
                                                  category,"\ncorresponding to the transition ",asWarningMessage,"\n")
      return(NULL)
      
      }
    myIDX=which(logi.vec.fin ==T)
    heaStr<-paste0('hea', myIDX,sep="");
    #heaStrings
    for(hea in heaStr){
      #category<-"h6"
      bact.tmp<-listOfHashes[[hea]][[metaboliteSet[j]]][[category]]  ########## hash 3 contains category Neg→Pos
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
  
  #matlist.wSmat<-proc_res$wSmat[metaboliteSet,
                                #bactunion2sparsifyMatrix]
  
  
  return(A)
  #dim(A)
}


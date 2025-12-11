getTransitionPatterns <- function(supercategory=c("upcat",  "downcat"),
                                  uniontargetedbact ,        
                                             metabolite,
                                             IndiSet, #=cluster_within_group()
                                             listOfHashes,
                                             matlist.tmp) {
                                               
  #upcat<-c("hNegPos","h0Pos","hPosmorePos", "hNeg0", "hNeglessNeg")
  #downcat<-c("hPosNeg","hPos0","hNegmoreNeg","hPoslessPos","h0Neg")
  
  myZerosOnes.mat<-matrix(0, nrow=length(IndiSet),ncol = length(uniontargetedbact ))
  myDiffs.mat<-matrix(0, nrow=length(IndiSet),ncol = length(uniontargetedbact ))
  rownames(myZerosOnes.mat)<-rownames(myDiffs.mat)<-IndiSet
  colnames(myZerosOnes.mat)<-colnames(myDiffs.mat)<-uniontargetedbact
  
  if(supercategory == "upcat"){tcat<-upcat<-c("hNegPos","h0Pos","hPosmorePos", "hNeg0", "hNeglessNeg")}
  else if(supercategory == "downcat"){tcat<-c("hPosNeg","hPos0","hNegmoreNeg","hPoslessPos","h0Neg")}
  
  for(indi in IndiSet){
    myMetab=metabolite
    tmp<-listOfHashes[[indi]][[myMetab]]
    selbact<-unlist(tmp[which(names(tmp)%in%tcat)])
    myZerosOnes.mat[indi,selbact]<-1
    
    tmp2<-matlist.tmp[[indi]][["wSmatHat"]][myMetab,selbact]-matlist.tmp[[indi]][["wSmatStart"]][myMetab,gsub("_hat","_start",selbact)]
    myDiffs.mat[indi,selbact]<-tmp2
  }
  
  which(rowSums(myZerosOnes.mat)>0)
  
  myDiffs.mat<-myDiffs.mat[,which(colSums(myZerosOnes.mat)>0)]
  myZerosOnes.mat<-myZerosOnes.mat[,which(colSums(myZerosOnes.mat)>0)]
  
  
  myZerosOnes.mat.nams<-myZerosOnes.mat
  colnames(myDiffs.mat)<-colnames(myZerosOnes.mat.nams)<-newNAMS[gsub("_hat","",colnames(myZerosOnes.mat))]
  
  
                                               
   return=list(myDiffs.mat,myZerosOnes.mat.nams)
}

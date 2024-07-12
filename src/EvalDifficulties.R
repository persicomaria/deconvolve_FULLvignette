Eval_Difficulties = function(p,SmatCORR,Smat,delSet,dVec,wTrue) {
# this function evaluates the difficulties of the problem min(|| Smat[,-delset]%*%w -dVec ||) with 2 constrainta on w solved by cvxr. 
# input parameters:
# Smat original dictionary matrix Smat, dimensions mxp
# p number of columns of original dictionary matrix Smat
# SmatCORR correlation matrix of Smat, dimensions pxp
# delSet is a vector of length < p which represent the deleted atoms of the Smat dictionary
# dVec is a vector of length m used in problem formulation
# wTrue is a vector of length p such that Smat*wTrue=dVec

# output is a list containing our measures for the difficulties of the problem (see publication)

res=list()
Spot=as.matrix(Smat[,-delSet])
W=which(wTrue!=0)
# potential, dVec, w ground truth , w_post_proc
res[["numOfSmatReducedCol"]]=list()
numOfSmatReducedCol=p-length(delSet)
res[["numOfSmatReducedCol"]]=numOfSmatReducedCol

res[["numSValuesNoZero"]]=list()
if(dim(Spot)[2]>1){
svdOutput<-svd(Spot)
res[["numSValuesNoZero"]]<-length(which(svdOutput$d>10^(-4)))
}else{res[["numSValuesNoZero"]]<-1}

    crossCorActivePotential=SmatCORR[W,-delSet]
    maxes<-apply(crossCorActivePotential,1,max)


res[["MAXES"]]<-list()
res[["MAXES"]]<-maxes

ww=wTrue[W]
res[["SCORE"]]<-list()
res[["SCORE"]]<-sum(maxes*ww)

CORdVecSmat=rep(0,numOfSmatReducedCol)

  for (ii in 1:numOfSmatReducedCol){
    CORdVecSmat[ii]=cor(dVec,Spot[,ii])
  }
res[["CORdVecSmat"]]<-list() 
res[["CORdVecSmat"]]<-CORdVecSmat
return(res)
}

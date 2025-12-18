cvxrCall = function(Smat,dVec,denoising) {
#function calling cvxr library: 
# INPUT 
#S mat = nxp matrix, 
#dVec= nx1, 
#denoising == no when the exact solution exists, meaning that whatRAW exists such that Smat %*% whatRaw == dVec
#denoising == yes  when the exact solution does not exist
# OUTPUT:  
# whatRaw, solution to the basis pursuit problem with or without denoising
# command line example: wHat_loo_up<-cvxrCall(Smat1[,-toBeRemoved],d,"yes")
#inside script getSpeSetMostTargeted_LOOtunedUP.v4.R at row 177,  wHat_loo_up<-cvxrCall(Smat1[,-toBeRemoved],d,"yes")


result=list()   

Smat<-as.matrix(Smat)
p=dim(Smat)[2]

dVec=as.matrix(dVec)

if(denoising=="no"){
 betahat <- Variable(p)
  objective <- Minimize(sum(abs(betahat)))  
  constraint1<- betahat >= 0
  constraint2<- Smat %*% betahat == dVec 
  problem <- Problem(objective, constraints = list(constraint1, constraint2))  #
  result <- solve(problem)
  whatRaw=result$getValue(betahat)


}else if(denoising=="yes"){
 betahat <- Variable(p) 
  objective <- Minimize(norm(Smat %*% betahat-dVec,"F")) 
  constraint1<- betahat >= 0 
  # we have to strength the constraint on the L1 norm to make a sparce solution because we have very few not null equations 
  constraint2<- sum(abs(betahat))<=20
  problem <- Problem(objective, constraints = list(constraint1, constraint2))  #
  result <- solve(problem)
  whatRaw=result$getValue(betahat)
} 
return(whatRaw)

}

# example

cvxrCall = function(Smat,dVec,lambd, alph) {
#function calling cvxr library: 
# INPUT 
#S mat = nxp matrix, 
#dVec= nx1, 
#lambd and alph - penalty coefficients in the elastic net, if lambda=0 and alpha=0, no elastic net is used

# OUTPUT:  
# whatRaw, solution to the basis pursuit problem with or without denoising

  elastic_reg <- function(beta, lambda = lambd, alpha = alph) {
    ridge <- (1 - alpha) / 2 * sum(beta^2)
    lasso <- alpha * p_norm(beta, 1)
    lambda * (lasso + ridge)
  }
  
  result=list()   

  if(!is.matrix(Smat)){Smat<-as.matrix(Smat); cat("S was converted to matrix!")}

  p=dim(Smat)[2]

  dVec=as.matrix(dVec)

  betahat <- Variable(p) 

  loss<-norm(Smat %*% betahat-dVec,"F")
  #loss<-norm(Smat %*% betahat-dVec)

  #objective <- loss + elastic_reg(betahat, lambda=lambd, alpha=alph)
  #objective <- loss
  objective <- Minimize(loss)

  constraint1<- betahat >= 0   

  constraint2<- sum(betahat)==100

  #problem<-Problem(Minimize(objective), constraints = list(constraint1, constraint2))
  problem<-Problem(objective, constraints = list(constraint1, constraint2))

  result3 <- psolve(problem, solver="ECOS", num_iter = 200)

  tmpres <- result$getValue(betahat)
  
  whatRaw <-tmpres
  

  return(whatRaw)

}


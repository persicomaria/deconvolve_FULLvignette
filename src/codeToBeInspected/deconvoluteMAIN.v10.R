deconvoluteMAIN <- function(Smat,wRef,wStart,xtrs=NULL,ompCall=FALSE, maxit=200) {
library(CVXR)
library(nnls)
library(SimDesign)
  
# added extra slots in result list by MP Fri 15-11-24, removed R6 class object 25-11-24
  # computing bimodal minimum and everything below removing / added 26-11-2024
# function performs deconvolution using convex optimization with optional dictionary selection by basis pursuit
# INPUT 
# Smat - nxp matrix (dictionary of metabolites x bacteria)
# dRef - nx1 (vector of the reference metabolic potential we want to approach to)
# wRef - nx1 (vector of the bacterial composition of the reference from which the dRef was computed), 
  # written by MP  Fri 15-11-24: given that we added the slots of bacteria sets to be used by visualization function, wref cannot be null and is not optional anymore.
  #from wref, estimation error can be computed.
#@
    #wRef<-wref
    #wStart<-wstart
    #Smat<-Smat2
    #xtrs=colnames(Smat23)
# wstart- nx1 (vector of the bacterial composition of the reference from which the dStart can be computed)
# xtrs - a vector of names of extra bacteria that are not part of wStart (e.g.probiotics)  
# ompCall - orthogonal matrix pursuit TRUE if to be used for dictionary definition prior to convex optimization (radically decreases computational time and provides more condensed solutions)
# needs to source("omp_saveDetails.R")
# OUTPUT:  
# wHat - vector of estimated bacterial proportions, including prediction error
# dHat - vector of estimated metabolic potential after the calculation of wHat
# kHat - number of selected species (non 0)
# predErr - prediction error
# estErr - estimation error 
  
  #source("~/deconvolve_github_persicomaria/microbiomeDeconvolve/src/core/ompMAIN.R")

  if(!is.matrix(Smat)){Smat<-as.matrix(Smat); cat("S was converted to matrix!")}
  
  if(!is.null(xtrs)){if(length(setdiff(xtrs,colnames(Smat)))>0){stop("Your S matrix does not comprise columns for extra species defined in parameter xtrs. Please, adjust your S matrix or set the xtrs parameter to NULL.")}}
  if(length(setdiff(names(wStart),colnames(Smat)))>0){stop("Your S matrix does not comprise columns for the species defined in the wStart.")}
  if(length(setdiff(names(wRef),colnames(Smat)))>0){stop("Your S matrix does not comprise columns for the species defined in the wRef.")}
 if(identical(wRef,wStart)==T){stop(
   "You are providing as reference vector the incorrect compositional vector, please check that your reference vector is not the compositional vector representing the input bacteria community alias wStart."
   )}

 if(sum(wStart) !=100){cat("the compositional you provided does not sum up to 100 so doing rescaling to 100 \n")}
 wStart.rescaled<-(wStart/sum(wStart))*100
 wStart<-wStart.rescaled

  sel<-c(names(wStart),xtrs)
  #Smat<-Smat[,sel]
  Smat_dcv<- Smat[,sel] #Smat
#colnames(Smat_dcv)
# adjusting variables to desired formats

  
  dRef <- as.matrix(Smat[,names(wRef)] %*% wRef)
  #length(dRef)
# optional selection of variables by basis pursuit
#  ompCall=FALSE
if (ompCall){
  resOMP <- omp(Smat_dcv,dRef, 
              nonneg = TRUE, ncoef = NULL, maxit = maxit, 
              tol = 1e-05, ztol = 1e-12, verbose = FALSE)
  Smat_dcv <- Smat_dcv[,which(resOMP$coef>0)]
}else{resOMP <- "OMP was not performed"}
  
# defining variables for optimization 
  p <-dim(Smat_dcv)[2]
  betahat <- Variable(p) 
  loss<-norm(Smat_dcv %*% betahat-dRef,"F") #defining loss function; added specification F (Fobrenius) Wed 20-11-24
#maxit=200
# optimize by CVXR
  objective <- Minimize(loss)
  constraint1 <- betahat >= 0   
  constraint2 <- sum(betahat)==100
  problem <- Problem(objective, constraints = list(constraint1, constraint2))
  result <- psolve(problem, solver="ECOS", num_iter=maxit)

  ## creating results, adjusting wHat size so that it fits the lengths of Smat_dcv
  wHat<-c(result$getValue(betahat))
  
  wHat[which(wHat<1e-5)]<-0
  
  if(ompCall){wHatTmp<-rep(0, ncol(Smat_dcv));
         wHatTmp[which(resOMP$coef>0)]<-wHat;
         wHat<-wHatTmp}
  
  names(wHat)<-colnames(Smat_dcv) #added by eva 25-11-24
  
  # added by MP 15-11-24
  #commonSpeciesSC <- intersect(colnames(Smat), names(wStart))
  #dstart = as.matrix(Smat[,commonSpeciesSC]) %*% as.matrix(wStart[commonSpeciesSC])
  dStart <- as.matrix(Smat[,names(wStart)]) %*% cbind(wStart)  
  names(dStart)<-rownames(Smat)
  
  ## added by MP, Fri 15-11-24
  #names(wHat) <- commonSpeciesSC# removed by Eva, wHat is longer, has length of Smat_dcv, so it did not fit
  
  # this gives a matrix with dimnames(sHat)[[2]] == "wHat", I do not like this so I change in lines 85 and 86 (1-2-25)
  dHat.tmp <- as.matrix(Smat_dcv[,names(wHat)])%*%cbind(wHat)
  dHat <-as.vector(dHat.tmp)
  names(dHat)<-dimnames(dHat.tmp)[[1]]
  
  # computing errors
  dif <- dRef-dHat
  norm_dRef <- sqrt(sum((dRef)^2))
  predErr <- sqrt(sum((sort(dif))^2))/norm_dRef
  RMSEres <- RMSE(dRef-dHat, type="RMSE")
  RMSEinv <- RMSE(dRef+dRef, type="RMSE")
  RMSEzero <- RMSE(dRef-rep(0, length(dRef)), type="RMSE")
  RMSEmax <- RMSE(dRef-rep(max(dRef), length(dRef)), type="RMSE")
  RMSEmin <- RMSE(dRef-rep(min(dRef), length(dRef)), type="RMSE")
  RMSEdhat <- c(RMSEres, RMSEinv, RMSEzero, RMSEmax, RMSEmin)
  names(RMSEdhat) <- c("RMSEres", "RMSEinv", "RMSEzero", "RMSEmax", "RMSEmin")
  
  estErr <- norm(as.matrix(wRef-wHat[names(wRef)]), "2")/norm(wRef, "2");
  #RMSEwhat <- c(RMSEres = RMSE(wRef-wHat[names(wRef)], type="RMSE"),
  #                RMSEinv = RMSE(wRef+wRef, type="RMSE"),
  #                RMSEmax = RMSE(sort(wRef)-c(100,rep(0, length(wRef)-1)))
  #                )

  shrd<-intersect(names(wStart),names(wRef))
  
  "%w/o%" <- function(x, y) x[!x %in% y] #--  x without y
  case.spcfc <- names(wStart) %w/o% shrd
  ref.spcfc <- names(wRef) %w/o% shrd
  
  #xtrs.idx <- which((wStart == 0))
  #xtrs <-names(wStart)[xtrs.idx]
  #xtrs<-setdiff(names(Smat_dcv), names(wStart))
  
  return(list(#Smat = Smat_dcv,
              wRef = wRef,
              dRef = dRef,
              wHat = wHat,
              wStart = wStart,
              shrd = shrd,
              case.spcfc = case.spcfc,
              ref.spcfc = ref.spcfc,
              xtrs = xtrs,
              kHat = sum(wHat>0), 
              dHat = dHat,
              dStart = dStart,
              predErr = predErr,
              estErr = estErr,
              #RMSEdhat = RMSEdhat,
              #RMSEwhat = RMSEwhat,
              result = result))#, 
              #resOMP = resOMP))
}


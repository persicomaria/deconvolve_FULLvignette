
wHatPostProcessing = function(wHat,thres) {
# this function eliminates from vector wHat the smallest coefficient, 
# preserving the sum(wHat)-100 <thres or at least  sum(wHat)-100 <10*thres
#   
#   if the input vector has length 1 then the post processed vector is itself

wHat[which(wHat<0)]<-0 # we imposed to work in the positive orthant so negative numbers are numerical errors
p=length(wHat)

Vettore_sorted_retIndexT=sort(wHat,decreasing=T,index.return=T)  
cumulativeSum=cumsum(Vettore_sorted_retIndexT$x)  # cumulativeSum is a vector!
#
appoggio=which(abs(cumulativeSum -100) <=thres )
#
if(length((appoggio))>=1){

k_hat=appoggio[1]
}else{
#
appoggio=which(abs(cumulativeSum -100) <=thres*10 )
if(length((appoggio))>=1){
  k_hat=appoggio[1]
  }else{
    cat("No postproc: the vector components of (cumsum(wHatRAW) -100) are all greater then 0.1  \n")
k_hat=c()
}
}
#
if ( is.null(k_hat)){
  w_post_proc=wHat  
}else{
positionsToBeSelected=Vettore_sorted_retIndexT$ix[1:k_hat] # these are the ranks of the sorted wHat
#
w_post_proc=rep(0,p)
w_post_proc[positionsToBeSelected]<-wHat[positionsToBeSelected]
}
#

return(w_post_proc)
}

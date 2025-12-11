generateWeightBasedDelSet= function(LOK,wvec.gtruth) {
max_iter=100 # num max of iteration in the while cycle to construnct del set
 
  if(LOK=="low") {
    min_lok=1
    max_lok=5}
  if (LOK=="medium"){
    min_lok=5
    max_lok=10}
   if(LOK=="high"){
    min_lok=10
    max_lok=20}
    #build the species' set to be deleted
  Del_set=c()
  actives_positions_app=which(as.vector(wvec.gtruth)>0 & as.vector(wvec.gtruth)<= max_lok)
  
  if (length(actives_positions_app)==1){Del_set=actives_positions_app}
  
  if (length(actives_positions_app)==0){Del_set=which(as.vector(wvec.gtruth)==min(wvec.gtruth[which(as.vector(wvec.gtruth)>0)]))}
  
  if (length(actives_positions_app)>1){
  
  
   j<-sample(actives_positions_app,1,replace=F)
  Del_set=c(Del_set,j)
  actives_positions_app=setdiff(actives_positions_app,j)
  iter=0
  while (sum(wvec.gtruth[Del_set]) <min_lok && iter <=max_iter) {
    iter=iter+1
      j<-sample(actives_positions_app,1,replace=F)
      if ((sum(wvec.gtruth[Del_set])+wvec.gtruth[j])<=max_lok) {
      Del_set=c(Del_set,j)
      actives_positions_app=setdiff(actives_positions_app,j)}
         } 
    # end of while
     
  }
return(Del_set)
 } 

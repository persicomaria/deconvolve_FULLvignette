### original version of inspectBactContr
inspectBactContr<-function(bact, deconvoluteRes, Smat, bactNams, chemNams)
{
  
  deconvoluteRes<-deconvoluteResOMPno
  
  dRef  <- deconvoluteRes$dRef
  dHat  <- deconvoluteRes$dHat
  
  
  if (is.matrix(dHat) == TRUE ){
    dHat.temp<-as.vector(dHat)
    names(dHat.temp)<-rownames(dHat)
    dHat<-dHat.temp
  }
  #head(dHat)
  
  
  wHat  <- deconvoluteRes$wHat # 
  #sort(wHat[which(wHat!=0)],decreasing = T)
  
  if(length(setdiff(names(wHat), colnames(Smat)))>0){stop("S matrix does not comprise all the bacteria used in the estimated wHat. This happens if S matrix does not correspond to the one that was used in the deconvoluteMAIN function!")}
  
  # creaging Smat weighted by wHat
  SmatWhat<-t(t(Smat[,names(wHat)])*wHat)
  #dim(SmatWhat)
  colnames(SmatWhat)<-paste0(names(wHat),"_hat")
  Sweighted_cats<-t(apply(SmatWhat,1,function(x) tapply(x, factor(as.character(sign(x)), levels=c("-1","0","1")), sum)))[,c(1,3)]
  # head(Sweighted_cats)
  #      -1  1
  #  C00469        NA NA
  #  C00084        NA NA
  #  C00473 -4.982641 NA
  #  C00376        NA NA
  #  C05577        NA NA
  #  C05576        NA NA
  Sweighted_cats[which(is.na(Sweighted_cats))]<-0
  cat("check point\n")
  cat(bact,"\n")
  Sweighted_cats<-cbind(Sweighted_cats, cbind(SmatWhat[,bact]))
  
  #head(Sweighted_cats)
  #              -1 1
  #C00469  0.000000 0  0.000000
  #C00084  0.000000 0  0.000000
  #C00473 -4.982641 0 -2.154423
  #C00376  0.000000 0  0.000000
  #C05577  0.000000 0  0.000000
  #C05576  0.000000 0  0.000000
  bact_wD<-cbind(SmatWhat[,bact]) #individual bacterial contribution in wHat
  #head(bact_wD)
  #        [,1]
  #C00469  0.000000
  #C00084  0.000000
  #C00473 -2.154423
  #C00376  0.000000
  #C05577  0.000000
  #C05576  0.000000
  
  #x<-Sweighted_cats[3,] # just as example
  # x
  #         -1         1
  #  -4.982641  0.000000 -2.154423
  # as.character(sign(x))
  #  [1] "-1" "0"  "-1"
  # as.character(sign(x[3]))
  #  [1] "-1"
  #> x["-1"]
  #-1
  #-4.982641
  #which(Sweighted_cats[,3]>0)
  ##x<-Sweighted_cats[3255,] # just another example
  
  # Sweighted_cats[3255,]
  #         -1           1
  #-0.02653342 31.60819481  6.46326824
  #  as.character(sign(x[3]))
  #[1] "1"
  # x["1"]
  #       1
  #31.60819
  # 6.46326824/31.60819
  #> 6.46326824/31.60819
  #[1] 0.2044808
  prop_diff<-bact_wD[names(dHat),]/apply(Sweighted_cats[names(dHat),],1,function(x) x[as.character(sign(x[3]))])
  #prop_diff[3255]
  #C03652
  #0.2044808
  # it is the single bact contr divided by the sum of all prmt scores for category 1 or -1
  
  
  colnames(Sweighted_cats)<-c("consumed_in_dHat","produced_in_dHat", "bact_contribution")
  #chemNams<-CHEMnamsKEGGCMPD
  diff_fin_tab<-data.frame(cmpds=names(dHat),
                           nams=chemNams[names(dHat)],
                           Sweighted_cats[names(dHat),],
                           type=c("consumed","none","produced")[sign(bact_wD[names(dHat),])+2],
                           prop_diff=prop_diff)
  
  
  #View(diff_fin_tab)
  #dim(diff_fin_tab)
  return(diff_fin_tab)
}
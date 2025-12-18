generateCorrBasedDelSet=function(SmatCORR,W,corrTHR){



tempLogicalVec=apply(SmatCORR[W,],2,function(x) any (abs(x)>=corrTHR)) ## 
del_set=which(tempLogicalVec==T)

return(del_set)
}


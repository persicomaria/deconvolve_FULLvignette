getMetabolitesMappedOnKeggModules<-function(tCat,metabInTransitionCategory,N){
 # kegg modules and description 
  # KeggModules$description
  # KeggModules$definition 
  
  ############################################# used at row ...
  #"%w/o%" <- function(x, y) x[!x %in% y] #--  x without y
  ###############################################################
  #"module"
  # mapping on kegg modules
  
  load("./Data/compoundsInEach_KEGG_Module.list.rda")
  load("./Data/Module_Dictionary_keggID_Description_ModuleNames.rda")
  
  #@@
  #tCat="h0Pos"
  #metabInTransitionCategory<-clpsStringMetabs
  #N=5
  
  #str(compoundsInkeggModID)
  #$ M00570: chr [1:7] "C00188" "C00109" "C06006" "C14463" ...
  #$ M00165: chr [1:14] "C00199" "C01182" "C00011" "C00197" ...
  
  intSizeNorm.vec<-c()
  #names(intSizeNorm.vec)<-names(compoundsInkeggModID)
  intSizeNorm.tmp<-vector(mode = "numeric",length = length(names(compoundsInkeggModID)))
  names(intSizeNorm.tmp)<-names(compoundsInkeggModID)
  #names(intSizeNorm.tmp)<-names(compoundsInkeggModID)
  intSizeNorm.vec<-unlist(lapply(1:length(names(compoundsInkeggModID)), function(i) {#
    modString<-names(compoundsInkeggModID)[i];
    cat(modString,"\n")
    ##intSize.vec.list[[modString]]<-list()
    intSizeNorm.tmp[i]<-length(intersect(compoundsInkeggModID[[modString]],metabInTransitionCategory))/length(compoundsInkeggModID[[modString]]);
    #names(intSizeNorm.tmp)[i]<-modString  
    ##intSize.vec<-c(intSize.vec,intSize.tmp)
    
    return(intSizeNorm.tmp)
    ##return(unlist(intSize.vec))
  }
  )
  )
  #length(intSizeNorm.vec)
  #names(intSizeNorm.vec)<-names(compoundsInkeggModID)
  sMod.vec=sort(intSizeNorm.vec,decreasing = T,index.return=T)
  #my20Mod=names(head(sort(intSizeNorm.vec,decreasing = T),20))
  #my25ModMetabolites0PosUpTo20=names(sMod.vec$x)[1:25]
  topNmodules=names(sMod.vec$x)[1:N]
  
  
  intListCat<-list()
  intListCat[[tCat]]<-list()
  for(ele in topNmodules){
    intListCat[[tCat]][[ele]]<-intersect(compoundsInkeggModID[[ele]],metabInTransitionCategory)
    
  }
  
  myRes<-list()
  myRes[[tCat]]<-list()
  myRes[[tCat]][["sMod.vec"]]<-list()
  myRes[[tCat]][["topNmodules"]]<-list()
  myRes[[tCat]][["intListCat"]]<-list()
  
  myRes[[tCat]][["sMod.vec"]]<-sMod.vec
  myRes[[tCat]][["topNmodules"]]<-topNmodules
  myRes[[tCat]][["intListCat"]]<-intListCat
  return(myRes)
  #myRes[[tCat]][["intListCat"]]
}
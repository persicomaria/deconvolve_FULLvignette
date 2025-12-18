getMetabolitesMappedOnKeggModules<-function(tCat,metabInTransitionCategory,N){
  library(hash)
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
  intListCat<-list()
  for(ele in topNmodules){
    intListCat[[ele]]<-intersect(compoundsInkeggModID[[ele]],metabInTransitionCategory)
    
  }
  
  
  h3<-hash()
  for(j in 1:length(topNmodules)){
    #j=382
    keggModID<-topNmodules[j]
    set.tmp=compoundsInkeggModID[[keggModID]]
    
    for(cmp in metabInTransitionCategory){
      #if (!is.na(cmp) {
      # If the key is already in the hash table, add the other moduleID
      if (has.key(cmp, h3)) {
        h3[[cmp]] <- paste(h3[[cmp]],keggModID,sep=";")
      } else {
        # If the key is not in the hash table, initialize the the first keggModID
        h3[[cmp]] <- keggModID
      }
      #}
    }
  }
  
  
  
  #myRes<-list()
  
  myRes<-list()
  myRes[["sMod.vec"]]<-list()
  myRes[["topNmodules"]]<-list()
  myRes[["intListCat"]]<-list()
  myRes[["hMetabTopNkeggModule"]]<-list()
  myRes[["sMod.vec"]]<-sMod.vec
  myRes[["topNmodules"]]<-topNmodules
  myRes[["intListCat"]]<-intListCat
  myRes[["hMetabTopNkeggModule"]]<-h3
  
  return(myRes)
  #myRes[[tCat]][["intListCat"]]
}
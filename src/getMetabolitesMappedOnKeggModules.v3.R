getMetabolitesMappedOnKeggModules<-function(tCat,metabInTransitionCategory,N,keggModuleData){
  library(hash)
 # kegg modules and description 
  # KeggModules$description
  # KeggModules$definition 
  
  #keggModuleDataListOf3Slots[["metabs2mod"]]<-
  #keggModuleDataListOf3Slots[[""]]<-
  #keggModuleDataListOf3Slots[[""]]<-hashmetab2mods
  
  compoundsInkeggModID<-keggModuleData[["metabs2mod"]]
  Module_Names.df<-keggModuleData[["modID2modDesc2Path"]]
  hashmetab2mods<-keggModuleData[["metab2mods"]]
  
  ############################################# used at row ...
  #"%w/o%" <- function(x, y) x[!x %in% y] #--  x without y
  ###############################################################
  #"module"
  # mapping on kegg modules
 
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
    #cat(modString,"\n")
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
  
  topNmod.collector<-c()
  hashSSmetab2mods<-hash()
  hashSStopNmetab2mods<-hash()
  #intListCat<-list()
  for(mtb in metabInTransitionCategory){
    hashSSmetab2mods[[mtb]]<-hashmetab2mods[[mtb]]
    
    for(mod in topNmodules){
      mod.tmp=hashSSmetab2mods[[mtb]][grep(mod,hashSSmetab2mods[[mtb]])]
      topNmod.collector<-c(topNmod.collector,mod.tmp)
    }
    hashSStopNmetab2mods[[mtb]]<-topNmod.collector
    
  }
  
  
  
  #myRes<-list()
  
  myRes<-list()
  myRes[["sMod.vec"]]<-list()
  myRes[["topNmodules"]]<-list()
  myRes[["intListCat"]]<-list()
  myRes[["hMetab2keggModule"]]<-list()
  myRes[["hMetabTopNkeggModule"]]<-list()
  
  myRes[["sMod.vec"]]<-sMod.vec
  myRes[["topNmodules"]]<-topNmodules
  myRes[["intListCat"]]<-intListCat
  myRes[["hMetab2keggModule"]]<-hashSSmetab2mods
  myRes[["hMetabTopNkeggModule"]]<-hashSStopNmetab2mods
  
  return(myRes)
  #myRes[[tCat]][["intListCat"]]
}
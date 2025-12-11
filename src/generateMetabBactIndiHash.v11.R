# feeding this function with proc_res per single indi pair (i.e. "hea1_pat22")
# generating hash where key = metabolite_hea1_pat22
# value : the targeted bacteria in the transition category tCat together with info related to if they go up or down
generate_hash<-function(procresIndiPair,tCat,indiString){
library(stringr)
library(xtable)
library(hash)
  #@@
  #procresIndiPair<-procres_object
  MetabSelection<-procresIndiPair$final_variables_cmpds
  
  myRes<-list()
  list2xtable<-list()
  #@@
 #procres_catMatrix.listOfIndi<- proc_res
 #MetabSelection<-metabMappedInModX
   
  h_tCat<-hash()
   
  my_tCat_Hash<-list()
  
  my_tCat_Hash[[tCat]]<-list() #"No change"
  
 
  #@MetabSelection<-c("C00463","C00445","C00439")
  
 #for(i in 1:length(procres_catMatrix.listOfIndi)){
    #@@@
    #indiString<-names(procres_catMatrix.listOfIndi)[i]#paste('hea',i,sep = "")
    #indiString<-"hea32"
procres_catMatrix<-procresIndiPair$wSmatDiffCateg

wHat.tmp<-procresIndiPair$wHat  
wStart.tmp<-procresIndiPair$wStart
wShift.tmp<-wHat.tmp-wStart.tmp

mat.neg.tCat<-which(procres_catMatrix == tCat, arr.ind = TRUE)
keys_to_remove_tCat<-c()

for( key in MetabSelection){ 
    #my_tCat_Hash<-list()
  #@@@  
    #key="C00463"
    complex_key=paste(key, indiString,sep='_')
    
    cat("fill ",tCat, "\n")
     h_tCat[[complex_key]]<- colnames(procres_catMatrix)[mat.neg.tCat[rownames(mat.neg.tCat)%in%key,"col"]]# No change 12 
    mybactSel<-as.vector( h_tCat[[complex_key]])
    
    if(length(mybactSel)>0){UpOrDownInfo=sign(wShift.tmp)[mybactSel]
     h_tCat[[complex_key]]<-paste0(as.vector( h_tCat[[complex_key]]),'_',UpOrDownInfo)}
    
    
    if (  length( h_tCat[[complex_key]]) == 0) {
      keys_to_remove_tCat <- c(keys_to_remove_tCat, complex_key)
    }
    
  } # end for loop on key-> metab in $final_variables_cmpds
  
  cat("Remove entries where value is empty\n")
  cat("Adding UpOrDownInfo as component of hash values\n")
  ####################################################### 1
  cat("updating",tCat,"\n")
  #cat("updating hNegmoreNeg\n")
  cat("before\n")
  
  cat(length(keys(h_tCat)),"\n") 
  if(is.null(keys_to_remove_tCat)){
    next;
    #mybactSel<-as.vector(values(hNegmoreNeg))
    
    #if(length(mybactSel)>0){UpOrDownInfo=sign(wShift.tmp)[mybactSel]
    #values(hNegmoreNeg)<-paste0(as.vector(values(hNegmoreNeg)),'_',as.vector(UpOrDownInfo))}
    
    #my_tCat_Hash[[tCat]]<-h_tCat
    }else{
  del(keys_to_remove_tCat, h_tCat)
  cat("after\n")
  cat(length(keys(h_tCat)),"\n") 
  
  
  #my_tCat_Hash[[tCat]]<-h_tCat
  
  }
  
#}
 
#}# end of loop for individuals
  
 source("~/deconvolve_github_persicomaria/FULL/codechuncks/src/hash_to_latex_table.R") 
  
  #@@
  #list2xtable<-list()
  #for(ele in names(my_tCat_Hash)){
    
    
    cat("start deriving raw data for transition category:",tCat,"\n")
    list2xtable[[tCat]]<-list()
    #df.tmp <- hash_to_latex_table(my_tCat_Hash[[ele]], return_xtable = FALSE)
    #head(df)
    #@@
    df.tmp <- hash_to_latex_table(h_tCat, return_xtable = FALSE)# my_tCat_Hash[[ele]]
    
    
    list2xtable[[tCat]]<-df.tmp 
    cat("end deriving raw data for transition category:",tCat,"\n")
 # }
  
  
  # To get a data.frame instead
  #df1 <- hash_to_latex_table(my_tCat_Hash[["hNegmoreNeg"]], return_xtable = FALSE)
  #head(df)
  #list2xtable[["hNegmoreNeg"]]<-df1
  
  # To get a data.frame instead
  #df2 <- hash_to_latex_table(my_tCat_Hash[["hNeglessNeg"]], return_xtable = FALSE)
  #head(df)
  #list2xtable[["hNeglessNeg"]]<-df2
  
  #df2 <- hash_to_latex_table(my_tCat_Hash[["hPoslessPos"]], return_xtable = FALSE)
  #head(df)
  #list2xtable[["hPoslessPos"]]<-df2
  
  myRes[["my_tCat_Hash"]]<-list()
  myRes[["list2xtable"]]<-list()
  
  myRes[["my_tCat_Hash"]]<-h_tCat#my_tCat_Hash
  myRes[["list2xtable"]]<-list2xtable
  
  return(myRes)
  #keys(my_tCat_Hash[["h0Pos"]])
}


#values(h0Neg)

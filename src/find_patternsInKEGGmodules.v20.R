# I have as output of proc_res 
# it can be a list with results from multiple indi or it can contains an outoput result from a single indi
# proc_res$cat.matrix.list
# sdp stands for single deconvolute pair
find_MetaboBactIndi_patterns<-function(procres_object,
                                       ExpFlag,
                                       tCat,
                                       indiPairString,
                                       sdp.targeted.cmpds,
                                       sdp.targeted.bact,
                                       keggModuleData){# 
 
  #indiPairString<-names(procres_object)
  
  #IndiInCohortRangeOrIndex<-1 # 1:6
  #procres_object <- my_input_proc_res#
  #TransitionCategory<- "0Pos"
#tCat<-TransitionCategory
  #keggModuleDataListOf3Slots[["metabs2mod"]]<-compoundsInkeggModID
  #keggModuleDataListOf3Slots[["modID2modDesc2Path"]]<-Module_Names.df
  #keggModuleDataListOf3Slots[["metab2mods"]]<-hashmetab2mods
  
  #names(procres_object)
  #IndiInCohortRangeOrIndex<-1:32
  #ModulesSet<-keggModuleData[[1]]
  #compoundsInkeggModID<-keggModuleData[[2]]
 
  # ,cmpThres=20
  source("~/deconvolve_github_persicomaria/FULL/codechuncks/src/generateMetabBactIndiHash.v11.R")
  library(dplyr)
  library(tidyr)
  library(stringr)
  library(purrr)
  
  
  # Function to get individuals per group
  get_individuals <- function(group_string, df) {
    # Split the semicolon-separated metabolites
    mets <- unlist(strsplit(group_string, ";"))
    
    # Filter df by metabolites
    inds <- df %>%
      filter(Metabolite %in% mets) %>%
      pull(Individual) %>%
      unique()
    
    # Collapse individuals with ;
    paste(inds, collapse = ";")
  }
  
  #@@@
  #tCat
  # Path to the cached file
  hash_file <- paste("./HashPlusXtable_tCat_",tCat,'_',indiPairString,".rda",sep="")
    #"DataRR/Res_TransitionCategory_singleIndiPair_listOfHashes_list2xtable.rda"
  
  # Check if file exists
  if (file.exists(hash_file)) {
    message("Loading cached hash structure...")
    load(hash_file)  # This will load the object(s) into the environment
  } else {
    message("Hash structure not found. Generating both single indi pair hash and final aggregated results hash...")

Res_TransitionCategory_singleIndiPair<-list()

#@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@
#for(i in 1:length(names(procres_object))){
  #indiPairString<-names(procres_object)[i]
  #proc_res<-procres_object[[indiPairString]]
#Res_TransitionCategory_singleIndiPair[["tables"]]<-list()

Res_TransitionCategory_singleIndiPair[[indiPairString]]<-generate_hash(procres_object,
                                                                       tCat,
                                                                       indiPairString#,
                                                                       #procres_object$final_variables_cmpds
                                                                       )# union.targeted.cmpds metabMappedInModX
#keys(Res_TransitionCategory_singleIndiPair$listOfH$hPosmorePos)
#values(Res_TransitionCategory_singleIndiPair$listOfH$hNegmoreNeg)
#Res_TransitionCategory_singleIndiPair$list2xtable$hPoslessPos
#

filename<-paste("./HashPlusXtable_tCat_",tCat,'_',ExpFlag,'_',indiPairString,".rda",sep="")
filepath<-paste("./",filename,sep="")
save(Res_TransitionCategory_singleIndiPair,file=filepath)
#"./DataRR/Res_TransitionCategory_singleIndiPairHash_list2xtable.rda")#Res_TransitionCategory_singleIndiPair_listOfHashes_list2xtable.rda

}##end for message 

return(Res_TransitionCategory_singleIndiPair)
}



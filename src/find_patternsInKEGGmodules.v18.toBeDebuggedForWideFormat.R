# I have as output of proc_res 
# it can be a list with results from multiple indi or it can contains an outoput result from a single indi
# proc_res$cat.matrix.list
# sdp stands for single deconvolute pair
find_MetaboBactIndi_patterns<-function(procres_object,
                                       tCat,
                                       indiPairString,
                                       sdp.targeted.cmpds,
                                       sdp.targeted.bact,
                                       keggModuleData){# 
 
  indiPairString<-names(procres_object)
  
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
  hash_file <- paste("./DataRR/Res_tCat_",tCat,'_',indiPairString,"_HashPlusXtable.rda",sep="")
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
                                                                       tCat#,
                                                                       #indiPairString,
                                                                       #procres_object$final_variables_cmpds
                                                                       )# union.targeted.cmpds metabMappedInModX
#keys(Res_TransitionCategory_singleIndiPair$listOfH$hPosmorePos)
#values(Res_TransitionCategory_singleIndiPair$listOfH$hNegmoreNeg)
#Res_TransitionCategory_singleIndiPair$list2xtable$hPoslessPos
#

filename<-paste("Res_tCat_",tCat,'_',indiPairString,"_HashPlusXtable.rda",sep="")
filepath<-paste("./DataRR/",filename,sep="")
save(Res_TransitionCategory_singleIndiPair,file=filepath)
#"./DataRR/Res_TransitionCategory_singleIndiPairHash_list2xtable.rda")#Res_TransitionCategory_singleIndiPair_listOfHashes_list2xtable.rda

}##end for message 

  
#} #end for message 

source("./src/getMetabolitesMappedOnKeggModules.v3.R") # tCat,metabInTransitionCategory,N

Res_TransitionCategory_singleIndiPairWideFormat<-list()
Res_TransitionCategory_singleIndiPairWideFormatBis<-list()


#for(tCat in names(Res_TransitionCategory_singleIndiPair$listOfH)[-1]){
  Res_TransitionCategory_singleIndiPairWideFormat[[tCat]]<-list()
  Res_TransitionCategory_singleIndiPairWideFormatBis[[tCat]]<-list()
  #@@
  #tCat="h0Pos"
  
  #newele=gsub("^h","",tCat) 
  #cat(newele,"\n")
  
  #explore comb transCategory_bacterium, 
  #then get metabolites for this combination 
  #then do the mapping of these metabs on kegg modules def
  # then get the top N enriched kegg modules
  # then build a small data frame module centric for this specific bacterium where metabs and indi are collapsed in strings of metabs and indi 

  
#@@@@@@@@@@@@@@@@@@@@ something like table 3 in overleaf ?????????????????????????????
  for(bact in union.targeted.bact){
    cat(bact,"\n")
    # read all hash file
    # define superKey: metab _ indiPair ("C00123_hea3_pat11")
    # define associated bact for transition category tCat
    
  }
  myVec.tmp=Res_TransitionCategory_singleIndiPair[["list2xtable"]][[tCat]][,"Bacterium"]
  #length(myVec.tmp)
  
  toFinalDFperTransCat<-list()
  for(bact in unique(myVec.tmp) ){ 
    
    toFinalDFperTransCat[[bact]]<-list()
    #@@
    #bact="469618_1"
    ssDF.tmp=Res_TransitionCategory_singleIndiPair[["list2xtable"]][[tCat]][myVec.tmp%in%bact,]
    #numBactRep=dim(ssDF.tmp)[1]
    
    clpsStringMetabs=unique(ssDF.tmp[,"Metabolite"])
    #Info2=paste0(clpsStringMetabs,collapse=";")
    
    res.metab.keggmod<-getMetabolitesMappedOnKeggModules(tCat,clpsStringMetabs,5,keggModuleData)
    #temp=res.metab.keggmod[[tCat]][["intListCat"]][[tCat]]
    #collapsed <- sapply(temp, function(x) paste(temp$x, collapse = ";"))
    #names(res.metab.keggmod)
    # Extract the sublist
    temp <- res.metab.keggmod[["intListCat"]]# res.metab.keggmod[["hMetabTopNkeggModule"]]
    
    #updatedMetabSet=unique(as.vector(unlist(temp)))
    #target_mets <- c("C00022", "C00036", "C00122", "C00026")
    
    #filtered_df <- ssDF.tmp %>%
      #filter(Metabolite %in% updatedMetabSet) %>%
      #group_by(Metabolite) %>%
      #summarise(Individuals = paste(unique(Individual), collapse = ";")) %>%
      #ungroup()
    
    #logicalVec=ssDF.tmp[,"Metabolite"]%in%updatedMetabSet
    #clpsStringIndi=ssDF.tmp[,"Individual"][]
    
    # collapsing metabolites based on their mapping with top N kegg modules
    collapsed <- sapply(temp, function(x) paste(x, collapse = ";"))
    
    # Convert to a data frame
    temp_df <- data.frame(collapsed_column = collapsed, stringsAsFactors = FALSE)
    # Collapse each element (sublist of compounds) with ";"
    #metabolites  <- sapply(temp, function(x) paste(x, collapse = ";"))
    
    
    ######## collapsing individuals by metabolite_groups
    
    metabolite_groups<-as.character(temp_df[,"collapsed_column"])
    individuals_collapsed <- sapply(metabolite_groups, get_individuals, df = ssDF.tmp)
    
    # Combine into a data frame
    result_indiCollapsedBy_metabolite_groups <- data.frame(
      Metabolite_Group = metabolite_groups,
      Individuals = as.vector(individuals_collapsed),
      stringsAsFactors = FALSE
    )
    
    # View the result
    #print(result_indiCollapsedBy_metabolite_groups)
    
    stopifnot(identical(
      as.vector(result_indiCollapsedBy_metabolite_groups[,"Metabolite_Group"]),
              as.vector(temp_df[,"collapsed_column"])
      )
    )
              
    # Convert to a data frame
    result_df <- data.frame(keggModulesIDs=rownames(temp_df),
                            collapsed_metabolites = as.character(temp_df[,"collapsed_column"]),
                            transCat=rep(tCat,len=length(rownames(temp_df))),
                            bacteria=stringr::str_split_fixed(rep(bact,len=length(rownames(temp_df))),"_",2)[,1],
                            relAbuBactUpOrDown=stringr::str_split_fixed(rep(bact,len=length(rownames(temp_df))),"_",2)[,2],
                            result_indiCollapsedBy_metabolite_groups[,"Individuals"],
                            stringsAsFactors = FALSE)
    
    # View result
    toFinalDFperTransCat[[bact]]<-result_df # Res_TransitionCategory_singleIndiPairWideFormat[[tCat]]
    
  }# end for bact unique
  
  df2latexOrCSVfile <- do.call(rbind,toFinalDFperTransCat )
  
  # mkdir CSV_todaysDate
  
  # mkdir LATEX_todaysDate
  
  #bactSetTransCat=unique(stringr::str_split_fixed(as.vector(myDF.tmp[,"Bacterium"][bact]),"_",2)[,2])

Res_TransitionCategory_singleIndiPairWideFormat[[tCat]]<-df2latexOrCSVfile
cat("for transition category",tCat,"\n")
cat("end deriving WF type one\n")
###################################### another point of view: metab centric per trans cat ##############################
myHashForWideFormatBisModules<-hash()


myHashForWideFormatBisBact<-hash()
#myHashForWideFormatBisBact[[parts[1]]]<-bact.collector

myHashForWideFormatBisIndi<-hash()
#myHashForWideFormatBisIndi[[parts[1]]]<-myIndi

bact.collector<-c()
indi.collector<-c()

results <- data.frame(
  Metabolite = character(),
  Bacteria = character(),
  Individuals = character(),
  Modules = character(),
  stringsAsFactors = FALSE
)

##################################
complexkeysPerTCAT=keys(Res_TransitionCategory_singleIndiPair$listOfH[[tCat]])
metabkeysPerTCAT=unique(stringr::str_split_fixed(keys(Res_TransitionCategory_singleIndiPair$listOfH[[tCat]]),"_",2)[,1])

#dataframe.tmp=as.data.frame(values(Res_TransitionCategory_singleIndiPair$listOfH[[tCat]]))
for(metab in metabkeysPerTCAT){
  
  ss.tmp=complexkeysPerTCAT[grep(metab,complexkeysPerTCAT)]
  individual2metab=unique(stringr::str_split_fixed(ss.tmp,"_",2)[,2])
  
  myHashForWideFormatBisIndi[[metab]]<-paste0(individual2metab,";",collapse = "")
  
  for(x in ss.tmp){
    #parts <- strsplit(complexKey, "_")[[1]]
    
    #key2check<-paste(parts[1],'_hea',x,sep="")
    #inditobeIncluded.check<-paste('hea',x,sep="")
    
    #if(has.key(key2check,Res_TransitionCategory_singleIndiPair$listOfH[[tCat]])){
      
      #indi.collector<-c(indi.collector,inditobeIncluded.check)
      bact.collector<-c(bact.collector,Res_TransitionCategory_singleIndiPair$listOfH[[tCat]][[x]])
  }
  
  
  bact.collector<-unique(bact.collector)
  
  myHashForWideFormatBisBact[[metab]]<-paste0(bact.collector,";",collapse = "")
  myHashForWideFormatBisModules[[metab]]<-paste0(res.metab.keggmod[["hMetabTopNkeggModule"]][[metab]],";",collapse = "")
  
  #check done 12-5-25 unique(stringr::str_split(DF2latexOrCSVlongFwideF1wF2$WF2$h0Pos[109,"Bacteria"],";")[[1]])
  rows <- data.frame(
    Metabolite = metab,#rep(metabolite, length(bacteria)),
    Bacteria = myHashForWideFormatBisBact[[metab]],#bacteria,
    Individuals = myHashForWideFormatBisIndi[[metab]],#rep(individual, length(bacteria)),
    Modules = myHashForWideFormatBisModules[[metab]],
    stringsAsFactors = FALSE
  )
  results <- rbind(results, rows)
  
  
  }

Res_TransitionCategory_singleIndiPairWideFormatBis[[tCat]]<- results  
cat("for transition category",tCat,"\n")
cat("end deriving Wide Format type two\n")

#} # end for tCat elements (13)
myRes<-list()
myRes[["WF1"]]<-list()
myRes[["WF2"]]<-list()

myRes[["WF1"]]<-Res_TransitionCategory_singleIndiPairWideFormat
  myRes[["WF2"]]<-Res_TransitionCategory_singleIndiPairWideFormatBis
#metabInCat_PosmorePos=stringr::str_split_fixed(keys(Res_TransitionCategory_singleIndiPair$listOfH$hPosmorePos),"_",2)[,1]
#res.metab.mod<-getMetabolitesMappedOnKeggModules("PosmorePos",metabInCat_PosmorePos,10)
#res.metab.mod[["sortVec"]]
#res.metab.mod[["topNmodIDs"]]
# I will use this result to restrict the latex table (the metab belonging to the intersection)
# outputting csv files for each transition category
#return(Res_TransitionCategory_singleIndiPairWideFormat)
return(myRes)

}



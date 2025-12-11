# I have as output of proc_res 
# it can be a list with results from multiple indi or it can contains an outoput result from a single indi
# proc_res$cat.matrix.list
find_MetaboBactIndi_patterns<-function(procres_dcvt,IndiInCohortRangeOrIndex,keggModuleData){# 
  
  #keggModuleDataListOf3Slots[["metabs2mod"]]<-compoundsInkeggModID
  #keggModuleDataListOf3Slots[["modID2modDesc2Path"]]<-Module_Names.df
  #keggModuleDataListOf3Slots[["metab2mods"]]<-hashmetab2mods
  
  #names(procres_dcvt)
  #IndiInCohortRangeOrIndex<-1:32
  #ModulesSet<-keggModuleData[[1]]
  #compoundsInkeggModID<-keggModuleData[[2]]
 
  # ,cmpThres=20
  
  library(dplyr)
  library(tidyr)
  library(stringr)
  library(purrr)
  ####################################################################
  #IndiInCohortRangeOrIndex=1:32
  # IndiInCohortRangeOrIndex=c(1,23,32) # 1:5
  if (is.numeric(IndiInCohortRangeOrIndex)) {
    if (length(IndiInCohortRangeOrIndex) == 1) {
      proc_res=procres_dcvt[[paste("hea",IndiInCohortRangeOrIndex,sep = "")]]  # single element
    } else {
      proc_res=procres_dcvt[paste("hea",IndiInCohortRangeOrIndex,sep = "")]    # sublist
    }
  } else {
    stop("IndiInCohortRangeOrIndex must be numeric index or range.")
  }
  #####################################################
  #names(proc_res)
  union.bact<-c()
  union.targeted.bact<- unique(unlist(lapply(1:length(names(proc_res)), function(i) {#
    heaString<-names(proc_res)[i];
    proc_restmp<-proc_res[[heaString]]
    idx.hats<-grep("_hat" ,proc_restmp$finalSelectionOfBacteria)
    bact.tmp<-proc_restmp$finalSelectionOfBacteria[idx.hats]
    union.bact<-c(union.bact,bact.tmp)
    return(union.bact);
  }
  
  )
  )
  )
  #union.targeted.bact
  
  union.cmpds<-c()
  union.targeted.cmpds<- unique(unlist(lapply(1:length(names(proc_res)), function(i) {#
    heaString<-names(proc_res)[i];
    proc_restmp<-proc_res[[heaString]]
    tmp.cmpds<-proc_restmp$final_variables_cmpds
    #bact.tmp<-proc_res[[heaString]]$final_variables_cmpds
    union.cmpds<-c(union.cmpds,tmp.cmpds)
    return(union.cmpds);
  }
  
  )
  )
  )
  #union.targeted.cmpds
  
  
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
  
  # Path to the cached file
  hash_file <- "DataRR/listOfRes_listOfHashes_list2xtable.rda"
  
  # Check if file exists
  if (file.exists(hash_file)) {
    message("Loading cached hash structure...")
    load(hash_file)  # This will load the object(s) into the environment
  } else {
    message("Hash structure not found. Generating it...")
  
  

#listOfH=list()
  #res.metab.mod<-getMetabolitesMappedOnKeggModules()
  #metabMappedInModX <- res.metab.mod[[1]]
  #targetedModules <- res.metab.mod[[2]]

#metabMappedInModX<-c("C00463" ,"C00445", "C00439")
source("./src/generateMetabBactIndiHash.v8.R")
listOfRes<-list()
# this is quite interesting in the view of understanding our tool
#updating hPosNeg
#993 
#after
#0 
#updating hNegPos
#993 
#0 

#listOfRes[["tables"]]<-list()
listOfRes<-generate_hash(proc_res,union.targeted.cmpds)# union.targeted.cmpds metabMappedInModX
 #keys(listOfRes$listOfH$hPosmorePos)
 #values(listOfRes$listOfH$hNegmoreNeg)
 #listOfRes$list2xtable$hPoslessPos
#
save(listOfRes,file="./DataRR/listOfRes_listOfHashes_list2xtable.rda")#listOfRes_listOfHashes_list2xtable.rda

} # end for case where hash data must be created
source("./src/getMetabolitesMappedOnKeggModules.v3.R") # tCat,metabInTransitionCategory,N

listOfResWideFormat<-list()
listOfResWideFormatBis<-list()

for(tCat in names(listOfRes$listOfH)[-1]){
  listOfResWideFormat[[tCat]]<-list()
  listOfResWideFormatBis[[tCat]]<-list()
  #@@
  #tCat="h0Pos"
  
  #newele=gsub("^h","",tCat) 
  #cat(newele,"\n")
  
  #explore comb transCategory_bacterium, 
  #then get metabolites for this combination 
  #then do the mapping of these metabs on kegg modules def
  # then get the top N enriched kegg modules
  # then build a small data frame module centric for this specific bacterium where metabs and indi are collapsed in strings of metabs and indi 
  
  myVec.tmp=listOfRes[["list2xtable"]][[tCat]][,"Bacterium"]
  #length(myVec.tmp)
  
  toFinalDFperTransCat<-list()
  for(bact in unique(myVec.tmp) ){ 
    
    toFinalDFperTransCat[[bact]]<-list()
    #@@
    #bact="469618_1"
    ssDF.tmp=listOfRes[["list2xtable"]][[tCat]][myVec.tmp%in%bact,]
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
    toFinalDFperTransCat[[bact]]<-result_df # listOfResWideFormat[[tCat]]
    
  }# end for bact unique
  
  df2latexOrCSVfile <- do.call(rbind,toFinalDFperTransCat )
  
  # mkdir CSV_todaysDate
  
  # mkdir LATEX_todaysDate
  
  #bactSetTransCat=unique(stringr::str_split_fixed(as.vector(myDF.tmp[,"Bacterium"][bact]),"_",2)[,2])

listOfResWideFormat[[tCat]]<-df2latexOrCSVfile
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
complexkeysPerTCAT=keys(listOfRes$listOfH[[tCat]])
metabkeysPerTCAT=unique(stringr::str_split_fixed(keys(listOfRes$listOfH[[tCat]]),"_",2)[,1])

#dataframe.tmp=as.data.frame(values(listOfRes$listOfH[[tCat]]))
for(metab in metabkeysPerTCAT){
  
  ss.tmp=complexkeysPerTCAT[grep(metab,complexkeysPerTCAT)]
  individual2metab=unique(stringr::str_split_fixed(ss.tmp,"_",2)[,2])
  
  myHashForWideFormatBisIndi[[metab]]<-paste0(individual2metab,";",collapse = "")
  
  for(x in ss.tmp){
    #parts <- strsplit(complexKey, "_")[[1]]
    
    #key2check<-paste(parts[1],'_hea',x,sep="")
    #inditobeIncluded.check<-paste('hea',x,sep="")
    
    #if(has.key(key2check,listOfRes$listOfH[[tCat]])){
      
      #indi.collector<-c(indi.collector,inditobeIncluded.check)
      bact.collector<-c(bact.collector,listOfRes$listOfH[[tCat]][[x]])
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

listOfResWideFormatBis[[tCat]]<- results  
cat("for transition category",tCat,"\n")
cat("end deriving Wide Format type two\n")

} # end for tCat elements (13)
myRes<-list()
myRes[["WF1"]]<-list()
myRes[["WF2"]]<-list()

myRes[["WF1"]]<-listOfResWideFormat
  myRes[["WF2"]]<-listOfResWideFormatBis
#metabInCat_PosmorePos=stringr::str_split_fixed(keys(listOfRes$listOfH$hPosmorePos),"_",2)[,1]
#res.metab.mod<-getMetabolitesMappedOnKeggModules("PosmorePos",metabInCat_PosmorePos,10)
#res.metab.mod[["sortVec"]]
#res.metab.mod[["topNmodIDs"]]
# I will use this result to restrict the latex table (the metab belonging to the intersection)
# outputting csv files for each transition category
#return(listOfResWideFormat)
return(myRes)

}



CohortLevelWrapper_find_MetaboBactIndi_patterns<-function(tCat,singlePair=NULL,subsetOrFull="all",path){

source("~/deconvolve_github_persicomaria/FULL/codechuncks/src/find_patternsInKEGGmodules.v19.R") # tCat,metabInTransitionCategory,N
#path<-"./toy_test_exportWorkflow_singlePair"
if(!is.null(singlePair)){
  files <- list.files(
    path = path,#"./",
    pattern = "\\.rda$",
    full.names = TRUE
  )
  
  if(length(files) !=1){
    stop("Invalid value for 'singlePair' ",
         singlePair,
         ".You requested the 'Association Analysis ' for a single deconvolute pair")
  }else{
    cat("processing single pair deconvoluted\n")
    proc_res_names <- regmatches(
      files,
      regexpr("([A-Za-z]+\\d+_[A-Za-z]+\\d+)(?=\\.rda$)", files, perl = TRUE)
    )
    indiPairString<-proc_res_names
    
    # just run find_pattern
    #for (i in seq_along(files)) {
      temp_env <- new.env()
      load(files, envir = temp_env)
      
      if ("result2" %in% ls(temp_env)) {
        my_input_proc_res<- temp_env$result2
      } else {
        warning(paste("File", files, "did not contain object 'result2'"))
      }
    #}
    procres_object<-my_input_proc_res
    
    hash.tCat.tmp<-find_MetaboBactIndi_patterns(procres_object,
                                                tCat,
                                                indiPairString,
                                                procres_object$final_variables_cmpds,
                                                procres_object$finalSelectionOfBacteria,
                                                keggModuleData)
    
    
    
  }
    
}else if(is.null(singlePair)){
  cat("generating hashes for multiple experiment-trajectories\n")
  #@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@
  # Step 1: List all .rda files
  files <- list.files(
    path = path,
    pattern = "\\.rda$",
    full.names = TRUE
  )
  
  # Step 2: Extract "suffixNumber_suffixNumber" from filenames
  proc_res_names <- regmatches(
    files,
    regexpr("([A-Za-z]+\\d+_[A-Za-z]+\\d+)(?=\\.rda$)", files, perl = TRUE)
  )
  
  # Step 3: Load each file into a temporary environment and extract 'result2'
  my_input_proc_res <- list()
  
  for (i in seq_along(files)) {
    temp_env <- new.env()
    load(files[i], envir = temp_env)
    
    if ("result2" %in% ls(temp_env)) {
      my_input_proc_res[[proc_res_names[i]]] <- temp_env$result2
    } else {
      warning(paste("File", files[i], "did not contain object 'result2'"))
    }
  }
  
  ########## another solution that should fix the misleading warning message 
  # requires having already files(by list.files) and proc_res_names(by regex on files )
  # Initialize
  my_input_proc_res <- list()
  load_log <- data.frame(
    file = files,
    name = proc_res_names,
    loaded = FALSE,
    stringsAsFactors = FALSE
  )
  
  # Loop through files
  for (i in seq_along(files)) {
    temp_env <- new.env()
    
    # Load and capture names of objects loaded
    loaded_names <- load(files[i], envir = temp_env)
    
    if ("result2" %in% loaded_names) {
      my_input_proc_res[[proc_res_names[i]]] <- temp_env$result2
      load_log$loaded[i] <- TRUE
    } else {
      message(sprintf("Skipping file: %s (no result2 in loaded objects)", files[i]))
    }
  }
  
# derive union of bact
# derive union of cmpds 
  #####################################################
#proc_res<-my_input_proc_res[[names(my_input_proc_res)[i]]]
  
  proc_res<-my_input_proc_res
  
  union.bact<-c()
  union.targeted.bact<- unique(unlist(lapply(1:length(names(proc_res)), function(i) {#
    indiPairString<-names(proc_res)[i];
    proc_restmp<-proc_res[[indiPairString]]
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
    indiPairString<-names(proc_res)[i];
    proc_restmp<-proc_res[[indiPairString]]
    tmp.cmpds<-proc_restmp$final_variables_cmpds
    #bact.tmp<-proc_res[[indiPairString]]$final_variables_cmpds
    union.cmpds<-c(union.cmpds,tmp.cmpds)
    return(union.cmpds);
  }
  
  )
  )
  )
  #union.targeted.cmpds
  ####################################################################
  
  # derive the aggregated hash for a chosen transition category 
  
  
  ## deriving an aggregated hash for all indiPairs in proc_res_object?
  aggregatedHashForTcat[[tCat]]<-hash()
  for(metab in union.targeted.cmpds){
    cat(metab,"\n")
    # read all hash file
    # define superKey: metab _ indiPair ("C00123_hea3_pat11")
    # define associated bact for transition category tCat
    
  }
  
  
  #IndiInCohortRangeOrIndex=1:32
  # IndiInCohortRangeOrIndex=c(1,23,32) # 1:5
  #if (is.numeric(IndiInCohortRangeOrIndex)) {
  #  if (length(IndiInCohortRangeOrIndex) == 1) {
  #    proc_res=procres_object[[paste("hea",IndiInCohortRangeOrIndex,sep = "")]]  # single element
  #  } else {
  #    proc_res=procres_object[paste("hea",IndiInCohortRangeOrIndex,sep = "")]    # sublist
  #  }
  #} else {
  #  stop("IndiInCohortRangeOrIndex must be numeric index or range.")
  #}
  
for(i in 1:length(names(my_input_proc_res)) ){
  #i=6
  indiPairString<- names(my_input_proc_res)[i]
  cat(indiPairString,"\n")
  procres_object<-my_input_proc_res[[indiPairString]]
  
  
  hash.tCat.tmp<-find_MetaboBactIndi_patterns(procres_object,
                                              tCat,
                                             indiPairString,
                                             procres_object$final_variables_cmpds,
                                             procres_object$finalSelectionOfBacteria,
                                              keggModuleData)

}
}# end for full of partial number of deconvoluted pairs to be analised in search of associations 
  
}
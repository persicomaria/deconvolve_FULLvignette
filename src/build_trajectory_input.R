build_trajectory_input <- function(
    input_dir = "inputDataForTrajectoryAnalysis",
    metabolite_name = "D-Galactose",
    kegg_id = "C00124",
    output_file = "trajectory_combined_input.csv"
) {
  
  library(dplyr)
  library(stringr)
  library(readr)
  library(purrr)
  
  files <- list.files(input_dir, full.names = TRUE)
  
  bacteria_files <- files[str_detect(files, "_bacteria\\.csv$")]
  metabolite_files <- files[str_detect(files, "_metabolites\\.csv$")]
  
  # helper to extract individual id
  get_id <- function(x) {
    str_extract(basename(x), "hea\\d+_pat\\d+")
  }
  
  results <- map_dfr(bacteria_files, function(bact_file) {
    
    id <- get_id(bact_file)
    metab_file <- metabolite_files[str_detect(metabolite_files, id)]
    
    if (length(metab_file) == 0) return(NULL)
    
    # load data
    bact <- read_csv(bact_file, show_col_types = FALSE)
    metab <- read_csv(metab_file, show_col_types = FALSE)
    
    # select metabolite of interest
    metab_row <- metab %>%
      filter(metabolite == metabolite_name | kegg_id == kegg_id)
    
    if (nrow(metab_row) == 0) return(NULL)
    
    # keep only distance columns from metabolite
    metab_dist <- metab_row %>%
      select(
        distance_dref_dhat,
        distance_dref_dstart,
        distance_dstart_dhat
      )
    
    # rename metabolite columns
    metab_dist <- metab_dist %>%
      rename_with(
        ~ paste0(.x, "_", metabolite_name, "_", kegg_id)
      )
    
    # combine with bacteria table
    bact %>%
      mutate(individual_id = id) %>%
      bind_cols(metab_dist[rep(1, nrow(bact)), ]) %>%
      select(
        individual_id,
        bacteria,
        distance_what_wstart,
        distance_what_wref,
        distance_wref_wstart,
        everything()
      )
  })
  
  write_csv(results, output_file)
  return(results)
}

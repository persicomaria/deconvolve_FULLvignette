source("./src/mofa_dGRNLR_view_selection.v3.R")

str(vec_store)

result <- select_best_mofa_views(
     vec_store        = vec_store,
     MIN_NONZERO      = 3,
     TOP_N_FEATURES   = 10000,
     N_FACTORS        = 10,
     HC_K             = 7,
     SEED             = 42,
     outfile_A        = "mofa_optionA.hdf5",
     outfile_B        = "mofa_optionB.hdf5"
   )

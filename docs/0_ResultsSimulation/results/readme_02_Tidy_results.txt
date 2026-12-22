Chapter 0_ResultsSimulation, document 02_Tidy_results.qmd

simulation_summary.csv             one row per community and dictionary scenario: status, errors (predErr, estErr), kHat, taxon recall and precision, dictionary size, fraction deleted, SCORE and MINS summaries
solution_abundance_summary.csv     one row per successful solution: number of estimated taxa above abundance cut-offs and number of taxa carrying 50, 90, 95 and 99 % of the abundance
deconvolution_results.tar          the 12 raw deconvolution_<distribution>_k<k>.rds files (xz-compressed) from 01_Simulations.qmd. The repository keeps this archive instead of the .rds files. Unpack it before running 02_Tidy_results.qmd from a fresh copy: in this folder run  tar -xf deconvolution_results.tar
sessionInfo_02_Tidy_results.txt    R environment of the last run of 02_Tidy_results.qmd

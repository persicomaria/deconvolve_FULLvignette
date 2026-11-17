export_latex_Table_B <- function(df_table_a,
                                 traj_b_path,
                                 traj_c_summary_path,
                                 target_factor,
                                 tol = 1e-6) {

  factor_title <- toupper(gsub("Factor", "Factor ", target_factor))

  traj_b_df <- read.csv(traj_b_path, row.names = 1, check.names = FALSE)
  colnames(traj_b_df) <- gsub("^relAbu_distanceSummary_allPairs_", "", colnames(traj_b_df))

  traj_c_summary <- read.csv(traj_c_summary_path, row.names = 1, check.names = FALSE)
  colnames(traj_c_summary) <- tolower(colnames(traj_c_summary))

  cat("\\begin{table*}[h!]\n\\centering\n\\begin{threeparttable}\n")
  cat(sprintf("\\caption{\\textbf{Table B (%s) -- Individual Compositional-Shift Profile.} ", factor_title))
  cat("Specific shift for the driver sample and the distribution across the remaining cohort (otherShiftCounts fixed order: \\texttt{Increased;Decreased;Removed;NoChange;Extras}; total count = 31).}\n")
  cat(sprintf("\\label{tab:bact_%s}\n", tolower(target_factor)))
  cat("\\resizebox{\\textwidth}{!}{%\n\\begin{tabular}{llcc}\n\\toprule\n")

  cat(sprintf("\\multicolumn{4}{c}{\\textbf{\\Large TABLE B -- MICROBIOME PROFILE (ASSOCIATED TO %s)}} \\\\\n", factor_title))
  cat("\\midrule\n")
  cat("\\textbf{sample} & \\textbf{feature\\_bact} & \\textbf{shift\\_label\\_for\\_indi} & \\textbf{otherShiftCounts} \\\\\n\\midrule\n")

  for (i in 1:nrow(df_table_a)) {
    curr_sample <- as.character(df_table_a$Sample_ID[i])
    curr_taxon  <- as.character(df_table_a$Taxon_ID[i])
    clean_sample <- gsub("_", "\\\\_", curr_sample)

    # 1. Precise Trajectory B Lookup
    indi_shift <- "NoChange"
    taxon_row_idx <- grep(paste0("\\b", curr_taxon, "\\b"), rownames(traj_b_df))
    if (length(taxon_row_idx) == 0) {
      taxon_row_idx <- grep(curr_taxon, rownames(traj_b_df), fixed = TRUE)
    }

    if (length(taxon_row_idx) > 0 && curr_sample %in% colnames(traj_b_df)) {
      val <- traj_b_df[taxon_row_idx[1], curr_sample]
      if (val > tol) indi_shift <- "Increased"
      else if (val < -tol) indi_shift <- "Decreased"
    }

    # 2. Trajectory C Lookup
    counts_str <- "N/A"
    full_taxon_display <- curr_taxon
    summary_row_idx <- grep(paste0("\\b", curr_taxon, "\\b"), rownames(traj_c_summary))
    if (length(summary_row_idx) == 0) {
      summary_row_idx <- grep(curr_taxon, rownames(traj_c_summary), fixed = TRUE)
    }

    if (length(summary_row_idx) > 0) {
      r_idx <- summary_row_idx[1]
      s_row <- traj_c_summary[r_idx, ]

      # Retrieve full taxon string (e.g. "Bacteroides uniformis (411470)")
      full_taxon_display <- rownames(traj_c_summary)[r_idx]

      n_inc <- ifelse("increased" %in% colnames(s_row), s_row[["increased"]], 0)
      n_dec <- ifelse("decreased" %in% colnames(s_row), s_row[["decreased"]], 0)
      n_rem <- ifelse("removed"   %in% colnames(s_row), s_row[["removed"]], 0)
      n_ext <- ifelse("extra"     %in% colnames(s_row), s_row[["extra"]], 0)
      n_noc <- max(0, 32 - (n_inc + n_dec + n_rem + n_ext))

      if (indi_shift == "Increased") n_inc <- max(0, n_inc - 1)
      if (indi_shift == "Decreased") n_dec <- max(0, n_dec - 1)
      if (indi_shift == "Removed")   n_rem <- max(0, n_rem - 1)
      if (indi_shift == "Extras")    n_ext <- max(0, n_ext - 1)
      if (indi_shift == "NoChange")  n_noc <- max(0, n_noc - 1)

      counts_str <- paste(n_inc, n_dec, n_rem, n_noc, n_ext, sep = ";")
    }

    clean_taxon_disp <- gsub("_", "\\\\_", full_taxon_display)

    cat(sprintf("%s & \\hypertarget{bact-%s-%s}{%s} & \\texttt{%s} & \\texttt{%s} \\\\\n",
                clean_sample, target_factor, curr_taxon, clean_taxon_disp,
                indi_shift, counts_str))
  }

  cat("\\bottomrule\n\\end{tabular}%\n}\n\\end{threeparttable}\n\\end{table*}\n\n")
}



export_latex_Table_C <- function(df_table_a,
                                 dshifts_csv_path,
                                 target_factor,
                                 kegg_to_name_vec = NULL) {

  factor_title <- toupper(gsub("Factor", "Factor ", target_factor))
  dshifts_df <- read.csv(dshifts_csv_path, row.names = 1, check.names = FALSE)
  categories_order <- c("PosmorePos", "PoslessPos", "NegmoreNeg", "NeglessNeg", "PosNeg", "NegPos")

  cat("\\begin{table*}[h!]\n\\centering\n\\begin{threeparttable}\n")
  cat(sprintf("\\caption{\\textbf{Table C (%s) -- Individual Transition-Category Profile.} ", factor_title))
  cat("Specific transition-category for the driver sample and the distribution across the remaining cohort (otherTransCatCounts fixed order: \\texttt{PosmorePos;PoslessPos;NegmoreNeg;NeglessNeg;PosNeg;NegPos}; total count = 31).}\n")
  cat(sprintf("\\label{tab:metab_%s}\n", tolower(target_factor)))
  cat("\\resizebox{\\textwidth}{!}{%\n\\begin{tabular}{llcc}\n\\toprule\n")

  cat(sprintf("\\multicolumn{4}{c}{\\textbf{\\Large TABLE C -- METABOLOMICS PROFILE (ASSOCIATED TO %s)}} \\\\\n", factor_title))
  cat("\\midrule\n")
  cat("\\textbf{sample} & \\textbf{linked\\_metabs} & \\textbf{transcat\\_label\\_for\\_indi} & \\textbf{otherTransCatCounts} \\\\\n\\midrule\n")

  for (i in 1:nrow(df_table_a)) {
    curr_sample   <- as.character(df_table_a$Sample_ID[i])
    curr_kegg     <- as.character(df_table_a$Metabolite_ID[i])
    clean_sample  <- gsub("_", "\\\\_", curr_sample)

    # 1. Resolve Chemical Name
    chemical_name <- curr_kegg
    if (!is.null(kegg_to_name_vec) && curr_kegg %in% names(kegg_to_name_vec)) {
      chemical_name <- kegg_to_name_vec[[curr_kegg]]
    }

    # 2. Format symmetrically as: "Chemical Name (KEGG ID)"
    if (chemical_name != curr_kegg) {
      metab_display <- sprintf("%s (%s)", chemical_name, curr_kegg)
    } else {
      metab_display <- curr_kegg
    }

    clean_metab_disp <- gsub("_", "\\\\_", metab_display)

    # 3. Row Lookup in dshifts_df using chemical_name
    metab_row_idx <- which(rownames(dshifts_df) == chemical_name)
    if (length(metab_row_idx) == 0) {
      metab_row_idx <- grep(chemical_name, rownames(dshifts_df), fixed = TRUE)
    }

    # 4. Column Lookup for Sample ID
    sample_col_idx <- which(colnames(dshifts_df) == curr_sample)
    if (length(sample_col_idx) == 0) {
      sample_col_idx <- grep(curr_sample, colnames(dshifts_df), fixed = TRUE)
    }

    if (length(metab_row_idx) > 0 && length(sample_col_idx) > 0) {
      r_idx  <- metab_row_idx[1]
      c_name <- colnames(dshifts_df)[sample_col_idx[1]]

      row_data <- dshifts_df[r_idx, ]
      indi_cat <- as.character(row_data[[c_name]])

      other_samples_data <- unlist(row_data[setdiff(colnames(dshifts_df), c_name)])
      counts <- table(factor(other_samples_data, levels = categories_order))
      counts_str <- paste(as.numeric(counts), collapse = ";")

      cat(sprintf("%s & \\hypertarget{metab-%s-%s}{%s} & \\texttt{%s} & \\texttt{%s} \\\\\n",
                  clean_sample, target_factor, curr_kegg, clean_metab_disp,
                  indi_cat, counts_str))
    } else {
      cat(sprintf("%s & \\hypertarget{metab-%s-%s}{%s} & \\textit{N/A} & \\textit{N/A} \\\\\n",
                  clean_sample, target_factor, curr_kegg, clean_metab_disp))
    }
  }

  cat("\\bottomrule\n\\end{tabular}%\n}\n\\end{threeparttable}\n\\end{table*}\n\n")
  cat("\\clearpage\n\n")
}

run_multiomics_pipeline <- function(master_table_a,
                                    traj_b_path = "trajHM_B.csv",
                                    traj_c_summary_path = "trajHM_C.csv",
                                    dshifts_csv_path = "myDshifts_categorical.csv",
                                    kegg_to_name_vec = NULL,
                                    export_TableB = TRUE,
                                    export_TableC = TRUE,
                                    output_csv_prefix = "Master_Table_A",
                                    output_tex_file = "Supplementary_Full_ABC.tex") {

  # Ensure file connections close safely on error
  on.exit(while (sink.number() > 0) sink())

  # Step 1: CSV Export
  csv_filename <- paste0(output_csv_prefix, "_All_Factors.csv")
  write.csv(master_table_a, csv_filename, row.names = FALSE)
  cat(sprintf("[1/2] Master Table A exported to CSV: '%s'\n", csv_filename))

  factors_present <- unique(master_table_a$Factor)

  # Step 2: LaTeX Generation
  sink(output_tex_file)

  cat("% ============================================================================\n")
  cat("% MULTI-OMICS SUPPLEMENTARY APPENDIX (TABLES A, B, C)\n")
  cat(sprintf("%% Generated automatically on %s\n", format(Sys.time(), "%Y-%m-%d %H:%M:%S")))
  cat("% ============================================================================\n\n")

  for (f_name in factors_present) {
    sub_table_a <- master_table_a %>% filter(Factor == f_name)

    if (nrow(sub_table_a) > 0) {
      export_latex_Table_A(sub_table_a, target_factor = f_name)

      if (export_TableB) {
        export_latex_Table_B(sub_table_a,
                             traj_b_path = traj_b_path,
                             traj_c_summary_path = traj_c_summary_path,
                             target_factor = f_name)
      }

      if (export_TableC) {
        export_latex_Table_C(sub_table_a,
                             dshifts_csv_path = dshifts_csv_path,
                             target_factor = f_name,
                             kegg_to_name_vec = kegg_to_name_vec)
      }
    }
  }

  sink()
  cat(sprintf("[2/2] Comprehensive LaTeX document generated: '%s'\n", output_tex_file))
}


run_multiomics_pipeline(
  master_table_a      = Master_Table_A_All_Factors,
  traj_b_path         = "trajHM_B.csv",
  traj_c_summary_path = "trajHM_C.csv",
  dshifts_csv_path    = "myDshifts_categorical.csv",
  kegg_to_name_vec    = CHEMnamsKEGGCMPD,
  export_TableB       = TRUE,
  export_TableC       = TRUE,
  output_tex_file     = "Supplementary_Full_ABC.tex"
)






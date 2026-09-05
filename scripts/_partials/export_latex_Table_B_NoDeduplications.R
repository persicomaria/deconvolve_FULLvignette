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

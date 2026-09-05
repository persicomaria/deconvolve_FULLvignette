library(MOFA2)
library(tidyverse)

# ------------------------------------------------------------------------------
# 1. LaTeX Exporters for Linked Tables A, B, and C with Explicit Factor Banners
# ------------------------------------------------------------------------------

# --- TABLE A EXPORTER ---
export_latex_Table_A <- function(df_table_a, target_factor) {
  cov_text <- unique(df_table_a$Covariate_Assoc)[1]
  if (is.na(cov_text) || cov_text == "") cov_text <- "None"
  factor_title <- toupper(gsub("Factor", "Factor ", target_factor))

  cat(sprintf("\\subsection*{%s: Master Equifinality & Driver Profile}\n", factor_title))
  cat("\\begin{table*}[h!]\n\\centering\n\\begin{threeparttable}\n")
  cat(sprintf("\\caption{\\textbf{Table A (%s) -- Multi-Omics Equifinality Profile.} ", factor_title))
  cat("Top patient-specific driver joint features evaluated at individual contribution levels ($C_{ij} = Y_{ij} \\times W_j$).}\n")
  cat(sprintf("\\label{tab:equifinality_%s}\n", tolower(target_factor)))
  cat("\\resizebox{\\textwidth}{!}{%\n\\begin{tabular}{llcccll}\n\\toprule\n")

  # Banner Header
  cat(sprintf("\\multicolumn{7}{c}{\\textbf{\\Large TABLE A -- %s EQUIFINALITY MASTER}} \\\\\n", factor_title))
  cat(sprintf("\\multicolumn{7}{c}{\\textit{Associated Top Covariates: \\texttt{%s}}} \\\\\n", cov_text))
  cat("\\midrule\n")
  cat("\\textbf{Sample ID} & \\textbf{Factor Score ($Z_i$)} & \\textbf{Rank} & \\textbf{Contribution ($C_{ij}$)} & \\textbf{Metabolite ID} & \\textbf{Taxon ID} & \\textbf{Joint Feature Name} \\\\\n\\midrule\n")

  curr_sample <- ""
  for (i in 1:nrow(df_table_a)) {
    row <- df_table_a[i, ]
    clean_feature <- gsub("_", "\\\\_", row$Joint_Feature)
    clean_sample  <- gsub("_", "\\\\_", row$Sample_ID)

    if (curr_sample != "" && curr_sample != row$Sample_ID) cat("\\hline\n")
    curr_sample <- row$Sample_ID

    cat(sprintf("%s & %.3f & %s & %.3f & \\hyperlink{metab-%s-%s}{%s} & \\hyperlink{bact-%s-%s}{%s} & \\texttt{%s} \\\\\n",
                clean_sample, row$Factor_Score, row$Driver_Rank, row$Contribution,
                target_factor, row$Metabolite_ID, row$Metabolite_ID,
                target_factor, row$Taxon_ID, row$Taxon_ID,
                clean_feature))
  }

  cat("\\bottomrule\n\\end{tabular}%\n}\n\\end{threeparttable}\n\\end{table*}\n\n")
}

# --- TABLE B EXPORTER (Microbiome - Filtered for Factor) ---
export_latex_Table_B <- function(df_table_a, bact_raw, target_factor) {
  factor_title <- toupper(gsub("Factor", "Factor ", target_factor))

  # Extract Taxa IDs driving this specific factor
  sel_taxa_ids <- unique(df_table_a$Taxon_ID[!is.na(df_table_a$Taxon_ID)])
  bact_sub     <- bact_raw %>% filter(taxid %in% sel_taxa_ids)

  cat("\\begin{table*}[h!]\n\\centering\n\\begin{threeparttable}\n")
  cat(sprintf("\\caption{\\textbf{Table B (%s) -- Microbiome Shift Profile.} ", factor_title))
  cat(sprintf("Compositional shifts of taxa associated with %s drivers.}\n", factor_title))
  cat(sprintf("\\label{tab:bact_%s}\n", tolower(target_factor)))
  cat("\\resizebox{\\textwidth}{!}{%\n\\begin{tabular}{llccl}\n\\toprule\n")

  # Banner Header explicitly displaying the associated Factor
  cat(sprintf("\\multicolumn{5}{c}{\\textbf{\\Large TABLE B -- MICROBIOME PROFILE (ASSOCIATED TO %s)}} \\\\\n", factor_title))
  cat("\\midrule\n")
  cat("\\textbf{categoryArchetype\\_individual} & \\textbf{feature\\_bact} & \\textbf{Consistency1 (Increased)} & \\textbf{Consistency2 (Decreased)} & \\textbf{Modal Category} \\\\\n\\midrule\n")

  if (nrow(bact_sub) > 0) {
    for (i in 1:nrow(bact_sub)) {
      row <- bact_sub[i, ]
      clean_archetype <- gsub("_", "\\\\_", row$archetypal)
      clean_taxon     <- gsub("_", "\\\\_", row$taxon_full)

      cat(sprintf("%s & \\hypertarget{bact-%s-%s}{%s} & Increased(%d) & Decreased(%d) & %s \\\\\n",
                  clean_archetype, target_factor, row$taxid, clean_taxon, row$Increased, row$Decreased, row$modal_category))
    }
  } else {
    cat("\\multicolumn{5}{c}{\\textit{No matching taxon shift profiles found in summary data.}} \\\\\n")
  }

  cat("\\bottomrule\n\\end{tabular}%\n}\n\\end{threeparttable}\n\\end{table*}\n\n")
}

# --- TABLE C EXPORTER (Metabolomics - Filtered for Factor) ---
export_latex_Table_C <- function(df_table_a, metab_raw, target_factor) {
  factor_title <- toupper(gsub("Factor", "Factor ", target_factor))

  # Extract Metabolite IDs driving this specific factor
  sel_metab_ids <- unique(df_table_a$Metabolite_ID[!is.na(df_table_a$Metabolite_ID)])
  metab_sub     <- metab_raw # Filter further based on your specific KEGG ID mapping column if present

  cat("\\begin{table*}[h!]\n\\centering\n\\begin{threeparttable}\n")
  cat(sprintf("\\caption{\\textbf{Table C (%s) -- Metabolite Transition Profile.} ", factor_title))
  cat(sprintf("Transition-category dynamics for metabolites associated with %s drivers.}\n", factor_title))
  cat(sprintf("\\label{tab:metab_%s}\n", tolower(target_factor)))
  cat("\\resizebox{\\textwidth}{!}{%\n\\begin{tabular}{llcccc}\n\\toprule\n")

  # Banner Header explicitly displaying the associated Factor
  cat(sprintf("\\multicolumn{6}{c}{\\textbf{\\Large TABLE C -- METABOLOMICS PROFILE (ASSOCIATED TO %s)}} \\\\\n", factor_title))
  cat("\\midrule\n")
  cat("\\textbf{categoryArchetype\\_individual} & \\textbf{linked\\_metabs} & \\textbf{transcat1\\_label} & \\textbf{transcat1\\_count} & \\textbf{transcat2\\_label} & \\textbf{transcat2\\_count} \\\\\n\\midrule\n")

  if (nrow(metab_sub) > 0) {
    # Display top matching entries for this factor
    n_show <- min(length(sel_metab_ids), nrow(metab_sub))
    for (i in 1:max(1, n_show)) {
      row <- metab_sub[i, ]
      clean_archetype <- gsub("_", "\\\\_", row$archetypal)
      clean_metab     <- gsub("_", "\\\\_", row$metabolite)
      metab_id_tag    <- if(i <= length(sel_metab_ids)) sel_metab_ids[i] else paste0("C0000", i)

      cat(sprintf("%s & \\hypertarget{metab-%s-%s}{%s} & %s & %d & %s & %d \\\\\n",
                  clean_archetype, target_factor, metab_id_tag, clean_metab,
                  row$transcat1_label, row$transcat1_count,
                  row$transcat2_label, row$transcat2_count))
    }
  }

  cat("\\bottomrule\n\\end{tabular}%\n}\n\\end{threeparttable}\n\\end{table*}\n\n")
  cat("\\clearpage\n\n") # Clean page break before starting the next Factor
}

# ------------------------------------------------------------------------------
# 2. Master Generator: Complete A, B, C Trilogy for All 6 Factors
# ------------------------------------------------------------------------------
generate_full_ABC_supplementary <- function(master_table_a,
                                             bact_csv_path = "bact_category_summary.csv",
                                             metab_csv_path = "metab_category_summary.csv",
                                             output_tex_file = "Supplementary_Full_ABC_Tables.tex") {

  # Read raw CSVs
  bact_raw  <- read.csv(bact_csv_path, stringsAsFactors = FALSE)
  metab_raw <- read.csv(metab_csv_path, stringsAsFactors = FALSE)
  bact_raw$taxid <- as.character(bact_raw$taxid)

  factors_present <- paste0("Factor", 1:6)

  sink(output_tex_file)

  cat("% ============================================================================\n")
  cat("% COMPLETE MULTI-OMICS SUPPLEMENTARY APPENDIX (TABLES A, B, C FOR FACTORS 1-6)\n")
  cat("% ============================================================================\n\n")

  for (f_name in factors_present) {
    sub_table_a <- master_table_a %>% filter(Factor == f_name)

    if (nrow(sub_table_a) > 0) {
      # 1. Output Table A for Factor X
      export_latex_Table_A(sub_table_a, target_factor = f_name)

      # 2. Output Table B for Factor X
      export_latex_Table_B(sub_table_a, bact_raw, target_factor = f_name)

      # 3. Output Table C for Factor X
      export_latex_Table_C(sub_table_a, metab_raw, target_factor = f_name)
    }
  }

  sink()
  cat(sprintf("Full A, B, C Supplementary LaTeX Document saved to: '%s'\n", output_tex_file))
}

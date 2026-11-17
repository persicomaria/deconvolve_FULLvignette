# =============================================================================
# whyThisAndNotThat.R
#
# PURPOSE: Compare two competing trajectories for the same source individual
#          (hea23_pat8  vs  hea23_pat11) and build hypotheses explaining why
#          the deconvolution algorithm preferred one over the other, using
#          KEGG-module step-level and taxon-level evidence.
#
# STRUCTURE:
#   PART 1 – Preamble  : run attribution for both pairs, save two CSV pairs
#   PART 2 – Analysis  : load CSVs, run 4-stage comparative analysis
#
# DEPENDENCIES: tidyverse, ggplot2, patchwork
#               kegg_driver_attribution_source.R (sourced below)
# =============================================================================

setwd("~/deconvolve_github_persicomaria/FULL/clean_codechuncks")
source("src/kegg_driver_attribution_source.R")

library(tidyverse)
library(ggplot2)
library(patchwork)

# ── Shared constants ──────────────────────────────────────────────────────────
COVERAGE_THRESHOLD <- 0.8
BASE_DIR <- "/home/maria/deconvolve_github_persicomaria/FULL/codechuncks/ReverseB_Smat_18Sept2025"
OUT_DIR  <- "output/attribution"
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

# The two pairs we are comparing
PAIR_BETTER <- "hea23_pat11"   # lower  prediction error
PAIR_WORSE  <- "hea23_pat8"    # higher prediction error

PAIRS <- c(PAIR_WORSE, PAIR_BETTER)

# ── Build error_df from pred_err_matrix + meta_df ────────────────────────────
# pred_err_matrix : rows = source (hea*), columns = target (pat* or hea*)
#                   access as pred_err_matrix["hea23", "pat8"]
# meta_df         : one row per best pair, columns include pred_err, CRC_stage
#                   rownames are pair_ids (e.g. "hea23_pat11")

stopifnot(exists("pred_err_matrix"),
          exists("meta_df"),
          all(c("pred_err", "CRC_stage") %in% names(meta_df)))

# Helper: parse "hea23_pat8" → source = "hea23", target = "pat8"
parse_pair <- function(pair_id) {
  parts <- str_match(pair_id, "^(hea\\d+)_(pat\\d+)$")
  list(source = parts[, 2], target = parts[, 3])
}

# Extract prediction errors for the two competing trajectories from the matrix
error_df <- map_dfr(PAIRS, function(pid) {
  p      <- parse_pair(pid)
  src    <- p$source   # e.g. "hea23"
  tgt    <- p$target   # e.g. "pat8"

  stopifnot(src %in% rownames(pred_err_matrix),
            tgt %in% colnames(pred_err_matrix))

  err <- pred_err_matrix[src, tgt]

  # Pull CRC_stage from meta_df if this pair appears there, else NA
  crc_stage <- if (pid %in% rownames(meta_df)) {
    meta_df[pid, "CRC_stage"]
  } else {
    # The worse pair may not be in meta_df; look up by patient column instead
    stage_row <- meta_df |> filter(patient == tgt)
    if (nrow(stage_row) > 0) stage_row$CRC_stage[1] else NA_character_
  }

  tibble(pair_id    = pid,
         source     = src,
         target     = tgt,
         pred_error = as.numeric(err),
         CRC_stage  = crc_stage)
})

cat("\n── Prediction errors for the two competing trajectories ─────\n")
print(error_df, width = 80)
cat(sprintf("\n  Δ pred_error (%s − %s) = %.6f\n\n",
            PAIR_WORSE, PAIR_BETTER,
            diff(error_df$pred_error[match(PAIRS, error_df$pair_id)])))

# =============================================================================
# ── PART 1 : PREAMBLE – attribution for both pairs ───────────────────────────
# =============================================================================

# Helper: load a single variable from a per-pair .rda result file
load_vector_single <- function(var_name, pair_id) {
  fpath <- file.path(BASE_DIR,
                     paste0("dcvltn_WvecRescaled_Smat18Sept2025_", pair_id, ".rda"))
  if (!file.exists(fpath)) stop("File not found: ", fpath)
  tmp_env <- new.env(parent = emptyenv())
  load(fpath, envir = tmp_env)
  if (!exists("result", envir = tmp_env)) stop("No 'result' object in: ", fpath)
  tmp_env$result[[var_name]]
}

# Ensure w-vectors are present for every pair we need
for (pid in PAIRS) {

  # wStart
  if (is.null(wstart_list[[pid]])) {
    message("Loading wStart for ", pid, " from disk …")
    loaded <- load_vector_single("wStart", pid)
    if (is.null(loaded)) stop("wStart could not be loaded for pair: ", pid)
    wstart_list[[pid]] <- loaded
  }

  # wHat
  if (is.null(what_list[[pid]])) {
    message("Loading wHat for ", pid, " from disk …")
    loaded <- load_vector_single("wHat", pid)
    if (is.null(loaded)) stop("wHat could not be loaded for pair: ", pid)
    what_list[[pid]] <- loaded
  }

  cat(sprintf("  [%s]  w_start entries: %d  |  w_est entries: %d\n",
              pid,
              sum(wstart_list[[pid]] != 0),
              sum(what_list[[pid]]   != 0)))
}

# ── Run triplet + attribution for each pair ───────────────────────────────────

run_attribution <- function(pid) {

  triplet_name <- paste0("triplet_", gsub("-", "_", pid))

  if (!exists(triplet_name)) {
    assign(triplet_name,
           triplet_module_analysis(
             pair_id            = pid,
             wstart_list        = wstart_list,
             what_list          = what_list,
             wref_list          = wref_list,
             kosByspe           = kosbyspe,
             detailed_flat      = detailed_flat,
             coverage_threshold = COVERAGE_THRESHOLD
           ),
           envir = .GlobalEnv)
  }

  triplet_df <- get(triplet_name)

  # attribute_pair() resolves w_start and w_est from the calling environment,
  # so we assign them explicitly in the global environment before each call.
  assign("w_start", wstart_list[[pid]], envir = .GlobalEnv)
  assign("w_est",   what_list[[pid]],   envir = .GlobalEnv)

  message(sprintf("  w_start non-zero: %d  |  w_est non-zero: %d",
                  sum(w_start != 0), sum(w_est != 0)))

  attr_out <- attribute_pair(
    pair_id                  = pid,
    triplet_df               = triplet_df,
    wstart_list              = wstart_list,
    what_list                = what_list,
    kosByspe                 = kosbyspe,
    detailed_flat            = detailed_flat,
    coverage_threshold       = COVERAGE_THRESHOLD,
    traj_classes_of_interest = c("gained_toward_ref",
                                 "gained_only_in_estimated",
                                 "lost_in_trajectory",
                                 "lost_by_deconvolution_but_in_ref")
  )

  # ── taxon changes ──────────────────────────────────────────────────────────
  taxon_chg <- get_taxon_changes(wstart_list[[pid]], what_list[[pid]])

  message("\n══ Taxon changes: ", pid, " ══")
  message(sprintf("  gained    : %d", sum(taxon_chg$change_type == "gained")))
  message(sprintf("  lost      : %d", sum(taxon_chg$change_type == "lost")))
  message(sprintf("  increased : %d", sum(taxon_chg$change_type == "increased")))
  message(sprintf("  decreased : %d", sum(taxon_chg$change_type == "decreased")))
  message(strrep("─", 48))

  write_csv(
    taxon_chg |> mutate(across(where(is.numeric), ~ round(.x, 6))),
    file.path(OUT_DIR, paste0(pid, "_taxon_changes.csv"))
  )

  # ── flatten list-columns before saving ────────────────────────────────────
  step_flat <- attr_out$step_detail |>
    mutate(
      pair_id         = pid,
      step_kos        = map_chr(step_kos,        ~ paste(.x, collapse = "|")),
      kos_gained_here = map_chr(kos_gained_here,  ~ paste(.x, collapse = "|")),
      kos_lost_here   = map_chr(kos_lost_here,    ~ paste(.x, collapse = "|")),
      marginal_kos    = map_chr(marginal_kos,     ~ paste(.x, collapse = "|")),
      marginal_taxa   = map_chr(marginal_taxa,    ~ paste(.x, collapse = "|"))
    )

  mod_flat <- attr_out$module_summary |>
    mutate(
      pair_id          = pid,
      all_marginal_taxa = map_chr(all_marginal_taxa, ~ paste(.x, collapse = "|")),
      all_marginal_kos  = map_chr(all_marginal_kos,  ~ paste(.x, collapse = "|"))
    )

  write_csv(step_flat, file.path(OUT_DIR, paste0(pid, "_step_detail.csv")))
  write_csv(mod_flat,  file.path(OUT_DIR, paste0(pid, "_module_summary.csv")))

  message("Saved CSVs for ", pid)

  list(step_detail    = step_flat,
       module_summary = mod_flat,
       taxon_changes  = taxon_chg)
}

attr_list <- setNames(lapply(PAIRS, run_attribution), PAIRS)

# =============================================================================
# ── PART 2 : ANALYSIS – 4-stage comparative workflow ─────────────────────────
# =============================================================================
# From here the code works purely from the flat CSV data frames produced above.
# Each stage adds columns to a growing comparison table and prints findings.

# ── Convenience: bind step_detail for both pairs ──────────────────────────────
steps_all <- bind_rows(
  attr_list[[PAIR_WORSE]]$step_detail,
  attr_list[[PAIR_BETTER]]$step_detail
) |>
  mutate(pair_id = factor(pair_id, levels = c(PAIR_WORSE, PAIR_BETTER)))

mods_all <- bind_rows(
  attr_list[[PAIR_WORSE]]$module_summary,
  attr_list[[PAIR_BETTER]]$module_summary
) |>
  mutate(pair_id = factor(pair_id, levels = c(PAIR_WORSE, PAIR_BETTER)))

# ── Attach prediction error ───────────────────────────────────────────────────
steps_all <- steps_all |>
  left_join(error_df, by = "pair_id")

mods_all <- mods_all |>
  left_join(error_df, by = "pair_id")

# =============================================================================
# STAGE 1 – Trajectory-level summary feature table
# =============================================================================
cat("\n\n══════════════════════════════════════════════════════════════\n")
cat("STAGE 1 : Trajectory-level summary features\n")
cat("══════════════════════════════════════════════════════════════\n\n")

# For each pair, summarise across ALL flip_direction categories
traj_summary <- steps_all |>
  group_by(pair_id, pred_error) |>
  summarise(
    n_steps_total   = n(),
    n_gained        = sum(flip_direction == "gained"),
    n_lost          = sum(flip_direction == "lost"),
    n_stable        = sum(flip_direction == "stable"),
    pct_gained      = round(100 * n_gained / n_steps_total, 1),
    pct_lost        = round(100 * n_lost   / n_steps_total, 1),
    directionality  = round((n_gained - n_lost) / n_steps_total, 3),  # +1 = all gained, -1 = all lost
    n_modules_touched = n_distinct(module_id),
    .groups = "drop"
  )

print(traj_summary, width = 120)

cat("\n► Interpretation guideline:\n")
cat("  A trajectory with lower pred_error and lower n_gained may indicate\n")
cat("  a more parsimonious deconvolution solution.\n")

# =============================================================================
# STAGE 2 – Module-level comparison: which modules drive each trajectory?
# =============================================================================
cat("\n\n══════════════════════════════════════════════════════════════\n")
cat("STAGE 2 : Module-level comparison\n")
cat("══════════════════════════════════════════════════════════════\n\n")

# 2a. Modules gained in WORSE but not BETTER (and vice versa)
gained_worse  <- steps_all |>
  filter(pair_id == PAIR_WORSE,  flip_direction == "gained") |>
  pull(module_id) |> unique()

gained_better <- steps_all |>
  filter(pair_id == PAIR_BETTER, flip_direction == "gained") |>
  pull(module_id) |> unique()

exclusive_worse  <- setdiff(gained_worse,  gained_better)
exclusive_better <- setdiff(gained_better, gained_worse)
shared_gained    <- intersect(gained_worse, gained_better)

cat(sprintf("Modules gained exclusively in %s (worse) : %d\n",  PAIR_WORSE,  length(exclusive_worse)))
cat(sprintf("Modules gained exclusively in %s (better): %d\n",  PAIR_BETTER, length(exclusive_better)))
cat(sprintf("Modules gained in BOTH                    : %d\n\n", length(shared_gained)))

cat("── Exclusive to WORSE (", PAIR_WORSE, ") ─────────────────────────────\n")
mods_all |>
  filter(pair_id == PAIR_WORSE, module_id %in% exclusive_worse) |>
  select(module_id, name, trajectory, n_steps_gained, delta_coverage,
         n_unique_marginal_taxa, n_unique_marginal_kos) |>
  arrange(desc(abs(delta_coverage))) |>
  print(n = Inf, width = 120)

cat("\n── Exclusive to BETTER (", PAIR_BETTER, ") ────────────────────────────\n")
mods_all |>
  filter(pair_id == PAIR_BETTER, module_id %in% exclusive_better) |>
  select(module_id, name, trajectory, n_steps_gained, delta_coverage,
         n_unique_marginal_taxa, n_unique_marginal_kos) |>
  arrange(desc(abs(delta_coverage))) |>
  print(n = Inf, width = 120)

# 2b. Step-position distribution: are gains early or late in the module?
cat("\n── Step-index distribution for 'gained' flips ───────────────\n")
step_pos <- steps_all |>
  filter(flip_direction == "gained") |>
  group_by(pair_id) |>
  summarise(
    mean_step_index   = round(mean(step_index), 2),
    median_step_index = median(step_index),
    max_step_index    = max(step_index),
    .groups = "drop"
  )
print(step_pos)

cat("\n► Hypothesis: if", PAIR_BETTER, "gains steps at earlier indices,\n")
cat("  it completes modules more efficiently (fewer steps needed).\n")

# =============================================================================
# STAGE 3 – Taxa specificity and reuse (Hypotheses A & B)
# =============================================================================
cat("\n\n══════════════════════════════════════════════════════════════\n")
cat("STAGE 3 : Taxa specificity and reuse\n")
cat("══════════════════════════════════════════════════════════════\n\n")

# Expand marginal_taxa (pipe-separated) into one row per taxon per step
steps_expanded <- steps_all |>
  filter(flip_direction == "gained") |>
  mutate(taxa_vec = str_split(marginal_taxa, "\\|")) |>
  unnest(taxa_vec) |>
  filter(taxa_vec != "")   # guard against empty strings

# 3a. Specificity score: proportion of gained steps where n_marginal_taxa == 1
specificity <- steps_all |>
  filter(flip_direction == "gained") |>
  group_by(pair_id, pred_error) |>
  summarise(
    n_gained         = n(),
    n_unambiguous    = sum(n_marginal_taxa == 1),
    specificity_score = round(n_unambiguous / n_gained, 3),   # Hypothesis B
    mean_n_taxa      = round(mean(n_marginal_taxa), 2),
    .groups = "drop"
  )

cat("── Hypothesis B : KO-assignment specificity ─────────────────\n")
print(specificity, width = 100)
cat("\n► Higher specificity_score in", PAIR_BETTER,
    "would support the 'unambiguous assignment' hypothesis.\n")

# 3b. Taxa reuse: how many gained steps does each taxon explain?  (Hypothesis A)
taxa_reuse <- steps_expanded |>
  group_by(pair_id, taxa_vec) |>
  summarise(n_steps_explained = n(), .groups = "drop")

taxa_reuse_summary <- taxa_reuse |>
  group_by(pair_id) |>
  summarise(
    n_distinct_taxa   = n_distinct(taxa_vec),
    max_reuse         = max(n_steps_explained),
    mean_reuse        = round(mean(n_steps_explained), 2),
    top_taxon         = taxa_vec[which.max(n_steps_explained)],
    top_taxon_steps   = max(n_steps_explained),
    .groups = "drop"
  )

cat("\n── Hypothesis A : taxon reuse concentration ─────────────────\n")
print(taxa_reuse_summary, width = 100)

cat("\n── Top taxa per pair (by steps explained) ───────────────────\n")
taxa_reuse |>
  group_by(pair_id) |>
  slice_max(n_steps_explained, n = 5) |>
  arrange(pair_id, desc(n_steps_explained)) |>
  print(n = Inf, width = 80)

cat("\n► Hypothesis A: if", PAIR_BETTER, "has a single dominant taxon explaining\n")
cat("  many KO gains, the deconvolution solution is more concentrated\n")
cat("  (parsimonious) and likely has lower residual error.\n")

# =============================================================================
# STAGE 4 – Module completion efficiency  (Hypothesis C)
# =============================================================================
cat("\n\n══════════════════════════════════════════════════════════════\n")
cat("STAGE 4 : Module completion efficiency\n")
cat("══════════════════════════════════════════════════════════════\n\n")

# For each pair × module: did the trajectory fully cover it (covered_est == TRUE)?
# Use step_detail: a module is "completed" if ALL its steps have covered_est TRUE
module_completion <- steps_all |>
  group_by(pair_id, module_id) |>
  summarise(
    n_steps          = n(),
    n_covered_est    = sum(covered_est),
    fully_completed  = all(covered_est),
    gained_steps     = sum(flip_direction == "gained"),
    .groups = "drop"
  )

completion_summary <- module_completion |>
  group_by(pair_id) |>
  summarise(
    n_modules_total     = n(),
    n_fully_completed   = sum(fully_completed),
    pct_fully_completed = round(100 * n_fully_completed / n_modules_total, 1),
    mean_gained_per_mod = round(mean(gained_steps), 2),
    .groups = "drop"
  ) |>
  left_join(error_df, by = "pair_id")

cat("── Module completion rates ───────────────────────────────────\n")
print(completion_summary, width = 100)

cat("\n► Hypothesis C: if", PAIR_BETTER, "completes a higher fraction of touched\n")
cat("  modules (pct_fully_completed) with fewer gained steps per module\n")
cat("  (mean_gained_per_mod), it represents a more efficient trajectory.\n")

# Modules completed in BETTER but not in WORSE
completed_better <- module_completion |>
  filter(pair_id == PAIR_BETTER, fully_completed) |>
  pull(module_id)

completed_worse  <- module_completion |>
  filter(pair_id == PAIR_WORSE,  fully_completed) |>
  pull(module_id)

cat(sprintf("\nModules fully completed only in %s (better): %d\n",
            PAIR_BETTER, length(setdiff(completed_better, completed_worse))))
cat(sprintf("Modules fully completed only in %s (worse) : %d\n",
            PAIR_WORSE,  length(setdiff(completed_worse,  completed_better))))

# =============================================================================
# STAGE 5 – Synthesis: ranked evidence table
# =============================================================================
cat("\n\n══════════════════════════════════════════════════════════════\n")
cat("STAGE 5 : Synthesis — evidence in favour of", PAIR_BETTER, "\n")
cat("══════════════════════════════════════════════════════════════\n\n")

delta_err <- abs(diff(error_df$pred_error[match(PAIRS, error_df$pair_id)]))

synthesis <- traj_summary |>
  select(pair_id, pred_error, n_gained, pct_gained, directionality,
         n_modules_touched) |>
  left_join(error_df |> select(pair_id, source, target, CRC_stage),
            by = "pair_id") |>
  left_join(specificity     |> select(pair_id, specificity_score, mean_n_taxa),
            by = "pair_id") |>
  left_join(taxa_reuse_summary |>
              select(pair_id, n_distinct_taxa, max_reuse, top_taxon, top_taxon_steps),
            by = "pair_id") |>
  left_join(completion_summary |>
              select(pair_id, pct_fully_completed, mean_gained_per_mod),
            by = "pair_id") |>
  arrange(pred_error) |>
  mutate(
    verdict          = if_else(pair_id == PAIR_BETTER, "BETTER", "WORSE"),
    delta_pred_error = delta_err   # same value on both rows for reference
  ) |>
  relocate(verdict, source, target, CRC_stage, pred_error, delta_pred_error,
           .after = pair_id)

cat("── Full synthesis table ──────────────────────────────────────\n")
print(synthesis, width = 180)

cat("\n── Evidence scorecard ───────────────────────────────────────\n")
# Simple side-by-side scorecard: one metric per row, BETTER vs WORSE columns
scorecard_vars <- c("pred_error", "n_gained", "specificity_score",
                    "mean_n_taxa", "max_reuse", "pct_fully_completed",
                    "mean_gained_per_mod")
scorecard <- synthesis |>
  select(verdict, all_of(scorecard_vars)) |>
  pivot_longer(-verdict, names_to = "metric", values_to = "value") |>
  pivot_wider(names_from = verdict, values_from = value) |>
  mutate(
    favours = case_when(
      metric %in% c("pred_error", "n_gained", "mean_n_taxa",
                    "mean_gained_per_mod")   ~ if_else(BETTER < WORSE, "BETTER ✓", "WORSE"),
      metric %in% c("specificity_score",
                    "max_reuse",
                    "pct_fully_completed")   ~ if_else(BETTER > WORSE, "BETTER ✓", "WORSE"),
      TRUE ~ "—"
    )
  )
print(scorecard, width = 100)

write_csv(synthesis, file.path(OUT_DIR, "whyThisAndNotThat_synthesis.csv"))
write_csv(scorecard, file.path(OUT_DIR, "whyThisAndNotThat_scorecard.csv"))
message("\nSynthesis and scorecard saved to ", OUT_DIR)

# =============================================================================
# OPTIONAL PLOTS
# =============================================================================

# Plot 1: gained steps per pair coloured by module
p1 <- steps_all |>
  filter(flip_direction == "gained") |>
  count(pair_id, module_id) |>
  ggplot(aes(x = pair_id, y = n, fill = pair_id)) +
  geom_boxplot(alpha = 0.6, outlier.shape = 21) +
  geom_jitter(width = 0.1, size = 1.5, alpha = 0.7) +
  labs(title = "Gained steps per module",
       x = NULL, y = "# gained steps") +
  theme_bw() + theme(legend.position = "none")

# Plot 2: taxon reuse distribution
p2 <- taxa_reuse |>
  ggplot(aes(x = pair_id, y = n_steps_explained, fill = pair_id)) +
  geom_boxplot(alpha = 0.6, outlier.shape = 21) +
  geom_jitter(width = 0.1, size = 1.5, alpha = 0.7) +
  labs(title = "Steps explained per taxon (reuse)",
       x = NULL, y = "# module steps explained") +
  theme_bw() + theme(legend.position = "none")

# Plot 3: specificity score (bar)
p3 <- specificity |>
  ggplot(aes(x = pair_id, y = specificity_score, fill = pair_id)) +
  geom_col(alpha = 0.8, width = 0.5) +
  scale_y_continuous(limits = c(0, 1)) +
  labs(title = "KO-assignment specificity",
       subtitle = "Fraction of gained steps with n_marginal_taxa == 1",
       x = NULL, y = "Specificity score") +
  theme_bw() + theme(legend.position = "none")

# Plot 4: module completion rate (bar)
p4 <- completion_summary |>
  ggplot(aes(x = pair_id, y = pct_fully_completed, fill = pair_id)) +
  geom_col(alpha = 0.8, width = 0.5) +
  labs(title = "Module completion rate (%)",
       x = NULL, y = "% fully completed modules") +
  theme_bw() + theme(legend.position = "none")

combined_plot <- (p1 | p2) / (p3 | p4) +
  plot_annotation(
    title    = paste("Why", PAIR_BETTER, "and not", PAIR_WORSE, "?"),
    subtitle = sprintf("pred_error  %s = %.4f  |  %s = %.4f",
                       PAIR_BETTER,
                       error_df$pred_error[error_df$pair_id == PAIR_BETTER],
                       PAIR_WORSE,
                       error_df$pred_error[error_df$pair_id == PAIR_WORSE])
  )

ggsave(file.path(OUT_DIR, "whyThisAndNotThat_plots.pdf"),
       combined_plot, width = 12, height = 10)
message("Plots saved to ", file.path(OUT_DIR, "whyThisAndNotThat_plots.pdf"))

cat("\n══ whyThisAndNotThat.R complete ══════════════════════════════\n\n")

# =============================================================================
# ── PART 3 : EXTENDED ANALYSIS – best vs runner-up across all 22 donors ──────
# =============================================================================
# For each hea donor:
#   BETTER = lowest  pred_error hea→pat  (already in meta_df)
#   WORSE  = second-lowest pred_error hea→pat  (runner-up from pred_err_matrix)
#
# Produces:
#   - all_pairs_df      : one row per pair with all scorecard features
#   - contrast_df       : one row per donor with BETTER/WORSE side-by-side
#   - regression summary: pred_error ~ n_gained + mean_gained_per_mod +
#                         pct_fully_completed  across all 44 pairs
# =============================================================================

cat("\n\n══════════════════════════════════════════════════════════════\n")
cat("PART 3 : Extended analysis across all 22 donors\n")
cat("══════════════════════════════════════════════════════════════\n\n")

# ── 3.0  Identify hea donors and extract best + runner-up per donor ───────────

# Donors present in meta_df
hea_donors <- unique(sub("_pat\\d+$", "", rownames(meta_df)))

# Extract hea→pat submatrix (rows = hea*, cols = pat*)
hea_rows <- rownames(pred_err_matrix)[grepl("^hea", rownames(pred_err_matrix))]
pat_cols  <- colnames(pred_err_matrix)[grepl("^pat", colnames(pred_err_matrix))]

hea_pat_mat <- pred_err_matrix[hea_rows, pat_cols, drop = FALSE]

# For each hea donor: rank patients by prediction error, take rank-1 and rank-2
pair_rank_df <- map_dfr(hea_donors, function(hea) {
  if (!hea %in% rownames(hea_pat_mat)) return(NULL)
  
  errs <- sort(hea_pat_mat[hea, ], na.last = TRUE)
  errs <- errs[!is.na(errs) & is.finite(errs)]
  
  if (length(errs) < 2) {
    message("  Skipping ", hea, ": fewer than 2 valid pat targets")
    return(NULL)
  }
  
  tibble(
    donor      = hea,
    rank       = c(1L, 2L),
    target     = names(errs)[1:2],
    pred_error = as.numeric(errs[1:2]),
    pair_id    = paste0(hea, "_", names(errs)[1:2]),
    verdict    = c("BETTER", "WORSE")
  )
})

cat(sprintf("Donors with valid best+runner-up pairs: %d\n", n_distinct(pair_rank_df$donor)))
cat(sprintf("Total pairs to process              : %d\n\n", nrow(pair_rank_df)))
print(pair_rank_df, n = Inf, width = 100)

# ── 3.1  Run attribution for every pair (skip if already done) ────────────────

# Cache environment to avoid re-running expensive computations
if (!exists(".attr_cache")) .attr_cache <- new.env(parent = emptyenv())

run_attribution_cached <- function(pid) {

  # Return cached result if available
  if (exists(pid, envir = .attr_cache)) {
    message("  [cache hit] ", pid)
    return(get(pid, envir = .attr_cache))
  }

  message("  [computing] ", pid)

  # Load w-vectors if missing
  if (is.null(wstart_list[[pid]])) {
    loaded <- tryCatch(load_vector_single("wStart", pid), error = function(e) NULL)
    if (is.null(loaded)) { message("  SKIP: wStart missing for ", pid); return(NULL) }
    wstart_list[[pid]] <<- loaded
  }
  if (is.null(what_list[[pid]])) {
    loaded <- tryCatch(load_vector_single("wHat", pid), error = function(e) NULL)
    if (is.null(loaded)) { message("  SKIP: wHat missing for ", pid); return(NULL) }
    what_list[[pid]] <<- loaded
  }

  # Set w_start / w_est in global env (attribute_pair uses lexical scoping)
  assign("w_start", wstart_list[[pid]], envir = .GlobalEnv)
  assign("w_est",   what_list[[pid]],   envir = .GlobalEnv)

  # Triplet analysis
  triplet_df <- tryCatch(
    triplet_module_analysis(
      pair_id            = pid,
      wstart_list        = wstart_list,
      what_list          = what_list,
      wref_list          = wref_list,
      kosByspe           = kosbyspe,
      detailed_flat      = detailed_flat,
      coverage_threshold = COVERAGE_THRESHOLD
    ),
    error = function(e) { message("  ERROR triplet: ", e$message); NULL }
  )
  if (is.null(triplet_df)) return(NULL)

  # Attribution
  attr_out <- tryCatch(
    attribute_pair(
      pair_id                  = pid,
      triplet_df               = triplet_df,
      wstart_list              = wstart_list,
      what_list                = what_list,
      kosByspe                 = kosbyspe,
      detailed_flat            = detailed_flat,
      coverage_threshold       = COVERAGE_THRESHOLD,
      traj_classes_of_interest = c("gained_toward_ref",
                                   "gained_only_in_estimated",
                                   "lost_in_trajectory",
                                   "lost_by_deconvolution_but_in_ref")
    ),
    error = function(e) { message("  ERROR attribution: ", e$message); NULL }
  )
  if (is.null(attr_out)) return(NULL)

  # Flatten step_detail list-columns
  step_flat <- attr_out$step_detail |>
    mutate(
      pair_id         = pid,
      step_kos        = map_chr(step_kos,        ~ paste(.x, collapse = "|")),
      kos_gained_here = map_chr(kos_gained_here,  ~ paste(.x, collapse = "|")),
      kos_lost_here   = map_chr(kos_lost_here,    ~ paste(.x, collapse = "|")),
      marginal_kos    = map_chr(marginal_kos,     ~ paste(.x, collapse = "|")),
      marginal_taxa   = map_chr(marginal_taxa,    ~ paste(.x, collapse = "|"))
    )

  mod_flat <- attr_out$module_summary |>
    mutate(
      pair_id           = pid,
      all_marginal_taxa = map_chr(all_marginal_taxa, ~ paste(.x, collapse = "|")),
      all_marginal_kos  = map_chr(all_marginal_kos,  ~ paste(.x, collapse = "|"))
    )

  result <- list(step_detail    = step_flat,
                 module_summary = mod_flat)

  # Cache and save
  assign(pid, result, envir = .attr_cache)
  write_csv(step_flat, file.path(OUT_DIR, paste0(pid, "_step_detail.csv")))
  write_csv(mod_flat,  file.path(OUT_DIR, paste0(pid, "_module_summary.csv")))

  result
}

# Run over all pairs
all_pairs     <- pair_rank_df$pair_id
attr_all      <- setNames(lapply(all_pairs, run_attribution_cached), all_pairs)
failed_pairs  <- names(Filter(is.null, attr_all))

if (length(failed_pairs) > 0)
  message("\nFailed pairs (skipped): ", paste(failed_pairs, collapse = ", "))

# ── 3.2  Compute scorecard features for every successful pair ─────────────────

compute_features <- function(pid, attr_result) {
  
  steps <- attr_result$step_detail
  mods  <- attr_result$module_summary

  if (nrow(steps) == 0) return(NULL)

  # Trajectory-level
  traj_feat <- steps |>
    summarise(
      n_steps_total     = n(),
      n_gained          = sum(flip_direction == "gained"),
      n_lost            = sum(flip_direction == "lost"),
      n_stable          = sum(flip_direction == "stable"),
      pct_gained        = round(100 * n_gained / n_steps_total, 1),
      directionality    = round((n_gained - n_lost) / n_steps_total, 3),
      n_modules_touched = n_distinct(module_id)
    )

  # Specificity (gained steps only)
  gained_steps <- steps |> filter(flip_direction == "gained")
  if (nrow(gained_steps) == 0) {
    spec_feat <- tibble(specificity_score = NA_real_, mean_n_taxa = NA_real_)
  } else {
    spec_feat <- gained_steps |>
      summarise(
        specificity_score = round(mean(n_marginal_taxa == 1), 3),
        mean_n_taxa       = round(mean(n_marginal_taxa), 2)
      )
  }

  # Taxa reuse
  if (nrow(gained_steps) == 0) {
    reuse_feat <- tibble(n_distinct_taxa = NA_integer_,
                         max_reuse       = NA_integer_,
                         top_taxon       = NA_character_,
                         top_taxon_steps = NA_integer_)
  } else {
    taxa_reuse <- gained_steps |>
      separate_rows(marginal_taxa, sep = "\\|") |>
      filter(marginal_taxa != "") |>
      count(marginal_taxa, name = "n_steps_explained")

    reuse_feat <- tibble(
      n_distinct_taxa = nrow(taxa_reuse),
      max_reuse       = max(taxa_reuse$n_steps_explained),
      top_taxon       = taxa_reuse$marginal_taxa[which.max(taxa_reuse$n_steps_explained)],
      top_taxon_steps = max(taxa_reuse$n_steps_explained)
    )
  }

  # Module completion
  mod_comp <- steps |>
    group_by(module_id) |>
    summarise(fully_completed = all(covered_est),
              gained_steps    = sum(flip_direction == "gained"),
              .groups = "drop")

  comp_feat <- mod_comp |>
    summarise(
      n_modules_total     = n(),
      n_fully_completed   = sum(fully_completed),
      pct_fully_completed = round(100 * n_fully_completed / n_modules_total, 1),
      mean_gained_per_mod = round(mean(gained_steps), 2)
    )

  bind_cols(tibble(pair_id = pid), traj_feat, spec_feat, reuse_feat, comp_feat)
}

# Build feature table for all successful pairs
all_features_list <- map2(
  names(attr_all),
  attr_all,
  ~ if (!is.null(.y)) compute_features(.x, .y) else NULL
)

all_pairs_df <- bind_rows(Filter(Negate(is.null), all_features_list)) |>
  left_join(pair_rank_df |> select(pair_id, donor, target, pred_error, verdict, rank),
            by = "pair_id") |>
  left_join(
    meta_df |>
      rownames_to_column("pair_id") |>
      select(pair_id, CRC_stage),
    by = "pair_id"
  ) |>
  # For runner-ups CRC_stage may be missing; fill from patient column
  left_join(
    meta_df |>
      rownames_to_column("pair_id") |>
      mutate(target = patient) |>
      select(target, CRC_stage) |>
      distinct(),
    by = "target",
    suffix = c("", "_from_pat")
  ) |>
  mutate(CRC_stage = coalesce(CRC_stage, CRC_stage_from_pat)) |>
  select(-CRC_stage_from_pat) |>
  arrange(donor, rank)

cat("\n── All-pairs feature table ───────────────────────────────────\n")
print(all_pairs_df, n = Inf, width = 160)

write_csv(all_pairs_df, file.path(OUT_DIR, "all_pairs_features.csv"))
message("Saved: all_pairs_features.csv")

# ── 3.3  Donor-level contrast table (BETTER vs WORSE side by side) ────────────

cat("\n\n── Donor-level contrast: BETTER vs WORSE ─────────────────────\n")

contrast_df <- all_pairs_df |>
  select(donor, verdict, pred_error, n_gained, pct_gained,
         specificity_score, mean_n_taxa, max_reuse,
         pct_fully_completed, mean_gained_per_mod, CRC_stage) |>
  pivot_wider(
    names_from  = verdict,
    values_from = c(pred_error, n_gained, pct_gained, specificity_score,
                    mean_n_taxa, max_reuse, pct_fully_completed,
                    mean_gained_per_mod),
    names_glue  = "{.value}__{verdict}"
  ) |>
  mutate(
    delta_pred_error        = pred_error__WORSE  - pred_error__BETTER,
    delta_n_gained          = n_gained__WORSE    - n_gained__BETTER,
    delta_pct_completed     = pct_fully_completed__WORSE - pct_fully_completed__BETTER,
    delta_gained_per_mod    = mean_gained_per_mod__WORSE - mean_gained_per_mod__BETTER
  ) |>
  arrange(desc(delta_pred_error))

print(contrast_df, n = Inf, width = 200)
write_csv(contrast_df, file.path(OUT_DIR, "donor_contrast.csv"))
message("Saved: donor_contrast.csv")

# ── 3.4  Test the biological plausibility hypothesis ─────────────────────────
# H: across all 44 pairs, lower pred_error associates with
#    fewer gained steps and lower module completion rate

cat("\n\n── Hypothesis test: pred_error ~ functional activity metrics ─\n")

# Simple correlations
cor_vars <- c("n_gained", "pct_gained", "mean_gained_per_mod",
              "pct_fully_completed", "max_reuse")

cor_results <- map_dfr(cor_vars, function(v) {
  x <- all_pairs_df$pred_error
  y <- all_pairs_df[[v]]
  ok <- complete.cases(x, y)
  ct <- cor.test(x[ok], y[ok], method = "spearman")
  tibble(
    metric   = v,
    rho      = round(ct$estimate, 3),
    p_value  = round(ct$p.value, 4),
    n        = sum(ok),
    direction = if_else(ct$estimate > 0, "higher error → more gains",
                                         "higher error → fewer gains")
  )
})

cat("\nSpearman correlations with pred_error:\n")
print(cor_results, width = 100)

# Linear model
lm_fit <- lm(pred_error ~ n_gained + pct_fully_completed + mean_gained_per_mod,
             data = all_pairs_df)
cat("\n── Linear model: pred_error ~ n_gained + pct_fully_completed + mean_gained_per_mod\n")
print(summary(lm_fit))

write_csv(cor_results, file.path(OUT_DIR, "hypothesis_correlations.csv"))

# ── 3.5  Summary plot: pred_error vs key features, coloured by verdict ────────

p_gained <- ggplot(all_pairs_df,
                   aes(x = n_gained, y = pred_error,
                       colour = verdict, shape = CRC_stage)) +
  geom_point(size = 3, alpha = 0.8) +
  geom_smooth(method = "lm", se = TRUE, aes(group = 1), colour = "grey40") +
  scale_colour_manual(values = c(BETTER = "#2166ac", WORSE = "#d6604d")) +
  labs(title = "Prediction error vs gained KO steps",
       x = "# gained steps", y = "pred_error") +
  theme_bw()

p_completed <- ggplot(all_pairs_df,
                      aes(x = pct_fully_completed, y = pred_error,
                          colour = verdict, shape = CRC_stage)) +
  geom_point(size = 3, alpha = 0.8) +
  geom_smooth(method = "lm", se = TRUE, aes(group = 1), colour = "grey40") +
  scale_colour_manual(values = c(BETTER = "#2166ac", WORSE = "#d6604d")) +
  labs(title = "Prediction error vs module completion rate",
       x = "% fully completed modules", y = "pred_error") +
  theme_bw()

p_delta <- ggplot(contrast_df,
                  aes(x = delta_n_gained, y = delta_pred_error,
                      colour = CRC_stage, label = donor)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey60") +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey60") +
  geom_point(size = 3, alpha = 0.8) +
  ggrepel::geom_text_repel(size = 2.5) +
  labs(title = "Per-donor: Δ pred_error vs Δ n_gained (WORSE − BETTER)",
       x = "Δ n_gained (runner-up − best)",
       y = "Δ pred_error (runner-up − best)") +
  theme_bw()

p_stage <- ggplot(all_pairs_df,
                  aes(x = CRC_stage, y = pct_fully_completed,
                      fill = verdict)) +
  geom_boxplot(alpha = 0.7, outlier.shape = 21) +
  scale_fill_manual(values = c(BETTER = "#2166ac", WORSE = "#d6604d")) +
  labs(title = "Module completion by CRC stage and verdict",
       x = "CRC stage", y = "% fully completed modules") +
  theme_bw()

extended_plot <- (p_gained | p_completed) / (p_delta | p_stage) +
  plot_annotation(
    title    = "Extended analysis: pred_error and functional activity across all donors",
    subtitle = sprintf("%d donors  |  %d pairs  |  %d failed",
                       n_distinct(pair_rank_df$donor),
                       nrow(pair_rank_df),
                       length(failed_pairs))
  )

ggsave(file.path(OUT_DIR, "extended_analysis_plots.pdf"),
       extended_plot, width = 14, height = 11)
message("Plots saved: extended_analysis_plots.pdf")

cat("\n══ PART 3 complete ════════════════════════════════════════════\n\n")

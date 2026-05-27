# =============================================================================
# Integrated Differential KEGG Module Activity Analysis
# Layer 1 : Observed CRC (n=22) vs Healthy (n=32) — Fisher's exact test
# Layer 2 : In-silico augmentation via 32 EST triplet profiles
#            2a. Power-boosted Fisher test  (obs. CRC + pseudo-CRC EST)
#            2b. Trajectory evidence score  (non-parametric cross-validation)
# Integration: Evidence-tier ranking by convergence across all three signals
# =============================================================================
# Inputs (all in working directory or paths set in Section 0):
#   all_results.csv                     — observed pipeline output
#   DataRR/what_list.rda                — estimated KO profiles per individual
#   DataRR/wref_list.rda                — reference KO profiles
#   DataRR/wstart_list.rda             — starting (healthy) KO profiles
#   + source file defining:
#       triplet_module_analysis()
#       summarise_triplet()
#       kosbyspe, detailed_flat         — ancillary objects required by the fn
# =============================================================================

# ── 0. Setup ──────────────────────────────────────────────────────────────────

required_pkgs <- c("tidyverse", "ggrepel", "pheatmap",
                   "RColorBrewer", "scales", "patchwork")
for (pkg in required_pkgs) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    message("Installing: ", pkg)
    install.packages(pkg, repos = "https://cloud.r-project.org")
  }
}
suppressPackageStartupMessages({
  library(tidyverse)
  library(ggrepel)
  library(pheatmap)
  library(RColorBrewer)
  library(scales)
  library(patchwork)
})

#dir.create("output", showWarnings = FALSE)

# ── USER-CONFIGURABLE PATHS & PARAMETERS ──────────────────────────────────────
OUT_DIR  <- "output/fishertestEmpowered"
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

RDA_DIR            <- "DataRR"          # folder containing the three .rda files
SOURCE_FILE        <- NULL              # path to .R file defining triplet fns,
                                        # or NULL if already loaded in session
COVERAGE_THRESHOLD <- 0.75             # passed to triplet_module_analysis()
SUMMARISE_THRESH   <- 0.80             # passed to summarise_triplet()
OBS_CSV            <- "all_results.csv"

# The 32 selected pairs (one per healthy donor, lowest prediction error)
PAIR_IDS <- c(
  "hea1_pat17",  "hea2_pat1",   "hea3_pat9",   "hea4_pat8",
  "hea5_pat9",   "hea6_pat1",   "hea7_pat6",   "hea8_pat10",
  "hea9_pat1",   "hea10_pat13", "hea11_pat18", "hea12_pat10",
  "hea13_pat1",  "hea14_pat1",  "hea15_pat9",  "hea16_pat10",
  "hea17_pat1",  "hea18_pat9",  "hea19_pat1",  "hea20_pat9",
  "hea21_pat11", "hea22_pat10", "hea23_pat11", "hea24_pat6",
  "hea25_pat1",  "hea26_pat8",  "hea27_pat6",  "hea28_pat8",
  "hea29_pat8",  "hea30_pat10", "hea31_pat8",  "hea32_pat8"
)

# Trajectory classes that count as evidence for CRC enrichment / depletion
CRC_ENRICHMENT_CLASSES  <- c("gained_toward_ref", "gained_only_in_estimated")
CRC_DEPLETION_CLASSES   <- c("lost_in_trajectory")

# ── 1. Source helper functions & load shared objects ──────────────────────────

if (!is.null(SOURCE_FILE)) source(SOURCE_FILE)

load(file.path(RDA_DIR, "what_list.rda"))    # → what_list
load(file.path(RDA_DIR, "wref_list.rda"))    # → wref_list
load(file.path(RDA_DIR, "wstart_list.rda"))  # → wstart_list
# kosbyspe and detailed_flat are assumed already in the environment
# (loaded via SOURCE_FILE or the user's session setup)

# ── 2. Load observed data & build Layer-1 binary matrix ───────────────────────

raw <- read_csv(OBS_CSV, show_col_types = FALSE) |>
  rename_with(~ gsub("^\\.\\.\\..*", "rowid", .x))

cat("── Observed data ────────────────────────────────────────────\n")
cat("  CRC subjects    :", n_distinct(raw$individual[raw$group == "CRC"]), "\n")
cat("  Healthy subjects:", n_distinct(raw$individual[raw$group == "H"]),   "\n")
cat("  Unique modules  :", n_distinct(raw$module_id), "\n\n")

sample_meta <- raw |>
  distinct(group, individual) |>
  mutate(subject_id = paste0(group, "_", individual),
         group      = factor(group, levels = c("H", "CRC")))

n_crc_obs <- sum(sample_meta$group == "CRC")
n_h_obs   <- sum(sample_meta$group == "H")

all_modules <- raw |> distinct(module_id, name) |> arrange(module_id)
ALL_MOD_IDS <- all_modules$module_id

# Full observed binary matrix (209 modules × 54 subjects)
obs_binary <- expand_grid(
  subject_id = sample_meta$subject_id,
  module_id  = ALL_MOD_IDS
) |>
  left_join(
    raw |>
      mutate(subject_id = paste0(group, "_", individual)) |>
      distinct(subject_id, module_id) |>
      mutate(active = 1L),
    by = c("subject_id", "module_id")
  ) |>
  replace_na(list(active = 0L)) |>
  pivot_wider(names_from = subject_id, values_from = active) |>
  column_to_rownames("module_id") |>
  as.matrix()

crc_obs_subjects <- sample_meta$subject_id[sample_meta$group == "CRC"]
h_obs_subjects   <- sample_meta$subject_id[sample_meta$group == "H"]

# ── 3. LAYER 2 — Loop over all 32 triplets ────────────────────────────────────
# Each call to triplet_module_analysis() returns a data frame with 551 rows
# (modules present in ≥1 state) and columns including:
#   module_id, coverage_est, active_est, trajectory, pair_id
# We accumulate two outputs:
#   (a) est_binary_list  : per-pair named vector of active_est (209 modules)
#   (b) traj_list        : per-pair named vector of trajectory class (209 modules)

cat("── Running triplet_module_analysis() for", length(PAIR_IDS), "pairs ────\n")

est_binary_list <- vector("list", length(PAIR_IDS))
traj_list       <- vector("list", length(PAIR_IDS))
names(est_binary_list) <- PAIR_IDS
names(traj_list)       <- PAIR_IDS

for (pid in PAIR_IDS) {
  cat("  processing:", pid, "\n")

  triplet <- triplet_module_analysis(
    pair_id            = pid,
    wstart_list        = wstart_list,
    what_list          = what_list,
    wref_list          = wref_list,
    kosByspe           = kosbyspe,
    detailed_flat      = detailed_flat,
    coverage_threshold = COVERAGE_THRESHOLD
  )

  # ── 3a. EST binary presence (binarised at COVERAGE_THRESHOLD) ──────────────
  # triplet contains only modules present in ≥1 state; absent = 0 for EST too.
  # We join against the full module universe to guarantee a 209-row vector.
  est_vec <- tibble(module_id = ALL_MOD_IDS) |>
    left_join(
      triplet |> select(module_id, active_est),
      by = "module_id"
    ) |>
    mutate(active_est = replace_na(as.integer(active_est), 0L)) |>
    pull(active_est, name = module_id)

  est_binary_list[[pid]] <- est_vec

  # ── 3b. Trajectory class (NA for modules absent from triplet output) ────────
  traj_vec <- tibble(module_id = ALL_MOD_IDS) |>
    left_join(
      triplet |> select(module_id, trajectory),
      by = "module_id"
    ) |>
    pull(trajectory, name = module_id)

  traj_list[[pid]] <- traj_vec
}

cat("\n")

# ── 3c. Assemble EST binary matrix (209 modules × 32 pseudo-CRC subjects) ─────

est_binary_mat <- do.call(cbind, est_binary_list)   # 209 × 32
rownames(est_binary_mat) <- ALL_MOD_IDS
colnames(est_binary_mat) <- paste0("EST_", PAIR_IDS)

# ── 3d. Assemble trajectory class matrix (209 modules × 32 pairs) ─────────────

traj_class_mat <- do.call(cbind, traj_list)          # 209 × 32, character
rownames(traj_class_mat) <- ALL_MOD_IDS
colnames(traj_class_mat) <- PAIR_IDS

cat("── Triplet matrices assembled ───────────────────────────────\n")
cat("  EST binary    :", nrow(est_binary_mat), "modules ×",
    ncol(est_binary_mat), "pseudo-CRC subjects\n")
cat("  Trajectory    :", nrow(traj_class_mat), "modules ×",
    ncol(traj_class_mat), "pairs\n\n")

# ── 4. LAYER 1 — Observed Fisher's exact test ─────────────────────────────────

run_fisher <- function(active_crc_vec, active_h_vec, n_crc, n_h) {
  # active_*_vec : integer 0/1 vectors of length n_crc / n_h respectively
  crc_act  <- sum(active_crc_vec)
  h_act    <- sum(active_h_vec)
  ct <- matrix(c(crc_act,        n_crc - crc_act,
                 h_act,          n_h   - h_act),
               nrow = 2, byrow = TRUE)
  ft <- fisher.test(ct, alternative = "two.sided")
  list(
    n_active_crc = crc_act,
    n_active_h   = h_act,
    odds_ratio   = unname(ft$estimate),
    ci_low       = ft$conf.int[1],
    ci_high      = ft$conf.int[2],
    p_value      = ft$p.value
  )
}

cat("── Layer 1: observed Fisher tests ──────────────────────────\n")

layer1 <- map_dfr(ALL_MOD_IDS, function(mod) {
  res <- run_fisher(
    active_crc_vec = obs_binary[mod, crc_obs_subjects],
    active_h_vec   = obs_binary[mod, h_obs_subjects],
    n_crc          = n_crc_obs,
    n_h            = n_h_obs
  )
  tibble(module_id = mod,
         n_active_CRC_obs  = res$n_active_crc,
         n_active_H_obs    = res$n_active_h,
         prevalence_CRC_obs = res$n_active_crc / n_crc_obs,
         prevalence_H_obs   = res$n_active_h   / n_h_obs,
         delta_prev_obs     = res$n_active_crc / n_crc_obs -
                              res$n_active_h   / n_h_obs,
         OR_obs             = res$odds_ratio,
         ci_low_obs         = res$ci_low,
         ci_high_obs        = res$ci_high,
         p_obs              = res$p_value)
}) |>
  mutate(
    q_obs        = p.adjust(p_obs, method = "BH"),
    sig_obs_nom  = p_obs  < 0.05,
    sig_obs_fdr  = q_obs  < 0.05
  )

cat("  Nominal hits (p<0.05)  :", sum(layer1$sig_obs_nom), "\n")
cat("  FDR hits    (q<0.05)   :", sum(layer1$sig_obs_fdr), "\n\n")

# ── 5. LAYER 2a — Power-boosted Fisher test ───────────────────────────────────
# CRC side : 22 observed + 32 EST pseudo-CRC  = 54 total
# H   side : 32 observed healthy (unchanged)

cat("── Layer 2a: power-boosted Fisher tests ────────────────────\n")

n_crc_boost <- n_crc_obs + ncol(est_binary_mat)   # 22 + 32 = 54
n_h_boost   <- n_h_obs                             # 32

# Build boosted CRC binary vectors per module
boosted_crc_mat <- cbind(
  obs_binary[ALL_MOD_IDS, crc_obs_subjects],
  est_binary_mat[ALL_MOD_IDS, ]
)   # 209 × 54

layer2a <- map_dfr(ALL_MOD_IDS, function(mod) {
  res <- run_fisher(
    active_crc_vec = boosted_crc_mat[mod, ],
    active_h_vec   = obs_binary[mod, h_obs_subjects],
    n_crc          = n_crc_boost,
    n_h            = n_h_boost
  )
  tibble(module_id = mod,
         n_active_CRC_boost  = res$n_active_crc,
         prevalence_CRC_boost = res$n_active_crc / n_crc_boost,
         delta_prev_boost     = res$n_active_crc / n_crc_boost -
                                res$n_active_h   / n_h_boost,
         OR_boost             = res$odds_ratio,
         p_boost              = res$p_value)
}) |>
  mutate(
    q_boost       = p.adjust(p_boost, method = "BH"),
    sig_boost_nom = p_boost < 0.05,
    sig_boost_fdr = q_boost < 0.05
  )

cat("  Nominal hits (p<0.05)  :", sum(layer2a$sig_boost_nom), "\n")
cat("  FDR hits    (q<0.05)   :", sum(layer2a$sig_boost_fdr), "\n\n")

# ── 6. LAYER 2b — Trajectory evidence score ──────────────────────────────────
# For each module: fraction of 32 triplets where it is classified as a
# CRC-enrichment class (gained_toward_ref, gained_only_in_estimated)
# or a CRC-depletion class (lost_in_trajectory).
# Modules absent from a triplet's output contribute NA → excluded from denom.

cat("── Layer 2b: trajectory evidence scores ────────────────────\n")

layer2b <- map_dfr(ALL_MOD_IDS, function(mod) {
  traj_row   <- traj_class_mat[mod, ]          # 32 character values or NA
  n_observed <- sum(!is.na(traj_row))          # pairs where module appeared
  n_enrich   <- sum(traj_row %in% CRC_ENRICHMENT_CLASSES, na.rm = TRUE)
  n_deplete  <- sum(traj_row %in% CRC_DEPLETION_CLASSES,  na.rm = TRUE)
  n_stable   <- sum(traj_row == "stable_across_all",       na.rm = TRUE)
  n_ref_excl <- sum(traj_row == "ref_exclusive",            na.rm = TRUE)
  n_hea_stab <- sum(traj_row == "healthy_specific_stable",  na.rm = TRUE)

  # Scores: fraction of observed triplets with that class
  score_enrich  <- if (n_observed > 0) n_enrich  / n_observed else NA_real_
  score_deplete <- if (n_observed > 0) n_deplete / n_observed else NA_real_

  # Net trajectory direction: positive = CRC-enriched, negative = CRC-depleted
  net_traj_score <- if (n_observed > 0)
    (n_enrich - n_deplete) / n_observed else NA_real_

  tibble(
    module_id      = mod,
    n_triplets_obs = n_observed,
    n_gained       = n_enrich,
    n_lost         = n_deplete,
    n_stable       = n_stable,
    n_ref_excl     = n_ref_excl,
    n_hea_stable   = n_hea_stab,
    score_enrich   = score_enrich,
    score_deplete  = score_deplete,
    net_traj_score = net_traj_score
  )
})

cat("  Modules with ≥1 trajectory observation:",
    sum(layer2b$n_triplets_obs > 0, na.rm = TRUE), "\n")
cat("  Modules gained in ≥50% of triplets    :",
    sum(layer2b$score_enrich >= 0.5, na.rm = TRUE), "\n")
cat("  Modules lost   in ≥50% of triplets    :",
    sum(layer2b$score_deplete >= 0.5, na.rm = TRUE), "\n\n")

# ── 7. Integration — evidence-tier ranking ────────────────────────────────────
# Three independent signals per module:
#   S1 : Layer 1 p_obs  < 0.05
#   S2 : Layer 2a q_boost < 0.05  (FDR-corrected boosted test)
#   S2': Layer 2a p_boost < 0.05  (nominal, if FDR still absent)
#   S3 : |net_traj_score| ≥ 0.25  (≥25% of observed triplets show direction)
#
# Evidence tiers (n signals supporting same direction):
#   ★★★  Strong      : S1 + S2 (FDR) + S3
#   ★★   Moderate    : S1 + S2' (nominal) + S3,  OR  S1 + S2 (FDR)
#   ★    Suggestive  : S1 + S3,  OR  S2 + S3,  OR  S2 (FDR) alone
#   —    Inconclusive: S1 only, or no signal

cat("── Integration: evidence-tier assignment ───────────────────\n")

integrated <- layer1 |>
  left_join(layer2a |> select(module_id, prevalence_CRC_boost, delta_prev_boost,
                               OR_boost, p_boost, q_boost,
                               sig_boost_nom, sig_boost_fdr),
            by = "module_id") |>
  left_join(layer2b, by = "module_id") |>
  left_join(all_modules, by = "module_id") |>
  mutate(
    # Direction agreement between layer 1 and trajectory
    traj_direction_agrees = case_when(
      delta_prev_obs  > 0 & net_traj_score  > 0 ~ TRUE,
      delta_prev_obs  < 0 & net_traj_score  < 0 ~ TRUE,
      TRUE ~ FALSE
    ),
    traj_strong  = !is.na(net_traj_score) &
                   abs(net_traj_score) >= 0.25 &
                   traj_direction_agrees,
    # Evidence tier
    evidence_tier = case_when(
      sig_obs_nom & sig_boost_fdr & traj_strong               ~ "Strong",
      sig_obs_nom & sig_boost_nom & traj_strong               ~ "Moderate",
      sig_obs_nom & sig_boost_fdr                             ~ "Moderate",
      (sig_obs_nom & traj_strong) |
        (sig_boost_fdr & traj_strong)                         ~ "Suggestive",
      sig_boost_fdr                                           ~ "Suggestive",
      TRUE                                                    ~ "Inconclusive"
    ),
    evidence_tier = factor(evidence_tier,
                           levels = c("Strong", "Moderate",
                                      "Suggestive", "Inconclusive")),
    # Stars label
    stars = recode(evidence_tier,
                   Strong       = "\u2605\u2605\u2605",
                   Moderate     = "\u2605\u2605",
                   Suggestive   = "\u2605",
                   Inconclusive = "\u2014")
  ) |>
  arrange(evidence_tier, p_obs)

tier_counts <- integrated |> count(evidence_tier)
print(tier_counts)
cat("\n")

# Save full integrated table
write_csv(
  integrated |>
    select(module_id, name, evidence_tier, stars,
           prevalence_CRC_obs, prevalence_H_obs, delta_prev_obs,
           OR_obs, p_obs, q_obs,
           prevalence_CRC_boost, delta_prev_boost, OR_boost, p_boost, q_boost,
           n_triplets_obs, n_gained, n_lost, score_enrich, score_deplete,
           net_traj_score, traj_strong) |>
    mutate(across(where(is.numeric), ~ round(.x, 5))),
  paste0(OUT_DIR,"/integrated_results.csv",sep="")
)
message("Integrated results written to output/integrated_results.csv")

# ── 8. Figure 1 — Evidence-tier volcano (observed Δprev, Layer 1 p) ───────────

pal_tier <- c(
  "Strong"       = "#D85A30",
  "Moderate"     = "#BA7517",
  "Suggestive"   = "#378ADD",
  "Inconclusive" = "#B4B2A9"
)

label_df <- integrated |>
  filter(evidence_tier != "Inconclusive") |>
  mutate(log10p = -log10(p_obs))

plot_vol <- integrated |>
  mutate(log10p = -log10(p_obs))

p_vol <- ggplot(plot_vol,
                aes(x = delta_prev_obs, y = log10p, colour = evidence_tier)) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed",
             colour = "grey60", linewidth = 0.45) +
  geom_vline(xintercept = 0, colour = "grey80", linewidth = 0.35) +
  geom_point(aes(size = ifelse(evidence_tier == "Inconclusive", 1.4, 2.4)),
             alpha = 0.82) +
  scale_size_identity() +
  geom_text_repel(
    data   = label_df,
    aes(label = module_id),
    size   = 2.9, max.overlaps = 25, box.padding = 0.4,
    colour = "grey20"
  ) +
  scale_colour_manual(values = pal_tier, name = "Evidence tier") +
  scale_x_continuous(labels = label_percent(accuracy = 1)) +
  labs(
    title    = "Differential KEGG module activity — observed data",
    subtitle = paste0(
      "Layer 1 Fisher test | n=", n_crc_obs, " CRC, n=", n_h_obs,
      " healthy | dashed: p=0.05 | colour = integrated evidence tier"
    ),
    x = "\u0394 prevalence, observed (CRC \u2212 healthy)",
    y = "\u2212log\u2081\u2080(p-value)"
  ) +
  theme_bw(base_size = 12) +
  theme(legend.position   = "bottom",
        panel.grid.minor  = element_blank(),
        plot.title        = element_text(face = "bold", size = 13),
        plot.subtitle     = element_text(size = 10, colour = "grey40"))
#paste0(OUT_DIR,"/integrated_results.csv",sep="")
ggsave(paste0(OUT_DIR,"/01_volcano_observed.pdf",sep=""), p_vol,
       width = 8, height = 6, useDingbats = FALSE)
ggsave(paste0(OUT_DIR,"/01_volcano_observed.png",sep=""), p_vol, width = 8, height = 6, dpi = 300)
message("Figure 1 saved.")

# ── 9. Figure 2 — Side-by-side: observed vs boosted Δprev ────────────────────

compare_df <- integrated |>
  filter(evidence_tier != "Inconclusive" | sig_obs_nom | sig_boost_fdr) |>
  select(module_id, delta_prev_obs, delta_prev_boost, evidence_tier, p_obs, q_boost) |>
  mutate(label = ifelse(evidence_tier %in% c("Strong", "Moderate"), module_id, NA))

p_compare <- ggplot(compare_df,
                    aes(x = delta_prev_obs, y = delta_prev_boost,
                        colour = evidence_tier)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed",
              colour = "grey70", linewidth = 0.5) +
  geom_hline(yintercept = 0, colour = "grey80", linewidth = 0.35) +
  geom_vline(xintercept = 0, colour = "grey80", linewidth = 0.35) +
  geom_point(size = 2.5, alpha = 0.8) +
  geom_text_repel(aes(label = label), size = 2.9,
                  max.overlaps = 20, box.padding = 0.4,
                  colour = "grey20", na.rm = TRUE) +
  scale_colour_manual(values = pal_tier, name = "Evidence tier") +
  scale_x_continuous(labels = label_percent(accuracy = 1)) +
  scale_y_continuous(labels = label_percent(accuracy = 1)) +
  labs(
    title    = "Observed vs in-silico-boosted \u0394 prevalence",
    subtitle = paste0(
      "x-axis: CRC (n=", n_crc_obs, ") vs healthy (n=", n_h_obs, ") | ",
      "y-axis: CRC+EST (n=", n_crc_boost, ") vs healthy (n=", n_h_boost, ")"
    ),
    x = "\u0394 prevalence, observed",
    y = "\u0394 prevalence, boosted (obs + EST)"
  ) +
  theme_bw(base_size = 12) +
  theme(legend.position  = "bottom",
        panel.grid.minor = element_blank(),
        plot.title       = element_text(face = "bold", size = 13),
        plot.subtitle    = element_text(size = 10, colour = "grey40"))
#paste0(OUT_DIR,"/integrated_results.csv",sep="")
ggsave("output/02_delta_prev_comparison.pdf", p_compare,
       width = 7, height = 7, useDingbats = FALSE)
ggsave("output/02_delta_prev_comparison.png", p_compare,
       width = 7, height = 7, dpi = 300)
message("Figure 2 saved.")

# ── 10. Figure 3 — Cross-validation scatter: obs Δprev vs trajectory score ────

p_xval <- ggplot(
  integrated |> filter(!is.na(net_traj_score)),
  aes(x = delta_prev_obs, y = net_traj_score, colour = evidence_tier)
) +
  geom_hline(yintercept = c(-0.25, 0.25), linetype = "dotted",
             colour = "grey65", linewidth = 0.5) +
  geom_hline(yintercept = 0,  colour = "grey80", linewidth = 0.35) +
  geom_vline(xintercept = 0,  colour = "grey80", linewidth = 0.35) +
  geom_point(aes(size = n_triplets_obs / 32), alpha = 0.78) +
  scale_size_continuous(name = "Triplet coverage", labels = label_percent(),
                        range = c(1, 5)) +
  geom_text_repel(
    data = integrated |>
      filter(!is.na(net_traj_score),
             evidence_tier %in% c("Strong", "Moderate", "Suggestive")),
    aes(label = module_id),
    size = 2.9, max.overlaps = 20, box.padding = 0.4,
    colour = "grey20"
  ) +
  scale_colour_manual(values = pal_tier, name = "Evidence tier") +
  scale_x_continuous(labels = label_percent(accuracy = 1)) +
  labs(
    title    = "Cross-validation: observed \u0394 prevalence vs trajectory evidence",
    subtitle = paste0(
      "y-axis: (n gained \u2212 n lost) / n observed triplets | ",
      "dotted lines: \u00b125% threshold | point size = triplet coverage"
    ),
    x = "\u0394 prevalence, observed (CRC \u2212 healthy)",
    y = "Net trajectory score (32 pairs)"
  ) +
  theme_bw(base_size = 12) +
  theme(legend.position  = "right",
        panel.grid.minor = element_blank(),
        plot.title       = element_text(face = "bold", size = 13),
        plot.subtitle    = element_text(size = 10, colour = "grey40"))

ggsave("output/03_crossvalidation_scatter.pdf", p_xval,
       width = 9, height = 6.5, useDingbats = FALSE)
ggsave("output/03_crossvalidation_scatter.png", p_xval,
       width = 9, height = 6.5, dpi = 300)
message("Figure 3 saved.")

# ── 11. Figure 4 — Trajectory class heatmap across 32 pairs ──────────────────
# Rows = modules NOT "Inconclusive" in integrated analysis
# Columns = 32 pairs (triplets)

traj_plot_modules <- integrated |>
  filter(evidence_tier != "Inconclusive") |>
  arrange(evidence_tier, desc(abs(delta_prev_obs))) |>
  pull(module_id)

# Subset and recode trajectory classes as integers for pheatmap
traj_class_levels <- c(
  "stable_across_all"              =  0L,
  "gained_toward_ref"              =  2L,
  "gained_only_in_estimated"       =  1L,
  "lost_in_trajectory"             = -2L,
  "lost_by_deconvolution_but_in_ref" = -1L,
  "ref_exclusive"                  =  3L,
  "healthy_specific_stable"        = -3L
)

traj_num_mat <- apply(
  traj_class_mat[traj_plot_modules, , drop = FALSE], 2,
  function(col) {
    v <- traj_class_levels[col]
    v[is.na(col)] <- NA_integer_
    as.integer(v)
  }
)
rownames(traj_num_mat) <- traj_plot_modules

short_name <- function(x, n = 42)
  ifelse(nchar(x) > n, paste0(substr(x, 1, n), "\u2026"), x)

name_lookup <- setNames(all_modules$name, all_modules$module_id)
make_label  <- function(ids)
  paste0(ids, " | ", short_name(name_lookup[ids], 40))

rownames(traj_num_mat) <- make_label(rownames(traj_num_mat))

# Row annotation (evidence tier)
row_ann <- integrated |>
  filter(module_id %in% traj_plot_modules) |>
  arrange(evidence_tier, desc(abs(delta_prev_obs))) |>
  mutate(label = make_label(module_id)) |>
  select(label, evidence_tier) |>
  column_to_rownames("label")

ann_colours <- list(
  evidence_tier = c(
    Strong       = "#D85A30",
    Moderate     = "#BA7517",
    Suggestive   = "#378ADD",
    Inconclusive = "#B4B2A9"
  )
)

# Colour palette: diverging, centred on 0 (stable)
heat_palette <- c(
  "#085041",   # -3  healthy_specific_stable   (dark teal)
  "#1D9E75",   # -2  lost_in_trajectory        (teal)
  "#9FE1CB",   # -1  lost_by_deconvolution     (light teal)
  "#F1EFE8",   #  0  stable_across_all         (near-white)
  "#F5C4B3",   #  1  gained_only_in_estimated  (light coral)
  "#D85A30",   #  2  gained_toward_ref         (coral)
  "#4A1B0C"    #  3  ref_exclusive             (dark coral)
)

pheatmap(
  traj_num_mat,
  color            = heat_palette,
  breaks           = c(-3.5, -2.5, -1.5, -0.5, 0.5, 1.5, 2.5, 3.5),
  annotation_row   = row_ann,
  annotation_colors = ann_colours,
  cluster_rows     = FALSE,
  cluster_cols     = TRUE,
  show_colnames    = TRUE,
  fontsize_row     = 7,
  fontsize_col     = 7,
  na_col           = "#E8E6DC",
  border_color     = "white",
  main             = "Trajectory class per module across 32 pairs",
  filename         = "output/04_trajectory_heatmap.pdf",
  width = 16, height = max(5, nrow(traj_num_mat) * 0.32 + 3)
)
pheatmap(
  traj_num_mat,
  color            = heat_palette,
  breaks           = c(-3.5, -2.5, -1.5, -0.5, 0.5, 1.5, 2.5, 3.5),
  annotation_row   = row_ann,
  annotation_colors = ann_colours,
  cluster_rows     = FALSE,
  cluster_cols     = TRUE,
  show_colnames    = TRUE,
  fontsize_row     = 7,
  fontsize_col     = 7,
  na_col           = "#E8E6DC",
  border_color     = "white",
  main             = "Trajectory class per module across 32 pairs",
  filename         = "output/04_trajectory_heatmap.png",
  width = 16, height = max(5, nrow(traj_num_mat) * 0.32 + 3)
)
message("Figure 4 saved.")

# ── 12. Figure 5 — Boosted volcano (Layer 2a) ─────────────────────────────────

p_vol2 <- integrated |>
  mutate(log10p_boost = -log10(p_boost)) |>
  ggplot(aes(x = delta_prev_boost, y = log10p_boost, colour = evidence_tier)) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed",
             colour = "grey60", linewidth = 0.45) +
  geom_hline(yintercept = -log10(
    integrated$q_boost[integrated$sig_boost_fdr] |> max(na.rm = TRUE)
  ), linetype = "dotted", colour = "#D85A30", linewidth = 0.45) +
  geom_vline(xintercept = 0, colour = "grey80", linewidth = 0.35) +
  geom_point(aes(size = ifelse(evidence_tier == "Inconclusive", 1.4, 2.4)),
             alpha = 0.82) +
  scale_size_identity() +
  geom_text_repel(
    data = integrated |>
      mutate(log10p_boost = -log10(p_boost)) |>
      filter(sig_boost_fdr | evidence_tier %in% c("Strong", "Moderate")),
    aes(label = module_id),
    size = 2.9, max.overlaps = 25, box.padding = 0.4, colour = "grey20"
  ) +
  scale_colour_manual(values = pal_tier, name = "Evidence tier") +
  scale_x_continuous(labels = label_percent(accuracy = 1)) +
  labs(
    title    = "Power-boosted differential analysis (Layer 2a)",
    subtitle = paste0(
      "CRC+EST n=", n_crc_boost, " vs healthy n=", n_h_boost,
      " | dashed: p=0.05 | dotted: BH-FDR 5% threshold"
    ),
    x = "\u0394 prevalence, boosted",
    y = "\u2212log\u2081\u2080(p-value, boosted)"
  ) +
  theme_bw(base_size = 12) +
  theme(legend.position  = "bottom",
        panel.grid.minor = element_blank(),
        plot.title       = element_text(face = "bold", size = 13),
        plot.subtitle    = element_text(size = 10, colour = "grey40"))

ggsave("output/05_volcano_boosted.pdf", p_vol2,
       width = 8, height = 6, useDingbats = FALSE)
ggsave("output/05_volcano_boosted.png", p_vol2,
       width = 8, height = 6, dpi = 300)
message("Figure 5 saved.")

# ── 13. Figure 6 — Summary bar: trajectory class breakdown (top modules) ───────

top_modules <- integrated |>
  filter(evidence_tier != "Inconclusive") |>
  slice_head(n = 20)

traj_breakdown <- traj_class_mat[top_modules$module_id, , drop = FALSE] |>
  as_tibble(rownames = "module_id") |>
  pivot_longer(-module_id, names_to = "pair_id", values_to = "trajectory") |>
  filter(!is.na(trajectory)) |>
  count(module_id, trajectory) |>
  group_by(module_id) |>
  mutate(frac = n / sum(n)) |>
  ungroup() |>
  left_join(all_modules, by = "module_id") |>
  mutate(
    module_label = factor(
      paste0(module_id, " | ", short_name(name, 38)),
      levels = rev(paste0(top_modules$module_id, " | ",
                          short_name(name_lookup[top_modules$module_id], 38)))
    ),
    trajectory = factor(trajectory, levels = names(traj_class_levels))
  )

traj_pal <- c(
  "stable_across_all"              = "#D3D1C7",
  "gained_toward_ref"              = "#D85A30",
  "gained_only_in_estimated"       = "#F5C4B3",
  "lost_in_trajectory"             = "#1D9E75",
  "lost_by_deconvolution_but_in_ref" = "#9FE1CB",
  "ref_exclusive"                  = "#4A1B0C",
  "healthy_specific_stable"        = "#085041"
)

p_traj_bar <- ggplot(traj_breakdown,
                     aes(x = frac, y = module_label, fill = trajectory)) +
  geom_col(width = 0.7) +
  scale_fill_manual(values = traj_pal, name = "Trajectory class",
                    drop = FALSE) +
  scale_x_continuous(labels = label_percent(accuracy = 1),
                     expand = expansion(mult = c(0, 0.02))) +
  labs(
    title    = "Trajectory class breakdown across 32 pairs",
    subtitle = "Top modules by integrated evidence tier | fractions of observed triplets",
    x = "Fraction of triplets", y = NULL
  ) +
  theme_bw(base_size = 11) +
  theme(
    panel.grid.major.y = element_blank(),
    panel.grid.minor   = element_blank(),
    legend.position    = "bottom",
    legend.key.size    = unit(0.4, "cm"),
    plot.title         = element_text(face = "bold", size = 12),
    plot.subtitle      = element_text(size = 10, colour = "grey40")
  ) +
  guides(fill = guide_legend(nrow = 3))

ggsave("output/06_trajectory_breakdown.pdf", p_traj_bar,
       width = 11, height = 8, useDingbats = FALSE)
ggsave("output/06_trajectory_breakdown.png", p_traj_bar,
       width = 11, height = 8, dpi = 300)
message("Figure 6 saved.")

# ── 14. Session info ───────────────────────────────────────────────────────────

cat("\n── Session information ──────────────────────────────────────\n")
sessionInfo()

cat("\n\u2713 All outputs written to ./output/\n")
cat("  integrated_results.csv\n")
cat("  01_volcano_observed.pdf/.png\n")
cat("  02_delta_prev_comparison.pdf/.png\n")
cat("  03_crossvalidation_scatter.pdf/.png\n")
cat("  04_trajectory_heatmap.pdf/.png\n")
cat("  05_volcano_boosted.pdf/.png\n")
cat("  06_trajectory_breakdown.pdf/.png\n")

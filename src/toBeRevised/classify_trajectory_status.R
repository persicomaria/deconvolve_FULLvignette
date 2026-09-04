## ============================================================================
##  classify_trajectory_status()
##
##  Cleans wRef/wStart/wHat, computes delta = wHat - wStart, assigns each
##  taxon x trajectory row to one status category, and builds collision-safe
##  taxon labels (via make_taxon_labels(), expected to already be sourced).
##
##  Status categories:
##     A  increased   wStart > 0  &  wHat > wStart
##     B  decreased   wStart > 0  &  wHat < wStart   (and not "removed")
##     C  extra       subgroup == "xtrs"  &  wHat > 0  (algorithm-introduced taxon)
##     D  removed     wStart > 0  &  wHat < epsilon   (crossed from > 0 toward ~0)
##                    -- renamed from "depleted" in earlier drafts --
##     (+ no_change   everything else)
##
##  Returns the input data frame with added columns: delta, status, taxon.
## ============================================================================
library(dplyr)

classify_trajectory_status <- function(combined_raw, epsilon = 1e-9) {

  combined <- combined_raw %>%
    filter(nchar(bacteria) > 0) %>%
    mutate(
      across(c(wRef, wStart, wHat), ~ {
        x <- trimws(as.character(.x))
        x[x == "" | toupper(x) == "NA"] <- "0"
        as.numeric(x)
      }),
      delta = wHat - wStart,
      status = case_when(
        subgroup == "xtrs"  & wHat >  epsilon  ~ "extra",       # C
        wStart   >  epsilon & wHat >  wStart   ~ "increased",   # A
        wStart   >  epsilon & wHat <  epsilon  ~ "removed",     # D (was "depleted")
        wStart   >  epsilon & wHat <  wStart   ~ "decreased",   # B
        TRUE                                   ~ "no_change"
      ),
      taxon = make_taxon_labels(bacteria)
    )

  ## Taxon collision safety-net: fall back to the full bacteria string if
  ## two different taxa were truncated to the same display label.
  bt_unique  <- unique(combined[, c("bacteria", "taxon")])
  taxon_freq <- table(bt_unique$taxon)
  collisions <- bt_unique[bt_unique$taxon %in% names(taxon_freq[taxon_freq > 1]), ]
  if (nrow(collisions) > 0) {
    message("Taxon collision detected -- falling back to full bacteria string")
    combined$taxon <- combined$bacteria
  } else {
    message("Taxon labels unique (", length(unique(combined$taxon)), " taxa)")
  }

  message("Status breakdown (A=increased, B=decreased, C=extra, D=removed):")
  print(table(combined$status))

  combined
}

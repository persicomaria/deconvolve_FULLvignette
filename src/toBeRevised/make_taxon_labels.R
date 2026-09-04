## ============================================================================
##  make_taxon_labels()
##
##  Build a short, human-readable, collision-safe taxon label from the raw
##  "bacteria" string (format: "<numericID>_<Genus_species_...>").
##
##  If two different IDs would truncate to the same display name, the ID is
##  appended in parentheses to disambiguate (handled downstream by the
##  collision check in classify_trajectory_status()).
## ============================================================================
library(stringr)

make_taxon_labels <- function(bacteria_vec) {
  id_part   <- str_extract(bacteria_vec, "^\\d+")
  name_part <- bacteria_vec |>
    str_replace("^\\d+_", "") |>
    str_replace_all("_", " ") |>
    str_trunc(55)
  dup_labels <- name_part[duplicated(name_part) | duplicated(name_part, fromLast = TRUE)]
  ifelse(
    name_part %in% dup_labels,
    paste0(str_trunc(name_part, 48), " (", id_part, ")"),
    name_part
  )
}

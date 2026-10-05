extract_top_features <- function(factor_name, view_name, n_top = 20) {
  out <- mofa_weights %>%
    dplyr::filter(factor == factor_name, view == view_name) %>%
    dplyr::arrange(dplyr::desc(abs(loading))) %>%
    dplyr::slice_head(n = n_top) %>%
    dplyr::mutate(
      direction      = ifelse(loading > 0, "positive", "negative"),
      # strip the view suffix MOFA adds to features duplicated across views
      feature_clean  = sub("_(hat_minus_start|ref_minus_start|hat_minus_ref)$", "",
                           as.character(feature)),
      kegg_id        = sub("^dGRNLR_([^_]+)_.*$", "\\1", feature_clean),
      taxon_id       = sub("^dGRNLR_[^_]+_(.+)$", "\\1", feature_clean),
      chem_name      = unname(CHEMnamsKEGGCMPD[kegg_id]),
      species_name   = unname(newNAMS[taxon_id]),
      readable_label = paste0(
        ifelse(is.na(species_name), taxon_id, species_name), " | ",
        ifelse(is.na(chem_name),    kegg_id,  chem_name)
      )
    )
  # Guard: KEGG compound (C#####) or glycan (G#####) ids expected in kegg_id
  bad <- !grepl("^[CG][0-9]{5}$", out$kegg_id)
  if (any(bad)) stop(sprintf("Unexpected feature format, e.g. '%s' (kegg_id parsed as '%s')",
                             out$feature[bad][1], out$kegg_id[bad][1]))
  out
}
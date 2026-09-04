## ============================================================================
##  compute_subgroup_lookup() / make_row_annotation()
##
##  compute_subgroup_lookup(combined) returns a taxon -> majority-subgroup
##  lookup table (one row per taxon), used to colour-code heatmap rows.
##
##  make_row_annotation(taxa_vec, sg_lookup, subgroup_colours) builds the
##  ComplexHeatmap rowAnnotation object for a given (ordered) vector of taxa.
## ============================================================================
library(ComplexHeatmap)
library(grid)

compute_subgroup_lookup <- function(combined) {
  sg_counts <- aggregate(n ~ taxon + subgroup,
                          data = transform(combined[, c("taxon", "subgroup")], n = 1L),
                          FUN  = sum)
  sg_counts <- sg_counts[order(sg_counts$taxon, -sg_counts$n), ]
  sg_counts <- sg_counts[!duplicated(sg_counts$taxon), ]
  sg_counts
}

make_row_annotation <- function(taxa_vec, sg_lookup,
                                 subgroup_colours = c(shared = "#4DACA5",
                                                       ref_specific = "#D9A04B",
                                                       xtrs = "#A44DA0")) {
  sg_sub <- sg_lookup[match(taxa_vec, sg_lookup$taxon), ]
  sg_vec <- sg_sub$subgroup
  names(sg_vec) <- taxa_vec
  rowAnnotation(
    Subgroup = sg_vec,
    col      = list(Subgroup = subgroup_colours),
    show_legend = TRUE,
    annotation_legend_param = list(
      Subgroup = list(title = "Subgroup", labels_gp = gpar(fontsize = 9))
    )
  )
}

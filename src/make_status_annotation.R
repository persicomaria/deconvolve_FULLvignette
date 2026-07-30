## ============================================================================
##  make_status_annotation()
##
##  Column annotation bar for Heatmap C, colour-coding each status category
##  (A increased, B decreased, C extra, D removed). Only columns actually
##  present in `statuses` get a legend entry (guards against ComplexHeatmap
##  crashing on an unmatched name).
## ============================================================================
library(ComplexHeatmap)
library(grid)

STATUS_COLOURS <- c(
  increased = "#1A9850",   # A
  decreased = "#FC8D59",   # B
  extra     = "#7B2D8B",   # C
  removed   = "#800026"    # D (was "depleted")
)

make_status_annotation <- function(statuses, status_colours = STATUS_COLOURS) {
  colours        <- status_colours[statuses]
  colours        <- colours[!is.na(colours)]
  statuses_clean <- names(colours)
  if (length(statuses_clean) == 0) return(NULL)
  columnAnnotation(
    Status = statuses_clean,
    col    = list(Status = colours),
    show_legend = TRUE,
    annotation_legend_param = list(
      Status = list(title = "Status", labels_gp = gpar(fontsize = 9))
    )
  )
}

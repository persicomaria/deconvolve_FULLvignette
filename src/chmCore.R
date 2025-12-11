heatmapDisjointBacteriaSet = function(
   # indiID,
    datareduced2plot,
    col_fun,
    dend,
    dendcpd,
    labelcolors.row,
    #ffaces.row,
    row_ha,
    
    column_ha_bottom,
    nClBact,
    nClCPDS
    
    )
{

 hmD<-Heatmap(  datareduced2plot,
    name="hm for SWmat",
    col=col_fun,
    #na_col = "black",

    cluster_rows=dend,#we use the order provided by hclust
    row_split = nClBact,
    show_row_dend=TRUE,
    row_dend_side = "left",
    row_dend_width = unit(6, "cm"),

    row_dend_reorder = F,

    show_column_dend=TRUE,
    cluster_columns=dendcpd,
    column_split = nClCPDS,
    row_gap = unit(3, "mm"), column_gap = unit(3, "mm"), border = TRUE,
    column_dend_reorder = FALSE,
    row_names_gp = gpar( fontfamily="sans",#
        fontsize = 9.5,    #
        col =names(labelcolors.row)#,
        #fontface=names(ffaces.row)
                            ),

    column_names_gp = gpar(#
        fontsize = 8,
        col = 'black'
                          ),

    rect_gp = gpar(col = "black",lw=0.1),
    na_col = "grey70",


    show_row_names = TRUE,

    row_names_side="left",

    show_heatmap_legend = TRUE ,

    column_names_rot = 45,

    left_annotation = row_ha,

    bottom_annotation  = column_ha_bottom,

    heatmap_height = unit(32, "cm") ,

    heatmap_legend_param = list(

    legend_direction = "vertical",

    legend_width = unit(6, "cm"))

)

return(hmD)
}

heatmapOvlBacteriaSet = function(
    indiID,
    datareduced2plot,
    #col_fun,
    dend,
    #dendcpd,
    labelcolors.row,
    ffaces.row,
    row_ha,
    
    column_ha_bottom,
    nClBact#,
    #nClCPDS
    )
{
  
  #define color functions
  define_colFun<-function(x)
  {
    refN<-ceiling(max(abs(range(x))))
    breakN=seq.int(-refN, refN, length.out=11)
    col_fun = colorRamp2(breakN,colorRampPalette( c("navy","blue","aquamarine","lightblue","#F8F8F8","white","lightyellow","yellow","orange","violetred1","magenta"))(11))
    return(col_fun)
  }
  
  col_fun <-define_colFun(x=as.vector(datareduced2plot))
  #col_fun_Dboth<-define_colFun(x=c(as.vector(myDref),as.vector(myDhat)))
  
  
cat("drawing heatmap for overlap set\n")
  
  
  
  
 hmD<-Heatmap(  datareduced2plot,
    name=indiID,
    col=col_fun,
    #na_col = "black",

    cluster_rows=dend,#we use the order provided by hclust
    row_split = nClBact,
    show_row_dend=FALSE,
    row_dend_side = "left",
    row_dend_width = unit(6, "cm"),

    row_dend_reorder = F,

    show_column_dend=FALSE,
    ##cluster_columns=dendcpd,
    ##column_split = nClCPDS,
    row_gap = unit(3, "mm"), column_gap = unit(3, "mm"), border = TRUE,
    ##column_dend_reorder = FALSE,
    row_names_gp = gpar( fontfamily="sans",#
        fontsize = 7,    #
        col =names(labelcolors.row),
        fontface=names(ffaces.row)
                            ),

    column_names_gp = gpar(#
        fontsize = 5.5,
        col = 'black'
                          ),

    rect_gp = gpar(col = "black",lw=0.1),
    na_col = "grey70",

    show_row_names = TRUE,

    row_names_side="left",

    show_heatmap_legend = TRUE ,

    column_names_rot = 45,

    right_annotation = row_ha,

    bottom_annotation  = column_ha_bottom,

    heatmap_height = unit(22, "cm") ,

    heatmap_legend_param = list(

    legend_direction = "vertical",

    legend_width = unit(6, "cm"))

)

return(hmD)
}

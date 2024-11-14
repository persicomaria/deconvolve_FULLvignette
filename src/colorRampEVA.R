#refN=6
#breaks = seq.int(-refN, refN, length.out=26) # i have 25 intervals

#colorsFun=colorRampPalette( c("navy","blue","aquamarine","green","grey50","grey80","white","white","white","yellow","gold","orange","violetred1","magenta","brown"))
#hist(datareduced3plot, breaks=seq.int(-6,6, length.out = 26), col=colorsFun(25), ylim=c(0,50))
#define color functions
#define_colFun<-function(x)
#{
#  refN<-ceiling(max(abs(range(x))))
#  breakN=seq.int(-refN, refN, length.out=26)
#  col_fun = colorRampEVA(breakN,colorsFun(25))
#  return(col_fun)
#}

#col_fun<-define_colFun(x=as.vector(log10_datareduced2plot))
#col_fun_Dboth<-define_colFun(x=c(as.vector(log10_myDstart),as.vector(log10_myDhat),as.vector(log10_myDref)))

#hist(datareduced3plot, breaks=seq.int(-6,6, length.out = 26), col=col_fun(seq.int(-6,6, length.out = 25)), ylim=c(0,50))

#transparency = 0
#space = "LAB"
#hcl_palette = NULL
#reverse = FALSE

library(colorspace)


.restrict_in<-function (x, lower, upper) 
{
  x[x > upper] = upper
  x[x < lower] = lower
  x
}

colorRampEVA<-function(breaks, colors, transparency = 0, space = "LAB", hcl_palette = NULL, 
          reverse = FALSE) 
{
  breaks_o = breaks
  if (!is.null(hcl_palette)) {
    breaks = sort(breaks)
    if (length(breaks) == 2) {
      breaks2 = seq(breaks[1], breaks[2], length = 1000)
      colors = hcl.colors(1000-1, palette = hcl_palette, 
                          rev = reverse)
    }
    else {
      nb = length(breaks)
      nl = ceiling(1000/nb)
      breaks2 = seq(breaks[1], breaks[2], length = nl)
      for (i in 2:(nb - 1)) {
        breaks2 = c(breaks2, seq(breaks[i], breaks[i + 
                                                     1], length = nl)[-1])
      }
      colors = hcl.colors(length(breaks2)-1, palette = hcl_palette, 
                          rev = reverse)
    }
    breaks_o = breaks
    breaks = breaks2
  }

  l = duplicated(breaks)
  breaks = breaks[!l]
#  colors = colors[!l]
  if (length(breaks) == 1) {
    stop_wrap("You should have at least two distinct break values.")
  }
  if (!space %in% c("RGB", "LAB", "XYZ", "sRGB", "LUV", "HLS")) {
    stop_wrap("`space` should be in 'RGB', 'LAB', 'XYZ', 'sRGB', 'LUV'")
  }

    transparency = 1 - ifelse(transparency > 1, 1, ifelse(transparency < 
                                                          0, 0, transparency))[1]
  transparency_str = sprintf("%X", round(transparency * 255))
  if (nchar(transparency_str) == 1) 
    transparency_str = paste0("0", transparency_str)
  
  fun = function(x = NULL, return_rgb = FALSE, max_value = 1) {
    if (is.null(x)) {
      stop_wrap("Please specify `x`\n")
    }
    att = attributes(x)
    if (is.data.frame(x)) 
      x = as.matrix(x)
    l_na = is.na(x)
    if (all(l_na)) {
      return(rep(NA, length(l_na)))
    }
    x2 = x[!l_na]
    x2 = ifelse(x2 < breaks[1], breaks[1], ifelse(x2 > breaks[length(breaks)], 
                                                  breaks[length(breaks)], x2))
    ibin = .bincode(x2, breaks, right = TRUE, include.lowest = TRUE)
    res_col = character(length(x2))
    for (i in unique(ibin)) {
      l = ibin == i
      res_col[l] <-colors[i]
    }
    res_col = paste(res_col, transparency_str[1], sep = "")
    if (return_rgb) {
      res_col = t(col2rgb(as.vector(res_col), alpha = TRUE)/255)
      return(res_col)
    }
    else {
      res_col2 = character(length(x))
      res_col2[l_na] = NA
      res_col2[!l_na] = res_col
      attributes(res_col2) = att
      return(res_col2)
    }
  }
  attr = list(breaks = breaks_o, colors = fun(breaks_o), transparency = 1 - 
                transparency, space = space)
  attributes(fun) = attr
  return(fun)
}
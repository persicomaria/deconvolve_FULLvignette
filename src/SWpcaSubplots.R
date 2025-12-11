SWpcaSubplots <- function(
   
    pcaobj,#
    indiID,
    selection,
    subPlot = TRUE,
    xlims,
    ylims,
    descString) # cluster membership or threshold ?
{
  
source("./src/mybiplotdebug1bis.R")  

pcaobj[[indiID]]<-list() 

#indiString=paste() 
# call the core function  

plt<-mybiplotdebug( pcaobj[selection,],
                      selection,#vector of indices
                      showLoadings = T,
                      labSize = 3.5,
                      pointSize = 3,
                      sizeLoadingsNames = 2.5,
                      lengthLoadingsArrowsFactor = 0.5,
                      ntopLoadings = 5,
                      max.overlaps = 100,
                      
                      lab = rownames(pcaobj$rotated),
                      selectLab=rownames(pcaobj$rotated)[selection],#
                      colLoadingsArrows="grey", 
                      colby = colnames(pcaobj$metadata)[2] #'subgroups',#
                      colkey = c(
                        hat_shrd = "darkolivegreen3",
                        #hat_intxtrs = 'gold3',
                        hat_spcfc='blue',
                        hat_xtrs= 'orange',
                        
                        start_shrd='darkgreen',
                        #start_intxtrs='salmon',
                        start_spcfc='navy',
                        start_xtrs='gray40', #they were zeros
                        
                        ref_shrd='lightgreen',
                        #ref_intxtrs='gold',
                        ref_spcfc='violet'),
                      
                      #colkey = c(hat = "darkolivegreen3", start = 'darkgreen',ref='lightgreen'),
                      ylim=ylims,#c(-5, 2.5),
                      xlim=xlims#c(-15, 0)
  )
  
  
pcaobj[[indiID]]<-plt
  
# generate pdf  
  
fileName=paste('SWpcaPlot', '_selBasedOn_', descString,'_',indiID,'.pdf',sep="")
pdf(fileName, width =20, height=26)
#return(list( hm.disj, )
plot(pcaobj[[indiID]])
dev.off()
  
}
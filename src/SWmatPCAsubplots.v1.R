SWpcaSubplots <- function(
    expFlag,
    cluMethod,
    indiID,
    pcaobj,#
   
    selection,
    #subPlot = TRUE,
    xlims,
    ylims,
    descString) # if sel based on cluster then clID else if based on threshold thres value 
{
  
source("./src/mybiplotdebug1bis.R")  

if(expFlag=="reverse"){
  
  if(cluMethod=="hc"){
  maintitle=paste('reverse_hea',indiID,"hc",sep="")}else if(cluMethod=="km"){
    maintitle=paste('reverse_hea',indiID,"km",sep="")
  }
}  
  
  pcaobjsubplot<-list()
  pcaobjsubplot[[descString]]<-list()
#indiString=paste() 
# call the core function  

subplt<-mybiplotdebug( pcaobj,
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
                      colby = colnames(pcaobj$metadata)[2], #'subgroups',#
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
                      xlim=xlims,#c(-15, 0),
                    title = maintitle,
  )

pcaobjsubplot[[descString]]<-subplt
# generate pdf  

fileName=paste('SWpcaPlot', '_selBasedOn_',descString,'_' ,maintitle,'.pdf',sep="")
pdf(fileName, width =20, height=26)
#return(list( hm.disj, )
plot(pcaobjsubplot[[descString]])
dev.off() 
  

return(pcaobjsubplot[[descString]]) 

  
}
indiIDstring<-heaString

ExperimentWithExtra<-EXTRAS

WSmat1<-inputdataLasagnaDisj#,# it is generated inside main script with cbind(SmatTarget,SmatSource)
WSmat2<-inputdataLasagnaOvl#,
setA#,# disjoint set for bacteria belonging to REF COMMUNITY only
setB#,# disjoint set for bacteria belonging to SOURCE COMMUNITY only
setC#, # NULL or overlap set of bacteria that have been detected both in REF COMMUNITY and SOURCE COMMUNITY
wHat#,
wRef<-wref#,
dref#,
dhat#,
cmpdsSet<-allcmpdfFromPCsLdgs[[heaString]]
nClBact=4
nClCPDS=4


#define color functions
define_colFun<-function(x)
{
  refN<-ceiling(max(abs(range(x))))
  breakN=seq.int(-refN, refN, length.out=11)
  col_fun = colorRamp2(breakN,colorRampPalette( c("navy","blue","aquamarine","lightblue","#F8F8F8","white","lightyellow","yellow","orange","violetred1","magenta"))(11))
  return(col_fun)
}

indiID<-indiIDstring
datareduced2plot<-datareduced2plotForOvl
col_fun
dend<-dend2
#dendcpd,
labelcolors.row#,labelcolors.row
ffaces.row#,
row_ha#,

column_ha_bottom#,
nClBact=4#,




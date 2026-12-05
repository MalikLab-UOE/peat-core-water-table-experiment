source('Scripts/common.R');source('Scripts/network.R')
path<-file.path(Sys.getenv('PEAT_PLOTS','Plots/Recomputed'),'Supplementary_Figure_5.pdf')
dir.create(dirname(path),recursive=TRUE,showWarnings=FALSE)
g<-after$graph;set.seed(20261028)
pdf(path,width=12,height=10)
plot(g,layout=layout_with_fr(g),vertex.size=ifelse(V(g)$kind=='MAG',3,1.5),vertex.label=NA,
 vertex.color=ifelse(V(g)$kind=='MAG','#CC7744','#4C9B9A'),edge.color=adjustcolor('gray50',alpha.f=.3))
dev.off()
# Stochastic network coordinates need not match the manually arranged slide.

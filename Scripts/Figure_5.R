source('Scripts/common.R')
source('Scripts/auxiliary_genes.R')
suppressPackageStartupMessages(library(patchwork))
a<-auxiliary_inputs();r<-auxiliary_analysis();out<-output_dir('Figure_5')
for(n in c('sample','core','tests','L1tests','L1group_tests','L1core','L1means','effects'))write.csv(r[[n]],file.path(out,paste0(n,'.csv')),row.names=FALSE)
theme_set(theme_classic(base_size=12))
cls<-c(metabolic='Metabolic',physiological='Physiological',regulatory='Regulatory')
class_plot<-function(cl) {
  z<-filter(r$core,Metric=='Mean_genomic_gene_percent',Classification==cl)
  overall<-z %>% group_by(Depth) %>% summarise(Value=mean(Value),.groups='drop')
  star<-filter(r$tests,Metric=='Mean_genomic_gene_percent',Classification==cl,Test=='Depth')$stars
  ggplot(z,aes(factor(Depth),Value,group=Code,color=Treatment))+geom_line(alpha=.35)+geom_point(size=2)+
    geom_line(data=overall,aes(group=1),color='black')+geom_point(data=overall,aes(group=1),color='black',fill='white',shape=23,size=3)+
    scale_color_manual(values=health_colors,labels=health_labels)+scale_x_discrete(labels=c('5 cm','20 cm'))+
    labs(title=cls[[cl]],x=NULL,y='Mean gene fraction per vMAG (%)',color='Ecosystem health treatment')+
    annotate('text',x=1.5,y=max(z$Value)*1.1,label=star)+expand_limits(y=0)
}
e<-r$effects;e$Classification<-factor(e$Classification,rev(names(cls)))
forest<-ggplot(e,aes(Ratio,Classification))+geom_vline(xintercept=1,linetype=2,color='gray65')+
  geom_errorbar(aes(xmin=Lower,xmax=Upper),orientation='y',width=.12)+geom_point(size=3)+
  geom_text(aes(label=paste0(round(Ratio,2),'x ',stars)),hjust=-.25,nudge_x=.2)+
  scale_x_log10(limits=c(.3,6),breaks=c(.5,1,2,4))+scale_y_discrete(labels=cls)+labs(title='Depth contrast',x='20 cm / 5 cm',y=NULL)
selected<-c('Carbon fixation & C1 metabolism','Oxygen metabolism','Sulfur metabolism','Secondary metabolite metabolism',
 'Carbohydrate metabolism','Cofactor & vitamin metabolism','Metabolic substrate transport','Lipid & fatty acid metabolism')
small<-lapply(selected,function(f) {
  z<-filter(r$L1core,Feature==f);s<-filter(r$L1means,Feature==f);q<-filter(r$L1tests,Feature==f)$stars
  ggplot(z,aes(factor(Depth),Value,color=Treatment,group=Code))+geom_line(alpha=.13)+geom_point(alpha=.2,size=1)+
    geom_errorbar(data=s,aes(y=Mean,ymin=Lower,ymax=Upper,group=Treatment),width=.08)+
    geom_line(data=s,aes(y=Mean,group=Treatment),linewidth=.8)+geom_point(data=s,aes(y=Mean,group=Treatment),size=2)+
    scale_color_manual(values=health_colors,labels=health_labels)+scale_x_discrete(labels=c('5 cm','20 cm'))+
    labs(title=f,x=NULL,y='Weighted AMGs per 1,000 vMAGs',color='Ecosystem health treatment')+
    annotate('text',x=1.5,y=max(c(z$Value,s$Upper))*1.1,label=if(nzchar(q))paste('Overall depth:',q)else'')+
    expand_limits(y=0)+theme(plot.title=element_text(size=11))
})
p<-(class_plot('metabolic')+class_plot('physiological')+forest)/(wrap_plots(small,ncol=4))+
  plot_layout(heights=c(1.2,2),guides='collect')&theme(legend.position='bottom')
save_plot(p,'Figure_5',18,13)
print(r$tests)

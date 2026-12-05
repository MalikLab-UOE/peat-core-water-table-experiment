source('Scripts/common.R')
options(contrasts=c('contr.treatment','contr.poly'))
suppressPackageStartupMessages(library(patchwork))
plots<-list();out<-output_dir('Supplementary_Figure_1')
for(kind in c('mags','virus')) {
 e<-new.env();sys.source(paste0('Scripts/original_',kind,'_selection.R'),e)
 z<-e$df_long;z$Treatment<-factor(z$Treatment,names(health_colors));z$MAG_Group<-factor(z$MAG_Group,names(health_colors))
 write.csv(z,file.path(out,paste0(kind,'_plot_values.csv')),row.names=FALSE)
 plots[[kind]]<-ggplot(z,aes(Treatment,zscore_abundance,fill=Treatment))+geom_boxplot(outlier.shape=NA)+
  geom_point(position=position_jitter(width=.13,height=0,seed=28),size=1)+facet_wrap(~MAG_Group,scales='free_y')+
  scale_fill_manual(values=health_colors,guide='none')+scale_x_discrete(labels=health_labels)+
  labs(title=if(kind=='mags')'Microbial community'else'Viral community',x=NULL,y='Variance-stabilized abundance (mean Z-score)')+theme_classic()
}
save_plot(wrap_plots(plots,ncol=1),'Supplementary_Figure_1',12,8)
# This reproduces the original coverage-scaled, treatment-only DESeq2 workflow.
# It is distinct from the updated read-count selection in Figure 2.

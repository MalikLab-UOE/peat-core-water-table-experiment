source('Scripts/common.R')
fraction<-new.env();sys.source('Scripts/lysogenic_fraction.R',fraction)
oxygen<-new.env();sys.source('Scripts/lysogenic_oxygen.R',oxygen)
pal<-setNames(unname(health_colors),c('Near Natural','Restored','Damaged'))
p<-ggplot(fraction$d,aes(Treatment,Ratio,color=Treatment,shape=Time))+geom_boxplot(aes(group=Treatment),outlier.shape=NA)+
 geom_point(position=position_jitter(width=.13,height=0,seed=1))+facet_wrap(~Depth)+scale_color_manual(values=pal)+
 labs(x='Ecosystem health treatment',y='Lysogenic abundance ratio')+theme_classic()+theme(legend.position='bottom')
save_plot(p,'Figure_4_lysogenic_fraction',11,6)
# Preserve the established D50 exclusion in the displayed panel; the analysis
# also returns regressions using all 86 oxygen-matched samples.
p<-ggplot(oxygen$keep,aes(Oxygen,Ratio,color=Sample))+geom_point()+geom_smooth(method='lm',formula=y~x)+
 scale_color_manual(values=health_colors,labels=health_labels)+labs(x='Oxygen',y='Lysogenic abundance ratio',color='Ecosystem health treatment')+theme_classic()
save_plot(p,'Figure_4_oxygen',9,6)

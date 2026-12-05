source('Scripts/common.R')
alpha<-new.env();sys.source('Scripts/alpha_coupling.R',alpha)
turnover<-new.env();sys.source('Scripts/abundance_turnover.R',turnover)
suppressPackageStartupMessages(library(patchwork))
pal<-setNames(unname(health_colors),c('Near natural','Restored','Damaged'))
draw<-function(z,x,y,xlab,ylab)ggplot(z,aes(.data[[x]],.data[[y]],color=Treatment))+geom_point()+
 geom_smooth(aes(group=1),method='lm',formula=y~x,color='black')+facet_wrap(~Depth)+scale_color_manual(values=pal)+
 labs(x=xlab,y=ylab)+theme_classic()+theme(legend.position='bottom')
p1<-draw(alpha$al$trimmed_mean,'mags_Shannon','vmags_Shannon','MAG Shannon diversity','vMAG Shannon diversity')
p2<-draw(turnover$ab$trimmed_mean,'log_MAG','log_vMAG','log10 MAG coverage per million reads','log10 vMAG coverage per million reads')
p3<-draw(filter(turnover$td,metric=='trimmed_mean'),'MAG_Bray','vMAG_Bray','MAG Bray-Curtis turnover','vMAG Bray-Curtis turnover')+facet_grid(Transition~Depth)
save_plot(p1/p2,'Supplementary_Figure_2_diversity_abundance',12,10)
save_plot(p3,'Supplementary_Figure_2_turnover',12,10)

source('Scripts/common.R')
suppressPackageStartupMessages(library(patchwork))
alpha<-new.env();sys.source('Scripts/alpha_diversity.R',alpha)
beta<-new.env();sys.source('Scripts/beta_diversity.R',beta)
taxa<-new.env();sys.source('Scripts/taxonomy.R',taxa)
pal<-setNames(unname(health_colors),c('Near Natural','Restored','Damaged'))
panels<-lapply(names(beta$scores),function(kind)ggplot(beta$scores[[kind]],aes(NMDS1,NMDS2,color=Treatment,shape=Time))+
 geom_point()+stat_ellipse(aes(group=interaction(Treatment,Depth)),linewidth=.4)+
 stat_ellipse(aes(group=Depth),color='black',linetype=2,linewidth=.4)+scale_color_manual(values=pal)+theme_classic()+labs(title=kind))
save_plot(wrap_plots(panels,ncol=2),'Figure_2_NMDS',13,6)
p<-ggplot(alpha$d,aes(Treatment,Shannon,color=Treatment,shape=Time))+geom_boxplot(aes(group=Treatment),outlier.shape=NA)+
 geom_point(position=position_jitter(width=.12,height=0,seed=1))+facet_grid(Community~Depth,scales='free_y')+
 scale_color_manual(values=pal)+labs(x='Ecosystem health treatment')+theme_classic()+theme(legend.position='bottom')
save_plot(p,'Figure_2_Shannon',11,8)
p<-ggplot(taxa$fig,aes(Sample,relative_abundance,fill=taxa))+geom_col()+facet_grid(Type~Depth)+
 scale_fill_manual(values=taxa$new_palette)+scale_x_discrete(labels=health_labels)+
 labs(x='Ecosystem health treatment',y='Relative abundance',fill='Taxonomy')+theme_classic()+theme(legend.position='bottom')
save_plot(p,'Figure_2_taxonomy',14,11)

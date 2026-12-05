source('Scripts/common.R')
vmr<-new.env();sys.source('Scripts/community_VMR.R',vmr)
phylum<-new.env();sys.source('Scripts/phylum_VMR.R',phylum)
pal<-setNames(unname(health_colors),c('Near natural','Restored','Damaged'))
p<-ggplot(vmr$d,aes(Treatment,log10_VMR,color=Treatment,shape=Time))+geom_boxplot(aes(group=interaction(Treatment,Time)),outlier.shape=NA,position=position_dodge(.7))+
 geom_point(position=position_jitterdodge(jitter.width=.12,dodge.width=.7,seed=1))+facet_wrap(~Depth)+scale_color_manual(values=pal)+
 labs(x='Ecosystem health treatment',y='log10 VMR')+theme_classic()+theme(legend.position='bottom')
save_plot(p,'Figure_3_community_VMR',12,6)
# Both separate and suffix-merged GTDB phyla are fitted by phylum_VMR.R.
for(version in c('separate','merged')) {
 d<-read.csv(file.path(output_dir('phylum_VMR'),version,'time_contrasts_all_three.csv')) %>% filter(contrast!='Rise - High')
 d$stars<-ifelse(is.na(d$q_BH)|d$q_BH>=.05,'',ifelse(d$q_BH<.001,'***',ifelse(d$q_BH<.01,'**','*')))
 p<-ggplot(d,aes(Treatment,Phylum,fill=effect_log2))+geom_tile(color='white')+geom_text(aes(label=stars))+
  facet_grid(contrast~Depth)+scale_fill_gradient2(low='#446DA2',high='#C66B3C',limits=c(-1,1),oob=scales::squish,na.value='gray80')+
  labs(x='Ecosystem health treatment',y=NULL,fill='log2 fold change')+theme_minimal()+theme(panel.grid=element_blank())
 save_plot(p,paste0('Figure_3_phylum_',version),12,11)
}

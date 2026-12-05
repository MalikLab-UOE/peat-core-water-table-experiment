source('Scripts/common.R')
veg<-input_csv('experimentenvdata/vegetation_cover_table.csv',check.names=FALSE) %>%
 mutate(Site=dplyr::recode(Sample,'Degraded'='DAM','Near-natural'='NAT','Restored'='RES'),Code=paste(Site,sub(' .*','',Replicate),sep='-'))
z<-sample_metadata() %>% distinct(Code,Sample) %>% left_join(veg %>% select(Code,Moss=`Moss (%)`,Vegetation_label=Replicate),by='Code')
stopifnot(nrow(z)==15,all(is.finite(z$Moss)))
z$Sample<-factor(z$Sample,names(health_colors))
p<-ggplot(z,aes(Sample,Moss,color=Sample))+geom_boxplot(outlier.shape=NA)+geom_point(position=position_jitter(width=.1,height=0,seed=1))+
 scale_color_manual(values=health_colors,labels=health_labels,guide='none')+scale_x_discrete(labels=health_labels)+
 labs(x='Ecosystem health',y='Moss cover (%)')+theme_classic()
save_plot(p,'Supplementary_Figure_7_moss',7,5)
write.csv(z,file.path(output_dir('Supplementary_Figure_7'),'moss_cover.csv'),row.names=FALSE)
# Use core identifiers as in the confirmed 15-core plot. Two original vegetation
# regime labels conflict with sampling metadata; retain them in the output.
# The sampling-area history/hydrology schematic is retained, not reconstructed.

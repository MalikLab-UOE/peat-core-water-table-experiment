source('Scripts/common.R');source('Scripts/auxiliary_genes.R')
suppressPackageStartupMessages(library(patchwork))
a<-auxiliary_inputs();m<-a$metadata;y<-a$L1
h<-sqrt(t(sweep(y,2,colSums(y),'/')))
ad<-as.data.frame(m);ad$Depth<-factor(ad$Depth);ad$Time<-factor(ad$Time)
form<-c('Treatment','Code','Depth','Treatment:Depth','Code:Depth','Time','Treatment:Time','Depth:Time','Treatment:Depth:Time')
rss<-numeric(length(form)+1)
for(i in 0:length(form)) {
  f<-if(i==0)~1 else as.formula(paste('~',paste(form[seq_len(i)],collapse='+')))
  rss[i+1]<-sum(qr.resid(qr(model.matrix(f,ad)),h)^2)
}
variance<-data.frame(Component=c(form,'Residual'),SS=c(-diff(rss),tail(rss,1))) %>% mutate(Percent=100*SS/rss[1])
# Descriptive sequential SS, not four independent causal effects.
bar<-variance %>% filter(Component%in%c('Treatment:Depth','Treatment','Depth','Time')) %>%
 mutate(Label=dplyr::recode(Component,'Treatment:Depth'='Ecosystem health × depth','Treatment'='Ecosystem health','Depth'='Depth','Time'='Water table depth'))
bar$Label<-factor(bar$Label,bar$Label[order(bar$Percent)])
cp<-core_values(y,m)
heat<-bind_rows(lapply(c('NAT','RES','DAM'),function(g) {
  a5<-rowMeans(cp$D5[,cp$health==g,drop=FALSE]);a20<-rowMeans(cp$D20[,cp$health==g,drop=FALSE])
  data.frame(Feature=rownames(y),Treatment=g,Mean_5=a5,Mean_20=a20,Contrast=(a20-a5)/(a20+a5))
}))
features<-c(setdiff(sort(unique(heat$Feature)),'Other'),'Other')
heat$Feature<-factor(heat$Feature,rev(features));heat$Treatment<-factor(heat$Treatment,names(health_colors))
p1<-ggplot(bar,aes(Percent,Label))+geom_col(fill='#708497',width=.6)+geom_text(aes(label=sprintf('%.1f%%',Percent)),hjust=-.15)+
  scale_x_continuous(expand=expansion(mult=c(0,.2)))+labs(title='Variance components',x='Total functional variation (%)',y=NULL)+theme_classic()
p2<-ggplot(heat,aes(Treatment,Feature,fill=Contrast))+geom_tile(color='white')+
  scale_fill_gradient2(low='#446DA2',mid='white',high='#C66B3C',limits=c(-1,1),breaks=c(-1,0,1),labels=c('5 cm higher','Equal','20 cm higher'))+
  scale_x_discrete(labels=health_labels)+labs(x=NULL,y=NULL,fill='Depth contrast')+theme_minimal()+theme(panel.grid=element_blank())
p<-p1+p2+plot_layout(widths=c(1,2))+plot_annotation(tag_levels='a')&theme(plot.tag=element_text(face='bold'))
save_plot(p,'Supplementary_Figure_6',14,8)
out<-output_dir('Supplementary_Figure_6');write.csv(variance,file.path(out,'variance_components.csv'),row.names=FALSE);write.csv(heat,file.path(out,'L1_depth_contrast.csv'),row.names=FALSE)

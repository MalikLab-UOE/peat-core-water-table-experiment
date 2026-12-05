source('Scripts/common.R');source('Scripts/environment.R')
z<-environment_long() %>% mutate(Time=factor(Time,phase_names),Panel=paste(Endpoint,Depth_label))
s<-z %>% group_by(Panel,Treatment,Regime,Time) %>% summarise(Mean=mean(Value,na.rm=TRUE),SE=sd(Value,na.rm=TRUE)/sqrt(sum(is.finite(Value))),.groups='drop')
p<-ggplot(s,aes(Time,Mean,color=Treatment,linetype=Regime,group=interaction(Treatment,Regime)))+
 geom_line()+geom_point()+geom_errorbar(aes(ymin=Mean-SE,ymax=Mean+SE),width=.1)+
 facet_wrap(~Panel,scales='free_y',ncol=3)+scale_color_manual(values=health_colors,labels=health_labels)+
 scale_x_discrete(labels=c('High water table','Drawdown','Rise'))+
 labs(x='Water table dynamics',y=NULL,color='Ecosystem health treatment')+theme_classic()+theme(legend.position='bottom')
save_plot(p,'Figure_1_environment',15,8)
# Experimental-design drawings are retained in Plots/Figure_1, not regenerated.

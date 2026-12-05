source('Scripts/common.R');source('Scripts/lifestyle_dynamics.R')
z<-d %>% mutate(Fraction=100*Fraction) %>% pivot_longer(c(VMR,P_VMR,O_VMR,Fraction),names_to='Response',values_to='Value')
s<-z %>% group_by(Response,Treatment,Depth,Time) %>% group_modify(~sum_ci(.x$Value)) %>% ungroup()
pal<-setNames(unname(health_colors),c('Near Natural','Restored','Damaged'))
p<-ggplot(z,aes(Time,Value,color=Treatment,group=interaction(Treatment,Code)))+geom_point(alpha=.35,size=1)+
 geom_line(data=s,aes(y=mean,group=Treatment))+geom_point(data=s,aes(y=mean,group=Treatment),size=2)+
 geom_errorbar(data=s,aes(y=mean,ymin=lower,ymax=upper,group=Treatment),width=.1)+facet_grid(Response~Depth,scales='free_y')+
 scale_color_manual(values=pal)+theme_classic()+theme(legend.position='bottom')+labs(x='Water table dynamics',y=NULL)
save_plot(p,'Supplementary_Figure_3_trajectories',12,13)
decomp<-ch %>% filter(Stage%in%c('Drawdown','Rise')) %>%
 mutate(Viral=P_numerator_contribution+O_numerator_contribution,Microbial=P_denominator_contribution+O_denominator_contribution) %>%
 pivot_longer(c(Viral,Microbial),names_to='Component',values_to='Contribution') %>%
 group_by(Treatment,Depth,Stage,Component) %>% summarise(Contribution=mean(Contribution),.groups='drop')
p<-ggplot(decomp,aes(Treatment,Contribution,fill=Component))+geom_col(position='dodge')+facet_grid(Stage~Depth)+
 scale_fill_manual(values=c(Viral='#4C9B9A',Microbial='#CC7744'))+labs(x='Ecosystem health treatment',y='Contribution to VMR change')+theme_classic()
save_plot(p,'Supplementary_Figure_3_decomposition',12,8)

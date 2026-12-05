# Portable analysis adapted from: core/analyze_core_lifestyle_dynamics.R
suppressPackageStartupMessages({library(dplyr);library(tidyr);library(lmerTest);library(emmeans);library(vegan);library(sandwich)})
options(contrasts=c('contr.sum','contr.poly'));set.seed(20261020)
out <- output_dir('lifestyle_dynamics')
for(p in c('tables','figures','source'))dir.create(file.path(out,p),recursive=TRUE,showWarnings=FALSE)
wr <- function(x,n)write.csv(x,file.path(out,'tables',paste0(n,'.csv')),row.names=FALSE)
v<-coverage_matrix();h<-coverage_matrix('mags');ids<-provirus_ids()
meta<-environment_metadata() %>% mutate(Treatment=factor(gsub('Near natural','Near Natural',Treatment),c('Near Natural','Restored','Damaged')),Time=factor(Time,phase_names),Code=factor(Code),CoreDepth=interaction(Code,Depth,drop=TRUE))
v<-v[,meta$Sample_name];h<-h[,meta$Sample_name]
d<-meta %>% mutate(Oxygen_420=Oxygen,Oxygen_old=Oxygen,V=colSums(v),P=colSums(v[ids,,drop=FALSE]),M=colSums(h),O=V-P,
 VMR=V/M,P_VMR=P/M,O_VMR=O/M,Fraction=P/V,log_VMR=log10(VMR),log_P_VMR=log10(P_VMR),log_O_VMR=log10(O_VMR),log_P_O=log10(P/O),
 V_norm=V/num_reads*1e6,P_norm=P/num_reads*1e6,O_norm=O/num_reads*1e6,M_norm=M/num_reads*1e6,
 log_V=log10(V_norm),log_P=log10(P_norm),log_O=log10(O_norm),log_M=log10(M_norm))
wr(d,'sample_data')
ctrl<-lmerControl(optimizer='bobyqa',optCtrl=list(maxfun=100000))
star<-function(p)ifelse(is.na(p),'NA',ifelse(p<.001,'***',ifelse(p<.01,'**',ifelse(p<.05,'*','ns'))))
extract<-function(m,term){
  mixed<-inherits(m,'merMod');a<-coef(summary(m))[term,];df<-if(mixed)a['df']else df.residual(m)
  tibble(n=nobs(m),beta=unname(a[1]),se=unname(a[2]),df=unname(df),lower=unname(a[1]-qt(.975,df)*a[2]),
    upper=unname(a[1]+qt(.975,df)*a[2]),p=unname(tail(a,1)),singular=if(mixed)isSingular(m)else FALSE,
    shapiro_p=shapiro.test(resid(m))$p.value,
    convergence=if(mixed&&!is.null(m@optinfo$conv$lme4$messages))paste(m@optinfo$conv$lme4$messages,collapse='; ')else 'OK')
}
responses<-c(log_VMR='Overall VMR',log_P_VMR='Provirus / MAG',log_O_VMR='Other viruses / MAG',log_P_O='Provirus / other viruses')
abundances<-c(log_V='Total viral coverage',log_P='Provirus coverage',log_O='Other viral coverage',log_M='MAG coverage')
intervals<-list(Drawdown=c(-1,1,0),Rise=c(0,-1,1),Endpoint=c(-1,0,1))
tests<-list();terms<-list();models<-list()
for(dep in levels(d$Depth))for(resp in c(names(responses),names(abundances))){
  z<-filter(d,Depth==dep);z$y<-z[[resp]]
  m<-lmer(y~Treatment*Time+(1|Code),z,control=ctrl);models[[paste(dep,resp)]]<-m
  a<-as.data.frame(anova(m,type=3,ddf='Satterthwaite'));a$term<-rownames(a)
  terms[[paste(dep,resp)]]<-mutate(a,Depth=dep,Response=resp,singular=isSingular(m))
  e<-as.data.frame(summary(contrast(emmeans(m,~Time|Treatment),method=intervals,adjust='none'),infer=c(TRUE,TRUE)))
  tests[[paste(dep,resp)]]<-mutate(e,Depth=dep,Response=resp,Family=if(resp%in%names(responses))'Ratios: 72 planned contrasts'else 'Normalized coverage: 72 planned contrasts')
}
tests<-bind_rows(tests)%>%group_by(Family)%>%mutate(q=p.adjust(p.value,'BH'),significance=star(q))%>%ungroup()%>%
  mutate(fold=10^estimate,fold_lower=10^lower.CL,fold_upper=10^upper.CL)
terms<-bind_rows(terms)%>%mutate(q=p.adjust(`Pr(>F)`,'BH'))
wr(tests,'time_contrasts');wr(terms,'time_omnibus_tests')

# Paired, additive decomposition: all components use the same microbial denominator.
changes<-list();composition<-list();DV<-as.matrix(vegdist(t(sweep(v,2,colSums(v),'/')),'bray'));DM<-as.matrix(vegdist(t(sweep(h,2,colSums(h),'/')),'bray'))
for(cd in unique(d$CoreDepth)){
  z<-filter(d,CoreDepth==cd)%>%arrange(Time);stopifnot(nrow(z)==3)
  for(stage in names(intervals)){
    ij<-switch(stage,Drawdown=c(1,2),Rise=c(2,3),Endpoint=c(1,3));a<-z[ij[1],];b<-z[ij[2],]
    row<-tibble(Code=a$Code,CoreDepth=cd,Treatment=a$Treatment,Depth=a$Depth,Stage=stage,
      from_sample=a$Sample_name,to_sample=b$Sample_name,delta_VMR=b$VMR-a$VMR,
      delta_P_VMR=b$P_VMR-a$P_VMR,delta_O_VMR=b$O_VMR-a$O_VMR,
      delta_Fraction_pp=100*(b$Fraction-a$Fraction),delta_Oxygen=b$Oxygen_420-a$Oxygen_420,
      delta_Oxygen_old=b$Oxygen_old-a$Oxygen_old,delta_Moisture=b$Moisture-a$Moisture,
      Bray_vMAG=DV[a$Sample_name,b$Sample_name],Bray_MAG=DM[a$Sample_name,b$Sample_name])
    for(r in c(names(responses),names(abundances)))row[[paste0('delta_',r)]]<-b[[r]]-a[[r]]
    for(comp in c('P','O')){
      va<-a[[paste0(comp,'_norm')]];vb<-b[[paste0(comp,'_norm')]];ma<-a$M_norm;mb<-b$M_norm
      row[[paste0(comp,'_numerator_contribution')]]<-(vb-va)*(1/ma+1/mb)/2
      row[[paste0(comp,'_denominator_contribution')]]<-(va+vb)*(1/mb-1/ma)/2
    }
    stopifnot(abs(row$delta_VMR-row$delta_P_VMR-row$delta_O_VMR)<1e-10,
      abs(row$delta_VMR-sum(row[,c('P_numerator_contribution','P_denominator_contribution','O_numerator_contribution','O_denominator_contribution')]))<1e-10)
    changes[[paste(cd,stage)]]<-row
  }
}
ch<-bind_rows(changes);wr(ch,'paired_changes_and_exact_decomposition')
paired_time<-list()
for(dep in levels(d$Depth))for(tr in levels(d$Treatment))for(stage in names(intervals))for(resp in c(names(responses),names(abundances))){
  y<-filter(ch,Depth==dep,Treatment==tr,Stage==stage)[[paste0('delta_',resp)]];tt<-t.test(y)
  sg<-as.matrix(expand.grid(rep(list(c(-1,1)),length(y))))
  paired_time[[paste(dep,tr,stage,resp)]]<-tibble(Depth=dep,Treatment=tr,Stage=stage,Response=resp,n=length(y),
    estimate=mean(y),lower=tt$conf.int[1],upper=tt$conf.int[2],p=tt$p.value,
    signflip_p=mean(abs(as.vector(sg%*%y/length(y)))>=abs(mean(y))-1e-12),
    Family=if(resp%in%names(responses))'Ratios: 72 planned contrasts'else 'Normalized coverage: 72 planned contrasts')
}
wr(bind_rows(paired_time)%>%group_by(Family)%>%mutate(q=p.adjust(p,'BH'),signflip_q=p.adjust(signflip_p,'BH'))%>%ungroup(),'time_paired_sensitivity')
sum_ci<-function(x){n<-sum(is.finite(x));x<-x[is.finite(x)];se<-sd(x)/sqrt(n);tibble(n=n,mean=mean(x),lower=mean(x)-qt(.975,n-1)*se,upper=mean(x)+qt(.975,n-1)*se)}
component_summary<-ch%>%select(Treatment,Depth,Stage,delta_VMR,delta_P_VMR,delta_O_VMR,ends_with('_contribution'))%>%
  pivot_longer(-c(Treatment,Depth,Stage),names_to='Component',values_to='value')%>%group_by(Treatment,Depth,Stage,Component)%>%group_modify(~sum_ci(.x$value))%>%ungroup()
wr(component_summary,'component_change_summary')


# Portable analysis adapted from: core/analyze_MAG_vMAG_diversity_coupling.R
suppressPackageStartupMessages({library(dplyr);library(vegan);library(lmerTest);library(emmeans);library(ggplot2)})
options(contrasts=c("contr.sum","contr.poly"));set.seed(20260915)
out<-output_dir('alpha_coupling');dir.create(out,recursive=TRUE,showWarnings=FALSE)
savecsv<-function(d,n)write.csv(d,file.path(out,paste0(n,".csv")),row.names=FALSE)
metrics<-c(trimmed_mean="Trimmed Mean",mean="Mean",reads_per_base="Reads per base")
meta<-environment_metadata()
meta$Treatment<-factor(meta$Treatment,c("Near natural","Restored","Damaged"));meta$Time<-factor(meta$Time,c("Predrought","Drought","Rewet"));meta$Depth<-factor(meta$Depth,c("5 cm","20 cm"));meta$Code<-factor(meta$Code);meta$UnitDepth<-interaction(meta$Code,meta$Depth)
al<-rows<-raw<-inter<-slopes<-qc<-loo<-list()
for(met in names(metrics)) {
 d<-meta;d$metric<-met
 for(kind in c("mags","vmags")) {
  v<-coverage_matrix(kind,met);stopifnot(!anyDuplicated(rownames(v)),all(meta$Sample_name%in%colnames(v)),all(is.finite(v)),all(v>=0))
  v<-t(v[,meta$Sample_name]);stopifnot(all(rowSums(v)>0))
  p<-decostand(v,"total")
  for(idx in c("Shannon","Simpson","Pielou"))d[[paste(kind,idx,sep="_")]]<-switch(idx,Shannon=diversity(p),Simpson=diversity(p,"simpson"),Pielou=diversity(p)/log(rowSums(p>0)))
 }
 al[[met]]<-d
 for(idx in c("Shannon","Simpson","Pielou"))for(dep in levels(d$Depth)) {
  z<-droplevels(subset(d,Depth==dep));z$x<-as.numeric(scale(z[[paste0("mags_",idx)]]));z$y<-z[[paste0("vmags_",idx)]]
  sd_x<-sd(z[[paste0("mags_",idx)]])
  for(method in c("pearson","spearman")) {
   rr<-cor.test(z$x,z$y,method=method,exact=FALSE)
   raw[[length(raw)+1]]<-data.frame(metric=met,index=idx,Depth=dep,method=method,r=unname(rr$estimate),p=rr$p.value)
  }
  for(model in c("mixed","within_core_fixed","moisture_adjusted")) {
   f<-switch(model,mixed=lmer(y~x+Treatment*Time+log_reads+(1|Code),z),within_core_fixed=lm(y~x+Code+Time+Treatment:Time+log_reads,z),moisture_adjusted=lmer(y~x+Moisture+Treatment*Time+log_reads+(1|Code),z))
   co<-coef(summary(f))["x",];df<-if(model=="within_core_fixed")df.residual(f) else co[3];p<-if(model=="within_core_fixed")co[4] else co[5]
   ci<-co[1]+c(-1,1)*qt(.975,df)*co[2]
   rows[[length(rows)+1]]<-data.frame(metric=met,index=idx,Depth=dep,model=model,n=nrow(z),slope_per_SD=co[1],lower=ci[1],upper=ci[2],MAG_SD=sd_x,slope_per_unit=co[1]/sd_x,p=p,singular=if(model=="within_core_fixed")NA else isSingular(f),residual_shapiro_p=shapiro.test(resid(f))$p.value)
  }
  if(idx=="Shannon"&met=="trimmed_mean")for(code in levels(z$Code)) {
   zz<-droplevels(z[z$Code!=code,]);f<-lmer(y~x+Treatment*Time+log_reads+(1|Code),zz);co<-coef(summary(f))["x",]
   loo[[length(loo)+1]]<-data.frame(Depth=dep,removed_core=code,slope=co[1],p=co[5])
  }
 }
 # Common scaling across both depths for formal slope comparisons.
 d$x<-as.numeric(scale(d$mags_Shannon));d$y<-d$vmags_Shannon
 m0<-lmer(y~x+Treatment*Depth*Time+log_reads+(1|Code)+(1|UnitDepth),d,REML=FALSE)
 md<-update(m0,.~.+x:Depth);mt<-update(m0,.~.+x:Treatment)
 ma<-update(m0,.~.+x:Depth+x:Treatment);mf<-update(ma,.~.+x:Depth:Treatment)
 for(test in c("MAG_x_Depth","MAG_x_Treatment","MAG_x_Depth_x_Treatment")) {
  tt<-switch(test,MAG_x_Depth=anova(m0,md),MAG_x_Treatment=anova(m0,mt),MAG_x_Depth_x_Treatment=anova(ma,mf))
  inter[[length(inter)+1]]<-data.frame(metric=met,test=test,chisq=tt$Chisq[2],df=tt$Df[2],p=tt$`Pr(>Chisq)`[2])
 }
 em<-as.data.frame(summary(emtrends(update(mf,REML=TRUE),~Treatment*Depth,var="x",lmer.df="satterthwaite"),infer=c(TRUE,TRUE)))
 em$metric<-met;slopes[[met]]<-em
}
a<-bind_rows(al);r<-bind_rows(rows)%>%group_by(index,model)%>%mutate(q=p.adjust(p,"BH"))%>%ungroup()
ra<-bind_rows(raw)%>%group_by(index,method)%>%mutate(q=p.adjust(p,"BH"))%>%ungroup()
it<-bind_rows(inter)%>%mutate(q=p.adjust(p,"BH"));sl<-bind_rows(slopes)%>%mutate(q=p.adjust(p.value,"BH"))
savecsv(a,"sample_paired_diversity");savecsv(r,"adjusted_associations");savecsv(ra,"raw_correlations");savecsv(it,"Shannon_slope_interactions");savecsv(sl,"exploratory_Treatment_Depth_slopes");savecsv(bind_rows(loo),"trimmed_Shannon_leave_core_out")

# Portable analysis adapted from: core/analyze_MAG_vMAG_abundance_turnover.R
suppressPackageStartupMessages({library(dplyr);library(vegan);library(lmerTest);library(ggplot2)})
options(contrasts=c("contr.sum","contr.poly"));set.seed(20260915)
out<-output_dir('abundance_turnover');dir.create(out,recursive=TRUE,showWarnings=FALSE)
savecsv<-function(d,n)write.csv(d,file.path(out,paste0(n,".csv")),row.names=FALSE)
meta<-environment_metadata()
meta$Treatment<-factor(meta$Treatment,c("Near natural","Restored","Damaged"));meta$Depth<-factor(meta$Depth,c("5 cm","20 cm"));meta$Time<-factor(meta$Time,c("Predrought","Drought","Rewet"));meta$Code<-factor(meta$Code)
metrics<-c(trimmed_mean="Trimmed Mean",mean="Mean",reads_per_base="Reads per base")
ab<-abtests<-turn<-betests<-raw<-qc<-list()
pairs<-list("Predrought to Drought"=c("Predrought","Drought"),"Drought to Rewet"=c("Drought","Rewet"),"Predrought to Rewet"=c("Predrought","Rewet"))
for(met in names(metrics)) {
 d<-meta;d$metric<-met;distances<-list()
 for(kind in c("mags","vmags")) {
  stopifnot(all(is.finite(m)),all(m>=0),all(rowSums(m)>0))
  d[[paste0(kind,"_sum")]]<-rowSums(m)
  d[[paste0(kind,"_per_million_R1")]]<-rowSums(m)/d$num_reads*1e6
  distances[[kind]]<-as.matrix(vegdist(decostand(m,"total"),"bray"))
 }
 d$log_MAG<-log10(d$mags_per_million_R1);d$log_vMAG<-log10(d$vmags_per_million_R1);ab[[met]]<-d
 for(dep in levels(d$Depth)) {
  z<-droplevels(subset(d,Depth==dep));z$x<-z$log_MAG;z$y<-z$log_vMAG
  rr<-cor.test(z$x,z$y);raw[[length(raw)+1]]<-data.frame(metric=met,analysis="abundance",group=dep,r=unname(rr$estimate),p=rr$p.value,n=nrow(z))
  for(model in c("mixed","within_core_fixed","moisture_adjusted")) {
   f<-switch(model,mixed=lmer(y~x+Treatment*Time+log_reads+(1|Code),z),within_core_fixed=lm(y~x+Code+Time+Treatment:Time+log_reads,z),moisture_adjusted=lmer(y~x+Moisture+Treatment*Time+log_reads+(1|Code),z))
   cf<-coef(summary(f))["x",];df<-if(model=="within_core_fixed")df.residual(f) else cf[3];pv<-if(model=="within_core_fixed")cf[4] else cf[5];ci<-cf[1]+c(-1,1)*qt(.975,df)*cf[2]
   abtests[[length(abtests)+1]]<-data.frame(metric=met,Depth=dep,model=model,n=nrow(z),slope=cf[1],lower=ci[1],upper=ci[2],p=pv,singular=if(model=="within_core_fixed")NA else isSingular(f))
  }
  # With an explicit reads covariate, the log-log slope is invariant to common library division.
  norm<-lm(y~x+Code+Time+Treatment:Time+log_reads,z)
  rawfit<-lm(log10(vmags_sum)~log10(mags_sum)+Code+Time+Treatment:Time+log_reads,z)
  stopifnot(abs(coef(norm)["x"]-coef(rawfit)["log10(mags_sum)"])<1e-8)
 }
 for(co in levels(d$Code))for(dep in levels(d$Depth))for(transition in names(pairs)) {
  ii<-which(d$Code==co&d$Depth==dep);ix<-ii[match(pairs[[transition]],d$Time[ii])];stopifnot(!anyNA(ix))
  turn[[length(turn)+1]]<-data.frame(metric=met,Code=co,Treatment=as.character(d$Treatment[ix[1]]),Depth=dep,Transition=transition,
   first_sample=d$Sample_name[ix[1]],second_sample=d$Sample_name[ix[2]],
   MAG_Bray=distances$mags[ix[1],ix[2]],vMAG_Bray=distances$vmags[ix[1],ix[2]],
   mean_log_reads=mean(d$log_reads[ix]),abs_read_change=abs(diff(d$log_reads[ix])),signed_read_change=diff(d$log_reads[ix]),
   MAG_log_abundance_change=diff(d$log_MAG[ix]),vMAG_log_abundance_change=diff(d$log_vMAG[ix]))
 }
}
td<-bind_rows(turn);td$Code<-factor(td$Code);td$Treatment<-factor(td$Treatment,levels(meta$Treatment));td$Depth<-factor(td$Depth,levels(meta$Depth))
change<-list()
for(met in names(metrics))for(transition in names(pairs)) {
 z<-droplevels(subset(td,metric==met&Transition==transition))
 for(response in c("beta_turnover","abundance_change")) {
  z$x<-if(response=="beta_turnover")z$MAG_Bray else z$MAG_log_abundance_change
  z$y<-if(response=="beta_turnover")z$vMAG_Bray else z$vMAG_log_abundance_change
  z$read_change<-if(response=="beta_turnover")z$abs_read_change else z$signed_read_change
  f<-lmer(y~x+Treatment*Depth+mean_log_reads+read_change+(1|Code),z)
  co<-coef(summary(f))["x",];ci<-co[1]+c(-1,1)*qt(.975,co[3])*co[2]
  rr<-cor.test(z$x,z$y)
  betests[[length(betests)+1]]<-data.frame(metric=met,Transition=transition,response=response,scope="pooled_adjusted",Depth="Both",n=nrow(z),slope=co[1],lower=ci[1],upper=ci[2],p=co[5],raw_r=unname(rr$estimate),singular=isSingular(f))
  # Within a single transition and depth each row is an independent core.
  for(dep in levels(z$Depth)) {
   zz<-droplevels(subset(z,Depth==dep));g<-lm(y~x+Treatment+mean_log_reads+read_change,zz);cc<-coef(summary(g))["x",];ci<-confint(g,"x")
   betests[[length(betests)+1]]<-data.frame(metric=met,Transition=transition,response=response,scope="within_depth",Depth=dep,n=nrow(zz),slope=cc[1],lower=ci[1],upper=ci[2],p=cc[4],raw_r=cor(zz$x,zz$y),singular=NA)
  }
 }
}
ar<-bind_rows(abtests)%>%group_by(model)%>%mutate(q=p.adjust(p,"BH"))%>%ungroup()
br<-bind_rows(betests)%>%group_by(response,scope)%>%mutate(q=p.adjust(p,"BH"))%>%ungroup()
loo<-list()
for(transition in names(pairs))for(dep in levels(meta$Depth)) {
 z<-droplevels(subset(td,metric=="trimmed_mean"&Transition==transition&Depth==dep))
 for(omit in as.character(z$Code)) {
  zz<-droplevels(subset(z,Code!=omit))
  f<-lm(vMAG_Bray~MAG_Bray+Treatment+mean_log_reads+abs_read_change,zz)
  cc<-coef(summary(f))["MAG_Bray",]
  loo[[length(loo)+1]]<-data.frame(Transition=transition,Depth=dep,omitted_core=omit,slope=cc[1],p=cc[4])
 }
}
savecsv(bind_rows(loo),"trimmed_beta_leave_core_out")
savecsv(bind_rows(ab),"sample_abundances");savecsv(ar,"abundance_models");savecsv(td,"paired_temporal_changes");savecsv(br,"temporal_synchrony_models");savecsv(bind_rows(raw),"raw_abundance_correlations")

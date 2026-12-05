# Portable analysis adapted from: core/filter_merge_phylum_vmr_20261027.R
suppressPackageStartupMessages({library(dplyr);library(tidyr);library(lmerTest);library(emmeans);library(ggplot2);library(ggh4x)})
options(contrasts=c('contr.sum','contr.poly'));set.seed(20261027)
out <- output_dir('phylum_VMR')
dir.create(out,recursive=TRUE,showWarnings=FALSE)
put <- function(z,name,folder=out) write.csv(z,file.path(folder,paste0(name,'.csv')),row.names=FALSE,na='')
pi <- phylum_inputs(); phyla <- pi$phyla
meta <- sample_metadata(TRUE) %>% mutate(Treatment=factor(gsub('Near natural','Near Natural',Treatment),c('Near Natural','Restored','Damaged')),Time=factor(Time,phase_names),Code=factor(Code))
vp <- pi$vp; hp <- pi$hp; pairs <- pi$pairs
v <- coverage_matrix(); m <- coverage_matrix('mags')
collapse <- function(z) sub('_[A-Z]+$','',z)
crosswalk <- tibble(Original_phylum=phyla,Separate=phyla,Merged=collapse(phyla))
put(crosswalk,'suffix_crosswalk')
all_support <- list();sens <- list();validation <- list();outputs <- list()
contrasts <- list('Drawdown - High'=c(-1,1,0),'Rise - Drawdown'=c(0,-1,1),'Rise - High'=c(-1,0,1))
time_pairs <- list('Drawdown - High'=c('Predrought','Drought'),'Rise - Drawdown'=c('Drought','Rewet'),'Rise - High'=c('Predrought','Rewet'))
bh <- function(p,n=length(p)) {q<-p.adjust(replace(p,!is.finite(p),1),'BH',n=n);q[!is.finite(p)]<-NA_real_;q}
control <- lmerControl(optimizer='bobyqa',optCtrl=list(maxfun=200000))
for(version in c('Separate','Merged')) {
 folder <- file.path(out,tolower(version));dir.create(folder,showWarnings=FALSE)
 transform <- if(version=='Separate') identity else collapse
 vv <- vp %>% mutate(Phylum=transform(Phylum)) %>% distinct(Phylum,Genome)
 hh <- hp %>% mutate(Phylum=transform(Phylum)) %>% distinct(Phylum,Genome)
 pp <- pairs %>% mutate(Phylum=transform(Phylum)) %>% distinct(Phylum,vMAG,MAG)
 support <- tibble(Phylum=sort(unique(transform(phyla)))) %>%
  left_join(pp %>% group_by(Phylum) %>% summarise(n_pairs=n(),n_local_hosts=n_distinct(MAG),n_local_viruses=n_distinct(vMAG),.groups='drop'),by='Phylum') %>%
  left_join(vv %>% count(Phylum,name='n_pool_viruses'),by='Phylum') %>%
  left_join(hh %>% count(Phylum,name='n_pool_hosts'),by='Phylum') %>%
  mutate(keep=n_pairs>=10 & n_local_hosts>=3,
   reason=case_when(keep~'Retained',n_pairs<10 & n_local_hosts<3~'Fewer than 10 pairs and 3 hosts',n_pairs<10~'Fewer than 10 pairs',TRUE~'Fewer than 3 hosts'),Version=version)
 put(support,'phylum_support_and_filter',folder);all_support[[version]]<-support
 sens[[version]] <- bind_rows(lapply(c(5,10,20),function(cut) {
  tibble(Version=version,Minimum_pairs=cut,Minimum_hosts=3,n_retained=sum(support$n_pairs>=cut & support$n_local_hosts>=3),
   Retained_phyla=paste(support$Phylum[support$n_pairs>=cut & support$n_local_hosts>=3],collapse='; '),
   n_retained_pair_only=sum(support$n_pairs>=cut))
 }))
 keep <- sort(support$Phylum[support$keep]);cat(version,': retaining',length(keep),'phyla\n')
 put(filter(vv,Phylum %in% keep),'viral_pool_members',folder)
 put(filter(hh,Phylum %in% keep),'host_pool_members',folder)
 put(filter(pp,Phylum %in% keep),'retained_local_pairs',folder)
 d <- bind_rows(lapply(keep,function(ph) {
  vs <- colSums(v[vv$Genome[vv$Phylum==ph],meta$Sample_name,drop=FALSE])
  hs <- colSums(m[hh$Genome[hh$Phylum==ph],meta$Sample_name,drop=FALSE])
  meta %>% mutate(Phylum=ph,Viral_abundance=vs,Host_abundance=hs,VMR=ifelse(hs>0,vs/hs,NA_real_),
   log10_VMR=ifelse(is.finite(VMR)&VMR>0,log10(VMR),NA_real_))
 }))
 stopifnot(nrow(d)==length(keep)*90,!anyDuplicated(d[c('Phylum','Sample_name')]))
 put(d,'phylum_sample_values',folder)
 put(d %>% group_by(Phylum,Depth,Treatment,Time) %>% summarise(n_positive=sum(is.finite(log10_VMR)),
  n_host_zero=sum(Host_abundance==0),n_virus_zero=sum(Viral_abundance==0),.groups='drop'),'sample_support',folder)
 models<-list();diagnostics<-list();raw<-list()
 for(ph in keep) for(dep in levels(meta$Depth)) {
  key<-paste(ph,dep);z<-d %>% filter(Phylum==ph,Depth==dep,is.finite(log10_VMR));warnings<-character()
  fit<-tryCatch(withCallingHandlers(lmer(log10_VMR~Treatment*Time+(1|Code),data=z,REML=TRUE,control=control),
   warning=function(w){warnings<<-c(warnings,conditionMessage(w));invokeRestart('muffleWarning')},
   message=function(w){warnings<<-c(warnings,conditionMessage(w));invokeRestart('muffleMessage')}),error=function(e)e)
  if(inherits(fit,'error')) {diagnostics[[key]]<-tibble(Phylum=ph,Depth=dep,n=nrow(z),status='Failed',message=conditionMessage(fit));next}
  models[[key]]<-fit
  diagnostics[[key]]<-tibble(Phylum=ph,Depth=dep,n=nrow(z),status='Fitted',singular=isSingular(fit),
   rank_deficient=length(attr(getME(fit,'X'),'col.dropped'))>0,message=paste(unique(warnings),collapse='; '))
  est<-as.data.frame(summary(contrast(emmeans(fit,~Time|Treatment,lmer.df='satterthwaite'),contrasts,adjust='none'),infer=c(TRUE,TRUE),adjust='none'))
  raw[[key]]<-est %>% mutate(Phylum=ph,Depth=dep)
 }
 ct<-expand_grid(Phylum=keep,Depth=levels(meta$Depth),Treatment=levels(meta$Treatment),contrast=names(contrasts)) %>%
  left_join(bind_rows(raw),by=c('Phylum','Depth','Treatment','contrast'))
 np<-vapply(seq_len(nrow(ct)),function(i){r<-ct[i,];tt<-time_pairs[[r$contrast]]
  z<-d %>% filter(Phylum==r$Phylum,Depth==r$Depth,Treatment==r$Treatment) %>%
   select(Code,Time,log10_VMR) %>% pivot_wider(names_from=Time,values_from=log10_VMR)
  as.integer(sum(is.finite(z[[tt[1]]]) & is.finite(z[[tt[2]]])))
 },integer(1))
 ct<-ct %>% mutate(n_paired_cores=np,model_p=p.value,
  status=case_when(!is.finite(model_p)~'Not estimable',n_paired_cores<3~'Fewer than 3 paired cores',TRUE~'Tested'),
  p.value=ifelse(status=='Tested',model_p,NA_real_),q_BH=bh(p.value),
  q_BH_450_slot_sensitivity=bh(p.value,450),effect_log2=estimate/log10(2),ratio=10^estimate,
  lower_ratio=10^lower.CL,upper_ratio=10^upper.CL)
 put(ct,'time_contrasts_all_three',folder);put(bind_rows(diagnostics),'model_diagnostics',folder)
 saveRDS(models,file.path(folder,'mixed_models.rds'))

}

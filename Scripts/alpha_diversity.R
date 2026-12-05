# Portable analysis adapted from: core/plot_alpha_depth_specific_corners.R
suppressPackageStartupMessages({library(ggplot2);library(patchwork);library(lmerTest);library(car)})
options(contrasts=c("contr.sum","contr.poly"))
out <- output_dir('alpha')
significant_only <- identical(Sys.getenv("ALPHA_SIGNIFICANT_ONLY"),"1")
if(significant_only)out <- file.path(out,"significant_only")
dir.create(out,recursive=TRUE,showWarnings=FALSE)
d <- alpha_data()
d$Treatment <- factor(d$Treatment,c("Near Natural","Restored","Damaged"))
d$Time <- factor(d$Time,c("Predrought","Drought","Rewet"))
d$Depth <- factor(d$Depth,c("5 cm","20 cm"))
stopifnot(nrow(d)==180)
stars <- function(q)ifelse(q<.001,"***",ifelse(q<.01,"**",ifelse(q<.05,"*","ns")))

for(kind in c('mags','vmags')) {
  a <- coverage_matrix(kind)
  ix <- which(d$Community==kind)
  recomputed <- vegan::diversity(t(a[,d$Sample_name[ix],drop=FALSE]))
  stopifnot(max(abs(recomputed-d$Shannon[ix]))<1e-10)
  d$Shannon[ix] <- recomputed
}

rows <- models <- list()
for(kind in c("mags","vmags"))for(dep in levels(d$Depth)) {
  z <- droplevels(subset(d,Community==kind & Depth==dep))
  stopifnot(nrow(z)==45,length(unique(z$Code))==15,all(table(z$Code,z$Time)==1))
  f <- lmer(Shannon~Treatment*Time+log_reads+(1|Code),data=z,REML=TRUE)
  stopifnot(!isSingular(f),is.null(f@optinfo$conv$lme4$messages))
  a <- as.data.frame(anova(f,type=3,ddf="Satterthwaite"))
  lf <- lm(Shannon~Treatment*Time+log_reads,data=z)
  la <- as.data.frame(car::Anova(lf,type=3))
  terms <- rownames(a)
  key <- paste(kind,dep,sep="_")
  rows[[key]] <- data.frame(Community=kind,Depth=dep,term=terms,
    partial_eta2=la[terms,"Sum Sq"]/(la[terms,"Sum Sq"]+sum(residuals(lf)^2)),
    mixed_F=a$`F value`,df1=a$NumDF,df2=a$DenDF,mixed_p=a$`Pr(>F)`,
    singular=isSingular(f),n=nrow(z),cores=length(unique(z$Code)))
  models[[key]] <- list(mixed=f,ordinary_lm=lf)
}
st <- do.call(rbind,rows)
st$mixed_q <- p.adjust(st$mixed_p,"BH")
st$significance <- stars(st$mixed_q)
write.csv(st,file.path(out,'depth_specific_all_16_tests.csv'),row.names=FALSE)
write.csv(d,file.path(out,'recomputed_Shannon.csv'),row.names=FALSE)
saveRDS(models,file.path(out,'models.rds'))

# Across-depth annotations retain the original multiple-metric correction
# families: three MAG metrics and four vMAG inputs, separately for each term.
global_rows<-list()
for(kind in c('mags','vmags')) {
  metrics<-c('reads_per_base','mean','trimmed_mean')
  if(kind=='vmags')metrics<-c(metrics,'previous_relative')
  for(metric in metrics) {
    z<-subset(d,Community==kind);z$Code<-factor(z$Code)
    z$UnitDepth<-interaction(z$Code,z$Depth,drop=TRUE)
    a<-if(metric=='previous_relative')as.matrix(read.csv('Data/virus/all_vmags_coverage_merged_new.csv',row.names=1,check.names=FALSE))else coverage_matrix(kind,metric)
    z$Shannon<-vegan::diversity(t(a[,z$Sample_name,drop=FALSE]))
    fit<-lmer(Shannon~log_reads+Treatment*Depth*Time+(1|Code)+(1|UnitDepth),z,REML=TRUE)
    aa<-as.data.frame(anova(fit,type=3,ddf='Satterthwaite'))
    lmfit<-lm(Shannon~log_reads+Treatment*Depth*Time,z)
    la<-as.data.frame(car::Anova(lmfit,type=3));terms<-rownames(aa)
    global_rows[[paste(kind,metric)]]<-data.frame(Community=kind,Metric=metric,term=terms,
      p=aa$`Pr(>F)`,F=aa$`F value`,partial_eta2=la[terms,'Sum Sq']/(la[terms,'Sum Sq']+sum(resid(lmfit)^2)))
  }
}
global<-do.call(rbind,global_rows)
global$q<-ave(global$p,interaction(global$Community,global$term),FUN=function(p)p.adjust(p,'BH'))
write.csv(global,file.path(out,'global_depth_model_tests.csv'),row.names=FALSE)

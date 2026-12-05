# Portable analysis adapted from: core/plot_provirus_oxygen_exclusion.R
suppressPackageStartupMessages({library(ggplot2);library(lmerTest)})
out <- output_dir('lysogenic_oxygen')
lysogenic_label <- '--lysogenic-label' %in% commandArgs(trailingOnly=TRUE)
if(lysogenic_label)out <- file.path(out,'lysogenic_abundance_ratio_label')
dir.create(out,recursive=TRUE,showWarnings=FALSE)
d <- subset(provirus_data(),!is.na(Oxygen))
d$Sample <- factor(d$Sample,c('DAM','NAT','RES'))
stopifnot(nrow(d)==86,!anyDuplicated(d$Sample_name),all(is.finite(d$Ratio)),all(is.finite(d$Oxygen)))
excluded <- d[d$Sample_name=='D50',]
stopifnot(nrow(excluded)==1,excluded$Sample=='NAT',excluded$Depth==20,
  excluded$Time=='Drought',excluded$Ratio==max(d$Ratio[d$Sample=='NAT']))
keep <- d[d$Sample_name!='D50',]
stopifnot(nrow(keep)==85)
stars <- function(q)ifelse(q<.001,'***',ifelse(q<.01,'**',ifelse(q<.05,'*','ns')))
rows <- mixed_rows <- models <- list()
for(version in c('All observations','Exclude D50')) {
  dd <- if(version=='All observations')d else keep
  part <- sensitivity <- list()
  for(treat in levels(d$Sample)) {
    z <- dd[dd$Sample==treat,]
    m <- lm(Ratio~Oxygen,data=z)
    cf <- coef(summary(m));ci <- confint(m)['Oxygen',]
    part[[treat]] <- data.frame(version=version,Treatment=treat,n=nrow(z),cores=length(unique(z$Core)),
      intercept=coef(m)[1],slope=coef(m)[2],slope_lower=ci[1],slope_upper=ci[2],
      R2=summary(m)$r.squared,p=cf['Oxygen','Pr(>|t|)'])
    # A separate sensitivity accounts for core clustering; it does not change the original descriptive OLS graphic.
    z$Core <- factor(z$Core)
    mm <- lmer(Ratio~Oxygen+(1|Core),data=z,REML=TRUE)
    mc <- coef(summary(mm))
    sensitivity[[treat]] <- data.frame(version=version,Treatment=treat,n=nrow(z),
      slope=mc['Oxygen','Estimate'],p=mc['Oxygen','Pr(>|t|)'],singular=isSingular(mm),
      convergence=paste(mm@optinfo$conv$lme4$messages,collapse='; '))
    models[[paste(version,treat,sep='_')]] <- list(ordinary=m,core_random_intercept=mm)
  }
  rr <- do.call(rbind,part);rr$q_BH3 <- p.adjust(rr$p,'BH');rr$significance <- stars(rr$q_BH3)
  rows[[version]] <- rr
  ss <- do.call(rbind,sensitivity);ss$q_BH3 <- p.adjust(ss$p,'BH');ss$significance <- stars(ss$q_BH3)
  mixed_rows[[version]] <- ss
}
stats <- do.call(rbind,rows)
write.csv(stats,file.path(out,'regression_before_after.csv'),row.names=FALSE)
write.csv(do.call(rbind,mixed_rows),file.path(out,'core_clustering_sensitivity.csv'),row.names=FALSE)
write.csv(excluded,file.path(out,'excluded_observation.csv'),row.names=FALSE)

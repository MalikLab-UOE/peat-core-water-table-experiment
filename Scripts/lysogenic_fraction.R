# Portable analysis adapted from: core/plot_provirus_alpha_style.R
suppressPackageStartupMessages({library(ggplot2);library(lmerTest);library(car);library(grid);library(gtable)})
options(contrasts=c('contr.sum','contr.poly'))
out <- output_dir('lysogenic_fraction')
pooled <- '--pooled-time' %in% commandArgs(trailingOnly=TRUE)
lysogenic_label <- '--lysogenic-label' %in% commandArgs(trailingOnly=TRUE)
if(pooled)out <- file.path(out,'pooled_treatment_boxes')
narrow <- '--narrow' %in% commandArgs(trailingOnly=TRUE)
if(narrow)out <- file.path(out,'narrower')
fig_width <- if(narrow)8.4 else 10.6
extra_narrow <- '--extra-narrow' %in% commandArgs(trailingOnly=TRUE)
if(extra_narrow) {
  out <- file.path(out,'extra_narrow')
  fig_width <- 7.4
}
if(lysogenic_label)out <- file.path(out,'lysogenic_abundance_ratio_label')
dir.create(out,recursive=TRUE,showWarnings=FALSE)
d <- provirus_data()
d$Treatment <- factor(d$Sample,c('NAT','RES','DAM'),c('Near Natural','Restored','Damaged'))
d$Depth <- factor(d$Depth,c(5,20),c('5 cm','20 cm'))
d$Time <- factor(d$Time,c('Predrought','Drought','Rewet'))
d$Core <- factor(d$Core)
d$CoreDepth <- interaction(d$Core,d$Depth,drop=TRUE)
d$response <- log10(d$Ratio+1e-6)
stopifnot(nrow(d)==90,!anyDuplicated(d$Sample_name),nlevels(d$Core)==15,
  all(table(d$Treatment,d$Depth,d$Time)==5),all(table(d$Core,d$Depth,d$Time)==1),
  all(is.finite(d$response)),all(d$Ratio>0 & d$Ratio<1),
  max(abs(d$Ratio-d$Provirus_sum/d$Total))<1e-10,
  max(abs(d$Total-d$Provirus_sum-d$Other_sum))<1e-7)
stars <- function(q)ifelse(q<.001,'***',ifelse(q<.01,'**',ifelse(q<.05,'*','ns')))
models <- list();tests <- list();diag <- list()
for(scope in c('Global',levels(d$Depth))) {
  z <- if(scope=='Global')d else droplevels(d[d$Depth==scope,])
  fixed <- if(scope=='Global')response~Treatment*Depth*Time+z_reads else response~Treatment*Time+z_reads
  mixed <- update(fixed,.~.+(1|Core))
  fit <- lmer(mixed,data=z,REML=TRUE)
  ordinary <- lm(fixed,data=z)
  stopifnot(is.null(fit@optinfo$conv$lme4$messages))
  a <- as.data.frame(anova(fit,type=3,ddf='Satterthwaite'))
  la <- as.data.frame(car::Anova(ordinary,type=3))
  terms <- rownames(a)
  tests[[scope]] <- data.frame(scope=scope,term=terms,
    partial_eta2=la[terms,'Sum Sq']/(la[terms,'Sum Sq']+sum(residuals(ordinary)^2)),
    mixed_F=a$`F value`,df1=a$NumDF,df2=a$DenDF,p=a$`Pr(>F)`,
    singular=isSingular(fit),n=nrow(z),cores=nlevels(z$Core))
  diag[[scope]] <- data.frame(scope=scope,singular=isSingular(fit),sigma=sigma(fit),
    max_abs_standardized_residual=max(abs(resid(fit)/sigma(fit))),
    residual_shapiro_p=shapiro.test(resid(fit))$p.value,
    residual_skew=mean((resid(fit)/sd(resid(fit)))^3))
  models[[scope]] <- list(mixed=fit,ordinary_lm=ordinary)
}
all_tests <- do.call(rbind,tests)
all_tests$family <- ifelse(all_tests$scope=='Global','Global factorial: 8 terms','Depth-specific: 2 depths x 4 terms')
all_tests$q <- ave(all_tests$p,all_tests$family,FUN=function(p)p.adjust(p,'BH'))
all_tests$significance <- stars(all_tests$q)
stopifnot(nrow(all_tests)==16)

# Sensitivity to a persistent within-core depth effect, without selecting a model by significance.
sens <- lmer(response~Treatment*Depth*Time+z_reads+(1|Core)+(1|CoreDepth),d,REML=TRUE)
sa <- as.data.frame(anova(sens,type=3,ddf='Satterthwaite'))
sensitivity <- data.frame(term=rownames(sa),F=sa$`F value`,p=sa$`Pr(>F)`,
  q=p.adjust(sa$`Pr(>F)`,'BH'),singular=isSingular(sens))
models$global_core_depth_sensitivity <- sens
write.csv(sensitivity,file.path(out,'global_core_depth_sensitivity.csv'),row.names=FALSE)
write.csv(all_tests,file.path(out,'all_model_terms.csv'),row.names=FALSE)
write.csv(do.call(rbind,diag),file.path(out,'model_diagnostics.csv'),row.names=FALSE)
saveRDS(models,file.path(out,'models.rds'))


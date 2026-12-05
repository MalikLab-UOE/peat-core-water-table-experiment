# Portable analysis adapted from: core/update_fig4a_trimmed_mean_20261106.R
suppressPackageStartupMessages({library(lmerTest);library(emmeans);library(car)})
options(contrasts=c('contr.sum','contr.poly'))
out <- output_dir('VMR');dir.create(out,recursive=TRUE,showWarnings=FALSE)
stars <- function(q) ifelse(q<.001,'***',ifelse(q<.01,'**',ifelse(q<.05,'*','ns')))
d <- sample_metadata(TRUE)
d$Treatment <- factor(d$Treatment,c('Near natural','Restored','Damaged'))
d$Depth <- factor(d$Depth,c('5 cm','20 cm'));d$Time <- factor(d$Time,c('Predrought','Drought','Rewet'))
d$Code <- factor(d$Code);d$CoreDepth <- interaction(d$Code,d$Depth,drop=TRUE)
stopifnot(nrow(d)==90,all(table(d$Code,d$Depth,d$Time)==1))
for(kind in c('mags','vmags')) {
  a <- coverage_matrix(kind)
  stopifnot(all(is.finite(a)),all(a>=0),!anyDuplicated(rownames(a)))
  d[[if(kind=='mags')'total_MAG' else 'total_vMAG']] <- colSums(a[,d$Sample_name,drop=FALSE])
}
d$VMR <- d$total_vMAG/d$total_MAG;d$log10_VMR <- log10(d$VMR)
stopifnot(all(is.finite(d$log10_VMR)))
get_tests <- function(mixed, fixed, scope) {
  a <- as.data.frame(anova(mixed, type = 3, ddf = "Satterthwaite"))
  la <- as.data.frame(car::Anova(fixed, type = 3))
  terms <- rownames(a)
  data.frame(scope = scope, term = terms,
    partial_eta2 = la[terms, "Sum Sq"] / (la[terms, "Sum Sq"] + sum(resid(fixed)^2)),
    mixed_F = a$`F value`, df1 = a$NumDF, df2 = a$DenDF, p = a$`Pr(>F)`,
    singular = isSingular(mixed), row.names = NULL)
}
fit_analysis <- function(dat) {
  global <- lmer(log10_VMR ~ Treatment * Depth * Time + (1 | Code) + (1 | CoreDepth), data = dat, REML = TRUE)
  global_lm <- lm(log10_VMR ~ Treatment * Depth * Time, data = dat)
  models <- list(Global = list(mixed = global, ordinary_lm = global_lm))
  omnibus <- list(Global = get_tests(global, global_lm, "Global"))
  for (dep in levels(dat$Depth)) {
    z <- droplevels(dat[dat$Depth == dep, ])
    mixed <- lmer(log10_VMR ~ Treatment * Time + (1 | Code), data = z, REML = TRUE)
    fixed <- lm(log10_VMR ~ Treatment * Time, data = z)
    models[[dep]] <- list(mixed = mixed, ordinary_lm = fixed)
    omnibus[[dep]] <- get_tests(mixed, fixed, dep)
  }
  tests <- do.call(rbind, omnibus)
  rownames(tests) <- NULL
  tests$family <- ifelse(tests$scope == "Global", "Global: 7 terms", "Depth-specific: 2 depths x 3 terms")
  tests$q <- ave(tests$p, tests$family, FUN = function(p) p.adjust(p, "BH"))
  tests$stars <- stars(tests$q)
  em <- emmeans(global, ~ Time | Treatment * Depth, lmer.df = "satterthwaite")
  contrast_spec <- list("Drought - Predrought" = c(-1, 1, 0), "Rewet - Drought" = c(0, -1, 1), "Rewet - Predrought" = c(-1, 0, 1))
  ct <- as.data.frame(summary(contrast(em, method = contrast_spec, adjust = "none"), infer = c(TRUE, TRUE), adjust = "none"))
  ct$q_BH18 <- p.adjust(ct$p.value, "BH", n = 18)
  ct$VMR_fold_later_over_earlier <- 10^ct$estimate
  ct$fold_lower_95 <- 10^ct$lower.CL
  ct$fold_upper_95 <- 10^ct$upper.CL
  ct$stars <- stars(ct$q_BH18)
  stopifnot(nrow(ct) == 18, nrow(tests) == 13)
  list(models = models, omnibus = tests, contrasts = ct, estimated_means = as.data.frame(em))
}


result <- fit_analysis(d)
write.csv(d,file.path(out,'sample_data.csv'),row.names=FALSE)
write.csv(result$omnibus,file.path(out,'omnibus_model_statistics.csv'),row.names=FALSE)
write.csv(result$contrasts,file.path(out,'time_pairwise_contrasts_BH18.csv'),row.names=FALSE)
saveRDS(result$models,file.path(out,'fitted_models.rds'))

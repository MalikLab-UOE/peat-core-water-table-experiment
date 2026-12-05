# Portable analysis adapted from: core/annotate_combined_beta_statistics.R
suppressPackageStartupMessages({library(vegan);library(ggplot2);library(patchwork);library(dplyr)})
options(contrasts=c("contr.sum","contr.poly"))
out <- output_dir('beta')
dir.create(out,recursive=TRUE,showWarnings=FALSE)
times <- c("high water table","Water table drawdown","Water table rise")
colors <- c("Near Natural"="#4DAF4A",Restored="#377EB8",Damaged="#E41A1C")
meta <- sample_metadata(TRUE)
meta$Treatment <- gsub('Near natural','Near Natural',meta$Treatment)
meta$Time <- times[match(meta$Time,phase_names)]
meta <- meta[order(meta$Code,meta$Depth,match(meta$Time,times)),]
rownames(meta) <- NULL
meta$Code <- factor(meta$Code)
meta$Treatment <- factor(meta$Treatment,names(colors))
meta$Depth <- factor(meta$Depth,c("5 cm","20 cm"))
meta$Time <- factor(meta$Time,times)
stopifnot(nrow(meta)==90,!anyNA(meta[c("Treatment","Depth","Time","log_reads")]),
          all(table(meta$Code,meta$Depth,meta$Time)==1),length(unique(meta$Code))==15)
nc <- nlevels(meta$Code);nd <- 2;nt <- 3;nperm <- 4999L
idx <- array(seq_len(nrow(meta)),dim=c(nt,nd,nc))
stopifnot(all(as.character(meta$Code[as.vector(idx[,,1])])==levels(meta$Code)[1]),
          all(as.character(meta$Time[idx[,1,1]])==times))
set.seed(20261012)
perms <- list(Treatment=matrix(0L,nperm,90),Depth=matrix(0L,nperm,90),Time=matrix(0L,nperm,90))
for(i in seq_len(nperm)) {
  # Move whole six-sample core profiles, preserving depth/phase correspondence.
  perms$Treatment[i,] <- as.vector(idx[,,sample.int(nc),drop=FALSE])
  pd <- pt <- idx
  for(k in seq_len(nc)) {
    # Depth exchange is synchronized across all three phases of a core.
    pd[,,k] <- idx[,sample.int(nd),k]
    # Phase exchange is synchronized across both depths of a core.
    pt[,,k] <- idx[sample.int(nt),,k]
  }
  perms$Depth[i,] <- as.vector(pd);perms$Time[i,] <- as.vector(pt)
}
for(term in names(perms))stopifnot(all(apply(perms[[term]],1,function(p)identical(sort(p),1:90))))
stopifnot(all(apply(perms$Treatment,1,function(p)all(meta$Depth[p]==meta$Depth & meta$Time[p]==meta$Time))),
          all(apply(perms$Depth,1,function(p)all(meta$Code[p]==meta$Code & meta$Time[p]==meta$Time))),
          all(apply(perms$Time,1,function(p)all(meta$Code[p]==meta$Code & meta$Depth[p]==meta$Depth))))
saveRDS(list(sample_order=meta$Sample_name,permutations=perms),file.path(out,"restricted_permutations.rds"))
mm <- model.matrix(~log_reads+Treatment*Depth*Time,meta)
asg <- attr(mm,"assign");term_names <- attr(terms(~log_reads+Treatment*Depth*Time),"term.labels")
stopifnot(qr(mm)$rank==ncol(mm))
results <- dispersion <- list();scores <- list();audits <- list()
for(kind in c("MAG","vMAG")) {
  message("Analyzing ",kind)
  d <- meta
  raw <- coverage_matrix(if(kind=='MAG')'mags' else 'vmags')
  x <- t(raw[,meta$Sample_name,drop=FALSE])
  stopifnot(all(is.finite(x)),all(x>=0),all(rowSums(x)>0))
  D <- vegdist(decostand(x,"total"),"bray")
  full <- dbrda(D~mm[,-1,drop=FALSE])
  for(term in c("Treatment","Depth","Time")) {
    message("  ",term)
    block <- match(term,term_names)
    target <- mm[,asg==block,drop=FALSE]
    nuisance <- mm[,asg!=block & asg!=0,drop=FALSE]
    fit <- dbrda(D~target+Condition(nuisance))
    test <- anova(fit,permutations=perms[[term]],model="reduced",parallel=1)
    stopifnot(abs(fit$tot.chi-full$tot.chi)<1e-10,
              abs(fit$CA$tot.chi-full$CA$tot.chi)<1e-10)
    results[[length(results)+1]] <- data.frame(Community=kind,term=term,
      R2=fit$CCA$tot.chi/fit$tot.chi,partial_R2=fit$CCA$tot.chi/(fit$CCA$tot.chi+fit$CA$tot.chi),
      F=test$F[1],df1=test$Df[1],df2=test$Df[2],p=test$`Pr(>F)`[1],n=90,cores=15,
      permutations=nperm,negative_eigenvalues=sum(fit$CA$eig<0))
    bd <- betadisper(D,meta[[term]],type="median",bias.adjust=TRUE)
    bt <- permutest(bd,permutations=perms[[term]])$tab
    dispersion[[length(dispersion)+1]] <- data.frame(Community=kind,term=term,F=bt$F[1],p=bt$`Pr(>F)`[1])
    saveRDS(fit,file.path(out,paste0(kind,"_",term,"_partial_dbrda.rds")))
  }
  ord <- metaMDS(D,k=2,trymax=100,trace=FALSE)
  d$NMDS1 <- scores(ord,display='sites')[,1]; d$NMDS2 <- scores(ord,display='sites')[,2]
  write.csv(d,file.path(out,paste0(kind,'_NMDS_scores.csv')),row.names=FALSE)
  d$Treatment <- factor(d$Treatment,names(colors));d$Time <- factor(d$Time,times)
  d$Depth <- factor(d$Depth,c("5 cm","20 cm"));scores[[kind]] <- d
}
st <- do.call(rbind,results);st$q <- p.adjust(st$p,"BH")
st$significance <- ifelse(st$q<.001,"***",ifelse(st$q<.01,"**",ifelse(st$q<.05,"*","ns")))
bd <- do.call(rbind,dispersion);bd$q <- p.adjust(bd$p,"BH")
write.csv(st,file.path(out,"beta_main_effect_tests_BH6.csv"),row.names=FALSE)
write.csv(bd,file.path(out,"dispersion_sensitivity_BH6.csv"),row.names=FALSE)


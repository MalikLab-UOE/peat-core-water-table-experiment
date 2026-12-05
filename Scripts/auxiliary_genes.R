# Figure 5 and Supplementary Figure 6: reconstruct from original annotation,
# predicted proteins, genome/contig mapping and per-sample coverage files.
suppressPackageStartupMessages({library(readr);library(Matrix)})
auxiliary_inputs <- function() cached('auxiliary',function() {
  norm <- function(x)gsub('=','_',gsub('\\./|\\.fasta','',x))
  map <- read.delim('Data/virus/vmags_singlegenom_map.tsv',header=FALSE)
  names(map)<-c('vmag','Genome');map$vmag<-norm(map$vmag);map$Genome<-norm(map$Genome)
  map<-distinct(map)
  raw <- read_tsv('Data/virus/amgs/aggregated_results/aggregated_results_categories.tsv',show_col_types=FALSE) %>%
    mutate(key=paste(Genome,Protein,sep='::'),Confidence=tolower(`Final AVG Confidence Level`)) %>%
    filter(Classification%in%c('metabolic','physiological','regulatory'),Confidence%in%c('medium','high','very high'))
  raw$vmag <- map$vmag[match(norm(raw$Genome),map$Genome)]
  ids <- rownames(coverage_matrix())
  fallback <- is.na(raw$vmag)&norm(raw$Genome)%in%ids
  raw$vmag[fallback] <- norm(raw$Genome[fallback])
  genes <- raw %>% distinct(key,Genome,Protein,Contig,vmag,Classification,Confidence,Function)
  stopifnot(nrow(genes)==547,!anyDuplicated(genes$key),!anyNA(genes$vmag),all(genes$vmag%in%ids))
  ln<-readLines('Data/virus/wtexperiment_vmags.faa');hdr<-sub(' .*','',substring(ln[startsWith(ln,'>')],2))
  vg<-regmatches(hdr,regexpr('^.+(?:_bin_[0-9]+|[.]part_[0-9]+)',hdr,perl=TRUE))
  protein_key<-function(x)gsub('[^A-Za-z0-9_.-]','_',x)
  ii<-match(protein_key(paste(genes$vmag,genes$Protein,sep='_')),protein_key(hdr))
  stopifnot(!anyNA(ii),all(vg[ii]==genes$vmag))
  cds<-as.integer(table(vg)[ids]);names(cds)<-ids
  stopifnot(length(cds)==6479,sum(cds)==83617,!anyNA(cds))
  classes<-c('metabolic','physiological','regulatory')
  counts<-sapply(classes,function(cl)as.integer(table(factor(genes$vmag[genes$Classification==cl],levels=ids))))
  rownames(counts)<-ids
  # Fractional allocation is across distinct L1 labels per gene, including zeros
  # for all non-carrier vMAGs in the community denominator.
  al<-raw %>% filter(Classification=='metabolic') %>% select(key,vmag,Feature=category_L1) %>%
    filter(!is.na(Feature),nzchar(trimws(Feature)),!tolower(trimws(Feature))%in%c('unknown','unclassified','na')) %>%
    distinct() %>% group_by(key) %>% mutate(Allocation=1/n()) %>% ungroup()
  missing<-genes %>% filter(Classification=='metabolic',!key%in%al$key) %>% transmute(key,vmag,Feature='Not assigned at L1',Allocation=1)
  al<-bind_rows(al,missing);features<-sort(unique(al$Feature))
  w<-sparseMatrix(i=match(al$Feature,features),j=match(al$vmag,ids),x=al$Allocation,dims=c(length(features),length(ids)),dimnames=list(features,ids))
  m<-sample_metadata() %>% arrange(Treatment,Code,Depth,Time)
  rel<-coverage_matrix()[ids,m$Sample_name];rel<-sweep(rel,2,colSums(rel),'/')
  list(genes=genes,counts=counts,cds=cds,allocation=al,weights=w,metadata=m,relative=rel,L1=as.matrix(w%*%rel)*1000)
})
core_values <- function(y,m) {
  cores<-unique(m$Code)
  list(cores=cores,health=sub('-.*','',cores),
    D5=sapply(cores,function(co)rowMeans(y[,m$Code==co&m$Depth==5,drop=FALSE])),
    D20=sapply(cores,function(co)rowMeans(y[,m$Code==co&m$Depth==20,drop=FALSE])))
}
signflip_p <- function(x) {
  signs<-as.matrix(expand.grid(rep(list(c(-1,1)),length(x))))
  mean(abs(signs%*%x)>=abs(sum(x))-max(1e-14,sum(abs(x))*1e-12))
}
sig_stars <- function(q)ifelse(is.na(q)|q>=.05,'',ifelse(q<.001,'***',ifelse(q<.01,'**','*')))
auxiliary_analysis <- function() cached('auxiliary_analysis',function() {
  a<-auxiliary_inputs();m<-a$metadata;cores<-unique(m$Code);health<-sub('-.*','',cores)
  set.seed(20261116);pl<-replicate(9999,sample(health))
  state <- function(v) {
    ss<-sum((v-mean(v))^2)
    obs<-sum(vapply(c('NAT','RES','DAM'),function(g)5*(mean(v[health==g])-mean(v))^2,numeric(1)))
    null<-Reduce('+',lapply(c('NAT','RES','DAM'),function(g)(as.numeric(crossprod(v-mean(v),pl==g))^2)/5))
    c(p=(1+sum(null>=obs-1e-12))/10000,R2=obs/ss)
  }
  sample<-bind_rows(lapply(colnames(a$counts),function(cl) {
    m %>% mutate(Classification=cl,Mean_count_per_vMAG=as.numeric(crossprod(a$counts[,cl],a$relative)),
      Mean_genomic_gene_percent=100*as.numeric(crossprod(a$counts[,cl]/a$cds,a$relative)))
  }))
  core<-sample %>% pivot_longer(c(Mean_count_per_vMAG,Mean_genomic_gene_percent),names_to='Metric',values_to='Value') %>%
    group_by(Classification,Metric,Code,Treatment,Depth) %>% summarise(Value=mean(Value),.groups='drop')
  tests<-list()
  for(metric in c('Mean_count_per_vMAG','Mean_genomic_gene_percent'))for(cl in colnames(a$counts)) {
    z<-core %>% filter(Metric==metric,Classification==cl) %>% select(Code,Depth,Value) %>% pivot_wider(names_from=Depth,values_from=Value,names_prefix='D')
    z<-z[match(cores,z$Code),];delta<-z$D20-z$D5
    h<-state((z$D20+z$D5)/2);hd<-state(delta)
    tests[[length(tests)+1]]<-data.frame(Classification=cl,Metric=metric,Test=c('Health','Depth','Health x depth'),
      p=c(h['p'],signflip_p(delta),hd['p']),R2=c(h['R2'],NA,hd['R2']),Mean_5=mean(z$D5),Mean_20=mean(z$D20),Ratio=mean(z$D20)/mean(z$D5))
  }
  tests<-bind_rows(tests) %>% mutate(q=p.adjust(p,'BH'),stars=sig_stars(q))
  pair<-core_values(a$L1,m);delta<-pair$D20-pair$D5
  L1tests<-data.frame(Feature=rownames(a$L1),p=apply(delta,1,signflip_p)) %>% mutate(q=p.adjust(p,'BH'),stars=sig_stars(q))
  group_tests<-bind_rows(lapply(c('NAT','RES','DAM'),function(g)data.frame(Feature=rownames(a$L1),Treatment=g,p=apply(delta[,health==g,drop=FALSE],1,signflip_p)))) %>% mutate(q=p.adjust(p,'BH'),stars=sig_stars(q))
  long<-bind_rows(lapply(seq_len(nrow(a$L1)),function(i)bind_rows(
    data.frame(Feature=rownames(a$L1)[i],Code=cores,Treatment=health,Depth=5,Value=pair$D5[i,]),
    data.frame(Feature=rownames(a$L1)[i],Code=cores,Treatment=health,Depth=20,Value=pair$D20[i,]))))
  set.seed(20261123)
  means<-long %>% group_by(Feature,Treatment,Depth) %>% group_modify(~{
    v<-.x$Value;b<-replicate(10000,mean(sample(v,length(v),replace=TRUE)))
    tibble(Mean=mean(v),Lower=quantile(b,.025),Upper=quantile(b,.975))}) %>% ungroup()
  set.seed(20261116)
  boot<-replicate(10000,unlist(lapply(c('NAT','RES','DAM'),function(g)sample(which(health==g),5,replace=TRUE))))
  effects<-bind_rows(lapply(colnames(a$counts),function(cl) {
    z<-core %>% filter(Classification==cl,Metric=='Mean_genomic_gene_percent') %>% select(Code,Depth,Value) %>% pivot_wider(names_from=Depth,values_from=Value,names_prefix='D')
    z<-z[match(cores,z$Code),];b<-apply(boot,2,function(ii)mean(z$D20[ii])/mean(z$D5[ii]))
    data.frame(Classification=cl,Ratio=mean(z$D20)/mean(z$D5),Lower=quantile(b,.025),Upper=quantile(b,.975))
  })) %>% left_join(tests %>% filter(Test=='Depth',Metric=='Mean_genomic_gene_percent') %>% select(Classification,q,stars),by='Classification')
  list(sample=sample,core=core,tests=tests,L1tests=L1tests,L1group_tests=group_tests,L1core=long,L1means=means,effects=effects)
})

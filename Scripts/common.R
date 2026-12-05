# Run scripts from the repository root. Inputs are unchanged project files.
suppressPackageStartupMessages({library(dplyr); library(tidyr); library(ggplot2)})
options(contrasts=c('contr.sum','contr.poly'))
.input_cache <- new.env(parent=emptyenv())
cached <- function(key, make) {
  if (!exists(key, .input_cache, inherits=FALSE)) assign(key, make(), .input_cache)
  get(key, .input_cache, inherits=FALSE)
}
input_csv <- function(path, ...) read.csv(file.path('Data',path), ...)
health_colors <- c(NAT='#4DAF4A',RES='#377EB8',DAM='#E41A1C')
health_labels <- c(NAT='Natural',RES='Restored',DAM='Damaged')
phase_names <- c('Predrought','Drought','Rewet')
output_dir <- function(name) {
  # Optional override keeps test runs outside the repository.
  p <- file.path(Sys.getenv('PEAT_RESULTS', 'Tables/Recomputed'),name)
  dir.create(p, recursive=TRUE, showWarnings=FALSE); p
}
save_plot <- function(p, name, width=10, height=6) {
  path <- file.path(Sys.getenv('PEAT_PLOTS','Plots/Recomputed'),name)
  dir.create(dirname(path),recursive=TRUE,showWarnings=FALSE)
  ggsave(paste0(path,'.pdf'),p,width=width,height=height)
  ggsave(paste0(path,'.png'),p,width=width,height=height,dpi=300)
}
sample_metadata <- function(labels=FALSE) {
  z <- cached('metadata',function() {
    m <- input_csv('samplelist_drought_new.csv') %>% filter(Drought=='Fluctuated')
    r <- read.delim('Data/read_counts.tsv')
    m$num_reads <- r$num_reads[match(m$Sample_name,r$sample)]
    m$log_reads <- log10(m$num_reads); m$z_reads <- m$log_reads-mean(m$log_reads)
    m$Treatment <- factor(m$Sample,c('NAT','RES','DAM'))
    m$Time <- factor(m$Time,phase_names)
    m$Core <- m$Code
    stopifnot(nrow(m)==90,!anyDuplicated(m$Sample_name),all(is.finite(m$log_reads)))
    m
  })
  if(labels) {
    z$Treatment <- factor(z$Sample,c('NAT','RES','DAM'),c('Near natural','Restored','Damaged'))
    z$Depth <- factor(z$Depth,c(5,20),c('5 cm','20 cm'))
  }
  z
}
coverage_matrix <- function(kind='vmags',metric='trimmed_mean') {
  cached(paste(kind,metric),function() {
    field <- c(trimmed_mean='Trimmed Mean',mean='Mean',reads_per_base='Reads per base',read_count='Read Count')[[metric]]
    ss <- sample_metadata()$Sample_name
    zz <- lapply(ss,function(s) read.delim(file.path('Data',paste0(kind,'_mapping_new'),paste0(s,'_',kind,'_coverage.tsv')),check.names=FALSE))
    ids <- sort(unique(unlist(lapply(zz,`[[`,'Genome'))))
    a <- matrix(0,length(ids),length(ss),dimnames=list(ids,ss))
    for(i in seq_along(ss)) {
      z <- zz[[i]]; col <- names(z)[endsWith(names(z),paste0(' ',field))]
      if(field=='Mean') col <- col[!endsWith(col,' Trimmed Mean')]
      stopifnot(length(col)==1,!anyDuplicated(z$Genome))
      a[match(z$Genome,ids),i] <- z[[col]]
    }
    stopifnot(all(is.finite(a)),all(a>=0),all(colSums(a)>0));a
  })
}
coverage_table <- function(kind,metric='trimmed_mean') data.frame(Genome=rownames(coverage_matrix(kind,metric)),coverage_matrix(kind,metric),check.names=FALSE)
provirus_ids <- function() cached('provirus_ids',function() {
  z <- read.delim('Data/provirus/vMAG_provirus_classification.tsv',stringsAsFactors=FALSE)
  stopifnot(identical(names(z),c('vMAG','Status')),!anyDuplicated(z$vMAG),
    !anyNA(z),all(z$Status%in%c('provirus','non-provirus')),
    nrow(z)==6479)
  ids <- z$vMAG[z$Status=='provirus']
  stopifnot(length(ids)==163);ids
})
environment_data <- function() cached('environment',function() {
  mm <- c(m1='Predrought',m4='Drought',m6='Rewet')
  core <- input_csv('samplelist_drought_new.csv') %>% transmute(Treatment=Sample,Replicate,Core=Code,Regime=ifelse(Drought=='Fluctuated','Drought','Control')) %>% distinct()
  ox <- input_csv('experimentenvdata/o2_droughtexp.csv',na.strings=c('NA','missing','')) %>%
    filter(Time%in%names(mm),Depth%in%c(4,20)) %>% transmute(Treatment=Site,Replicate,Time=unname(mm[Time]),Depth=ifelse(Depth==4,5,20),Oxygen=o2) %>%
    group_by(Treatment,Replicate,Time,Depth) %>% filter(n()==1) %>% ungroup()
  mo <- input_csv('experimentenvdata/Moisture_data_droughtexp.csv');names(mo)<-trimws(names(mo))
  mo <- mo %>% transmute(Treatment,Replicate,Time,Depth,Moisture=100*(before-after)/(before-tray_weight))
  dep <- crossing(core,Time=unname(mm),Depth=c(5,20)) %>% left_join(ox,by=c('Treatment','Replicate','Time','Depth')) %>% left_join(mo,by=c('Treatment','Replicate','Time','Depth'))
  flux <- function(files) bind_rows(lapply(files,function(f) input_csv(paste0('experimentenvdata/',f)) %>% transmute(Treatment,Replicate,Time=unname(mm[Measurement]),CO2=as.numeric(CO2),CH4=as.numeric(CH4))))
  dark <- flux(c('m1_dark_fluxes_updated.csv','m4_dark_fluxes.csv','dark_fluxes_m6.csv'))
  light <- flux(c('m1_light_fluxes_updated.csv','m4_light_fluxes.csv','light_fluxes_m6.csv'))
  gas <- crossing(core,Time=unname(mm)) %>% left_join(dark,by=c('Treatment','Replicate','Time')) %>% rename(CO2_dark=CO2,Methane=CH4) %>% left_join(light,by=c('Treatment','Replicate','Time')) %>% rename(CO2_light=CO2,CH4_light=CH4)
  list(depth=dep,flux=gas)
})
environment_metadata <- function() {
  m <- sample_metadata()
  e <- environment_data()
  m <- left_join(m,e$depth %>% select(Code=Core,Depth,Time,Oxygen,Moisture),by=c('Code','Depth','Time')) %>%
    left_join(e$flux %>% select(Code=Core,Time,CO2_dark,CO2_light,Methane),by=c('Code','Time'))
  m$Treatment <- factor(m$Sample,c('NAT','RES','DAM'),c('Near natural','Restored','Damaged'))
  m$Depth <- factor(m$Depth,c(5,20),c('5 cm','20 cm')); m
}
environment_long <- function() {
  e <- environment_data()
  bind_rows(e$depth %>% rename(O2=Oxygen) %>% pivot_longer(c(O2,Moisture),names_to='Endpoint',values_to='Value') %>% mutate(Depth_label=paste(Depth,'cm')),
    e$flux %>% rename(CO2=CO2_dark,CH4=Methane) %>% pivot_longer(c(CO2,CH4),names_to='Endpoint',values_to='Value') %>% mutate(Depth_label='Whole core')) %>%
    mutate(Wave_number=c(Predrought=1L,Drought=4L,Rewet=6L)[Time],Wave=paste0('m',Wave_number))
}
provirus_data <- function() {
  m <- sample_metadata();v <- coverage_matrix()[,m$Sample_name]; ids<-provirus_ids()
  m$Total<-colSums(v);m$Provirus_sum<-colSums(v[ids,,drop=FALSE]);m$Other_sum<-m$Total-m$Provirus_sum
  m$Ratio<-m$Provirus_sum/m$Total;m$Metric<-'Trimmed Mean'
  m$Oxygen<-environment_metadata()$Oxygen;m
}
alpha_data <- function() bind_rows(lapply(c('mags','vmags'),function(k) {
  m<-sample_metadata(TRUE);m$Treatment<-gsub('Near natural','Near Natural',m$Treatment)
  m$Community<-k;m$Shannon<-vegan::diversity(t(coverage_matrix(k)[,m$Sample_name]));m
}))
phylum_inputs <- function() cached('phylum',function() {
  e<-new.env();load('Data/hvlinks/.RData',envir=e)
  map<-e$vmags %>% transmute(Genome=gsub('\\./|\\.fasta','',V1),Virus=V2) %>% distinct()
  ph<-vapply(strsplit(e$iphop$Host.taxonomy,';',fixed=TRUE),function(x)sub('.*__','',x[2]),character(1))
  vp<-e$iphop %>% mutate(Phylum=ph) %>% select(Virus,Phylum) %>% distinct() %>% inner_join(map,by='Virus',relationship='many-to-many') %>% filter(Genome%in%rownames(coverage_matrix())) %>% distinct(Genome,Phylum)
  local<-e$housedata_iphop_split
  hp<-local %>% transmute(Genome=Host.genome,Phylum=sub('.*__','',Phylum)) %>% filter(Genome%in%rownames(coverage_matrix('mags'))) %>% distinct()
  pp<-map %>% inner_join(local,by='Virus',relationship='many-to-many') %>% transmute(vMAG=Genome,MAG=Host.genome,Phylum=sub('.*__','',Phylum)) %>% filter(vMAG%in%vp$Genome,MAG%in%hp$Genome) %>% distinct()
  phyla<-intersect(vp$Phylum,hp$Phylum)
  list(vp=filter(vp,Phylum%in%phyla),hp=filter(hp,Phylum%in%phyla),pairs=pp,phyla=sort(phyla))
})

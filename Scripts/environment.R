# Portable analysis adapted from: environment/plot_three_time_environment_flux_20261015.R
suppressPackageStartupMessages({library(dplyr);library(ggplot2);library(patchwork)})
two_columns <- '--two-columns' %in% commandArgs(trailingOnly=TRUE)
moisture_first <- two_columns || '--moisture-first' %in% commandArgs(trailingOnly=TRUE)
layout_suffix <- if(two_columns)'_two_columns' else if(moisture_first)'_moisture_first' else ''
result_dir <- output_dir('environment')
dir.create(result_dir,recursive=TRUE,showWarnings=FALSE)
input_file <- NULL
raw <- environment_long()
stopifnot(!anyDuplicated(raw[c('Core','Endpoint','Depth_label','Wave')]))
waves <- c(1L,4L,6L)
raw <- filter(raw,Wave_number%in%waves)
states <- c('NAT','RES','DAM');regimes<-c('Control','Drought')
gas_scale <- c(CO2=.167376858031658,CH4=.000930349831461143)
analysis_transform <- function(x,e)if(e%in%names(gas_scale))asinh(x/gas_scale[e]) else x
results<-pairs<-list();idx<-1L
for(e in c('O2','Moisture','CO2','CH4'))for(dep in unique(raw$Depth_label[raw$Endpoint==e]))
  for(st in states)for(reg in regimes)for(k in 1:2) {
    a<-waves[k];b<-waves[k+1L]
    d<-filter(raw,Endpoint==e,Depth_label==dep,Treatment==st,Regime==reg,is.finite(Value))
    z<-inner_join(select(filter(d,Wave_number==a),Core,earlier=Value),
      select(filter(d,Wave_number==b),Core,later=Value),by='Core')%>%arrange(Core)
    stopifnot(!anyDuplicated(z$Core));n<-nrow(z)
    z$change_raw<-z$later-z$earlier
    z$change_analysis<-analysis_transform(z$later,e)-analysis_transform(z$earlier,e)
    status<-if(n>=3)'tested' else 'not_tested_fewer_than_3_pairs'
    p<-statistic<-se<-lower<-upper<-exact_p<-NA_real_
    if(status=='tested') {
      tt<-t.test(z$change_analysis,mu=0,alternative='two.sided')
      p<-tt$p.value;statistic<-unname(tt$statistic)
      se<-sd(z$change_analysis)/sqrt(n);lower<-tt$conf.int[1];upper<-tt$conf.int[2]
      stopifnot(abs(p-2*pt(-abs(mean(z$change_analysis)/se),df=n-1))<1e-12)
      signs<-as.matrix(expand.grid(rep(list(c(-1,1)),n)))
      null<-as.numeric(signs%*%z$change_analysis)/n
      exact_p<-mean(abs(null)>=abs(mean(z$change_analysis))-1e-12)
    }
    results[[idx]]<-data.frame(Endpoint=e,Depth_label=dep,Treatment=st,Regime=reg,
      earlier_wave=paste0('m',a),later_wave=paste0('m',b),earlier_number=a,later_number=b,
      earlier_position=k,later_position=k+1L,n_pairs=n,matched_cores=paste(z$Core,collapse=';'),status=status,
      paired_mean_earlier=mean(z$earlier),paired_mean_later=mean(z$later),paired_change_raw=mean(z$change_raw),
      analysis_scale=if(e%in%names(gas_scale))paste0('asinh(value/',gas_scale[e],')') else 'raw',
      mean_change_analysis=mean(z$change_analysis),se_analysis=se,CI95_lower=lower,CI95_upper=upper,
      t=statistic,df=if(status=='tested')n-1 else NA_real_,p_value=p,exact_signflip_p=exact_p)
    pairs[[idx]]<-mutate(z,Endpoint=e,Depth_label=dep,Treatment=st,Regime=reg,
      earlier_wave=paste0('m',a),later_wave=paste0('m',b),status=status)
    idx<-idx+1L
  }
stats<-bind_rows(results)%>%group_by(Endpoint)%>%mutate(
  tests_in_BH_family=sum(is.finite(p_value)),q_BH_within_endpoint=p.adjust(p_value,'BH'),
  q_exact_signflip=p.adjust(exact_signflip_p,'BH'))%>%ungroup()%>%mutate(
  stars=case_when(is.na(p_value)~'',p_value<.001~'***',p_value<.01~'**',p_value<.05~'*',TRUE~''))
stopifnot(nrow(stats)==72,all(stats$n_pairs<=5),
  all(is.na(stats$p_value[stats$status!='tested'])),
  all(stats$stars[stats$status!='tested']==''))

write.csv(stats,file.path(result_dir,'adjacent_time_paired_tests.csv'),row.names=FALSE)
write.csv(bind_rows(pairs),file.path(result_dir,'paired_observations.csv'),row.names=FALSE)

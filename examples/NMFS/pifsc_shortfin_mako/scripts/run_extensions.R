library(rstan)
library(posterior)
library(data.table)
library(magrittr)
stopifnot(system2('python3',c('scripts/check_sources.py','--posterior'))==0)
out <- 'build/extensions'
dir.create(out,recursive=TRUE,showWarnings=FALSE)
# Require the accepted posterior diagnostics before extending those draws.
h <- read.csv('build/posterior_comparison/health.csv')
stopifnot(nrow(h)==2,all(h$passed))
s <- as.array(readRDS('build/stan_posterior/fit.rds'))
raw_names <- c('raw_logK','raw_logr','raw_logx0','raw_logsigmap','raw_sigmao_add',
 paste0('raw_epsp[',1:28,']'),'raw_logshape','raw_sigmaf',paste0('raw_F[',1:28,']'))
z <- s[,,raw_names];z[,,c(5,35:63)] <- log(z[,,c(5,35:63)])
export <- data.frame(chain=rep(1:5,each=dim(z)[1]),iteration=rep(seq_len(dim(z)[1]),5),
 log_density=0,matrix(z,ncol=63))
names(export)[4:66] <- paste0('coordinate_',0:62)
write.table(export,file.path(out,'stan_coordinates.csv'),sep=',',quote=FALSE,row.names=FALSE)
write.table(export[1:32,],file.path(out,'oracle_coordinates.csv'),sep=',',quote=FALSE,row.names=FALSE)
stopifnot(system2('./build/management',c('build/posterior/draws.csv',file.path(out,'quadra')))==0,
 system2('./build/management',c(file.path(out,'stan_coordinates.csv'),file.path(out,'stan')))==0)
qref <- read.csv(file.path(out,'quadra/reference_draws.csv'))
sref <- read.csv(file.path(out,'stan/reference_draws.csv'))
# Summarize by chain, retaining rank Rhat and Monte Carlo uncertainty.
summarize <- function(x) {
 n <- sum(x$chain==1);a <- array(as.matrix(x[,3:ncol(x)]),c(n,5,ncol(x)-2),
 dimnames=list(NULL,NULL,names(x)[3:ncol(x)]))
 as.data.frame(summarise_draws(as_draws_array(a),mean=mean,sd=sd,mcse_mean=mcse_mean,
 rhat=rhat,ess_bulk=posterior::ess_bulk,ess_tail=posterior::ess_tail,
 q05=function(x)unname(quantile(x,.05)),q50=function(x)unname(quantile(x,.5)),q95=function(x)unname(quantile(x,.95))))
}
a <- summarize(qref);b <- summarize(sref)
write.csv(a,file.path(out,'quadra_reference_summary.csv'),row.names=FALSE)
write.csv(b,file.path(out,'stan_reference_summary.csv'),row.names=FALSE)
comparison <- data.frame(variable=a$variable,mean_difference_mcse=abs(a$mean-b$mean)/sqrt(a$mcse_mean^2+b$mcse_mean^2),
 sd_relative_difference=abs(a$sd-b$sd)/((a$sd+b$sd)/2))
comparison$passed <- comparison$mean_difference_mcse<5&comparison$sd_relative_difference<.15
write.csv(comparison,file.path(out,'reference_comparison.csv'),row.names=FALSE)
stopifnot(all(is.finite(as.matrix(qref))),all(is.finite(as.matrix(sref))),
 all(a$rhat<1.01),all(b$rhat<1.01),all(a$ess_bulk>500),all(b$ess_bulk>500),
 all(a$ess_tail>500),all(b$ess_tail>500),all(comparison$passed))
# Replay 32 actual Stan draws through the unmodified upstream post-estimation helpers.
vars <- c('logK','r','x0','sigmap2','n','m','g','dmsy',paste0('x[',1:29,']'),
 paste0('raw_epsp[',1:28,']'),paste0('removals[',1:28,']'))
fixture <- rbindlist(lapply(vars,function(v) {
 bracket <- grepl('[',v,fixed=TRUE)
 data.table(run_id='fixture',iter=1:32,chain=1,chain_iter=1:32,variable=v,
 name=sub('\\[.*','',v),row=if(bracket)as.numeric(sub('.*\\[([0-9]+)\\]','\\1',v)) else NA_real_,
 col=NA_real_,value=s[1:32,1,v],treedepth=NA_real_,divergent=0,acceptance=NA_real_,
 stepsize=NA_real_,leapfrog=NA_real_,energy=NA_real_)
}))
d <- readRDS('build/stan_data.rds')
stan_data <- data.table(name=c('T','sigmac',rep('obs_removals',29)),row=c(NA,NA,1:29),value=c(29,d$sigmac,d$obs_removals))
noise <- read.csv(file.path(out,'stan/innovations.csv'))[1:32,]
write.csv(noise,file.path(out,'oracle_innovations.csv'),row.names=FALSE)
fwrite(fixture,file.path(out,'oracle_source_draws.csv'))
fixture_terminal <- copy(fixture[variable=='removals[28]'])
fixture_terminal[,`:=`(variable='removals[29]',row=29,value=noise$terminal_catch)]
with_terminal <- rbind(fixture,fixture_terminal)
source('reference/upstream/r_code/helper_fns/ssp_derived_quants.r')
ref <- ssp_derived_quants(with_terminal,stan_data,output='draws')
expected <- cbind(ref$msy,ref$Dmsy,ref$Pmsy,ref$Umsy,ref$Fmsy,
 ref$latest_population,ref$latest_P_Pmsy,
 ifelse(s[1:32,1,'removals[28]']/(s[1:32,1,'x[28]']*exp(s[1:32,1,'logK']))>1,.9999,s[1:32,1,'removals[28]']/(s[1:32,1,'x[28]']*exp(s[1:32,1,'logK']))))
expected <- cbind(expected,-log1p(-expected[,8])/ref$Fmsy)
ref_error <- max(abs(expected-as.matrix(sref[1:32,3:11]))/(1+abs(expected)))
stopifnot(ref_error<1e-10)
write.csv(data.frame(iteration=rep(1:32,9),variable=rep(names(sref)[3:11],each=32),
 native=as.vector(as.matrix(sref[1:32,3:11])),source=as.vector(expected)),
 file.path(out,'reference_source_replay.csv'),row.names=FALSE)
stress_log <- suppressWarnings(system2('./build/management',
 c(file.path(out,'oracle_coordinates.csv'),file.path(out,'stress'),'1000'),stdout=TRUE,stderr=TRUE))
stress_status <- attr(stress_log,'status')
stopifnot(identical(stress_status,1L),any(grepl('Invalid forecast state',stress_log,fixed=TRUE)))
writeLines(stress_log,file.path(out,'stress_rejection.txt'))
# Inject the native random multipliers into the source helper for an exact replay.
# The helper's equations and control flow remain unchanged; these are oracle tests.
env <- new.env(parent=globalenv())
sys.source('reference/upstream/r_code/helper_fns/ssp_forecast.r',envir=env)
env$sample <- function(x,size,replace=FALSE){stopifnot(!replace,size==32,length(x)==32);x}
checks <- list()
for(scalar in c(0,.5,1,1.5)) {
 call <- 0L
 env$rlnorm <- function(n,meanlog,sd){
  stopifnot(n==32);call <<- call+1L
  if(call==1L)noise$terminal_catch else noise[[paste0('eps',call-1L)]]
 }
 oracle <- env$ssp_forecast(data.frame(run_id='fixture'),fixture,stan_data,
 list(seed=1),sub_sample_prop=1,forecast_years=5,forecast_type='Catch',
 avg_years=3,scalar=scalar,resample_raw_epsp='FALSE')
 stopifnot(call==6)
 native <- read.csv(file.path(out,'stan/projection_draws.csv'))
 native <- native[native$chain==1&native$iteration<=32&native$catch_scalar==scalar,]
 for(t in 1:5) {
  ex <- oracle[name=='x'&row==29+t][order(iter)]$value
  ec <- oracle[name=='removals'&row==29+t][order(iter)]$value
  nv <- native[native$year==2022+t,]
  checks[[length(checks)+1]] <- data.frame(iteration=1:32,scalar=scalar,year=2022+t,
   depletion_native=nv$depletion,depletion_source=ex,catch_native=nv$catch_numbers,catch_source=ec)
 }
}
# The deliberately extreme quota must also produce invalid states in the source.
call <- 0L
stress_oracle <- suppressWarnings(env$ssp_forecast(data.frame(run_id='fixture'),fixture,stan_data,
 list(seed=1),sub_sample_prop=1,forecast_years=5,forecast_type='Catch',avg_years=3,
 scalar=1000,resample_raw_epsp='FALSE'))
stress_invalid <- stress_oracle[name=='x'&row>29, sum(!is.finite(value)|value<0)]
stopifnot(stress_invalid>0)
checks <- do.call(rbind,checks)
forecast_error <- max(abs(checks$depletion_native-checks$depletion_source)/(1+abs(checks$depletion_source)),
 abs(checks$catch_native-checks$catch_source)/(1+abs(checks$catch_source)))
write.csv(checks,file.path(out,'forecast_source_replay.csv'),row.names=FALSE)
stopifnot(forecast_error<1e-10)
# Policy summaries carry joint posterior uncertainty and new process innovations.
summary <- list()
for(engine in c('quadra','stan')) {
 p <- read.csv(file.path(out,engine,'projection_draws.csv'))
 stopifnot(all(is.finite(as.matrix(p))),all(p$depletion>=0),all(p$catch_numbers>=0))
 for(scalar in c(0,.5,1,1.5))for(year in 2023:2027){
  v <- p[p$catch_scalar==scalar&p$year==year,]
  stopifnot(nrow(v)==10000)
  summary[[length(summary)+1]] <- data.frame(engine=engine,catch_scalar=scalar,year=year,
   Pmsy_ratio_q05=unname(quantile(v$P_over_Pmsy,.05)),Pmsy_ratio_q50=median(v$P_over_Pmsy),
   Pmsy_ratio_q95=unname(quantile(v$P_over_Pmsy,.95)),Pr_P_below_Pmsy=mean(v$P_over_Pmsy<1),
   catch_q50=median(v$catch_numbers),catch_cap_fraction=mean(v$catch_capped))
 }
}
# Compare forecast means and spread with their chain-aware Monte Carlo uncertainty.
pq <- read.csv(file.path(out,'quadra/projection_draws.csv'))
ps <- read.csv(file.path(out,'stan/projection_draws.csv'))
projection_checks <- list()
for(scalar in c(0,.5,1,1.5))for(year in 2023:2027) {
 aa <- pq[pq$catch_scalar==scalar&pq$year==year,c('chain','iteration','P_over_Pmsy','catch_numbers')]
 bb <- ps[ps$catch_scalar==scalar&ps$year==year,c('chain','iteration','P_over_Pmsy','catch_numbers')]
 aa <- summarize(aa);bb <- summarize(bb)
 deterministic <- aa$sd==0&bb$sd==0&aa$mean==bb$mean
 mcse <- abs(aa$mean-bb$mean)/sqrt(aa$mcse_mean^2+bb$mcse_mean^2)
 spread <- abs(aa$sd-bb$sd)/((aa$sd+bb$sd)/2)
 mcse[deterministic] <- 0;spread[deterministic] <- 0
 passed <- deterministic | (mcse<5&spread<.15&aa$rhat<1.01&bb$rhat<1.01&
 aa$ess_bulk>500&bb$ess_bulk>500&aa$ess_tail>500&bb$ess_tail>500)
 projection_checks[[length(projection_checks)+1]] <- data.frame(scalar=scalar,year=year,
 variable=aa$variable,mean_difference_mcse=mcse,sd_relative_difference=spread,passed=passed)
}
projection_checks <- do.call(rbind,projection_checks)
write.csv(projection_checks,file.path(out,'projection_comparison.csv'),row.names=FALSE)
stopifnot(all(projection_checks$passed))
summary <- do.call(rbind,summary)
write.csv(summary,file.path(out,'projection_summary.csv'),row.names=FALSE)
write.csv(data.frame(reference_max_relative_error=ref_error,
 forecast_max_relative_error=forecast_error,oracle_draws=32,forecast_cases=nrow(checks),stress_rejected=stress_status==1,
 source_stress_invalid_states=stress_invalid,passed=TRUE),
 file.path(out,'validation.csv'),row.names=FALSE)
png(file.path(out,'projections.png'),width=1400,height=1000,res=140)
par(mfrow=c(2,2),mar=c(4,4,3,1))
for(scalar in c(0,.5,1,1.5)) {
 a <- summary[summary$engine=='quadra'&summary$catch_scalar==scalar,]
 b <- summary[summary$engine=='stan'&summary$catch_scalar==scalar,]
 plot(a$year,a$Pmsy_ratio_q50,type='n',ylim=range(0,summary$Pmsy_ratio_q95,1),
 xlab='Year',ylab='Population / source Pmsy',main=paste('Recent-catch multiplier:',scalar))
 polygon(c(a$year,rev(a$year)),c(a$Pmsy_ratio_q05,rev(a$Pmsy_ratio_q95)),col='#2878B533',border=NA)
 abline(h=1,lty=3);lines(a$year,a$Pmsy_ratio_q50,col='#2878B5',lwd=2)
 lines(b$year,b$Pmsy_ratio_q50,col='#D65F00',lty=2,lwd=2)
 legend('topleft',c('Quadra median','Stan median','Quadra 90% interval'),
 col=c('#2878B5','#D65F00','#2878B533'),lty=c(1,2,NA),pch=c(NA,NA,15),bty='n',cex=.8)
}
dev.off()
print(comparison);cat('Source reference error:',ref_error,'forecast error:',forecast_error,'\n')

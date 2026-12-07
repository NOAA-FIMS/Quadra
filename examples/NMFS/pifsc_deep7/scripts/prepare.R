# Execute the exact build_jabba call from the pinned public assessment script.
stopifnot(system2('python3','scripts/intake.py')==0)
options(digits=17)
base <- 'data/raw/assessment'
pkg <- 'data/raw/jabba'
e <- new.env(parent=globalenv())
for(file in c('jabba_utils.R','build_jabba.R','jabba2jags.R'))sys.source(file.path(pkg,'R',file),envir=e)
e$jb.params <- read.csv(file.path(base,'Data/JABBA_inputs.csv'),check.names=FALSE)
e$d7_catch <- read.csv(file.path(base,'Data/Total_catch.csv'))
e$d7_cpue <- read.csv(file.path(base,'Data/CPUE.csv'))
e$d7_se <- read.csv(file.path(base,'Data/SE.csv'))
stopifnot(nrow(e$jb.params)==1,e$jb.params$Scenario=='001_Base_case',
 identical(e$d7_catch$Year,1949:2023),identical(e$d7_cpue$YEAR,1949:2023),
 identical(e$d7_se$Year,1949:2023),identical(names(e$d7_cpue)[-1],c('FRS','BFISH')),
 identical(names(e$d7_se)[-1],c('FRS','BFISH')),all(e$d7_catch$Catch>0),
 all(as.matrix(e$d7_cpue[,-1])>0,na.rm=TRUE),all(as.matrix(e$d7_se[,-1])>0,na.rm=TRUE))
e$scenario <- e$jb.params$Scenario
e$d7_catch$Catch <- e$d7_catch$Catch/1e6
script <- readLines(file.path(base,'Scripts/run_jabba_general.R'),warn=FALSE)
start <- grep('jbinput = build_jabba(',script,fixed=TRUE)
end <- grep('verbose=TRUE)',script,fixed=TRUE)
stopifnot(length(start)==1,length(end)==1,start<end)
set.seed(20261206)
eval(parse(text=paste(script[start:end],collapse='\n')),envir=e)
jb <- e$jbinput;d <- jb$jagsdata
stopifnot(d$N==75,d$nI==2,d$nq==2,d$nvar==1,
 identical(as.numeric(d$TC),e$d7_catch$Catch),
 identical(d$I,unname(as.matrix(e$d7_cpue[,-1]))),
 jb$settings$model.type=='Pella_m',jb$settings$catch.error=='random',
 jb$settings$nsig.off.ind==1,jb$settings$index_type==c('relative','relative'))
dir.create('build',showWarnings=FALSE)
saveRDS(jb,'build/jbinput.rds')
e$jabba2jags(jb,'build')
write.csv(data.frame(year=1949:2023,catch_million_lb=d$TC,FRS=d$I[,1],BFISH=d$I[,2],
 FRS_SE2=d$SE2[,1],BFISH_SE2=d$SE2[,2]),'build/processed_inputs.csv',row.names=FALSE)
prior <- rbind(data.frame(parameter='K',center=d$K.pr[1],log_sd=d$K.pr[2]),
 data.frame(parameter='r',center=d$r.pr[1],log_sd=d$r.pr[2]),
 data.frame(parameter='psi',center=d$psi.pr[1],log_sd=d$psi.pr[2]),
 data.frame(parameter='m',center=d$mu.m,log_sd=d$m.CV))
write.csv(prior,'build/priors.csv',row.names=FALSE)
write.csv(data.frame(first_year=1949,last_year=2023,years=d$N,
 FRS_observations=sum(!is.na(d$I[,1])),BFISH_observations=sum(!is.na(d$I[,2])),
 n_variance_groups=d$nvar,estimated_extra_variance_index='FRS',catch_log_sd=d$CV.C[1],
 process_sd_soft_bound=d$sigmaproc_bound,shape_prior_center=d$mu.m),
 'build/intake_summary.csv',row.names=FALSE)
cat('Prepared exact public base-case inputs and generated JABBA.jags\n')

# Narrow native schema for this verified base-case configuration.
stopifnot(d$Plim==0,all(d$b.yr==0),all(d$cpue_lambda==1),
 all(d$b.pr==c(.5,.1,0,0)),all(d$sets.q==1:2),all(d$sets.var==1))
con <- file('build/model_input.txt','w')
writeLines('DEEP7_1',con);write(d$N,con)
constants <- c(d$K.pr,d$r.pr,d$psi.pr,d$mu.m,d$m.CV,d$igamma,
 d$sigmaproc_bound,d$sigmaobs_bound,d$P_bound,d$K_bounds,d$q_bounds)
write(constants,con,ncolumns=18);write(d$TC,con,ncolumns=75);write(d$CV.C,con,ncolumns=75)
index <- d$I;index[is.na(index)] <- -999
write(as.vector(t(index)),con,ncolumns=2);write(as.vector(t(d$SE2)),con,ncolumns=2)
close(con)

names <- c('logK','logr','logpsi','logm','log_process_precision','log_FRS_precision',
 'logq_FRS','logq_BFISH',paste0('logP_',1949:2024),paste0('log_estimated_catch_',1949:2023))
write.csv(data.frame(coordinate=seq_along(names)-1,name=names),'build/coordinate_map.csv',row.names=FALSE)

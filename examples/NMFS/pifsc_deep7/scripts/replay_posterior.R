# Reuse the accepted JAGS density oracle in scratch directories, preserving fit artifacts.
stopifnot(system2('python3','scripts/check_posterior_inputs.py')==0)
args <- commandArgs(trailingOnly=TRUE)
input <- if(length(args)>0)args[1] else 'build/posterior'
output <- if(length(args)>1)args[2] else 'build/posterior_replay'
dir.create(output,recursive=TRUE,showWarnings=FALSE)
jags <- normalizePath(Sys.getenv('DEEP7_JAGS','build/tools/bin/jags'),mustWork=TRUE)
root <- normalizePath('.')
# Check that the oracle data/model are the ones accepted for the native model.
stopifnot(system2('python3',c('scripts/check_posterior_inputs.py','--oracle'))==0)
settings <- read.csv(file.path(input,'settings.csv'));results <- list()
q <- read.csv(file.path(input,'draws.csv'),check.names=FALSE)
for(group in 0:4){
 work <- normalizePath(file.path(input,'probes',paste0('group_',group)),mustWork=TRUE)
 dir.create(file.path(work,'scripts'),showWarnings=FALSE)
 for(name in c('prepare_reference.R','check_native.R'))
  stopifnot(file.copy(file.path(root,'scripts',name),file.path(work,'scripts',name),overwrite=TRUE))
 for(name in c('jbinput.rds','JABBA.jags'))
  stopifnot(file.copy(file.path(root,'build',name),file.path(work,'build',name),overwrite=TRUE))
 for(chain in 1:5){
  iteration <- floor((settings$samples-1)*(2*group+1)/10)+1
  row <- q[q$chain==chain&q$iteration==iteration,]
  point <- read.csv(file.path(work,'build',paste0('point_fit_',chain-1,'.csv')))
  objective <- scan(file.path(work,'build',paste0('objective_fit_',chain-1,'.txt')),quiet=TRUE)
  stopifnot(nrow(row)==1,nrow(point)==159,
   max(abs(point$value-as.numeric(row[1,4:162])))<1e-12,
   abs(objective+row$log_density)<1e-8)
 }
 old <- setwd(work)
 log <- system2('Rscript',c('scripts/check_native.R','fit'),env=paste0('DEEP7_JAGS=',jags),stdout=TRUE,stderr=TRUE)
 writeLines(log,file.path(work,'oracle.log'))
 setwd(old)
 stopifnot(is.null(attr(log,'status'))||attr(log,'status')==0)
 result <- read.csv(file.path(work,'build/fit_validation/comparison.csv'))
 result$group <- group;result$chain <- result$point+1
 result$iteration <- floor((settings$samples-1)*(2*group+1)/10)+1
 stopifnot(nrow(result)==5,all(result$gradient_coordinates==159),all(result$max_JAGS_residual<1e-7))
 results[[group+1]] <- result
}
result <- do.call(rbind,results)
write.csv(result,file.path(output,'comparison.csv'),row.names=FALSE)
cat('Replayed 25 posterior points through the accepted JAGS oracle; maximum residual:',max(result$max_JAGS_residual),'\n')

stopifnot(system2('python3',c('scripts/posterior_snapshot.py','replay',input,output))==0)

args <- commandArgs(trailingOnly=TRUE)
warmup <- if(length(args)>0)as.integer(args[1]) else 50000L
retained_iterations <- if(length(args)>1)as.integer(args[2]) else 100000L
thin <- if(length(args)>2)as.integer(args[3]) else 10L
stopifnot(warmup>=1000,retained_iterations>=1000,thin>=1,retained_iterations%%thin==0)
stopifnot(system2('python3','scripts/intake.py')==0)
jb <- readRDS('build/jbinput.rds');d <- jb$jagsdata
source('data/raw/jabba/R/jabba_utils.R')
out <- 'build/jags_reference';dir.create(out,showWarnings=FALSE)
# Original fit_jabba default seed and initialization distributions.
set.seed(123)
ab <- get_beta(.75,CV=.05/.75)
write_jags <- function(values,file) {
 lines <- character()
 for(name in names(values)) {
  x <- values[[name]]
  if(is.character(x)) {
   stopifnot(length(x)==1);text <- encodeString(x,quote='"')
  } else {
   stopifnot(is.numeric(x),length(x)>0,all(is.finite(x)|is.na(x)))
   value <- ifelse(is.na(x),'NA',sprintf('%.17g',as.numeric(x)))
   text <- if(length(x)==1)value else paste0('c(',paste(value,collapse=','),')')
   if(!is.null(dim(x)))text <- paste0('structure(',text,', .Dim=c(',paste(dim(x),collapse=','),'))')
  }
  lines <- c(lines,paste0('`',name,'` <- ',text))
 }
 writeLines(lines,file)
 # Verify this legacy JAGS data encoding preserves values to machine precision and preserves dimensions.
 restored <- new.env();sys.source(file,envir=restored)
 for(name in names(values))stopifnot(isTRUE(all.equal(values[[name]],restored[[name]],check.attributes=TRUE,tolerance=8*.Machine$double.eps)))
}
for(chain in 1:3){
 init <- list(K=rlnorm(1,log(d$K.pr[1])-.5*.3^2,.3),
 r=rlnorm(1,log(d$r.pr[1]),d$r.pr[2]),q=runif(d$nq,1e-9,10),
 psi=rbeta(1,ab[1],ab[2]),isigma2.est=runif(1,20,100),itau2=runif(d$nvar,80,200),
 .RNG.name='base::Mersenne-Twister',.RNG.seed=1000L+chain)
 write_jags(init,file.path(out,paste0('init',chain,'.R')))
}
d <- d[!vapply(d,is.null,logical(1))]
write_jags(d,file.path(out,'data.R'))
monitors <- c('K','r','psi','m','q','sigma2','tau2','P','estC','MSY','SBmsy','Hmsy','BtoBmsy','HtoHmsy')
commands <- c('model in "build/JABBA.jags"','data in "build/jags_reference/data.R"',
 'compile, nchains(3)',sprintf('parameters in "build/jags_reference/init%d.R", chain(%d)',1:3,1:3),
 'initialize','adapt 1000',paste('update',warmup),sprintf('monitor %s, thin(%d)',monitors,thin),
 paste('update',retained_iterations),sprintf('parameters to "build/jags_reference/final%d.R", chain(%d)',1:3,1:3),'coda *, stem("build/jags_reference/coda")','exit')
writeLines(commands,file.path(out,'run.cmd'))
write.csv(data.frame(chains=3,adaptation=1000,burnin=warmup,sampling_iterations=retained_iterations,
 thin=thin,R_initialization_seed=123,JAGS_seeds='1001/1002/1003'),file.path(out,'settings.csv'),row.names=FALSE)

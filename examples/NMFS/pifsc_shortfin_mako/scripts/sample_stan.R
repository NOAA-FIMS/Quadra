library(rstan)
rstan_options(auto_write=TRUE)
args <- commandArgs(trailingOnly=TRUE)
warmup <- if(length(args)>0)as.integer(args[1]) else 2000L
samples <- if(length(args)>1)as.integer(args[2]) else 2000L
output <- if(length(args)>2)args[3] else 'build/stan_posterior'
stopifnot(warmup>=100,samples>=100)
dir.create(output,recursive=TRUE,showWarnings=FALSE)
sm <- stan_model('build/bspm_F_est.stan')
d <- readRDS('build/stan_data.rds')
# Independent initial draws, rather than recycling draws from Quadra.
p <- read.csv('build/fit/parameters_0.csv')$value
set.seed(97531)
init <- lapply(1:5,function(chain){
 z <- p+rnorm(length(p),sd=.3)
 list(raw_logK=z[1],raw_logr=z[2],raw_logx0=z[3],raw_logsigmap=z[4],
      raw_sigmao_add=exp(z[5]),raw_epsp=z[6:33],raw_logshape=z[34],
      raw_sigmaf=exp(z[35]),raw_F=exp(z[36:63]))
})
fit <- sampling(sm,data=d,init=init,seed=86421,chains=5,cores=5,
 iter=warmup+samples,warmup=warmup,thin=1,
 control=list(adapt_delta=.995,max_treedepth=15,metric='dense_e'),refresh=500)
saveRDS(fit,file.path(output,'fit.rds'))
write.csv(data.frame(chains=5,warmup=warmup,samples=samples,seed=86421,
 target_acceptance=.995,max_tree_depth=15,metric='dense_e'),file.path(output,'settings.csv'),row.names=FALSE)
cat('Saved original-model Stan posterior\n')

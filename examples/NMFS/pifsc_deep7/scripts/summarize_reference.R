library(coda)
library(posterior)
path <- 'build/jags_reference'
index <- file.path(path,'codaindex.txt')
chains <- lapply(1:3,function(i)read.coda(file.path(path,paste0('codachain',i,'.txt')),index,quiet=TRUE))
stopifnot(length(unique(vapply(chains,nrow,integer(1))))==1)
n <- nrow(chains[[1]]);p <- ncol(chains[[1]])
a <- array(NA_real_,c(n,3,p),dimnames=list(NULL,NULL,colnames(chains[[1]])))
for(i in 1:3)a[,i,] <- as.matrix(chains[[i]])
stopifnot(all(is.finite(a)))
s <- as.data.frame(summarise_draws(as_draws_array(a),mean=mean,sd=sd,
 mcse_mean=mcse_mean,rhat=rhat,ess_bulk=posterior::ess_bulk,ess_tail=posterior::ess_tail,
 q05=function(x)unname(quantile(x,.05)),q50=function(x)unname(quantile(x,.5)),q95=function(x)unname(quantile(x,.95))))
write.csv(s,file.path(path,'summary.csv'),row.names=FALSE)
health <- data.frame(chains=3,retained_draws_per_chain=n,parameters=p,max_rhat=max(s$rhat),
 min_bulk_ess=min(s$ess_bulk),min_tail_ess=min(s$ess_tail))
health$passed <- with(health,max_rhat<1.01&min_bulk_ess>500&min_tail_ess>500)
write.csv(health,file.path(path,'health.csv'),row.names=FALSE)
print(health);print(s[s$variable%in%c('K','r','psi','m','MSY','SBmsy','Hmsy'),])
saveRDS(a,file.path(path,'draws.rds'))
png(file.path(path,'trace.png'),width=1400,height=900,res=140)
par(mfrow=c(2,3),mar=c(4,4,2,1))
subset <- seq.int(1,n,by=max(1L,n%/%2000L))
for(name in c('K','r','psi','m','sigma2','tau2')) {
 plot(subset,a[subset,1,name],type='n',ylim=range(a[,,name]),
 xlab='Retained draw',ylab=name,main=name)
 for(chain in 1:3)lines(subset,a[subset,chain,name],col=c('#2878B5','#D65F00','#5AA469')[chain])
 legend('topright',paste('Chain',1:3),col=c('#2878B5','#D65F00','#5AA469'),lty=1,bty='n',cex=.7)
}
dev.off()
# Tie diagnostics to these exact chains, settings and model before publication.
files <- c(file.path(path,c('codaindex.txt',paste0('codachain',1:3,'.txt'),'settings.csv','data.R','run.cmd','summary.csv','health.csv','draws.rds')),'build/JABBA.jags')
hash <- tools::md5sum(files)
write.csv(data.frame(path=names(hash),md5=unname(hash)),file.path(path,'summary_inputs.csv'),row.names=FALSE)
stopifnot(health$passed)

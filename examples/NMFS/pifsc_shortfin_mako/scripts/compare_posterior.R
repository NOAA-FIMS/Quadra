library(posterior)
library(rstan)
args <- commandArgs(trailingOnly=TRUE)
qp <- if(length(args)>0)args[1] else 'build/posterior'
sp <- if(length(args)>1)args[2] else 'build/stan_posterior'
out <- if(length(args)>2)args[3] else 'build/posterior_comparison'
dir.create(out,recursive=TRUE,showWarnings=FALSE)
d <- readRDS('build/stan_data.rds')
sfit <- readRDS(file.path(sp,'fit.rds'))
rstan_options(auto_write=TRUE)
sm <- stan_model('build/bspm_F_est.stan')
livefit <- sampling(sm,data=d,chains=0)
q <- read.csv(file.path(qp,'draws.csv'),check.names=FALSE)
stopifnot(length(unique(q$chain))==5,all(is.finite(as.matrix(q))))
# Replay posterior points through the original Stan target, including constants.
probe <- unique(round(seq(1,nrow(q),length.out=25)))
replay <- data.frame(row=probe,quadra=q$log_density[probe])
replay$stan <- vapply(probe,function(i)-63*.5*log(2*pi)+
 log_prob(livefit,as.numeric(q[i,4:66]),adjust_transform=TRUE),numeric(1))
replay$error <- abs(replay$quadra-replay$stan)
write.csv(replay,file.path(out,'target_replay.csv'),row.names=FALSE)
stopifnot(all(is.finite(replay$error)),max(replay$error)<1e-8)
qarray <- array(NA_real_,c(sum(q$chain==1),5,63))
for(c in 1:5) qarray[,c,] <- as.matrix(q[q$chain==c,4:66])
names <- c('raw_logK','raw_logr','raw_logx0','raw_logsigmap','raw_sigmao_add',
 paste0('raw_epsp[',1:28,']'),'raw_logshape','raw_sigmaf',paste0('raw_F[',1:28,']'))
sall <- as.array(sfit)
sarray <- sall[,,names,drop=FALSE]
positive <- c(5,35,36:63)
sarray[,,positive] <- log(sarray[,,positive])
# Compare physical parameters and all annual states as well as raw coordinates.
derive <- function(z) {
 K <- exp(z[,1]*d$PriorSD_logK+d$PriorMean_logK)
 r <- exp(z[,2]*d$PriorSD_logr+d$PriorMean_logr)
 x0 <- exp(z[,3]*d$PriorSD_logx0+d$PriorMean_logx0)
 sigmap <- exp(z[,4]*d$PriorSD_logsigmap+d$PriorMean_logsigmap)
 sigmao <- d$sigmao_input+exp(z[,5])*d$PriorSD_sigmao_add
 shape <- exp(z[,34]*d$PriorSD_logshape+d$PriorMean_logshape)
 sigmaf <- exp(z[,35])*d$PriorSD_sigmaf
 dm <- exp(-log(shape)/(shape-1)); h <- 2*dm; m <- r*h/4
 g <- exp(shape*log(shape)/(shape-1))/(shape-1)
 x <- matrix(NA_real_,nrow(z),29);rem <- matrix(NA_real_,nrow(z),28);x[,1] <- x0
 for(t in 1:28) {
  production <- ifelse(x[,t]<=dm,x[,t]+r*x[,t]*(1-x[,t]/h),
                      x[,t]+g*m*x[,t]*(1-x[,t]^(shape-1)))
  available <- production*exp(z[,5+t]*sigmap-sigmap^2/2)
  F <- exp(z[,35+t])*sigmaf
  x[,t+1] <- available*exp(-F);rem[,t] <- available*(1-exp(-F))*K
 }
 colnames(z) <- paste0('coordinate_',0:62)
 colnames(x) <- paste0('depletion_',1994:2022);colnames(rem) <- paste0('removals_',1994:2021)
 cbind(z,K,r,x0,sigmap,sigmao,shape,sigmaf,x,rem)
}
expand <- function(a) {
 first <- derive(a[,1,]);o <- array(NA_real_,c(dim(a)[1:2],ncol(first)),
 dimnames=list(NULL,NULL,colnames(first)))
 for(c in 1:5)o[,c,] <- derive(a[,c,]);o
}
qa <- expand(qarray);sa <- expand(sarray)
# Independent derivation must reproduce Stan's transformed annual states.
state_error <- 0
for(c in 1:5)for(t in 1:29)state_error <- max(state_error,
 max(abs(sa[,c,paste0('depletion_',1993+t)]-sall[,c,paste0('x[',t,']')])) )
stopifnot(state_error<1e-10,all(is.finite(qa)),all(is.finite(sa)))
summarize <- function(a)as.data.frame(summarise_draws(as_draws_array(a),
 mean=mean,sd=sd,mcse_mean=mcse_mean,rhat=rhat,ess_bulk=ess_bulk,ess_tail=ess_tail,
 q05=function(x)unname(quantile(x,.05)),q50=function(x)unname(quantile(x,.5)),q95=function(x)unname(quantile(x,.95))))
qs <- summarize(qa);ss <- summarize(sa)
write.csv(qs,file.path(out,'quadra_summary.csv'),row.names=FALSE)
write.csv(ss,file.path(out,'stan_summary.csv'),row.names=FALSE)
health <- function(a,engine,bfmi,divergences,depth_hits) data.frame(engine=engine,
 max_rhat=max(a$rhat),min_bulk_ess=min(a$ess_bulk),min_tail_ess=min(a$ess_tail),
 min_bfmi=min(bfmi),divergences=divergences,depth_hits=depth_hits)
qc <- read.csv(file.path(qp,'chain_diagnostics.csv'))
sparams <- get_sampler_params(sfit,inc_warmup=FALSE)
sbfmi <- sapply(sparams,function(a)mean(diff(a[,'energy__'])^2)/var(a[,'energy__']))
healths <- rbind(health(qs,'Quadra',qc$bfmi,sum(qc$divergences),sum(qc$depth_hits)),
 health(ss,'Stan',sbfmi,sum(sapply(sparams,function(a)sum(a[,'divergent__']))),
 sum(sapply(sparams,function(a)sum(a[,'treedepth__']>=15)))))
healths$passed <- with(healths,is.finite(max_rhat)&max_rhat<1.01&
 min_bulk_ess>500&min_tail_ess>500&min_bfmi>.3&divergences==0&depth_hits==0)
write.csv(healths,file.path(out,'health.csv'),row.names=FALSE)
comp <- data.frame(variable=qs$variable,quadra_mean=qs$mean,stan_mean=ss$mean,
 mean_difference_mcse=abs(qs$mean-ss$mean)/sqrt(qs$mcse_mean^2+ss$mcse_mean^2),
 sd_relative_difference=abs(qs$sd-ss$sd)/((qs$sd+ss$sd)/2),
 q05_difference=qs$q05-ss$q05,q50_difference=qs$q50-ss$q50,q95_difference=qs$q95-ss$q95)
comp$passed <- comp$mean_difference_mcse<5&comp$sd_relative_difference<.15
write.csv(comp,file.path(out,'comparison.csv'),row.names=FALSE)
write.csv(data.frame(max_state_error=state_error,passed=all(healths$passed)&all(comp$passed)),
 file.path(out,'validation.csv'),row.names=FALSE)
print(healths);print(comp[order(-comp$mean_difference_mcse),][1:5,])

# Conditional posterior-predictive draws preserve the source lognormal bias correction.
predictive <- function(a,engine,seed) {
 set.seed(seed)
 z <- matrix(a,nrow=dim(a)[1]*dim(a)[2]);colnames(z) <- dimnames(a)[[3]]
 result <- list();k <- 0
 add <- function(series,year,observed,mu,rep) {
  data.frame(engine=engine,series=series,year=year,observed=observed,
   mean_q05=unname(quantile(mu,.05)),mean_q50=unname(quantile(mu,.5)),mean_q95=unname(quantile(mu,.95)),
   predictive_q05=unname(quantile(rep,.05)),predictive_q50=unname(quantile(rep,.5)),predictive_q95=unname(quantile(rep,.95)))
 }
 for(t in 1:28) {
  mu <- z[,paste0('removals_',1993+t)]
  k <- k+1;result[[k]] <- add('catch_numbers',1993+t,d$obs_removals[t],mu,
    mu*exp(rnorm(nrow(z),-d$sigmac^2/2,d$sigmac)))
 }
 for(j in which(d$lambdas==1)) {
  keep <- which(d$index[,j]>0)
  x <- z[,paste0('depletion_',1994:2022)]
  sigma <- outer(z[,'sigmao'],d$sigmao_mat[keep,j])
  sum1 <- rowSums(log(matrix(d$index[keep,j],nrow(z),length(keep),byrow=TRUE)/x[,keep])/sigma^2)
  sum2 <- rowSums(1/sigma^2)
  qhat <- exp((.5*length(keep)+sum1)/sum2)
  for(i in seq_along(keep)) {
   t <- keep[i];mu <- qhat*x[,t];sd <- sigma[,i]
   k <- k+1;result[[k]] <- add(paste0('index_',j),1993+t,d$index[t,j],mu,
     mu*exp(rnorm(nrow(z),-sd^2/2,sd)))
  }
 }
 do.call(rbind,result)
}
pp <- rbind(predictive(qa,'Quadra',1907),predictive(sa,'Stan',1908))
pp$covered <- pp$observed>=pp$predictive_q05&pp$observed<=pp$predictive_q95
write.csv(pp,file.path(out,'predictive_summary.csv'),row.names=FALSE)
# Figures are scientific artifacts, with uncertainty distinguished from predictions.
png(file.path(out,'posterior_predictive.png'),width=1400,height=850,res=140)
par(mfrow=c(2,1),mar=c(4,5,2,1))
for(series in unique(pp$series)) {
 a <- pp[pp$engine=='Quadra'&pp$series==series,]
 b <- pp[pp$engine=='Stan'&pp$series==series,]
 plot(a$year,a$observed,type='n',ylim=range(a$predictive_q05,a$predictive_q95,a$observed),
 xlab='Year',ylab=if(series=='catch_numbers')'Catch (numbers)' else 'Standardized index',main=series)
 polygon(c(a$year,rev(a$year)),c(a$predictive_q05,rev(a$predictive_q95)),col='#2878B533',border=NA)
 lines(a$year,a$mean_q50,col='#2878B5',lwd=2)
 lines(b$year,b$mean_q50,col='#D65F00',lty=2,lwd=2)
 points(a$year,a$observed,pch=16,cex=.7)
 legend('topleft',c('Observed','Quadra median conditional mean','Stan median conditional mean','Quadra 90% predictive interval'),
 col=c('black','#2878B5','#D65F00','#2878B533'),pch=c(16,NA,NA,15),lty=c(NA,1,2,NA),bty='n',cex=.75)
}
dev.off()
png(file.path(out,'parameter_posteriors.png'),width=1400,height=1000,res=140)
par(mfrow=c(3,3),mar=c(4,4,2,1))
for(name in c('K','r','x0','sigmap','sigmao','shape','sigmaf')) {
 a <- as.numeric(qa[,,name]);b <- as.numeric(sa[,,name])
 lim <- range(quantile(c(a,b),c(.005,.995)))
 da <- density(a,from=lim[1],to=lim[2]);db <- density(b,from=lim[1],to=lim[2])
 plot(da,col='#2878B5',main=name,xlab=name,ylim=range(0,da$y,db$y),lwd=2)
 lines(db,col='#D65F00',lty=2,lwd=2)
 legend('topright',c('Quadra','Stan'),col=c('#2878B5','#D65F00'),lty=c(1,2),bty='n',cex=.8)
}
dev.off()
stopifnot(all(healths$passed),all(comp$passed))

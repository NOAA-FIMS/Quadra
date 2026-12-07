library(posterior)
stopifnot(system2('python3','scripts/check_posterior_inputs.py')==0)
args <- commandArgs(trailingOnly=TRUE)
input <- if(length(args)>0)args[1] else 'build/posterior'
output <- if(length(args)>1)args[2] else 'build/posterior_comparison'
dir.create(output,recursive=TRUE,showWarnings=FALSE)
q <- read.csv(file.path(input,'draws.csv'),check.names=FALSE)
reference <- read.csv('reference/baseline/summary.csv',check.names=FALSE)
stopifnot(ncol(q)==162,length(unique(q$chain))==5,all(is.finite(as.matrix(q))),nrow(reference)==313)
counts <- table(q$chain);stopifnot(length(unique(counts))==1)
n <- unname(counts[1])
TC <- read.csv('reference/intake/processed_inputs.csv')$catch_million_lb
physical <- function(z){
 K <- exp(z[,1]);r <- exp(z[,2]);psi <- exp(z[,3]);m <- exp(z[,4])
 lead <- cbind(K,r,psi,m,exp(z[,7]),exp(z[,8]),exp(-z[,5]),exp(-z[,6]))
 colnames(lead) <- c('K','r','psi','m','q[1]','q[2]','sigma2','tau2')
 P <- exp(z[,9:84]);C <- exp(z[,85:159])
 delta <- m-1;Dmsy <- exp(-log1p(delta)/delta);Dmsy[delta==0] <- exp(-1)
 Hmsy <- r/m;SBmsy <- K*Dmsy;MSY <- SBmsy*Hmsy
 BtoBmsy <- P/Dmsy
 HtoHmsy <- sweep(1/(P[,1:75]*K*Hmsy),2,TC,'*')
 colnames(P) <- paste0('P[',1:76,']');colnames(C) <- paste0('estC[',1:75,']')
 colnames(BtoBmsy) <- paste0('BtoBmsy[',1:76,']');colnames(HtoHmsy) <- paste0('HtoHmsy[',1:75,']')
 cbind(lead,P,C,MSY,SBmsy,Hmsy,BtoBmsy,HtoHmsy)[,reference$variable]
}
a <- array(NA_real_,c(n,5,313),dimnames=list(NULL,NULL,reference$variable))
for(chain in 1:5){
 rows <- q[q$chain==chain,];stopifnot(identical(rows$iteration,seq_len(n)))
 a[,chain,] <- physical(as.matrix(rows[,4:162]))
}
stopifnot(all(is.finite(a)))
s <- as.data.frame(summarise_draws(as_draws_array(a),mean=mean,sd=sd,mcse_mean=mcse_mean,
 rhat=rhat,ess_bulk=ess_bulk,ess_tail=ess_tail,
 q05=function(x)unname(quantile(x,.05)),q50=function(x)unname(quantile(x,.5)),q95=function(x)unname(quantile(x,.95))))
stopifnot(identical(s$variable,reference$variable))
write.csv(s,file.path(output,'quadra_summary.csv'),row.names=FALSE)
chain <- read.csv(file.path(input,'chain_diagnostics.csv'))
raw <- read.csv(file.path(input,'parameter_diagnostics.csv'))
health <- data.frame(engine=c('Quadra','JAGS'),chains=c(5,3),
 max_rhat=c(max(s$rhat),max(reference$rhat)),min_bulk_ess=c(min(s$ess_bulk),min(reference$ess_bulk)),
 min_tail_ess=c(min(s$ess_tail),min(reference$ess_tail)),
 min_bfmi=c(min(chain$bfmi),NA),divergences=c(sum(chain$divergences),NA),
 depth_hits=c(sum(chain$depth_hits),NA),mass_update_failures=c(sum(chain$mass_update_failures),NA))
health$passed <- with(health,max_rhat<1.01&min_bulk_ess>500&min_tail_ess>500)
health$passed[1] <- health$passed[1]&health$min_bfmi[1]>.3&health$divergences[1]==0&
 health$depth_hits[1]==0&health$mass_update_failures[1]==0&max(raw$rhat)<1.01&
 min(raw$bulk_ess)>500&min(raw$tail_ess)>500
write.csv(health,file.path(output,'health.csv'),row.names=FALSE)
comparison <- data.frame(variable=s$variable,quadra_mean=s$mean,JAGS_mean=reference$mean,
 mean_difference_combined_mcse=abs(s$mean-reference$mean)/sqrt(s$mcse_mean^2+reference$mcse_mean^2),
 sd_relative_difference=abs(s$sd-reference$sd)/((s$sd+reference$sd)/2),
 q05_difference=s$q05-reference$q05,q50_difference=s$q50-reference$q50,q95_difference=s$q95-reference$q95)
comparison$passed <- with(comparison,mean_difference_combined_mcse<5&sd_relative_difference<.15)
write.csv(comparison,file.path(output,'comparison.csv'),row.names=FALSE)
write.csv(data.frame(quantities=313,max_mean_difference_mcse=max(comparison$mean_difference_combined_mcse),
 max_sd_relative_difference=max(comparison$sd_relative_difference),
 passed=all(health$passed)&all(comparison$passed)),file.path(output,'validation.csv'),row.names=FALSE)
# Archive summaries rather than requiring the large original JAGS chains at runtime.
png(file.path(output,'parameter_intervals.png'),width=1400,height=1000,res=140)
par(mfrow=c(3,3),mar=c(4,4,3,1))
for(name in c('K','r','psi','m','sigma2','tau2','q[1]','q[2]')){
 i <- match(name,s$variable);lo <- c(s$q05[i],reference$q05[i]);hi <- c(s$q95[i],reference$q95[i])
 plot(1:2,c(s$q50[i],reference$q50[i]),ylim=range(lo,hi),xaxt='n',xlab='',ylab=name,
 main=name,pch=c(16,18),col=c('#2878B5','#D65F00'))
 axis(1,at=1:2,labels=c('Quadra','JAGS'))
 arrows(1:2,lo,1:2,hi,angle=90,code=3,length=.04,col=c('#2878B5','#D65F00'))
}
plot.new();text(.5,.5,'Median and 90% posterior intervals',cex=.9)
dev.off()
png(file.path(output,'native_traces.png'),width=1400,height=900,res=140)
par(mfrow=c(2,3),mar=c(4,4,2,1));colors <- c('#2878B5','#D65F00','#5AA469','#AA4499','#777777')
keep <- seq.int(1,n,by=max(1L,n%/%1500L))
for(name in c('K','r','psi','m','sigma2','tau2')){
 plot(keep,a[keep,1,name],type='n',ylim=range(a[,,name]),xlab='Retained draw',ylab=name,main=name)
 for(chain in 1:5)lines(keep,a[keep,chain,name],col=colors[chain])
 legend('topright',paste('Chain',1:5),col=colors,lty=1,bty='n',cex=.65)
}
dev.off()
png(file.path(output,'relative_trajectories.png'),width=1400,height=900,res=140)
par(mfrow=c(2,1),mar=c(4,5,2,1))
for(type in c('BtoBmsy','HtoHmsy')){
 years <- if(type=='BtoBmsy')1949:2024 else 1949:2023
 i <- match(paste0(type,'[',seq_along(years),']'),s$variable)
 plot(years,s$q50[i],type='n',ylim=range(s$q05[i],s$q95[i],reference$q50[i],1),
 xlab='Year',ylab=if(type=='BtoBmsy')'B / Bmsy' else 'H / Hmsy',main='Source reference-point conventions')
 polygon(c(years,rev(years)),c(s$q05[i],rev(s$q95[i])),col='#2878B533',border=NA)
 abline(h=1,lty=3);lines(years,s$q50[i],col='#2878B5',lwd=2)
 lines(years,reference$q50[i],col='#D65F00',lty=2,lwd=2)
 if(type=='BtoBmsy')abline(v=2023,lty=3,col='gray50')
 legend('topleft',c('Quadra median','JAGS median','Quadra 90% posterior interval'),
 col=c('#2878B5','#D65F00','#2878B533'),lty=c(1,2,NA),pch=c(NA,NA,15),bty='n',cex=.8)
}
dev.off()
print(health);print(comparison[order(-comparison$mean_difference_combined_mcse),][1:5,])
stopifnot(system2('python3',c('scripts/posterior_snapshot.py','comparison',input,output))==0)
stopifnot(all(health$passed),all(comparison$passed))

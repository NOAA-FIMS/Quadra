library(posterior)
stopifnot(system2('python3',c('scripts/check_sources.py','--posterior'))==0,
 system2('python3','scripts/check_extensions.py')==0)
out <- 'build/projection_uncertainty'
dir.create(out,recursive=TRUE,showWarnings=FALSE)
input <- scan('build/model_input.txt',skip=1,quiet=TRUE)
stopifnot(input[1]==29,input[2]==7)
prior <- input[3:12];sc <- input[15];terminal_observed <- input[52]
B <- 16L # Terminal-catch replicates conditional on each posterior draw.
R <- 16L # Process trajectories conditional on each terminal catch.
seed <- 20261206L
policies <- c(0,.5,1,1.5)
state <- function(q) {
 z <- as.matrix(q[,4:66]);K <- exp(z[,1]*prior[2]+prior[1]);r <- exp(z[,2]*prior[4]+prior[3])
 sp <- exp(z[,4]*prior[8]+prior[7]);shape <- exp(z[,34]*prior[10]+prior[9])
 dm <- exp(-log(shape)/(shape-1));h <- 2*dm;m <- r*h/4;g <- exp(shape*log(shape)/(shape-1))/(shape-1)
 grow <- function(x)ifelse(x<=dm,x+r*x*(1-x/h),x+g*m*x*(1-x^(shape-1)))
 x <- exp(z[,3]*prior[6]+prior[5]);rem <- matrix(NA_real_,nrow(z),28)
 for(t in 1:28){a <- grow(x)*exp(z[,5+t]*sp-sp^2/2);F <- exp(z[,35+t])*exp(z[,35])*input[16]
  rem[,t] <- a*(1-exp(-F))*K;x <- a*exp(-F)}
 list(K=K,r=r,sp=sp,dm=dm,x=x,rem2020=rem[,27],rem2021=rem[,28],grow=grow)
}
mcse <- function(x) {
 if(all(x==x[1]))return(0)
 posterior::mcse_mean(matrix(x,ncol=5))
}
prob_summary <- function(p,engine,scalar,year,kind) {
 error <- mcse(p)
 chains <- matrix(p,ncol=5)
 rh <- posterior::rhat(chains);mean_ess <- posterior::ess_basic(chains)
 stopifnot(is.finite(error),is.finite(rh),rh<1.01,mean_ess>500)
 data.frame(engine=engine,catch_scalar=scalar,year=year,kind=kind,
 probability=mean(p),mcse=error,rhat=rh,mean_ess=mean_ess,mc_error_low=max(0,mean(p)-1.96*error),
 mc_error_high=min(1,mean(p)+1.96*error))
}
replays <- probabilities <- components <- deterministic <- list()
for(engine in c('quadra','stan')) {
 path <- if(engine=='quadra')'build/posterior/draws.csv' else 'build/extensions/stan_coordinates.csv'
 q <- read.csv(path);N <- nrow(q);stopifnot(N==10000,identical(q$chain,rep(1:5,each=2000L)))
 s <- state(q)
 native <- read.csv(file.path('build/extensions',engine,'projection_draws.csv'))
 noise <- read.csv(file.path('build/extensions',engine,'innovations.csv'))
 # Check the independent R propagation against every accepted native forecast.
 for(scalar in policies) {
  x <- s$x;quota <- scalar*(s$rem2020+s$rem2021+noise$terminal_catch)/3
  for(t in 1:5) {
   removal <- if(t==1)pmin(noise$terminal_catch/s$K,x) else pmin(quota/s$K,x)
   x <- (s$grow(x)-removal)*noise[[paste0('eps',t)]]
   catch <- pmin(quota/s$K,x)*s$K
   v <- native[native$catch_scalar==scalar&native$year==2022+t,]
   err <- max(abs(x-v$depletion)/(1+abs(v$depletion)),abs(catch-v$catch_numbers)/(1+abs(v$catch_numbers)))
   stopifnot(is.finite(err),err<1e-10)
   replays[[length(replays)+1]] <- data.frame(engine=engine,scalar=scalar,year=2022+t,max_relative_error=err,draws=N)
   probabilities[[length(probabilities)+1]] <- prob_summary(as.numeric(v$P_over_Pmsy<1),engine,scalar,2022+t,'single_future')
  }
 }
 for(scalar in policies) {
  # Independent nested innovations; common random numbers across policies/engines.
  set.seed(seed)
  terminal <- terminal_observed*exp(sc*rnorm(N*B)-sc^2/2)
  quota <- rep(scalar*(s$rem2020+s$rem2021+terminal)/3,R)
  x <- rep(s$x,B*R)
  for(t in 1:5) {
   removal <- if(t==1)pmin(rep(terminal,R)/s$K,x) else pmin(quota/s$K,x)
   eps <- exp(s$sp*rnorm(length(x))-s$sp^2/2)
   x <- (s$grow(x)-removal)*eps
   stopifnot(all(is.finite(x)),all(x>=0))
   y <- x/s$dm
   # Conditional process variances for N posterior draws times B terminal catches.
   pmat <- matrix(y,nrow=N*B,ncol=R)
   pmean <- rowMeans(pmat)
   pvar <- pmax(0,(rowSums(pmat^2)-R*pmean^2)/(R-1))
   cmat <- matrix(pmean,nrow=N,ncol=B)
   theta_mean <- rowMeans(cmat)
   cvar <- pmax(0,(rowSums(cmat^2)-B*theta_mean^2)/(B-1))
   within_process <- mean(pvar)
   within_terminal <- mean(cvar)-within_process/R
   between_posterior <- var(theta_mean)-mean(cvar)/B
   total <- within_process+within_terminal+between_posterior
   # Exact finite-sample ANOVA identity, separate from Monte Carlo component estimates.
   pooled <- var(y)
   reconstruction <- (B*R*(N-1)*var(theta_mean)+N*R*(B-1)*mean(cvar)+N*B*(R-1)*within_process)/(N*B*R-1)
   closure <- abs(pooled-reconstruction)/(1+abs(pooled))
   stopifnot(closure<1e-10,min(within_process,within_terminal,between_posterior)>=0,total>0)
   components[[length(components)+1]] <- data.frame(engine=engine,catch_scalar=scalar,year=2022+t,
    posterior_state_variance=between_posterior,terminal_catch_variance=within_terminal,
    future_process_variance=within_process,total_variance=total,
    posterior_state_fraction=between_posterior/total,terminal_catch_fraction=within_terminal/total,
    future_process_fraction=within_process/total,pooled_variance=pooled,anova_error=closure)
   conditional_probability <- rowMeans(matrix(y<1,nrow=N,ncol=B*R))
   probabilities[[length(probabilities)+1]] <- prob_summary(conditional_probability,engine,scalar,2022+t,'nested_future')
  }
  # Diagnostic with terminal catch and process multipliers fixed at their means.
  x <- s$x;quota <- scalar*(s$rem2020+s$rem2021+terminal_observed)/3
  for(t in 1:5){
   removal <- if(t==1)pmin(terminal_observed/s$K,x) else pmin(quota/s$K,x)
   x <- s$grow(x)-removal
   deterministic[[length(deterministic)+1]] <- data.frame(engine=engine,catch_scalar=scalar,year=2022+t,
     q05=unname(quantile(x/s$dm,.05)),q50=median(x/s$dm),q95=unname(quantile(x/s$dm,.95)))
  }
 }
}
replays <- do.call(rbind,replays);probabilities <- do.call(rbind,probabilities)
components <- do.call(rbind,components);deterministic <- do.call(rbind,deterministic)
write.csv(replays,file.path(out,'kernel_replay.csv'),row.names=FALSE)
write.csv(probabilities,file.path(out,'probabilities.csv'),row.names=FALSE)
write.csv(components,file.path(out,'variance_components.csv'),row.names=FALSE)
write.csv(deterministic,file.path(out,'fixed_future_summary.csv'),row.names=FALSE)
# Compare estimated probabilities between engines with combined Monte Carlo error.
a <- probabilities[probabilities$engine=='quadra',];b <- probabilities[probabilities$engine=='stan',]
stopifnot(all(a$catch_scalar==b$catch_scalar),all(a$year==b$year),all(a$kind==b$kind))
comparison <- a[,c('catch_scalar','year','kind')]
comparison$absolute_difference <- abs(a$probability-b$probability)
comparison$combined_mcse <- sqrt(a$mcse^2+b$mcse^2)
comparison$difference_mcse <- comparison$absolute_difference/comparison$combined_mcse
comparison$difference_mcse[comparison$absolute_difference==0&comparison$combined_mcse==0] <- 0
comparison$passed <- comparison$difference_mcse<5
write.csv(comparison,file.path(out,'probability_comparison.csv'),row.names=FALSE)
stopifnot(all(comparison$passed),max(probabilities$mcse[probabilities$kind=='nested_future'])<.01,all(is.finite(as.matrix(components[,-1]))))
write.csv(data.frame(terminal_replicates=B,process_replicates=R,seed=seed,
 kernel_forecasts=sum(replays$draws),max_kernel_error=max(replays$max_relative_error),
 max_anova_error=max(components$anova_error),max_probability_difference_mcse=max(comparison$difference_mcse),passed=TRUE),
 file.path(out,'validation.csv'),row.names=FALSE)
png(file.path(out,'uncertainty_components.png'),width=1400,height=1000,res=140)
par(mfrow=c(2,2),mar=c(4,4,3,1))
colors <- c('#2878B5','#E6A23C','#5AA469')
for(scalar in policies){
 v <- components[components$engine=='quadra'&components$catch_scalar==scalar,]
 parts <- t(as.matrix(v[,c('posterior_state_fraction','terminal_catch_fraction','future_process_fraction')]))
 barplot(parts,names.arg=v$year,col=colors,border=NA,ylim=c(0,1.25),
 ylab='Fraction of projected population-ratio variance',xlab='Year',main=paste('Recent-catch multiplier:',scalar))
 legend('top',c('Posterior parameters and state','Terminal catch','Future process'),fill=colors,bty='n',cex=.75)
}
dev.off()
png(file.path(out,'risk_probabilities.png'),width=1400,height=1000,res=140)
par(mfrow=c(2,2),mar=c(4,4,3,1))
for(scalar in policies){
 a <- probabilities[probabilities$engine=='quadra'&probabilities$catch_scalar==scalar&probabilities$kind=='nested_future',]
 b <- probabilities[probabilities$engine=='stan'&probabilities$catch_scalar==scalar&probabilities$kind=='nested_future',]
 plot(a$year,a$probability,type='b',col='#2878B5',ylim=range(0,a$mc_error_high,b$mc_error_high),
 xlab='Year',ylab='Pr(population below source Pmsy)',main=paste('Recent-catch multiplier:',scalar),pch=16)
 arrows(a$year,a$mc_error_low,a$year,a$mc_error_high,angle=90,code=3,length=.04,col='#2878B5')
 lines(b$year,b$probability,col='#D65F00',lty=2,lwd=2)
 legend('topleft',c('Quadra, 95% Monte Carlo error','Stan'),col=c('#2878B5','#D65F00'),lty=c(1,2),bty='n',cex=.8)
}
dev.off()
cat('Maximum probability difference:',max(comparison$difference_mcse),'combined MCSE\n')

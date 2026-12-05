library(rstan)
rstan_options(auto_write=TRUE)
sm <- stan_model('build/bspm_F_est.stan')
d <- readRDS('build/stan_data.rds'); fit <- sampling(sm,data=d,chains=0)
s <- read.csv('build/fit/starts.csv')
stopifnot(nrow(s)==5,all(s$accepted==1),all(is.finite(s$objective)),diff(range(s$objective))<1e-7)
constant <- 63*.5*log(2*pi)
fn <- function(x)-log_prob(fit,x,adjust_transform=TRUE)+constant
gr <- function(x)-grad_log_prob(fit,x,adjust_transform=TRUE)
for(k in seq_len(nrow(s))) {
 p <- read.csv(sprintf('build/fit/parameters_%d.csv',s$start[k]))
 v <- fn(p$value); g <- gr(p$value)
 stopifnot(is.finite(v),all(is.finite(g)),abs(v-s$objective[k])<1e-7,
           max(abs(g-p$gradient))<1e-7,sqrt(sum(g*g))<=1e-6)
 s$stan_objective[k] <- v;s$stan_gradient_norm[k] <- sqrt(sum(g*g))
}
# Independent BFGS fit to the original Stan density from the unperturbed start.
ref <- optim(rep(0,63),fn,gr,method='BFGS',control=list(maxit=5000,reltol=1e-14))
# Tighten to a stationary point; BFGS may stop on a relative objective criterion.
ref <- optim(ref$par,fn,gr,method='BFGS',control=list(maxit=5000,reltol=1e-15))
stopifnot(ref$convergence==0,abs(ref$value-min(s$objective))<1e-7,
 sqrt(sum(gr(ref$par)^2))<1e-4)
h <- optimHess(ref$par,fn,gr)
eigenvalues <- eigen(h,symmetric=TRUE,only.values=TRUE)$values
stopifnot(all(is.finite(eigenvalues)),min(eigenvalues)>0)
write.csv(s,'build/fit/stan_comparison.csv',row.names=FALSE)
write.csv(data.frame(coordinate=0:62,value=ref$par,gradient=gr(ref$par)),
 'build/fit/stan_bfgs_parameters.csv',row.names=FALSE)
write.csv(data.frame(objective=ref$value,gradient_norm=sqrt(sum(gr(ref$par)^2)),
 min_hessian_eigenvalue=min(eigenvalues),max_hessian_eigenvalue=max(eigenvalues)),
 'build/fit/stan_bfgs_summary.csv',row.names=FALSE)
write.csv(data.frame(eigenvalue=eigenvalues),'build/fit/hessian_eigenvalues.csv',row.names=FALSE)
print(s);cat('Independent Stan BFGS objective:',ref$value,'\n')

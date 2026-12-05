library(rstan)
rstan_options(auto_write=TRUE)
options(mc.cores=1)
# Compile the original archived assessment model, without changing its equations.
file.copy('reference/upstream/src/bspm_F_est.stan','build/bspm_F_est.stan',overwrite=TRUE)
sm <- stan_model('build/bspm_F_est.stan')
d <- readRDS('build/stan_data.rds')
fit <- sampling(sm,data=d,chains=0)
results <- list()
points <- list(c(0,0),c(.002,0),c(.05,2))
for(k in seq_along(points)) {
  point <- points[[k]]
  stopifnot(system2('./build/mako',c('build/model_input.txt',point))==0)
  a <- read.csv('build/quadra_check.csv')
  value <- -log_prob(fit,a$value,adjust_transform=TRUE)
  grad <- -grad_log_prob(fit,a$value,adjust_transform=TRUE)
  expected <- scan('build/quadra_objective.txt',quiet=TRUE)
  # Sampling statements omit fixed standard-normal constants; explicit target +=
  # lognormal_lpdf calls retain their observation constants.
  value <- value+nrow(a)*.5*log(2*pi)
  stopifnot(is.finite(value),all(is.finite(grad)),abs(value-expected)<1e-7,
            max(abs(grad-a$gradient))<1e-7)
  write.csv(data.frame(coordinate=a$coordinate,quadra=a$gradient,stan=grad,
                      error=a$gradient-grad),sprintf('build/stan_gradient_check_%d.csv',k),row.names=FALSE)
  results[[k]] <- data.frame(point=k,amplitude=point[1],initial_depletion_shift=point[2],
     objective=expected,stan_objective=value,objective_error=abs(value-expected),
     max_gradient_error=max(abs(grad-a$gradient)),coordinates=nrow(a))
}
result <- do.call(rbind,results)
write.csv(result,'build/stan_comparison.csv',row.names=FALSE)
print(result)

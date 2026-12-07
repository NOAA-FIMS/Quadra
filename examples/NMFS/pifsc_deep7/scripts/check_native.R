library(coda)
jags <- Sys.getenv('DEEP7_JAGS','build/tools/bin/jags')
jb <- readRDS('build/jbinput.rds')
# Reuse only the serializer definition, without executing the reference driver.
expressions <- parse('scripts/prepare_reference.R')
writer <- Filter(function(x)is.call(x)&&identical(x[[1]],as.name('<-'))&&identical(x[[2]],as.name('write_jags')),as.list(expressions))
stopifnot(length(writer)==1);eval(writer[[1]])
original <- paste(readLines('build/JABBA.jags'),collapse='\n')
# Diagnostic descendants only: all parent equations remain the original generated model.
diagnostic <- '
 lK <- logdensity.lnorm(K,log(K.pr[1]),pow(K.pr[2],-2))
 lr <- logdensity.lnorm(r,log(r.pr[1]),pow(r.pr[2],-2))
 lpsi <- logdensity.lnorm(psi,log(psi.pr[1]),pow(psi.pr[2],-2))
 lm <- logdensity.lnorm(m,log(mu.m),pow(m.CV,-2))
 lprec <- logdensity.gamma(isigma2.est,igamma[1],igamma[2])
 for(j in 1:nq){lq[j] <- logdensity.unif(q[j],q_bounds[1],q_bounds[2])}
 for(j in 1:nvar){ltau[j] <- logdensity.gamma(itau2[j],0.2,0.1)
  lobspen[j] <- logdensity.norm(obs.pen[j],penObs[j],1000)}
 for(t in 1:(N+1)){lP[t] <- logdensity.lnorm(P[t],Pmean[t],iPV[t])}
 for(t in 1:N){
  lC[t] <- logdensity.lnorm(estC[t],log(TC[t]),pow(CV.C[t],-2))
  lpenP[t] <- logdensity.norm(pen.P[t],penB[t],1000)
  lpenBK[t] <- logdensity.norm(pen.bk[t],penBK[t],pow(b.pr[2],-2))
  for(j in 1:nI){lI[t,j] <- observation_mask[t,j]*logdensity.lnorm(I[t,j],Imean[t,j],ivar.obs[t,j])}
 }
 lKpen <- logdensity.norm(K.pen,penK,1000)
 lprocpen <- logdensity.norm(proc.pen,penProc,1000)
 oracle_nll <- -(lK+lr+lpsi+lm+lprec+sum(lq)+sum(ltau)+sum(lobspen)+sum(lP)+sum(lC)+sum(lpenP)+sum(lpenBK)+sum(lI)+lKpen+lprocpen)
 oracle_difference <- oracle_nll-expected_physical_nll
}'
original_lines <- readLines('build/JABBA.jags')
end <- grep('END OF MODEL',original_lines,fixed=TRUE)
stopifnot(length(end)==1)
model <- paste0(paste(original_lines[seq_len(end-1)],collapse='\n'),diagnostic)
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==0||identical(args,'fit'))
prefix <- if(length(args))'fit_' else ''
points <- if(length(args))0:4 else 0:3
output <- if(length(args))'build/fit_validation' else 'build/native_validation';dir.create(output,showWarnings=FALSE)
writeLines(model,file.path(output,'point_model.jags'))
result <- list()
for(point in points){
 a <- read.csv(sprintf(paste0('build/point_',prefix,'%d.csv'),point));z <- a$value
 objective <- scan(sprintf(paste0('build/objective_',prefix,'%d.txt'),point),quiet=TRUE)
 d <- jb$jagsdata;d <- d[!vapply(d,is.null,logical(1))]
 d$K <- exp(z[1]);d$r <- exp(z[2]);d$psi <- exp(z[3]);d$m <- exp(z[4])
 d$isigma2.est <- exp(z[5]);d$itau2 <- exp(z[6]);d$q <- exp(z[7:8]);d$P <- exp(z[9:84]);d$estC <- exp(z[85:159])
 d$observation_mask <- 1*(!is.na(d$I));d$expected_physical_nll <- objective+sum(z)
 write_jags(d,file.path(output,'point_data.R'))
 commands <- c('load dic',paste0('model in "',output,'/point_model.jags"'),
 paste0('data in "',output,'/point_data.R"'),'compile, nchains(1)','initialize',
 'monitor oracle_difference','monitor deviance','update 2',
 paste0('coda *, stem("',output,'/point',point,'")'),'exit')
 writeLines(commands,file.path(output,'point.cmd'))
 log <- system2(jags,file.path(output,'point.cmd'),stdout=TRUE,stderr=TRUE)
 writeLines(log,file.path(output,paste0('point',point,'.log')))
 stopifnot(is.null(attr(log,'status'))||attr(log,'status')==0)
 draws <- as.matrix(read.coda(file.path(output,paste0('point',point,'chain1.txt')),
 file.path(output,paste0('point',point,'index.txt')),quiet=TRUE))
 error <- max(abs(draws[,'oracle_difference']))
 deviance_error <- max(abs(draws[,'deviance']/2-d$expected_physical_nll))
 stopifnot(is.finite(error),error<1e-7,
 deviance_error<max(.01,abs(d$expected_physical_nll)*1e-5))
 result[[point+1]] <- data.frame(point=point,objective=objective,
 max_JAGS_residual=error,deviance_rounding_error=deviance_error,
 gradient_coordinates=nrow(a),max_FD_error=max(abs(a$gradient-a$numerical)))
}
result <- do.call(rbind,result)
write.csv(result,file.path(output,'comparison.csv'),row.names=FALSE)
print(result)

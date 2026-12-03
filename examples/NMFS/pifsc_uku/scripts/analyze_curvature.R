args <- commandArgs(TRUE)
if(length(args)!=1)stop("Use analyze_refinement.R directory")
b <- args[1]
read <- function(name) as.matrix(read.csv(file.path(b,name),row.names=1,check.names=FALSE))
a <- read("hessian_coarse.csv"); h <- read("hessian_fine.csv")
stopifnot(identical(dimnames(a),dimnames(h)),all(is.finite(a)),all(is.finite(h)),all(diag(h)>0))
d <- 1/sqrt(diag(h)); ac <- a*outer(d,d); hc <- h*outer(d,d)
asym <- max(norm(ac-t(ac),"F")/norm(ac,"F"),norm(hc-t(hc),"F")/norm(hc,"F"))
change <- norm(ac-hc,"F")/norm(hc,"F")
x <- eigen((ac+t(ac))/2,symmetric=TRUE); y <- eigen((hc+t(hc))/2,symmetric=TRUE)
positive <- min(x$values)>0 && min(y$values)>0
sechange <- NA_real_
accepted <- positive && asym<1e-4 && change<1e-4
if(accepted){
  cv <- (y$vectors %*% diag(1/y$values) %*% t(y$vectors))*outer(d,d)
  ca <- (x$vectors %*% diag(1/x$values) %*% t(x$vectors))*outer(d,d)
  sechange <- max(abs(sqrt(diag(ca)/diag(cv))-1))
  accepted <- all(is.finite(cv)) && sechange<.01
  if(accepted){dimnames(cv)<-dimnames(h);write.csv(data.frame(parameter=rownames(cv),cv,check.names=FALSE),file.path(b,"covariance.csv"),row.names=FALSE,quote=FALSE)}
}
text <- sprintf('{"accepted":%s,"scaled_asymmetry":%.17g,"scaled_step_difference":%.17g,"scaled_minimum_eigenvalue":%.17g,"scaled_maximum_eigenvalue":%.17g,"maximum_se_step_change":%s}',if(accepted)"true" else "false",asym,change,min(y$values),max(y$values),if(is.na(sechange))"null" else sprintf("%.17g",sechange))
writeLines(text,file.path(b,"curvature_summary.json"));cat(text,"\n")
if(!accepted)quit(status=2)

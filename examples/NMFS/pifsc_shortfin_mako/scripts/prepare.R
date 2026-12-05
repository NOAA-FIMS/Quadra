options(digits=17)
# Reproduce the representative scenario's input transformations using base R.
u <- 'reference/upstream/input_data/'
dir.create('build',showWarnings=FALSE)
z <- read.csv(paste0(u,'0020-ASPMchgMX.cpue.csv'))
years <- sort(unique(floor(z$Time))); fleets <- sort(unique(z$Fleet_name))
stopifnot(identical(years,as.numeric(1994:2022)),length(fleets)==7)
index <- se <- matrix(-999,length(years),length(fleets))
for(j in seq_along(fleets)) {
 a <- z[z$Fleet_name==fleets[j],]; k <- match(floor(a$Time),years)
 stopifnot(!anyDuplicated(k),all(a$Obs>0),all(a$SE>0))
 index[k,j] <- a$Obs/mean(a$Obs); se[k,j] <- a$SE/mean(a$SE)
}
a <- read.csv(paste0(u,'0020-ASPMchgMX.catch.csv'))
a <- a[a$Time>=1994,]; catch <- aggregate(a$sel_num*1000,list(year=floor(a$Time)),sum)
b <- read.csv(paste0(u,'IATTC_CN_LL.csv'))
for(k in seq_len(nrow(b))) catch$x[match(b$time[k],catch$year)] <- catch$x[match(b$time[k],catch$year)]+b$IATTC_CN_LL_n[k]
stopifnot(identical(catch$year,years),all(is.finite(catch$x)),all(catch$x>0))
prior <- function(n) read.csv(paste0(u,n,'_pars.csv'))[,2]
set.seed(123); s <- sqrt(1/rgamma(100000,shape=4,rate=.01))
p <- nlminb(c(log(.05),.2),function(p)-sum(dnorm(log(s),p[1],p[2],log=TRUE)))$par
priors <- c(16,1,prior('rmax'),prior('init_dep'),p,prior('shape'))
con <- file('build/model_input.txt','w'); writeLines('MAKO1',con)
write(c(length(years),length(fleets)),con,ncolumns=2)
write(priors,con,ncolumns=10); write(c(.2,.2,.5,.025),con,ncolumns=4)
write(c(0,0,0,0,1,0,0),con,ncolumns=7)
write(catch$x,con,ncolumns=29)
write(as.vector(t(index)),con,ncolumns=7);write(as.vector(t(se)),con,ncolumns=7);close(con)
saveRDS(list(T=length(years),I=length(fleets),index=index,sigmao_mat=se,
 obs_removals=catch$x,sigmao_input=.2,PriorSD_sigmao_add=.2,sigmac=.5,PriorSD_sigmaf=.025,
 lambdas=c(0L,0L,0L,0L,1L,0L,0L),PriorMean_logK=priors[1],PriorSD_logK=priors[2],
 PriorMean_logr=priors[3],PriorSD_logr=priors[4],PriorMean_logx0=priors[5],PriorSD_logx0=priors[6],
 PriorMean_logsigmap=priors[7],PriorSD_logsigmap=priors[8],PriorMean_logshape=priors[9],PriorSD_logshape=priors[10]),'build/stan_data.rds')
write.csv(data.frame(column=seq_along(fleets),fleet=fleets,active=seq_along(fleets)==5),'build/index_columns.csv',row.names=FALSE)

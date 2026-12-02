args <- commandArgs(TRUE)
stopifnot(length(args)==1)
b <- args[1]
p <- read.csv(file.path(b,"profiles.csv"))
best <- read.csv(file.path(b,"preferred/likelihood.csv"))
minimum <- best$value[best$component=="TOTAL"]
png(file.path(b,"selectivity_profiles.png"),width=1600,height=650,res=150)
par(mfrow=c(1,3),mar=c(4.5,4.5,3,1),oma=c(0,0,2,0))
for(spec in list(c("fleet3_positive","Fleet 3 tail (positive branch)"),c("survey_top","Survey top logit"),c("fleet2_descending","Fleet 2 descending log SD"))){
  r <- p[p$profile==spec[1],];r <- r[order(r$fixed_value),]
  plot(r$fixed_value,r$objective-minimum,type="b",pch=19,col="#2166ac",xlab="Fixed native parameter",ylab="Objective above preferred fit",main=spec[2],ylim=c(0,max(r$objective-minimum)*1.08))
  abline(h=0,lty=3,col="gray50")
}
mtext("Nuisance-optimized penalized likelihood; local branches, no global-minimum claim",outer=TRUE,cex=.85)
dev.off()
r <- read.csv(file.path(b,"predictive_projections.csv"))
r <- r[r$scenario=="2022_F",]
png(file.path(b,"predictive_projections.png"),width=1500,height=700,res=150)
par(mfrow=c(1,2),mar=c(4,5,4,1),oma=c(2,0,1,0))
for(q in c("ssb","yield")){
  z <- r[r$quantity==q,]
  plot(z$year,z$deterministic,type="n",ylim=range(c(0,z$approx_combined_q975)),xlab="Year",ylab=if(q=="ssb")"Spawning biomass (tonnes)" else "Annual catch (tonnes)",main=paste(if(q=="ssb")"Spawning biomass" else "Catch","at 2022 F"))
  polygon(c(z$year,rev(z$year)),c(z$approx_combined_q025,rev(z$approx_combined_q975)),col="#d8e6f3",border=NA)
  polygon(c(z$year,rev(z$year)),c(z$process_q025,rev(z$process_q975)),col="#7fb3d5",border=NA)
  lines(z$year,z$deterministic,lwd=2)
  lines(z$year,z$process_median,col="#2166ac",lty=2,lwd=2)
  if(q=="ssb")legend("topleft",c("Mean-recruitment trajectory","Process median","95% recruitment process only","95% approximate parameter + process"),col=c("black","#2166ac","#7fb3d5","#d8e6f3"),lty=c(1,2,NA,NA),pch=c(NA,NA,15,15),bty="n",cex=.73)
}
mtext("Pointwise intervals; fixed sigmaR = 0.2. Combined band uses first-order log parameter effects.",outer=TRUE,side=1,cex=.85)
dev.off()

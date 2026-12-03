b <- "reference/extensions"
r <- read.csv(file.path(b,"predictive_projections.csv"));r <- r[r$scenario=="2023_F",]
png(file.path(b,"predictive_projections.png"),width=1500,height=700,res=150)
par(mfrow=c(1,2),mar=c(4,5,4,1),oma=c(2,0,1,0))
for(q in c("ssb","yield")){
  x <- r[r$quantity==q,]
  plot(x$year,x$deterministic,type="n",ylim=range(c(0,x$approx_combined_q975)),xlab="Year",ylab=if(q=="ssb")"Female spawning biomass (tonnes)" else "Annual catch (tonnes)",main=if(q=="ssb")"Uku spawning biomass at 2023 F" else "Uku catch at 2023 F")
  polygon(c(x$year,rev(x$year)),c(x$approx_combined_q025,rev(x$approx_combined_q975)),col="#d8e6f3",border=NA)
  polygon(c(x$year,rev(x$year)),c(x$process_q025,rev(x$process_q975)),col="#7fb3d5",border=NA)
  lines(x$year,x$deterministic,lwd=2);lines(x$year,x$process_median,lty=2,lwd=2,col="#2166ac")
  if(q=="ssb")legend("bottomleft",c("Mean-recruitment trajectory","Process median","95% recruitment process only","95% approximate parameter + process"),col=c("black","#2166ac","#7fb3d5","#d8e6f3"),lty=c(1,2,NA,NA),pch=c(NA,NA,15,15),cex=.74,bty="n")
}
mtext("Pointwise intervals; fixed sigmaR = 0.39. Combined band uses first-order log parameter effects.",side=1,outer=TRUE,cex=.85)
dev.off()

b <- "reference/validation"
x <- read.csv(file.path(b,"fitted_annual.csv"))
png(file.path(b,"historical_fit.png"),width=1400,height=650,res=150)
par(mfrow=c(1,2),mar=c(4,5,3,1),oma=c(2,0,0,0))
plot(x$year,x$ssb,type="l",lwd=2,col="#2166ac",xlab="Year",ylab="Female spawning biomass (tonnes)",main="Hawaii uku: fitted spawning biomass")
catch <- rowSums(x[paste0("catch_",1:7)])
plot(x$year,catch,type="l",lwd=2,col="#2166ac",xlab="Year",ylab="Annual catch (tonnes)",main="Fitted total removals")
mtext("Quadra joint fit to public 2024 base-case inputs; point estimates, without uncertainty bands",outer=TRUE,side=1,cex=.8)
dev.off()

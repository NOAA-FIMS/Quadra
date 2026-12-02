# Base R only. Optional chart of deterministic scenario trajectories.
d <- read.csv("build/projections.csv", check.names=FALSE)
r <- read.csv("build/reference_points.csv", check.names=FALSE)
scenarios <- unique(d$scenario)
colors <- c("#2c7a78", "#699444", "#245a9c", "#b35a34", "#7a4c9c")
labels <- c("No fishing", "Half 2022 F", "2022 F", "1.5 x 2022 F", "F at MSY (2012-2021 mix)")
png("build/projections.png", width=1500, height=850, res=140)
par(mfrow=c(1,2), mar=c(5,5,5,2), oma=c(4,0,0,0), family="sans")
for (quantity in c("ssb", "yield")) {
  plot(range(d$year), c(0,max(d[[quantity]])*1.08), type="n",
       xlab="Year", ylab=if (quantity=="ssb") "Spawning biomass (tonnes)" else "Annual dead catch (tonnes)",
       main=if (quantity=="ssb") "Spawning biomass" else "Catch", las=1, bty="l")
  abline(h=pretty(range(d[[quantity]])), col="#eeeeee", lwd=1)
  target <- if (quantity=="ssb") r$ssb[r$reference=="MSY"] else r$yield[r$reference=="MSY"]
  abline(h=target, col="#666666", lty=3, lwd=1.5)
  for (i in seq_along(scenarios)) {
    p <- d[d$scenario==scenarios[i], ]
    lines(p$year, p[[quantity]], col=colors[i], lwd=2.5)
  }
  if (quantity=="ssb") legend("topleft", legend=labels, col=colors, lwd=2.5, bty="n", cex=.8)
}
mtext("Deterministic scenarios from the 2022 fitted state; dotted lines mark MSY reference values.", outer=TRUE, side=1, line=.6, cex=.85)
mtext("These are model experiments, not management advice or predictive uncertainty intervals.", outer=TRUE, side=1, line=2, cex=.8, col="#555555")
invisible(dev.off())

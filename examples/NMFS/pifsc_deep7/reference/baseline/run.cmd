model in "build/JABBA.jags"
data in "build/jags_reference/data.R"
compile, nchains(3)
parameters in "build/jags_reference/init1.R", chain(1)
parameters in "build/jags_reference/init2.R", chain(2)
parameters in "build/jags_reference/init3.R", chain(3)
initialize
adapt 1000
update 100000
monitor K, thin(100)
monitor r, thin(100)
monitor psi, thin(100)
monitor m, thin(100)
monitor q, thin(100)
monitor sigma2, thin(100)
monitor tau2, thin(100)
monitor P, thin(100)
monitor estC, thin(100)
monitor MSY, thin(100)
monitor SBmsy, thin(100)
monitor Hmsy, thin(100)
monitor BtoBmsy, thin(100)
monitor HtoHmsy, thin(100)
update 1000000
parameters to "build/jags_reference/final1.R", chain(1)
parameters to "build/jags_reference/final2.R", chain(2)
parameters to "build/jags_reference/final3.R", chain(3)
coda *, stem("build/jags_reference/coda")
exit

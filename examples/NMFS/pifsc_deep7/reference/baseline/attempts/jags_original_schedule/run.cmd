model in "build/JABBA.jags"
data in "build/jags_reference/data.R"
compile, nchains(3)
parameters in "build/jags_reference/init1.R", chain(1)
parameters in "build/jags_reference/init2.R", chain(2)
parameters in "build/jags_reference/init3.R", chain(3)
initialize
adapt 1000
update 50000
monitor K , thin(10)
monitor r , thin(10)
monitor psi , thin(10)
monitor m , thin(10)
monitor q , thin(10)
monitor sigma2 , thin(10)
monitor tau2 , thin(10)
monitor P , thin(10)
monitor estC , thin(10)
monitor MSY , thin(10)
monitor SBmsy , thin(10)
monitor Hmsy , thin(10)
monitor BtoBmsy , thin(10)
monitor HtoHmsy , thin(10)
update 100000
coda *, stem("build/jags_reference/coda")
exit

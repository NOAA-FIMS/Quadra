# Uku model and conventions

## Structure and data

The public 2024 base-case SS3 inputs define 1948–2023, one 12-month season,
two subseasons, one area, and one modeled sex representing both sexes. Ages are
0–32+, with spawning/recruitment at the beginning of the year. Fraction female
is fixed at 0.5 for spawning biomass. There are six fishing fleets and a diver
index represented by a seventh catch-type fleet with no catch observations.

The inputs contain 385 catch rows (including five initialization rows), 125
abundance-index observations, and 76 annual number-frequency compositions
across 32 weight bins in kg. Catch is biomass in tonnes. Population numbers
are thousands of fish, individual weight is kg, and their product is tonnes.
There are no age/length compositions, discards, environmental effects, or tags.

## Biology

M=0.101/year. Von Bertalanffy growth is specified by 51.6 cm at age 3,
76.5 cm at age 32, and K=0.136/year. Growth below age 3 is linear from 1 cm
at birth. The 32+ mean length uses SS3's legacy `Linf_decay=-999` weighted
interpolation toward Linf, then normal within-year growth. Length CV is 0.12.
Normal age-length keys use the same CDF approximation as the reference;
open tails accumulate into the first and last population length bins.
Population length lower edges are 1–113 cm in 1 cm increments.

Individual weight is `1.18e-5 * L^3.043`. Maturity is logistic with L50=44.8 cm
and slope -3.44; spawning fecundity is proportional to mature female biomass,
with ages below 2 excluded. We integrate weight/maturity over the full length
distribution at age, rather than applying them only to mean length.
All biological parameters are fixed in this source model.

## Selectivity and mortality

Length selectivity is `logistic(log(19) * (L-L50) / width95)` evaluated at length
bin midpoints. Recent deep-sea handline mirrors the old deep-sea handline fleet;
the diver index mirrors trolling. Only the old deep-sea handline L50 and width
are estimated. Age selectivity is constant. Selected numbers and selected
weight at age integrate selection against midpoint age-length keys.

Each positive observed catch has a separately estimated annual fleet F
(370 parameters, bounded 0–4). Annual total mortality is
`Z[a,y] = M + sum_f F[f,y] * selectivity[f,a]`. The Baranov exposure
`(1-exp(-Z))/Z` determines catches and catch-timed indices. Initial-equilibrium
F for the old deep-sea handline fleet is separately estimated.

## Initial state and recruitment

Virgin numbers per recruit use M and a geometric 32+ accumulator. Initial
equilibrium numbers use M plus the initial fishing rate. The source disables
steepness in the initial equilibrium; initial recruitment is R0 times the fixed
regime multiplier. Ten early deviations (1938–1947) adjust initial ages 10–1,
including their year-specific recruitment bias correction.

Mean recruitment follows Beverton–Holt with fixed steepness 0.81. SS3 adds 0.1
tonnes to current spawning biomass in the annual recruitment calculation;
this is retained. Recruitment is multiplied by
`exp(dev[y] - 0.5 * bias[y] * sigmaR^2)`, with fixed sigmaR=0.39.
Bias adjustment rises linearly from zero at 1932.6 to 0.5241 at 1982,
stays flat through 1987.5, then declines linearly to zero at 2012.3.

Main deviations (1948–2022) sum to zero, implemented by making the final
deviation dependent on the other 74. The 2023 late and 2024 forecast deviation
have separate quadratic penalties. No 2024 population forecast is exposed by
the initial port. Numbers survive, age annually, and accumulate at age 32+.

## Observation likelihood

Catch residuals are
`[log(1.1*Cobs)-log(Cpred+0.1*Cobs)] / input_log_SE`, with half squared
residuals. The same expression is used for initial-equilibrium catch.
Zero observed catch rows contribute no catch likelihood and have no F parameter.

Commercial abundance indices use catch-timed vulnerable biomass; the diver
index uses catch-timed vulnerable numbers, as specified by its units and fleet
type in the inputs. Five independent estimated log catchabilities scale them.
The standard deviation is the input log SE plus 0.1. The lognormal index
likelihood is half squared standardized log residual plus log(SE), with no
bias correction because the source Q controls disable it.

Weight compositions are number frequencies. Length bins are mapped to kg
bins by overlap in the weight interval defined by the length-bin edges.
SS3 omits population bins lying wholly below the first observed weight bin;
the first crossing bin contributes its full interval. The upper observed bin
accumulates larger weights. Predicted compositions are normalized, 1e-9 is
added to each bin, and they are normalized again. Observations receive the
same adjustment. The likelihood is the multinomial deviance
`N * sum(obs * log(obs/pred))`, including the perfect-fit offset.

The recruitment penalty includes `sum(dev^2)/(2*sigmaR^2)` for early/main
deviations and the source's `sum(bias)*log(sigmaR)` term. Late/forecast
deviations have a separate quadratic penalty. The source soft-bound penalty
on estimated selectivity parameters is preserved, including its 0.0001
robustness terms. Other priors and optional penalties are inactive.

## Estimation and validation

The 496 labeled native entries include 466 active SS3 entries; enforcing the
main sum constraint gives 465 independent Quadra coordinates. Finite bounds
use logistic transforms. Recruitment deviations are joint parameters and no
transformation Jacobian or Laplace correction is added to the objective.
`quadra::optimize_lbfgs` performs the fit; a fresh AD evaluation must have
coordinate gradient norm <=1e-4 before fitted files are published.

Validation separately checks biology, virgin/initial equilibrium, annual
states, beginning/midpoint numbers-at-age, catches/F, abundance indices,
weight translation and predictions, and each nonzero likelihood component.
Predictions in reference CSVs are comparison fixtures only. Only observations,
fixed settings, parameter metadata and the explicitly labeled replay starting
vector enter the native model.

## Local uncertainty and projection extensions

[EXTENSIONS.md](EXTENSIONS.md) specifies the two-step full covariance, three
local alternate starts, source 2018 reference fishing mixture, 40% biomass and
30% SPR targets, and six deterministic projection scenarios. Reference F follows
SS3's number-weighted survivor-ratio convention over ages 5–30. Predictive paths
use fixed sigmaR=0.39; combined bands add correlated first-order log parameter
effects and omit parameter/process interactions. The historical likelihood and
its validated fitted checkpoint are preserved.

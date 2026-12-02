# Striped marlin model and validation contract

This implements only the hash-pinned `12-CAAL-old-growth-SD` model. The strict
Python parser consumes the entire original data and control files. It checks
unsupported optional settings rather than allowing generic SS3 input. The C++
normalized format is a versioned internal example schema, not a general SS3
interchange specification.

## Source conventions

The numerical specification was checked against SS3 tag `v3.30.23.1`, source
commit [`3a2526570d65fea511abb813c00cabfd53f7e345`](https://github.com/nmfs-ost/ss3-source-code/tree/3a2526570d65fea511abb813c00cabfd53f7e345).
Relevant routines are `SS_biofxn.tpl`, `SS_ALK.tpl`, `SS_selex.tpl`,
`SS_popdyn.tpl`, `SS_recruit.tpl`, `SS_expval.tpl`, `SS_readdata_330.tpl`,
`SS_prelim.tpl`, and `SS_objfunc.tpl`. Quadra calculates predictions independently
in this example's C++ templates. Matching the version matters: swordfish's
older spawning conventions and method-3 restrictions are not reused unchecked.

The state has 11 ages (0–10+) and one sex/area. Numbers are thousands of fish,
lengths cm, and weight kg per fish; numbers times kg yield tonnes. Fleet catch
unit code 2 is numbers, preserving original thousands-of-fish scaling. Seasons
are 0.25 calendar years. Recruitment settlement and spawning occur at the
beginning of January. The one-sex reproductive multiplier is one.

## Biology and selectivity

`biology.hpp` evaluates two-reference-age von Bertalanffy growth with lengths
L1 at age zero and L2 at age ten. For ordinary ages,

    Linf = (L2 - L1 exp(-10 K)) / (1 - exp(-10 K))
    L(a,t) = Linf + (L1 - Linf) exp(-K (a+t)).

The terminal plus group preserves the supplied legacy growth option -999:
January length averages a linear interpolation between age-ten length and
Linf over j=0,…,10 using weights exp(-0.2j); seasonal growth then approaches
Linf exponentially. This 0.2 is the legacy growth weighting convention, not
the natural mortality schedule. Length SD interpolates between young/old SD
as a function of mean length, and uses old SD at real ages >=10.

The normal age-length key integrates across 331 lower-edge bins, 5–335 cm,
absorbing both open tails into the terminal bins. Its differentiable normal CDF
uses the same polynomial and constant as ADMB's `cumd_norm`; substituting a
more accurate CDF would change the precise comparison target. Individual
weight is `alpha * length^beta`. Weights, logistic maturity, and fecundity
integrate over length-bin midpoints. Age zero contributes no reproductive
output. Age-specific M linearly interpolates toward the next integer age at
the beginning of each season, retaining terminal M in the plus group.

Length selectivity supports the pinned logistic pattern 1, double-normal
plateau pattern 24, and full-range mirrors using pattern 5 with -1 endpoints.
Pattern 24 includes estimated terminal logits. Below the first composition
length bin (20 cm), selection follows the source quadratic extension. The
pinned age-selection pattern 11 selects ages 0–10 with no further adjustment.
Length selection integrates at seasonal midpoints for fishing mortality.

## Initialization, recruitment, and catch conditioning

`population.hpp` independently computes unfished equilibrium numbers using
annual survival accumulated across all four seasonal M schedules and an
infinite plus group. It then applies the ten supplied early recruitment
age-structure deviations. Initial fishing mortality is zero in this model.

Each January, spawning biomass is the dot product of beginning numbers and
maturity/fecundity. Expected recruitment follows Beverton–Holt with R0 and h.
SS3 **adds 0.1 to current spawning biomass inside that calculation**. It then
applies the recruitment log deviation and `-0.5*bias(year)*sigmaR^2`, with the
source ramp from 1962 to 2006 and plateau through 2021. Late 2022 recruitment
has its separately penalized deviation and zero bias adjustment.

F method 4 is phase/fleet specific. At final phase, fleets 1–14 retain hybrid
catch conditioning; fleet 15 estimates F directly for its positive early
catches. The hybrid solver uses a Pope start plus three updates (F_Tune=4).
Each update uses the source aggregate Z adjustment, 0.0001 denominator
stabilizers, logistic caps, and maximum F of 20. Direct F contributes to Z
throughout this calculation but its catch is excluded from the hybrid target.
Converging the catch solver beyond those finite updates would change the
objective and is deliberately avoided.

For age a, total annual mortality rate is `Z=M+sum(F_f * selectivity_fa)`.
Quarterly catches use the Baranov exposure `(1-exp(-0.25 Z))/Z`. Survivors
advance through seasons, then age by one year with accumulation at age ten.
No SS3 numbers, recruitment predictions, or fishing-rate trajectories enter
this forward calculation; saved directly estimated F parameters are explicitly
labeled starting values, not reconstructed catches.

## Observation predictions and objective

`likelihood.hpp` computes these nonzero components:

- **Catch:** source stabilized log residual
  `0.5*[log(1.1 Cobs / (Cpred+0.1 Cobs))/SE]^2`.
- **Survey:** selected surviving abundance at the actual observation time;
  the length key uses the source subseason. Extra SD is added to input SD.
  Log q is profiled analytically with inverse-variance weights. The lognormal
  objective includes `log(SD)`.
- **Length compositions:** fishery samples integrate surviving numbers across
  the season, using midpoint length keys; the survey uses its explicit time.
  Population bins aggregate into the 63 data bins with open tails. Observed
  tails accumulate until exceeding 0.01; identical tail grouping is applied
  to predictions. The 0.0001 additive constant and normalization precede
  multinomial perfect-fit-offset deviance. Negative years remain excluded.
- **Conditional age-at-length:** selected numbers in the specified population
  length-bin range are projected through the source ageing-error matrix. That
  matrix integrates normal age error over integer-age bins, with open tails.
  The 0.0001 additive constant and source sample weighting are preserved.
  In this model the age variance multiplier is zero, so the effective sample
  size is the minimum **0.001** per row. The 75 CAAL rows therefore provide
  much less weight than their raw sample counts might suggest.
- **Weight compositions:** number frequencies are mapped from each population
  length bin into kg bins using its weight edges and proportional overlap.
  They receive the source 0.001 additive constant and variance sample weights.
  Negative source years are excluded. These are number frequencies in weight
  bins, not biomass-weighted observations.
- **Recruitment:** independent Gaussian deviation penalties, with the sum of
  bias adjustments multiplying `log(sigmaR)`. Late and one automatic forecast
  deviation enter the separate forecast recruitment penalty. The latter is
  included to reproduce the saved objective; this does not implement forecast
  population dynamics.
- **Soft boundaries:** the source symmetric-beta penalty for estimated
  selectivity parameters, including its 0.0001 stabilization.

All other source likelihood terms are zero in this configuration. No arbitrary
constants, alternative composition likelihood, random-effect marginalization,
or optimizer-coordinate Jacobian is added to the objective.

## Quadra fitting and validation

`model.hpp` exposes the scalar-templated objective through `QuadraModel`.
All 224 source active entries are represented; the 2021 main recruitment
deviation is reconstructed as minus the sum of the other 69 main deviations,
leaving 223 free coordinates. Early and late deviations are separate. Bounded
logistic coordinates preserve native bounds; the dependent deviation's bounds
are also checked. The default initial vector comes explicitly from `ss3.par`,
with every entry cross-checked against report labels and control metadata.
This is a common-start reproduction, not a control-initialization experiment.

`make test` checks 23,176 biology/selection/population/likelihood quantities
using the six significant digits printed by SS3, allowing a small numerical
CDF margin. It also checks all 223 AD derivatives against centered differences
with step 1e-6 at a deterministic perturbed vector. Some fitted double-normal
curves have very narrow descending limbs, so larger finite-difference steps
can span substantial curvature. The test is away from the near-stationary
saved vector to exercise nonzero derivatives.

`make fit` uses Quadra L-BFGS with a requested Euclidean coordinate-gradient
norm of 1e-4. It evaluates the final gradient on a fresh tape and rejects fits
that miss that tolerance. The retained first fit reproduces the saved optimum
locally. The follow-up [extension workflow](EXTENSIONS.md) adds validated local
curvature, three covariance-scaled alternate starts, reference points, and
deterministic projections. These remain local parameter-uncertainty and
robustness checks, with no global-optimum or predictive-interval claim.

## Preferred-fit refinement and predictive experiments

[REFINEMENT.md](REFINEMENT.md) documents the later profile search and preferred
checkpoint. It retains the same full penalized likelihood and parameter bounds.
Future recruitment variability uses mean-preserving IID lognormal multipliers
with fixed sigmaR=0.2. Approximate combined predictive bands apply correlated
first-order log parameter effects to nonlinear process trajectories, excluding
parameter/process interactions, observation error, and uncertainty in source-fixed
parameters. They remain experimental, pointwise intervals.

# Fit refinement and predictive experiments

The [retained preferred-fit report](reference/refinement/README.md) supersedes
the original fit as the best checked point found in this example. The original
SS3 reproduction and first start screen remain historical validation records.
No population, observation, penalty, bound or likelihood equation changed.

## Preferred checkpoint replay

After `make fetch`, run `make preferred-assessment` from this directory.
It needs a C++17 compiler, Python 3, and base R. Four independent worker
processes compute fresh AD-gradient differences for each Hessian step, 1e-6
and 5e-7. The covariance is accepted only if both scaled symmetric Hessians
are positive definite, asymmetry and step difference are below 1e-4, and
parameter SE changes are below 1%. No clipping or ridge is applied.
The original full penalized objective is differentiated in all 223 independent
bounded coordinates. `verify` independently evaluates its gradient; acceptance
requires `sqrt(g' covariance g) <= 1e-5`. The recorded point also has raw
Euclidean gradient norm below 2e-9.

The replay rebuilds 113 derived quantities and local log-delta intervals,
requires their SE changes below 1%, and checks the C++ propagation against
an independent direct linear solve in R. It then simulates 20,000 predictive
paths. Outputs go to `build/preferred_assessment/`; reference files are inputs.
Exact coordinate and native parameter checkpoints must agree and are both
hash-bound. `make test-refinement` rejects truncated, extra, misordered,
nonfinite, malformed, and mismatched coordinate files, and checks all 223
centered objective derivatives at a perturbed preferred-branch vector.

## Discovery sequence

The retained first start screen supplied seed-17, seed-41 and seed-93 fits.
Seed 93 had the lowest objective but had stalled in its line search.
A fresh Hessian at that point supplied a Newton correction, reducing the raw
gradient to 4.53e-9 without a material objective change. Seed 17 and seed 41
were also checked/polished; their objectives remained higher.

The command interfaces below run from this directory. Arguments in square
brackets are optional. `prefix` identifies a set of full parameter,
coordinate, likelihood, management and diagnostic output files.

```text
python3 scripts/refinement_curvature.py --fit fit.csv --output directory [--coordinates coordinates.csv]
Rscript scripts/analyze_refinement.R directory
./build/refine_fit polish fit.csv covariance.csv prefix [coordinates.csv]
./build/refine_fit verify fit.csv covariance.csv prefix [coordinates.csv]
./build/refine_fit profile fit.csv covariance.csv prefix parameter_name native_value [coordinates.csv]
./build/refine_fit release fit.csv covariance.csv prefix parameter_name native_step_scale [coordinates.csv]
python3 scripts/run_profiles.py --fit fit.csv --covariance covariance.csv --output directory [--coordinates coordinates.csv] [--endpoint-positive]
```

Build the programs with `make build/curvature_worker build/refine_fit
build/forecast_uncertainty`. For this discovery:

1. Curvature at `reference/extensions/starts/seed93_parameters.csv` was used
   to polish all three starts and condition the nuisance subspaces.
2. `run_profiles.py` at polished seed 93 optimized all 222 nuisance coordinates
   at each of five Fleet 3 endpoint logits (-900, -500, -100, -10, 0), five
   survey top logits (-3, -2, -1.75, -1, 0), and five Fleet 2 descending log SDs
   (-4, -2.9, -2, 0, 2). Each retains the entire original soft-bound penalty.
3. The fixed Fleet 3 endpoint at 0 found objective 837.183353918.
   `release` freed it with native step scale 1 while using the conditional
   covariance for the nuisance coordinates. All 223 coordinates then optimized
   together, giving objective 837.143888552 and endpoint logit 6.6974.
4. Four further nuisance profiles at endpoint logits 2, 4, 6.7 and 8 confirmed
   a shallow minimum on this positive branch. These used the released fit as
   the starting point and the seed-93 covariance as a preconditioner.
5. Fresh two-step curvature at the released fit supplied one final Newton
   correction. A second fresh two-step covariance was then computed at the
   exact polished checkpoint for uncertainty propagation.

These are local searches with conditional covariance scaling. The profile
gradient tolerance is 1e-4 in that scaled nuisance space; this is not a claim
that every profile has raw gradient below 1e-4. The mode `release` uses 1e-5.
Objective changes below 1e-9 are treated as numerical roundoff in Newton
polishing, which must also reduce the information-scaled gradient by 5%.
The original saturated-tail branch remains a distinct stationary solution.
The profile grid is too small to establish uniqueness or profile confidence
limits. Full conditional fitted checkpoints and all objective values are
retained in `reference/refinement/`.

## Forecast uncertainty

```text
./build/forecast_uncertainty fit.csv covariance.csv output_directory [draws=20000] [coordinates.csv]
```

The 2023–2032 scenarios use zero, half, full and 1.5 times terminal-2022
seasonal fleet F, plus the MSY fishing pattern from 2012–2021. Each path starts
from fitted end-2022 survivors, uses the source Beverton–Holt relationship
including SS3's +0.1 spawning-biomass adjustment, and applies IID annual
mean-preserving lognormal recruitment deviations with fixed sigmaR=0.2.
The process engine exactly replays the deterministic engine with sigmaR zero.

For approximate combined bands, the two-step-checked derivative of log
SSB/catch is multiplied by the full covariance Cholesky factor and independent
standard normals. This correlated parameter effect multiplies the nonlinear
process trajectory. It avoids invalid Gaussian draws of extremely weak
bounded selectivity parameters, but omits parameter/process interactions.
It is a local approximation, not full nonlinear parameter propagation.
No observation error or uncertainty in fixed parameters is included.

Parameter perturbations also recalculate terminal F and the MSY target:
the estimated policies are retargeted in this local uncertainty experiment.
Recruitment shocks are shared across scenarios. The process and parameter
streams are independent, with seeds 20261202 and 20261203 respectively.
Exact random sequences can differ across C++ standard-library implementations.

Acceptance requires the largest split-half quantile difference below 5%, the
largest Monte Carlo Gaussian SD error below 5%, and a recruitment multiplier
mean within 0.005 of one. These are numerical checks, not scientific validation
of the assumed recruitment distribution. Intervals are pointwise. Scientific
review, broader starts, control-initialized searches, and a full nonlinear
parameter/process analysis remain future assessment work.

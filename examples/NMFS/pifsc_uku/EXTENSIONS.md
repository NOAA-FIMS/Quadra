# Uku uncertainty and projection workflow

Run `make extended-validation` from this directory after `make fetch`. The
workflow requires C++17, Python 3 and base R. It checks the original SS3
reproduction, fitted-file safeguards, curvature, local alternate starts,
reference points, deterministic projections, local uncertainty and predictive
simulation before retaining a result bundle in `reference/extensions/`.
The preserved baseline is `reference/validation/fitted_parameters.csv`.

## Covariance and numerical checks

The Hessian is formed from fresh Quadra AD gradients at coordinate differences
1e-6 and 5e-7. Four independent worker processes are used for each step.
All 465 independent coordinates are included, with the main recruitment
deviation sum constraint enforced in the original model. No Laplace correction
or coordinate transformation Jacobian is added.

For each step, the Hessian is scaled by the inverse square roots of its fine
diagonal before checking symmetry, step differences, and eigenvalues. Both
symmetric scaled matrices must be positive definite. Relative asymmetry and
step change must be below 1e-4, and parameter SE sensitivity must be below 1%.
The fine symmetric inverse is transformed back to coordinate units. No ridge
or eigenvalue clipping is used. File identities bind the fit, normalized input
and compiled worker; subsequent stages refuse stale curvature.

Two finite-difference Jacobians propagate the full covariance into 133 derived
quantities: terminal SSB, equilibrium quantities, and projected SSB/catch.
Derived SE changes must be below 1%. A separate direct solve checks the
eigen-based covariance and delta propagation to 1e-5 relative SE.
Positive derived quantities receive local 95% log-delta intervals. Independent
native parameter intervals transform coordinate Wald limits back through the
bounded logistic transform. The dependent final recruitment deviation is
represented through the full covariance when propagating derived quantities;
the independent-parameter interval table does not include it as a free entry.

These intervals condition on all source-fixed parameters, including M, growth,
maturity, weight relationships, steepness and sigmaR. The Hessian describes
local penalized-likelihood curvature, not a posterior or a bootstrap distribution.
`weak_directions.csv` lists the largest loadings in the five weakest scaled
Hessian directions; signs are arbitrary.

## Local starts

Seeds 17, 41 and 93 draw independent `N(0, 0.05^2)` perturbations in covariance
Cholesky coordinates. The constant linear transformation is checked by comparing
both objective values and `L' * g` against a direct original-model AD evaluation.
The identical penalized likelihood is optimized with the Quadra objective/AD
adapter and vendored L-BFGS, using 100 history pairs. Acceptance requires a fresh
scaled gradient norm below 1e-7 and objective agreement within 1e-4. All derived
predictions must change by less than 0.01 baseline standard errors.
These are small local perturbations, not a broad global search.

## Reference points and projection dynamics

The SS3 forecast configuration selects the **2018 fishing mixture**, **40%
unfished SSB** target, and **30% SPR** target. Equilibrium yield and mature female
biomass use the fitted length selectivity and fixed biology, exact geometric
plus groups, and the positive Beverton–Holt equilibrium solution. Target roots
use bisection. MSY solves the yield derivative with a fourth-order centered
difference and bisection, then checks neighboring yields.

The annual F statistic reproduces SS3 reporting option 4: the log ratio of
survivors under M versus M+F, weighted by numbers over ages 5–30. It is not
the sum of apical rates or the arithmetic mean of F-at-age. Independent MSY
roots can differ slightly from SS3's finite-iteration outputs; the MSY comparison
tolerance is 2e-5 relative, while other equilibrium comparisons use 6e-6.
The 2024 catch under 2018 F is also compared with the source forecast.

All six scenarios start from end-2023 survivors, age into 2024 and project
through 2033. Fishing rates are constant within each path: zero, half, full
or 1.5 times the fitted terminal-2023 rates; F at MSY with the 2018 mixture;
and unscaled 2018 F. Mean recruitment uses the fitted Beverton–Holt function
with SS3's annual +0.1 SSB adjustment and no future deviations. Equilibrium
reference points omit that adjustment, following SS3. Long-run projection
tests use the adjusted fixed-point solution rather than equating the two
conventions approximately.

Each parameter perturbation re-estimates historical F patterns and MSY targets.
Thus local intervals include retargeting the estimated policy. This differs
from holding the fitted numerical F rates fixed across parameter perturbations.

## Predictive experiments

Twenty thousand paths multiply annual recruitment by
`exp(sigmaR * epsilon - 0.5 * sigmaR^2)`, using fixed sigmaR=0.39 and IID
standard normals. This is mean-preserving conditional on SSB; nonlinear path
means need not equal the deterministic trajectory. All scenarios share the same
recruitment shocks to aid comparisons. Process-only bands condition on the fit.

Approximate combined bands apply the factor
`J_log' * chol(Cov)` to independent standard normals, then multiply the
correlated log parameter effects into the nonlinear process trajectories.
The implementation uses the full rectangular parameter factor, without clipping
eigenvalues of a singular derived covariance. It does not draw parameters
through the nonlinear bounded model, and it omits parameter/process interactions.
Observation error and uncertainty in fixed settings are excluded.

Process and parameter streams have separate engines and normal distributions,
with seeds 20261203 and 20261204. Random sequences can differ between C++
standard-library implementations. Zero-noise paths must reproduce the independent
deterministic engine within 1e-8. Split-half quantile changes and sampled Gaussian
SD errors must each be below 5%; the recruitment multiplier mean must be within
0.005 of one. These are numerical checks of this experiment, not validation
of the assumed future recruitment distribution.

Intervals are pointwise, not simultaneous, and are not reconstructions of the
published catch-based AGEPRO bootstrap projections. Full nonlinear parameter
propagation, wider searches, structural sensitivities and scientific review
remain separate assessment work.

## Outputs and partial reruns

`make curvature` rebuilds the two-step covariance. After that,
`make alternate-starts` repeats the three local searches and `make uncertainty`
rebuilds management quantities, local intervals and predictive quantiles.
`make extended-validation` runs the complete sequence and retains results only
after every acceptance gate passes. Runtime fingerprints are checked before
and after the full calculation; `provenance.json` records implementation,
executable, input and artifact hashes. Original reproduction evidence stays
in `reference/validation/`.

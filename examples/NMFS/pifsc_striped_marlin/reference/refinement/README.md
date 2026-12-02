# Preferred fit and predictive projections

The preferred checked fit has objective **837.143888551978**, an improvement
of **0.08110568** from the original reproduction fit.
Its full 223-coordinate gradient norm is **1.13e-09**;
the information-scaled norm is **4.54e-12**.
The original [SS3 reproduction](../validation/README.md) and
[first alternate-start screen](../extensions/README.md) remain unchanged.
This is the best verified point found here, not a proof of a unique global optimum.

## What changed

Fresh local curvature and a Newton correction resolved the earlier seed-93
line-search precision failure (raw gradient 0.00109 to 4.53e-9).
All **19 nuisance-optimized profile points** passed their 1e-4 scaled-gradient
criterion. The Fleet 3 endpoint profile exposed a lower branch hidden by a
saturated negative logit. Releasing that endpoint with a native step scale of
one and reoptimizing all coordinates found an endpoint logit near **6.6974**.
One final Newton step reduced the raw gradient to the value above.
The likelihood equations, parameter bounds, data weights, and soft-bound
penalty were unchanged. Improved composition and index likelihoods explain
the reduction; the soft-bound penalty increased slightly.

The profiles are conditional optimized local branches, not a connected global
profile or confidence limits. Their objective differences are small, and the
survey top and selectivity tails remain weakly identified. The negative Fleet 3
tail plateau has almost constant data likelihood; its small variation comes
from the existing soft-bound penalty. See [all profile values](profiles.csv)
and [the plotted local branches](selectivity_profiles.png).

## Curvature and local parameter uncertainty

Fresh AD-gradient differences at steps 1e-6 and 5e-7 give a positive-definite
223-by-223 Hessian without eigenvalue clipping or regularization.
Scaled asymmetry: 4.74e-07; scaled step difference:
4.6e-07; minimum scaled eigenvalue:
0.000161143. Maximum parameter SE step change:
0.00108%.
A separate direct solve in R checks the covariance and C++ delta propagation.
All 223 centered objective-derivative checks also pass at a perturbed vector
on the preferred positive-tail branch.

Values below are tonnes with local 95% log-delta intervals:

| Quantity | Estimate (local 95% interval) |
| --- | ---: |
| Terminal 2022 SSB | 1,088.7 (592.5–2,000.4) |
| SSB at MSY | 2,514.8 (2,267.4–2,789.2) |
| Annual catch at MSY | 1,905.4 (1,793.1–2,024.6) |

The MSY reference uses the source-configured 2012–2021 fishing mixture.
These intervals describe local parameter curvature with fixed M, steepness,
sigmaR, maturity, weight relationships, and other source-fixed settings.

## Predictive experiments

20,000 paths use independent annual recruitment multipliers
`exp(0.2 * epsilon - 0.5 * 0.2^2)`, with IID standard-normal epsilon.
The mean-preserving correction applies to recruitment conditional on SSB;
it does not force the nonlinear trajectory mean to equal its deterministic path.
The process-only bands condition on the preferred fitted parameters.

The **approximate combined** bands multiply each process path by a correlated
first-order Gaussian effect on log SSB/catch from the full fitted covariance.
They include nonlinear recruitment process variation and local parameter
uncertainty, but omit parameter/process interactions and observation error.
They are not exact parameter draws, posterior intervals, simultaneous bands,
or a reconstruction of an official SS3 bootstrap forecast.
Historical F patterns and MSY policy targets are recalculated under parameter
perturbations; uncertainty therefore includes that policy retargeting.
Scenario paths share recruitment shocks for comparison.

2032 spawning biomass (tonnes), with pointwise 95% predictive intervals:

| Scenario | Mean-recruitment path | Process only | Approximate parameter + process |
| --- | ---: | ---: | ---: |
| no_fishing | 9,861.5 | 8,441.4–11,499.0 | 8,286.5–11,711.4 |
| half_2022_F | 4,421.4 | 3,668.6–5,300.9 | 2,811.8–6,858.6 |
| 2022_F | 2,373.7 | 1,913.5–2,918.8 | 1,197.5–4,639.4 |
| 1.5x_2022_F | 1,387.0 | 1,090.4–1,746.5 | 564.0–3,378.8 |
| F_MSY_2012_2021_mixture | 2,452.3 | 1,986.4–3,004.5 | 1,947.2–3,054.4 |

See [all years, scenarios and catch results](predictive_projections.csv) and
[the 2022-F chart](predictive_projections.png).
Checks include exact zero-process replay, two Jacobian steps,
split-half quantiles (maximum difference 2.08%),
Gaussian effect SDs (maximum Monte Carlo error 1.07%),
and mean recruitment multiplier (1.000354).

## Reproduce

From the repository root, after fetching the pinned data:

```bash
make -C examples/NMFS/pifsc_striped_marlin test test-refinement
make -C examples/NMFS/pifsc_striped_marlin preferred-assessment
```

The second command needs base R, computes a fresh two-step covariance at the
retained exact checkpoint, independently verifies the gradient, and rebuilds
local and predictive intervals under `build/preferred_assessment/`.
The full discovery sequence and command interfaces are in
[REFINEMENT.md](../../REFINEMENT.md). Exact optimizer coordinates accompany native
parameters to avoid a bounded-logit round-trip perturbing a tightly polished fit.
`provenance.json` binds retained artifacts, numerical inputs and implementation
sources by SHA-256. No official assessment or management status is implied.

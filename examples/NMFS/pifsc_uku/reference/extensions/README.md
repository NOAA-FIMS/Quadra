# Uku uncertainty, robustness and projections

All extension gates passed at the preserved [validated fit](../validation/README.md).
Three covariance-scaled starts converged back to its objective within 1.3e-10.
The underlying likelihood and reference fit are unchanged. These are local
robustness checks, not proof of a unique global optimum.

## Local uncertainty

The full 465-coordinate Hessian is positive definite without regularization or
eigenvalue clipping. Scaled asymmetry is 7.9e-09; two-step
relative difference is 6.32e-09; minimum scaled
eigenvalue is 0.000786971. Maximum parameter SE
step change is 0.000005%.
Derived SE step sensitivity is 0.00232%.
An independent direct solve agrees with the eigen-based covariance and delta
propagation to better than 1e-10 relative SE.

| Quantity | Estimate (local 95% log-delta interval) |
| --- | ---: |
| 2023 female spawning biomass, tonnes | 994.63 (740.24–1,336.46) |
| SSB at MSY, tonnes | 394.40 (348.67–446.13) |
| Annual catch at MSY, tonnes/year | 110.58 (97.84–124.98) |
| Annual F at MSY, SS3 convention | 0.13783 (0.13546–0.14023) |

The source benchmark uses the **2018 fishing mixture**, a **40% biomass target**,
and a **30% SPR target**. F uses SS3 option 4, the log ratio of surviving numbers
with M versus M+F over ages 5–30. Fourteen SS3 reference/forecast comparisons pass,
including the 2024 forecast catch. Independent converged MSY roots differ slightly
from SS3's finite-iteration outputs; the documented MSY tolerance is 2e-5 relative.
Tests also check unfished equilibrium, target roots, a yield maximum, and long-run
projection limits including SS3's annual +0.1 SSB recruitment adjustment.

The weakest scaled direction mixes R0, catchability, initial fishing and deep-sea
handline selectivity. See [weak directions](weak_directions.csv),
[parameter intervals](parameter_uncertainty.csv) and
[all 133 local derived intervals](local_uncertainty.csv).
The intervals condition on fixed M, growth, maturity, steepness, sigmaR,
weight relationships and the other source-fixed settings.

## Projection experiments

Six policies span 2024–2033: zero, half, full and 1.5 times terminal-2023 F,
F at MSY using the 2018 mixture, and unscaled 2018 F. These are experimental
constant-F policies, distinct from the published catch-based AGEPRO forecasts.
Mean-recruitment paths are in [projections.csv](projections.csv).

Twenty thousand nonlinear process paths use annual IID recruitment multipliers
`exp(0.39 * epsilon - 0.5 * 0.39^2)`. The mean-preserving correction applies
conditional on SSB. Recruitment shocks are shared across scenarios.
Process-only bands condition on the fitted parameters.

Approximate combined bands multiply the process paths by correlated first-order
Gaussian effects on log SSB/catch derived from the full covariance. They omit
parameter/process interactions, observation error, and uncertainty in fixed
parameters. They are pointwise local approximations, not posterior intervals,
full nonlinear parameter draws or reproductions of the official bootstrap.
Parameter perturbations recalculate historical F patterns and the MSY policy,
so local uncertainty includes this policy retargeting.

2033 female spawning biomass (tonnes), pointwise 95% predictive intervals:

| Scenario | Mean-recruitment path | Process only | Approximate parameter + process |
| --- | ---: | ---: | ---: |
| no_fishing | 1,237.9 | 1,100.9–1,408.8 | 967.2–1,587.9 |
| half_2023_F | 1,044.1 | 919.7–1,198.9 | 759.1–1,437.7 |
| 2023_F | 884.8 | 771.9–1,025.4 | 585.3–1,337.3 |
| 1.5x_2023_F | 753.3 | 650.5–882.2 | 451.0–1,256.3 |
| F_MSY_2018_mixture | 514.1 | 431.4–618.0 | 395.7–668.9 |
| 2018_F | 864.0 | 752.6–1,003.1 | 590.4–1,268.4 |

See the [projection chart](predictive_projections.png) and
[all predictive quantiles](predictive_projections.csv).
Zero-process paths exactly replay the deterministic engine. Maximum split-half
quantile difference is 1.89%; sampled
Gaussian-effect SD error is 0.83%; mean
recruitment multiplier is 1.000201.

## Reproduce

After fetching the public inputs, run from the repository root:

```bash
make -C examples/NMFS/pifsc_uku extended-validation
```

This requires Python 3, C++17 and base R. All numerical results are rebuilt
under `build/extensions/` before a new checked result bundle is retained here.
Hashes bind the fitted vector, normalized data, executables, implementation
and retained artifacts. See [EXTENSIONS.md](../../EXTENSIONS.md) for details.

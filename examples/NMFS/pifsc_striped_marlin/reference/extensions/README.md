# Local uncertainty and alternate-start results

The two-step full covariance, reference points, and deterministic projections
passed their checks. Alternate-start convergence and reference agreement are
reported separately below. These intervals are centered on the preserved
SS3 reproduction fit, not an alternate solution. The intervals
describe local parameter uncertainty; future process and observation errors
are excluded. They are not predictive intervals or management advice.

Terminal-2022 spawning biomass: **1,087.5 tonnes**, local 95%
log-delta interval **592.5–1,996.3 tonnes**.

## Reference points

The fishing mixture is the source-configured 2012–2021 average.

| Reference | SSB (tonnes) | SSB local 95% interval | Annual catch (tonnes) | Catch local 95% interval | Annual F |
| --- | ---: | --- | ---: | --- | ---: |
| unfished | 11,373.0 | 10,406.5–12,429.2 | 0.0 | 0.0–0.0 | 0.0000 |
| Btgt30 | 3,411.9 | 3,122.0–3,728.8 | 1,854.9 | 1,741.9–1,975.2 | 0.5507 |
| SPR30 | 2,881.2 | 2,636.3–3,148.7 | 1,896.0 | 1,782.6–2,016.7 | 0.6493 |
| MSY | 2,514.7 | 2,267.3–2,789.2 | 1,905.6 | 1,793.2–2,025.0 | 0.7316 |

## Deterministic projection endpoints: 2032

Future recruitment follows the fitted mean Beverton–Holt relationship,
with zero future deviations. Seasonal fleet-specific F stays constant within
each trajectory. Parameter perturbations re-estimate the historical F patterns
and re-target F at MSY; intervals therefore follow those scenario definitions.

| Scenario | SSB (tonnes) | SSB local 95% interval | Catch (tonnes) | Catch local 95% interval |
| --- | ---: | --- | ---: | --- |
| no_fishing | 9,860.3 | 9,097.9–10,686.7 | 0.0 | 0.0–0.0 |
| half_2022_F | 4,417.6 | 2,946.1–6,624.1 | 1,636.4 | 1,293.3–2,070.7 |
| 2022_F | 2,370.9 | 1,245.6–4,512.9 | 1,898.7 | 1,799.4–2,003.5 |
| 1.5x_2022_F | 1,385.1 | 585.9–3,274.3 | 1,791.7 | 1,468.9–2,185.4 |
| F_MSY_2012_2021_mixture | 2,452.1 | 2,243.5–2,680.0 | 1,870.7 | 1,772.6–1,974.2 |

[Deterministic trajectory chart](projections.png)

## Alternate starts

Covariance-scaled local perturbations preserve the original likelihood and
bounds. These checks do not replace control-initialization or broad start exploration.

| Seed | Starting objective | Final objective | Scaled gradient norm | Converged | Agrees within 1e-4 |
| --- | ---: | ---: | ---: | --- | --- |
| 17 | 837.48693298 | 837.22491224 | 4.24e-06 | yes | yes |
| 41 | 839.86836649 | 837.22152717 | 5.5e-06 | yes | no |
| 93 | 837.57870793 | 837.21778573 | 0.000106 | no | no |

All starts converged: **False**. All agreed with the reference: **False**.
Largest derived change across attempted solutions: **0.00931 reference standard errors**.
The main fit is preserved. `best_alternate_parameters.csv` retains the best
stationary alternate when available; `alternate_derived_sensitivity.csv` shows
each prediction change. Lower nonconverged attempts are not treated as optima.

## Numerical checks and interpretation

- Scaled Hessian minimum eigenvalue: 0.000158746.
- Two-step scaled Hessian difference: 3.45e-07.
- Largest relative parameter-SE change across steps: 1.12e-05.
- Full covariance inversion uses no ridge, eigenvalue clipping, or dropped parameter.
- Several selectivity-tail parameters have very broad local intervals; inspect
  `parameter_uncertainty.csv` and `weak_directions.csv` before interpreting precision.
- The independent MSY derivative root differs slightly from SS3's finite Newton
  search; the 14 source comparisons and tolerances are in `management_comparison.json`.
- The saved automatic 2023 SSB and catch forecast is reproduced. The ten-year
  scenarios are explicitly configured model experiments.

Reproduce with `make extended-validation` from the example directory.
Optional plots and independent R inversion checks use `make projection-plot`
and `make check-uncertainty-R`. See [EXTENSIONS.md](../../EXTENSIONS.md) for methods.
`provenance.json` binds inputs, source, numeric artifacts, and retained summaries.

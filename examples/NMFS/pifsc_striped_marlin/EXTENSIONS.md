# Local robustness, uncertainty, and projection workflow

Run from the example directory:

```bash
make extended-validation
```

This runs the original model checks and fit, two-step local curvature,
three covariance-scaled starts, equilibrium and projection checks, and local
parameter uncertainty for derived quantities. Alternate-start convergence and
agreement are separate gates. All three attempted solutions are retained;
if that robustness gate fails, the final command returns nonzero after saving
the uncertainty, projections, and diagnostic report. It writes scratch results under
`build/` and retains accepted summaries under `reference/extensions/`.
This is substantially slower than the initial fit: curvature alone requires
892 fresh first-order AD evaluations for 223 coordinates and two central steps.
No additional Python packages are required. Plotting is optional and uses base R:

```bash
make projection-plot
```

## Reference points

The source `forecast.ss` requests 30% SPR and 30% unfished biomass targets and
averages the fishing mixture over **2012–2021**. Biology and selection have no
historical time variation in this model. Reference calculations therefore use
that mixture, rather than silently substituting terminal-2022 fishing rates.

The equilibrium model computes seasonal survivorship and Baranov catch per
recruit, including the plus group. It solves positive Beverton–Holt equilibrium
recruitment analytically. Target roots use bisection. MSY uses a converged
fourth-order yield-derivative root. The latter differs slightly from SS3's
finite Newton search: checks allow 1e-5 relative differences for MSY outputs,
compared with 6e-6 for other printed reference/forecast comparisons. The saved
`management_comparison.json` reports the predictions and explicit tolerances.

The +0.1 current-SSB stabilizer in historical `Spawn_Recr` is retained in forward
projections. SS3's separate equilibrium recruitment equation omits it; the
reference calculator follows that distinction. Tests check zero-F yield,
virgin equilibrium, both target roots, the MSY local yield maximum, and the
long-horizon convergence of unfished and F-at-MSY projections (allowing for
that small historical stabilizer).

## Projection scenarios

`projections.csv` contains annual spawning biomass, recruitment, beginning-year
biomass, dead catch, and integrated apical F for 2023–2032. It starts from the
end of the independently fitted 2022 seasonal population, advances survivors,
and ages the plus group before applying January recruitment.

Five scenarios hold seasonal fleet-specific F constant throughout the future:

- No fishing.
- Half the terminal-2022 F pattern.
- The terminal-2022 F pattern.
- 1.5 times the terminal-2022 F pattern.
- F at MSY using the source's 2012–2021 reference mixture.

Future recruitment is deterministic arithmetic-mean Beverton–Holt recruitment,
with zero future deviations and no future bias correction. These are explicitly
configured model experiments. They are not a reproduction of an unspecified
published ten-year assessment forecast. The first year at terminal-2022 F is
checked against SS3's saved automatic one-year forecast for SSB and dead catch.
January SSB precedes future fishing, so its first projected value is common to
all five scenarios; catches respond immediately, SSB responds from 2024.

## Local curvature and intervals

Curvature uses central differences of **exact first-order Quadra AD gradients**
at steps 1e-6 and 5e-7 in the original bounded-logit coordinates. It is not
represented as an exact AD Hessian. The scale is deliberately smaller than in
the swordfish example because some estimated double-normal descending limbs
are extremely narrow.

Validation rescales the Hessian by its diagonal for numerical analysis, checks
symmetry and step agreement, and requires positive eigenvalues at both steps.
Accepted marginal standard errors must agree within 1% across steps. Inversion
uses the full joint Hessian, including all correlations and the source's actual
soft-bound penalty. No ridge, eigenvalue clipping, dropped parameter, or
pseudoinverse is used to make invalid curvature appear invertible. A failed
curvature gate stops interval production and records diagnostics instead.
`weak_directions.csv` identifies large loadings in the smallest scaled-curvature
eigenvectors.

`parameter_uncertainty.csv` reports optimizer-coordinate SEs, native delta-method
SEs, and bounded transforms of coordinate Wald intervals for the 223 independent
parameters. Very broad intervals on near-flat selectivity parameters should
be interpreted as weak local information, not evidence of biological precision.
The dependent final main recruitment deviation and analytically profiled q are
not separate rows in that independent-coordinate table. Near-saturated tail
logits can have essentially zero local biological gradient even when their
parameter intervals are broad. Local delta propagation cannot capture large
nonlinear changes far from the fitted point; those need profiles or a separate
sampling/structural-sensitivity analysis.

The management Jacobian is recomputed at two steps over the complete fitted
model. Each parameter perturbation also recomputes the estimated historical F
patterns and the MSY target. Thus the F-at-MSY scenario is re-targeted for each
perturbed model; its interval is not the sensitivity of a single fixed central
F-MSY action to an unknown true parameter vector. Within each trajectory the
selected seasonal rates are held constant. `management_uncertainty.csv` propagates the full covariance to reference
points, terminal SSB, and all 50 projected annual SSB/catch pairs. Derived SEs
must also agree within 1% across steps. Positive quantities use log-delta
95% intervals; structurally zero no-fishing catches remain zero. These intervals
represent **local parameter uncertainty only**. They exclude future recruitment
process noise, observation noise, and structural/model-selection uncertainty.
They are not predictive intervals or a bootstrap reproduction. They are also
conditional on the source's fixed parameters, including natural mortality,
steepness, sigmaR, and fixed weight/maturity relationships; no uncertainty is
invented for those controls.

## Alternate starts and provenance

Three fixed seeds (17, 41, 93) perturb the fitted bounded-logit coordinates by
0.05 times a standard-normal vector mapped through the full covariance Cholesky
factor. This is a constant linear coordinate change; it preserves the original
likelihood, parameter bounds, and recruitment sum constraint. The optimization
uses the Quadra AD objective with the vendored L-BFGS backend, 100 history
vectors, and a maximum of 1,200 iterations per seed. The three independent
processes run concurrently. Each checks a fresh scaled-gradient norm below
1e-5; agreement with the original objective within 1e-4 is reported separately.
The table also retains the original coordinate-gradient norm. A lower solution
is saved, not discarded as a comparison failure. Derived predictions from each
attempt are compared with the reference fit in units of its local standard error. These are local
robustness checks, not a claim of global optimization or a control-initialized
fit. The main accepted fit is never overwritten by these experiments. Accordingly,
the reported covariance and intervals remain centered on that preserved
reference fit, even when an alternate point has a lower objective. A new
preferred fit needs its own freshly validated curvature and interval workflow.

Curvature provenance binds the normalized inputs, complete fitted native
vector, fit summary, model headers, AD/optimizer implementation, and diagnostics
executable. Downstream scripts reject changed inputs instead of silently using
stale covariance. The retained record includes SHA-256 hashes of code, numeric
Hessian/covariance/Jacobian artifacts, and the exported summaries. Scratch
matrices remain under `build/`; `make extended-validation` regenerates them.

An optional independent numerical check uses base R to invert the diagonally
scaled Hessian and reproduce all derived standard errors (`make check-uncertainty-R`).
Its retained result is bound to the exact covariance, Hessian, and Jacobian files.

## Subsequent refinement

The first screen's lower points were subsequently polished and profiled.
The [refinement workflow](REFINEMENT.md) found a preferred fit with objective
837.143888552 and raw gradient norm 1.13e-9. Its fresh covariance, local
intervals, and recruitment process projections are reported separately in
[reference/refinement](reference/refinement/README.md). The historical strict
start-screen failure above remains an accurate record of that earlier run.

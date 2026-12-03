# Uku validation results

The joint Quadra fit converged with objective **359.196157504808** and
coordinate gradient norm **6.95686e-05** after 59
objective/gradient evaluations. All **12,733** SS3 comparisons,
**465** centered derivative checks, eight intake tests and eight
malformed-native-input checks passed in the recorded local run.

The SS3 3.30.19.01 replay has objective 359.196157522743. Evaluating the same
checkpoint in Quadra gives 359.196157505893 (difference 1.69e-8). The replay
itself issued a gradient warning (maximum component 0.00495839); it was run
without a Hessian. Its parameters serve as an independently reproduced starting
checkpoint, not proof of SS3 convergence. Quadra's final fit has its own fresh
gradient acceptance check. These gradients use different parameterizations and
norms and should not be compared directly.

The model has 466 active SS3 entries and 465 independent Quadra coordinates
after enforcing the main recruitment-deviation sum constraint. Recruitment
deviations are optimized jointly; this is a penalized likelihood fit without
Laplace marginalization. The likelihood, input weights, and fixed biology are
preserved. No reference prediction is used as an observation or population state.

Terminal 2023 female spawning biomass is **994.63 tonnes**, consistent with
the published rounded value of 995 tonnes. The public report's detailed model
settings and the selected public inputs remain the scientific specification.

The [historical fit chart](historical_fit.png) shows point estimates. The [extension results](../extensions/README.md) separately document covariance,
local alternate starts, reference points and experimental predictive projections.
The published AGEPRO bootstrap projections have not been ported.
This example is not a new official assessment or management recommendation.

The [model description](../../MODEL.md) documents equations and conventions.
`provenance.json` binds these results, the normalized runtime input, retained
SS3 benchmark and implementation sources by SHA-256.

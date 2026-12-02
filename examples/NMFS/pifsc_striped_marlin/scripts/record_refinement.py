#!/usr/bin/env python3
"""Retain checked refinement evidence without replacing the original SS3 reproduction."""
import csv
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
from intake import ROOT


def rows(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def main():
    work = ROOT / 'build/refinement'
    dest = ROOT / 'reference/refinement'
    dest.mkdir(parents=True, exist_ok=True)
    checks = {'fit': work/'preferred_fit/verified_summary.json',
              'curvature': work/'preferred_fit/curvature_summary.json',
              'predictive': work/'uncertainty/uncertainty_summary.json',
              'independent': work/'uncertainty/independent_R_check.json'}
    values = {k: json.loads(v.read_text()) for k,v in checks.items()}
    if not all(v.get('accepted',v.get('passed',False)) for v in values.values()):
        raise ValueError('refinement acceptance gate failed')
    if not json.loads((ROOT/'build/preferred_gradient_check.json').read_text())['passed']:
        raise ValueError('preferred-branch derivative check failed')
    identity=json.loads((work/'preferred_fit/identity.json').read_text())
    for key,path in [('fit_sha256',work/'preferred_fit/parameters.csv'),
                     ('coordinates_sha256',work/'preferred_fit/coordinates.csv'),
                     ('model_input_sha256',ROOT/'build/model_input.txt')]:
        if hashlib.sha256(path.read_bytes()).hexdigest()!=identity[key]:
            raise ValueError(f'curvature identity mismatch: {path}')
    profiles = []
    for name in ['profiles','profiles_positive']:
        profile = rows(work/name/'profiles.csv')
        if not all(p['accepted']=='1' for p in profile):
            raise ValueError('unconverged nuisance profile')
        profiles.extend(profile)
        shutil.copy2(work/name/'profile_identity.json',dest/f'{name}_identity.json')
        # Full fitted checkpoints allow each reported conditional point to be inspected.
        target=dest/name;target.mkdir(exist_ok=True)
        for pattern in ['*_parameters.csv','*_coordinates.csv','*_profile.csv']:
            for p in (work/name).glob(pattern):shutil.copy2(p,target/p.name)
    with (dest/'profiles.csv').open('w') as f:
        writer=csv.DictWriter(f,fieldnames=list(profiles[0]));writer.writeheader();writer.writerows(profiles)
    mapping = {
        'preferred_fit/parameters.csv':'preferred/parameters.csv',
        'preferred_fit/coordinates.csv':'preferred/coordinates.csv',
        'preferred_fit/verified_likelihood.csv':'preferred/likelihood.csv',
        'preferred_fit/verified_management.csv':'preferred/management.csv',
        'preferred_fit/verified_summary.json':'preferred/fit_summary.json',
        'preferred_fit/curvature_summary.json':'curvature_summary.json',
        'preferred_fit/covariance.csv':'preferred/covariance.csv',
        'preferred_fit/identity.json':'curvature_identity.json',
        'preferred_polished_trace.csv':'polish_trace.csv',
        'released_endpoint_release_summary.json':'released_endpoint_summary.json',
        'uncertainty/local_uncertainty.csv':'local_uncertainty.csv',
        'uncertainty/predictive_projections.csv':'predictive_projections.csv',
        'uncertainty/uncertainty_summary.json':'uncertainty_summary.json',
        'uncertainty/independent_R_check.json':'independent_R_check.json',
    }
    for source,target in mapping.items():
        path=dest/target;path.parent.mkdir(parents=True,exist_ok=True);shutil.copy2(work/source,path)
    for name in ['preferred_gradient_check.csv','preferred_gradient_check.json']:
        shutil.copy2(ROOT/'build'/name,dest/name)
    for seed in [17,41,93]:
        for suffix in ['summary.json','trace.csv','parameters.csv','coordinates.csv']:
            shutil.copy2(work/f'polished{seed}_{suffix}',dest/f'polished{seed}_{suffix}')
    estimates={r['quantity']:r for r in rows(dest/'local_uncertainty.csv')}
    fit,curv,mc=values['fit'],values['curvature'],values['predictive']
    def interval(key):
        r=estimates[key]
        return f"{float(r['estimate']):,.1f} ({float(r['lower95_log_delta']):,.1f}–{float(r['upper95_log_delta']):,.1f})"
    projection=[]
    for r in rows(dest/'predictive_projections.csv'):
        if r['year']=='2032' and r['quantity']=='ssb':
            projection.append(f"| {r['scenario']} | {float(r['deterministic']):,.1f} | {float(r['process_q025']):,.1f}–{float(r['process_q975']):,.1f} | {float(r['approx_combined_q025']):,.1f}–{float(r['approx_combined_q975']):,.1f} |")
    text=f'''# Preferred fit and predictive projections

The preferred checked fit has objective **{fit['objective']:.12f}**, an improvement
of **{837.2249942273168-fit['objective']:.8f}** from the original reproduction fit.
Its full 223-coordinate gradient norm is **{fit['raw_gradient_norm']:.3g}**;
the information-scaled norm is **{fit['information_gradient_norm']:.3g}**.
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
Scaled asymmetry: {curv['scaled_asymmetry']:.3g}; scaled step difference:
{curv['scaled_step_difference']:.3g}; minimum scaled eigenvalue:
{curv['scaled_minimum_eigenvalue']:.6g}. Maximum parameter SE step change:
{100*curv['maximum_se_step_change']:.5f}%.
A separate direct solve in R checks the covariance and C++ delta propagation.
All 223 centered objective-derivative checks also pass at a perturbed vector
on the preferred positive-tail branch.

Values below are tonnes with local 95% log-delta intervals:

| Quantity | Estimate (local 95% interval) |
| --- | ---: |
| Terminal 2022 SSB | {interval('SSB_2022')} |
| SSB at MSY | {interval('MSY_ssb')} |
| Annual catch at MSY | {interval('MSY_yield')} |

The MSY reference uses the source-configured 2012–2021 fishing mixture.
These intervals describe local parameter curvature with fixed M, steepness,
sigmaR, maturity, weight relationships, and other source-fixed settings.

## Predictive experiments

{mc['draws']:,} paths use independent annual recruitment multipliers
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
{chr(10).join(projection)}

See [all years, scenarios and catch results](predictive_projections.csv) and
[the 2022-F chart](predictive_projections.png).
Checks include exact zero-process replay, two Jacobian steps,
split-half quantiles (maximum difference {100*mc['maximum_split_quantile_change']:.2f}%),
Gaussian effect SDs (maximum Monte Carlo error {100*mc['maximum_parameter_sd_monte_carlo_error']:.2f}%),
and mean recruitment multiplier ({mc['mean_recruitment_multiplier']:.6f}).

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
'''
    (dest/'README.md').write_text(text)
    subprocess.run(['Rscript','scripts/plot_refinement.R',str(dest)],cwd=ROOT,check=True)
    digest=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
    code=[p for folder in ['src','include','scripts','tests'] for p in (ROOT/folder).rglob('*') if p.is_file() and '__pycache__' not in str(p)] + [ROOT/'Makefile']
    provenance={'source_manifest_sha256':digest(ROOT/'reference/source_manifest.json'),
                'model_input_sha256':digest(ROOT/'build/model_input.txt'),
                'implementation':{str(p.relative_to(ROOT)):digest(p) for p in sorted(code)},
                'artifacts':{str(p.relative_to(dest)):digest(p) for p in sorted(dest.rglob('*')) if p.is_file() and p.name!='provenance.json'},
                'numerical_inputs':{str(p.relative_to(ROOT)):digest(p) for p in [work/'preferred_fit/hessian_coarse.csv',work/'preferred_fit/hessian_fine.csv',work/'uncertainty/jacobian_coarse.csv',work/'uncertainty/jacobian_fine.csv']}}
    (dest/'provenance.json').write_text(json.dumps(provenance,indent=2)+'\n')
    print(f'Retained preferred-fit evidence: {dest}')


if __name__=='__main__':main()

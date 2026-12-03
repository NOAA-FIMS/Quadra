#!/usr/bin/env python3
import csv
import json
import shutil
import subprocess
from intake import ROOT, require
from run_extensions import digest, verify_curvature


def rows(path):
    with path.open() as f:return list(csv.DictReader(f))


def main():
    work=ROOT/'build/extensions';out=ROOT/'reference/extensions';out.mkdir(parents=True,exist_ok=True);verify_curvature()
    identity=json.loads((work/'run_identity_all.json').read_text())
    require(all(digest(ROOT/p)==h for p,h in identity.items()),'stale extension run')
    for name,key in [('curvature/curvature_summary.json','accepted'),('uncertainty_summary.json','accepted'),('predictive_summary.json','accepted'),('management_comparison.json','passed')]:require(json.loads((work/name).read_text())[key],f'failed gate: {name}')
    starts=rows(work/'alternate_starts.csv');require(len(starts)==3 and all(r['accepted']=='1' and r['agrees_with_reference']=='1' for r in starts),'local robustness failed')
    for name in ['alternate_starts.csv','alternate_derived_sensitivity.csv','local_uncertainty.csv','parameter_uncertainty.csv','weak_directions.csv','uncertainty_summary.json','management_comparison.json','predictive_projections.csv','predictive_summary.json','run_identity_all.json']:
        shutil.copy2(work/name,out/name)
    for name in ['reference_points.csv','projections.csv','quantities.csv']:shutil.copy2(work/'management'/name,out/name)
    for name in ['covariance.csv','curvature_summary.json','identity.json','coordinates_fine.csv']:shutil.copy2(work/'curvature'/name,out/name)
    (out/'starts').mkdir(exist_ok=True)
    for p in (work/'starts').glob('*.csv'):shutil.copy2(p,out/'starts'/p.name)
    local={r['quantity']:r for r in rows(out/'local_uncertainty.csv')}
    def interval(key):
        r=local[key];digits=5 if key.endswith('annual_f') else 2
        return f"{float(r['estimate']):,.{digits}f} ({float(r['lower95_log_delta']):,.{digits}f}–{float(r['upper95_log_delta']):,.{digits}f})"
    curv=json.loads((out/'curvature_summary.json').read_text());mc=json.loads((out/'predictive_summary.json').read_text());unc=json.loads((out/'uncertainty_summary.json').read_text())
    predictions=[r for r in rows(out/'predictive_projections.csv') if r['year']=='2033' and r['quantity']=='ssb']
    lines=[f"| {r['scenario']} | {float(r['deterministic']):,.1f} | {float(r['process_q025']):,.1f}–{float(r['process_q975']):,.1f} | {float(r['approx_combined_q025']):,.1f}–{float(r['approx_combined_q975']):,.1f} |" for r in predictions]
    text=f'''# Uku uncertainty, robustness and projections

All extension gates passed at the preserved [validated fit](../validation/README.md).
Three covariance-scaled starts converged back to its objective within 1.3e-10.
The underlying likelihood and reference fit are unchanged. These are local
robustness checks, not proof of a unique global optimum.

## Local uncertainty

The full 465-coordinate Hessian is positive definite without regularization or
eigenvalue clipping. Scaled asymmetry is {curv['scaled_asymmetry']:.3g}; two-step
relative difference is {curv['scaled_step_difference']:.3g}; minimum scaled
eigenvalue is {curv['scaled_minimum_eigenvalue']:.6g}. Maximum parameter SE
step change is {100*curv['maximum_se_step_change']:.6f}%.
Derived SE step sensitivity is {100*unc['maximum_derived_se_step_change']:.5f}%.
An independent direct solve agrees with the eigen-based covariance and delta
propagation to better than 1e-10 relative SE.

| Quantity | Estimate (local 95% log-delta interval) |
| --- | ---: |
| 2023 female spawning biomass, tonnes | {interval('SSB_2023')} |
| SSB at MSY, tonnes | {interval('MSY_ssb')} |
| Annual catch at MSY, tonnes/year | {interval('MSY_yield')} |
| Annual F at MSY, SS3 convention | {interval('MSY_annual_f')} |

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
{chr(10).join(lines)}

See the [projection chart](predictive_projections.png) and
[all predictive quantiles](predictive_projections.csv).
Zero-process paths exactly replay the deterministic engine. Maximum split-half
quantile difference is {100*mc['maximum_split_quantile_change']:.2f}%; sampled
Gaussian-effect SD error is {100*mc['maximum_parameter_sd_error']:.2f}%; mean
recruitment multiplier is {mc['mean_recruitment_multiplier']:.6f}.

## Reproduce

After fetching the public inputs, run from the repository root:

```bash
make -C examples/NMFS/pifsc_uku extended-validation
```

This requires Python 3, C++17 and base R. All numerical results are rebuilt
under `build/extensions/` before a new checked result bundle is retained here.
Hashes bind the fitted vector, normalized data, executables, implementation
and retained artifacts. See [EXTENSIONS.md](../../EXTENSIONS.md) for details.
'''
    (out/'README.md').write_text(text)
    subprocess.run(['Rscript','scripts/plot_extensions.R'],cwd=ROOT,check=True)
    code=[p for folder in ['src','include','scripts','tests'] for p in (ROOT/folder).rglob('*') if p.is_file() and '__pycache__' not in str(p)]+[ROOT/'Makefile']
    manifest={'source_manifest_sha256':digest(ROOT/'reference/source_manifest.json'),'fit_sha256':digest(ROOT/'reference/validation/fitted_parameters.csv'),
              'ss3_report_sha256':json.loads((ROOT/'reference/ss3/provenance.json').read_text())['source_outputs']['Report.sso'],
              'implementation':{str(p.relative_to(ROOT)):digest(p) for p in sorted(code)},
              'artifacts':{str(p.relative_to(out)):digest(p) for p in sorted(out.rglob('*')) if p.is_file() and p.name!='provenance.json'},
              'runtime_identity':identity,'numerical_inputs':{str(p.relative_to(ROOT)):digest(p) for p in [work/'curvature/hessian_coarse.csv',work/'curvature/hessian_fine.csv',work/'management/jacobian_coarse.csv',work/'management/jacobian_fine.csv']}}
    (out/'provenance.json').write_text(json.dumps(manifest,indent=2)+'\n');print(f'Retained accepted extension results: {out}')


if __name__=='__main__':main()

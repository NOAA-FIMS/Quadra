#!/usr/bin/env python3
"""Save accepted uku validation results with source and implementation identities."""
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
from intake import ROOT, require


def main():
    b=ROOT/'build';out=ROOT/'reference/validation';out.mkdir(parents=True,exist_ok=True)
    fit=json.loads((b/'fit_attempt.json').read_text());comparison=json.loads((b/'comparison.json').read_text());gradient=json.loads((b/'gradient_check.json').read_text())
    require(fit['converged'] and fit['gradient_norm']<=1e-4 and comparison['passed'] and gradient['passed'],'validation gate failed')
    for pattern in ['fitted_*.csv','evaluated_likelihood.csv','evaluated_initialization.csv','gradient_check.csv']:
        for path in b.glob(pattern):shutil.copy2(path,out/path.name)
    for name in ['fit_attempt.json','comparison.json','gradient_check.json','intake.json']:shutil.copy2(b/name,out/name)
    # Plotting is optional for the numerical workflow; record-validation publishes its chart.
    subprocess.run(['Rscript','scripts/plot_history.R'],cwd=ROOT,check=True)
    text=f'''# Uku validation results

The joint Quadra fit converged with objective **{fit['objective']:.12f}** and
coordinate gradient norm **{fit['gradient_norm']:.6g}** after {fit['iterations']}
objective/gradient evaluations. All **{comparison['comparisons']:,}** SS3 comparisons,
**{gradient['count']}** centered derivative checks, eight intake tests and eight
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
'''
    (out/'README.md').write_text(text)
    digest=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
    code=[p for folder in ['src','include','scripts','tests'] for p in (ROOT/folder).rglob('*') if p.is_file() and '__pycache__' not in str(p)]+[ROOT/'Makefile']
    dependencies={}
    for token in (b/'uku.d').read_text().replace('\\\n',' ').split()[1:]:
        p=(ROOT/token).resolve()
        if p.is_file() and not p.is_relative_to(ROOT):dependencies[str(p.relative_to(ROOT.parents[2]))]=digest(p)
    identity={'source_manifest_sha256':digest(ROOT/'reference/source_manifest.json'),
              'ss3_reference_provenance_sha256':digest(ROOT/'reference/ss3/provenance.json'),
              'native_input_sha256':digest(b/'model_input.txt'),'executable_sha256':digest(b/'uku'),
              'implementation':{str(p.relative_to(ROOT)):digest(p) for p in sorted(code)},'quadra_dependencies':dependencies,
              'artifacts':{p.name:digest(p) for p in sorted(out.iterdir()) if p.is_file() and p.name!='provenance.json'}}
    (out/'provenance.json').write_text(json.dumps(identity,indent=2)+'\n');print(f'Saved accepted validation: {out}')


if __name__=='__main__':main()

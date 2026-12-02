#!/usr/bin/env python3
"""Retain a reviewable record after `make test fit` has succeeded."""
import csv
import hashlib
import json
import shutil
import subprocess
from pathlib import Path
from intake import ROOT


def main():
    build = ROOT / 'build'
    fit = json.loads((build / 'fit_attempt.json').read_text())
    comparison = json.loads((build / 'comparison.json').read_text())
    gradients = list(csv.DictReader((build / 'gradient_check.csv').open()))
    if not fit['converged'] or fit['gradient_norm'] > 1e-4 or not comparison['passed']:
        raise ValueError('fit or comparison acceptance gate failed')
    if len(gradients) != 223 or any(float(r['error']) > float(r['tolerance']) for r in gradients):
        raise ValueError('gradient acceptance gate failed')
    destination = ROOT / 'reference/validation'
    destination.mkdir(exist_ok=True)
    for name in ('fit_attempt.json', 'comparison.json', 'fitted_annual.csv',
                 'fitted_likelihood.csv', 'gradient_check.csv'):
        shutil.copyfile(build / name, destination / name)
    specs = {r['name']: r for r in csv.DictReader((build / 'parameter_mapping.csv').open())}
    with (destination / 'estimated_parameters.csv').open('w') as f:
        writer = csv.writer(f)
        writer.writerow(['parameter', 'value', 'source_start', 'role'])
        for row in csv.DictReader((build / 'fitted_parameters.csv').open()):
            spec = specs[row['parameter']]
            if int(spec['phase']) > 0 or row['parameter'].startswith('LnQ_base_'):
                role = 'optimized'
                if row['parameter'] == 'Main_RecrDev_2021': role = 'dependent_sum_constraint'
                if row['parameter'].startswith('LnQ_base_'): role = 'profiled'
                writer.writerow([row['parameter'], row['value'], spec['saved_par_value'], role])
    manifest = json.loads((ROOT / 'reference/source_manifest.json').read_text())
    code_files = sorted([*ROOT.glob('include/marlin/*.hpp'), *ROOT.glob('src/*.cpp'),
                         *ROOT.glob('scripts/*.py'), *ROOT.glob('tests/*.cpp'), ROOT / 'Makefile'])
    provenance = {
        'source_commit': manifest['commit'], 'source_model': manifest['model'],
        'ss3_algorithm_source_commit': '3a2526570d65fea511abb813c00cabfd53f7e345',
        'quadra_repository_head': subprocess.check_output(['git', 'rev-parse', 'HEAD'], cwd=ROOT, text=True).strip(),
        'commands': ['make test', 'make fit'],
        'fit_start': 'explicitly mapped saved SS3 parameters; joint penalized likelihood',
        'gradient_check': {'coordinates': len(gradients), 'perturbation': '0.002*sin(i+1) in bounded-logit coordinates',
                           'centered_step': 1e-6, 'max_tolerance_fraction': max(float(r['error']) / float(r['tolerance']) for r in gradients)},
        'code_sha256': {str(p.relative_to(ROOT)): hashlib.sha256(p.read_bytes()).hexdigest() for p in code_files},
        'model_input_sha256': hashlib.sha256((build / 'model_input.txt').read_bytes()).hexdigest(),
        'source_manifest_sha256': hashlib.sha256((ROOT / 'reference/source_manifest.json').read_bytes()).hexdigest(),
    }
    (destination / 'provenance.json').write_text(json.dumps(provenance, indent=2) + '\n')
    print(f'Recorded accepted validation in {destination}')


if __name__ == '__main__': main()

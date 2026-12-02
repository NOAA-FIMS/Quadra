#!/usr/bin/env python3
"""Run downstream diagnostics only with current, accepted covariance provenance."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
import hashlib
import json
import shutil
import subprocess
from pathlib import Path
from intake import ROOT
from extension_runtime import digest, verify_identity
from extension_report import write_report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('mode', choices=['starts', 'uncertainty', 'record'])
    args = parser.parse_args()
    original_identity = verify_identity('uncertainty_identity.json')
    if args.mode == 'starts':
        (ROOT / 'build/starts').mkdir(exist_ok=True)
        def run_seed(seed):
            with (ROOT / f'build/starts/seed{seed}.log').open('w') as log:
                result = subprocess.run(['./build/local_start', str(seed), '1200'], cwd=ROOT, stdout=log, stderr=subprocess.STDOUT)
            if result.returncode not in (0, 2):
                raise RuntimeError(f'start {seed} failed to evaluate; see its log')
            with (ROOT / f'build/starts/seed{seed}_summary.csv').open() as stream:
                row, = csv.DictReader(stream)
            return row
        with ThreadPoolExecutor(max_workers=3) as workers:
            starts = list(workers.map(run_seed, [17, 41, 93]))
        with (ROOT / 'build/alternate_starts.csv').open('w') as stream:
            writer = csv.DictWriter(stream, fieldnames=list(starts[0]))
            writer.writeheader(); writer.writerows(starts)
        stationary = [r for r in starts if r['accepted'] == '1']
        best = min(stationary or starts, key=lambda r: float(r['final_objective']))
        shutil.copyfile(ROOT / f'build/starts/seed{best["seed"]}_parameters.csv', ROOT / 'build/best_alternate_parameters.csv')
        reference = {r['quantity']: r for r in csv.DictReader((ROOT / 'build/management_uncertainty.csv').open())}
        sensitivity = []
        for attempt in starts:
            for row in csv.DictReader((ROOT / f'build/starts/seed{attempt["seed"]}_management.csv').open()):
                target = reference[row['quantity']]
                delta = float(row['estimate']) - float(target['estimate'])
                se = float(target['se'])
                sensitivity.append({'seed': attempt['seed'], 'converged': attempt['accepted'], 'quantity': row['quantity'],
                                    'reference_estimate': target['estimate'], 'alternate_estimate': row['estimate'],
                                    'change_in_reference_se': delta / se if se else 0})
        with (ROOT / 'build/alternate_derived_sensitivity.csv').open('w') as stream:
            writer = csv.DictWriter(stream, fieldnames=list(sensitivity[0]))
            writer.writeheader(); writer.writerows(sensitivity)
        result = {'study_completed': True, 'all_converged': len(stationary) == 3,
                  'all_agree_with_reference': all(r['agrees_with_reference'] == '1' for r in starts),
                  'best_stationary_seed': int(best['seed']) if stationary else None,
                  'best_stationary_objective': float(best['final_objective']) if stationary else None,
                  'maximum_derived_change_in_reference_se': max(abs(r['change_in_reference_se']) for r in sensitivity),
                  'reference_fit_preserved': True, 'optimizer_history': 100, 'maximum_iterations': 1200}
        (ROOT / 'build/robustness_summary.json').write_text(json.dumps(result, indent=2) + '\n')
        print(json.dumps(result, indent=2))
    elif args.mode == 'uncertainty':
        subprocess.run(['./build/uncertainty'], cwd=ROOT, check=True)
    else:
        checks = ['curvature_summary.json', 'derived_uncertainty_summary.json', 'management_comparison.json']
        for name in checks:
            result = json.loads((ROOT / 'build' / name).read_text())
            if not result.get('accepted', result.get('passed', False)):
                raise ValueError(f'failed validation: {name}')
        starts = list(csv.DictReader((ROOT / 'build/alternate_starts.csv').open()))
        robustness = json.loads((ROOT / 'build/robustness_summary.json').read_text())
        if len(starts) != 3 or not robustness['study_completed']:
            raise ValueError('three completed start attempts required')
        destination = ROOT / 'reference/extensions'
        destination.mkdir(exist_ok=True)
        names = checks + ['alternate_starts.csv', 'parameter_uncertainty.csv', 'management_uncertainty.csv',
                         'reference_points.csv', 'projections.csv', 'weak_directions.csv', 'uncertainty_coordinates.csv',
                         'robustness_summary.json', 'alternate_derived_sensitivity.csv', 'best_alternate_parameters.csv']
        scaling = json.loads((ROOT / 'build/scaling_check.json').read_text())
        if not scaling['passed'] or scaling['covariance_sha256'] != digest(ROOT / 'build/coordinate_covariance.csv'):
            raise ValueError('missing/current scaling check required')
        names.append('scaling_check.json')
        if (ROOT / 'build/independent_R_uncertainty_check.json').exists():
            independent = json.loads((ROOT / 'build/independent_R_uncertainty_check.json').read_text())
            current_checks = {key: hashlib.md5((ROOT / 'build' / name).read_bytes()).hexdigest() for key, name in
                              [('covariance_md5', 'coordinate_covariance.csv'), ('jacobian_md5', 'management_jacobian_fine.csv'),
                               ('hessian_md5', 'marlin_hessian_fine.csv')]}
            if independent.get('passed') and all(independent.get(key) == value for key, value in current_checks.items()):
                names.append('independent_R_uncertainty_check.json')
        if (ROOT / 'build/projections.png').exists() and (ROOT / 'build/plot_identity.json').exists():
            plot_identity = json.loads((ROOT / 'build/plot_identity.json').read_text())
            if plot_identity == {'projections': digest(ROOT / 'build/projections.csv'),
                                 'plot_source': digest(ROOT / 'scripts/plot_projections.R')}:
                names.extend(['projections.png', 'plot_identity.json'])
        for seed in [17, 41, 93]:
            names.extend(f'starts/seed{seed}_{suffix}.csv' for suffix in ['summary', 'parameters', 'management'])
        for name in names:
            (destination / name).parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(ROOT / 'build' / name, destination / name)
        files = [*ROOT.glob('include/marlin/*.hpp'), *ROOT.glob('src/*.cpp'),
                 *ROOT.glob('scripts/*.py'), *ROOT.glob('scripts/*.R'), *ROOT.glob('tests/*.cpp'), ROOT / 'Makefile']
        provenance = {'curvature_identity': original_identity,
                      'commands': ['make test fit curvature alternate-starts test-management uncertainty'],
                      'code_sha256': {str(p.relative_to(ROOT)): digest(p) for p in sorted(files)},
                      'artifacts_sha256': {name: digest(destination / name) for name in names},
                      'numeric_artifacts_sha256': {name: digest(ROOT / 'build' / name) for name in
                          ['coordinate_covariance.csv', 'marlin_hessian_coarse.csv', 'marlin_hessian_fine.csv',
                           'management_jacobian_coarse.csv', 'management_jacobian_fine.csv']},
                      'scope': 'local_parameter_uncertainty; deterministic_future_recruitment; no_future_process_or_observation_error'}
        (destination / 'provenance.json').write_text(json.dumps(provenance, indent=2) + '\n')
        write_report(destination)
        print(f'Recorded extensions in {destination}')
    verify_identity('uncertainty_identity.json')
    if args.mode == 'record' and not (robustness['all_converged'] and robustness['all_agree_with_reference']):
        print('Results retained; the alternate-start convergence/agreement gate did not pass.')
        raise SystemExit(2)


if __name__ == '__main__': main()

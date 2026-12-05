"""Archive only a successfully checked evaluator and stationary fit set."""
import csv
import hashlib
import json
import shutil
import subprocess
from pathlib import Path

root = Path(__file__).resolve().parents[1]

def rows(path):
    with (root / path).open() as stream:
        return list(csv.DictReader(stream))

comparison = rows('build/stan_comparison.csv')
fits = rows('build/fit/stan_comparison.csv')
if len(comparison) != 3 or len(fits) != 5:
    raise SystemExit('Incomplete validation results')
for row in comparison:
    if not (float(row['objective_error']) < 1e-7
            and float(row['max_gradient_error']) < 1e-7):
        raise SystemExit('Evaluator validation failed')
for row in fits:
    if not (row['accepted'] == '1' and float(row['gradient_norm']) <= 1e-6
            and float(row['stan_gradient_norm']) <= 1e-6
            and abs(float(row['objective'])-float(row['stan_objective'])) < 1e-7):
        raise SystemExit('Fit validation failed')
ref = rows('build/fit/stan_bfgs_summary.csv')[0]
if not (float(ref['min_hessian_eigenvalue']) > 0
        and float(ref['gradient_norm']) < 1e-4
        and abs(float(ref['objective'])-float(fits[0]['objective'])) < 1e-7):
    raise SystemExit('Independent optimization failed')

files = ['stan_comparison.csv', 'index_columns.csv']
files += [f'stan_gradient_check_{i}.csv' for i in range(1, 4)]
files += ['fit/' + name for name in (
    'starts.csv', 'stan_comparison.csv', 'stan_bfgs_parameters.csv',
    'stan_bfgs_summary.csv', 'hessian_eigenvalues.csv')]
files += [f'fit/parameters_{i}.csv' for i in range(5)]
out = root / 'reference/validation'
for name in files:
    target = out / name
    target.parent.mkdir(parents=True, exist_ok=True)
    shutil.copyfile(root / 'build' / name, target)
source = ['include/model.hpp', 'src/mako.cpp', 'src/fit.cpp',
          'scripts/prepare.R', 'scripts/check_stan.R', 'scripts/check_fit.R',
          'scripts/record_validation.py', 'build/model_input.txt',
          'reference/source_manifest.json']
manifest = {
    'scope': 'Three evaluator vectors; five stationary unconstrained posterior modes; '
             'independent Stan BFGS and local curvature. No posterior-sampling validation.',
    'source_sha256': {p: hashlib.sha256((root / p).read_bytes()).hexdigest() for p in source},
    'artifact_sha256': {p: hashlib.sha256((out / p).read_bytes()).hexdigest() for p in files},
    'R': subprocess.check_output(['Rscript', '-e',
        'cat(R.version.string,"; rstan ",as.character(packageVersion("rstan")))'], text=True)
}
(out / 'validation_manifest.json').write_text(json.dumps(manifest, indent=2) + '\n')
print('Archived evaluator and five validated fit checkpoints')

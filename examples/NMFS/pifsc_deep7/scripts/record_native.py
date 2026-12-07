"""Archive accepted native likelihood, derivative and mode-fit evidence."""
import csv
import hashlib
import json
import math
import shutil
from pathlib import Path

root = Path(__file__).resolve().parents[1]
sha = lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
def read(name):
    with (root/name).open() as stream:
        return list(csv.DictReader(stream))
points = read('build/native_validation/comparison.csv')
fits = read('build/fit/starts.csv')
oracle_fits = read('build/fit_validation/comparison.csv')
if not (len(points)==4 and len(fits)==5 and len(oracle_fits)==5
        and all(math.isfinite(float(r['max_JAGS_residual'])) and float(r['max_JAGS_residual'])<1e-7
                and int(r['gradient_coordinates'])==159 for r in points+oracle_fits)
        and all(r['accepted']=='1' and float(r['gradient_norm'])<=1e-5 for r in fits)
        and max(float(r['objective']) for r in fits)-min(float(r['objective']) for r in fits)<1e-7):
    raise SystemExit('Native likelihood or fit validation failed')
for label in list(map(str,range(4)))+[f'fit_{i}' for i in range(5)]:
    p = read(f'build/point_{label}.csv')
    if not (len(p)==159 and all(math.isfinite(float(r['gradient'])) and math.isfinite(float(r['numerical']))
            and abs(float(r['gradient'])-float(r['numerical']))<=3e-4*(1+abs(float(r['numerical']))) for r in p)):
        raise SystemExit(f'Derivative check failed: {label}')
baseline = json.loads((root/'reference/baseline/manifest.json').read_text())
if sha(root/'build/JABBA.jags')!=baseline['model_sha256']:
    raise SystemExit('Generated model differs from the accepted original-backend reference')
out = root/'reference/native';out.mkdir(parents=True,exist_ok=True)
files = ['native_validation/comparison.csv',
         'fit_validation/comparison.csv','fit/starts.csv','model_input.txt','coordinate_map.csv']
files += [f'point_{i}.csv' for i in range(4)]+[f'point_fit_{i}.csv' for i in range(5)]
for name in files:
    dest = out/name;dest.parent.mkdir(parents=True,exist_ok=True)
    shutil.copyfile(root/'build'/name,dest)
old = root/'build/fit_lbfgs_attempt/starts.csv'
if old.exists():
    dest=out/'attempts/lbfgs_only.csv';dest.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(old,dest)
sources = ['include/model.hpp','src/deep7.cpp','src/fit.cpp','scripts/prepare.R',
           'scripts/prepare_reference.R','scripts/check_native.R','scripts/record_native.py',
           'reference/source_manifest.json','reference/baseline/manifest.json']
manifest = {'scope':'Native 159-coordinate unconstrained density and five-start joint mode fitting. '
                     'Missing observations and posterior-predictive nodes are marginalized. '
                     'No native posterior-sampling validation yet.',
 'gates':{'max_JAGS_density_residual':1e-7,'gradient_FD_tolerance':'3e-4*(1+abs(numerical))',
          'max_fit_gradient_norm':1e-5,'max_fit_objective_spread':1e-7},
 'gradient_checks':1431,
 'source_sha256':{p:sha(root/p) for p in sources},
 'generated_JAGS_model_sha256':sha(root/'build/JABBA.jags'),
 'diagnostic_JAGS_model_sha256':sha(root/'build/native_validation/point_model.jags'),
 'artifact_sha256':{str(p.relative_to(out)):sha(p) for p in out.rglob('*') if p.is_file() and p.name!='manifest.json'}}
(out/'manifest.json').write_text(json.dumps(manifest,indent=2)+'\n')
print('Archived native density checks, 1431 derivatives and five converged fits')

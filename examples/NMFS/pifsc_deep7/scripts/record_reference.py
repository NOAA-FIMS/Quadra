"""Record exact intake and, only on passing gates, original-backend reference evidence."""
import argparse
import csv
import hashlib
import json
import shutil
from pathlib import Path

root = Path(__file__).resolve().parents[1]
parser = argparse.ArgumentParser()
parser.add_argument('--intake-only', action='store_true')
args = parser.parse_args()
sha = lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
intake = root/'reference/intake'
intake.mkdir(parents=True,exist_ok=True)
for name in ['processed_inputs.csv','priors.csv','intake_summary.csv']:
    shutil.copyfile(root/'build'/name,intake/name)
source_files = ['reference/source_manifest.json','scripts/intake.py','scripts/prepare.R']
metadata = {'stage':'Original public base-case input reproduction; native implementation validated separately.',
            'source_sha256':{p:sha(root/p) for p in source_files},
            'generated_model_sha256':sha(root/'build/JABBA.jags'),
            'jbinput_sha256':sha(root/'build/jbinput.rds'),
            'artifact_sha256':{p.name:sha(p) for p in intake.glob('*.csv')}}
(intake/'manifest.json').write_text(json.dumps(metadata,indent=2)+'\n')
if args.intake_only:
    print('Recorded public base-case intake')
    raise SystemExit(0)
work = root/'build/jags_reference'
with (work/'health.csv').open() as stream:
    rows = list(csv.DictReader(stream))
if not (len(rows)==1 and rows[0]['passed']=='TRUE'
        and float(rows[0]['max_rhat'])<1.01
        and float(rows[0]['min_bulk_ess'])>500
        and float(rows[0]['min_tail_ess'])>500):
    raise SystemExit('Original-backend fit failed health checks; not archiving as an accepted reference')
with (work/'summary_inputs.csv').open() as stream:
    for item in csv.DictReader(stream):
        path = root/item['path']
        if hashlib.md5(path.read_bytes()).hexdigest()!=item['md5']:
            raise SystemExit(f'Stale reference diagnostics: {item["path"]}')
output = root/'reference/baseline'
output.mkdir(parents=True,exist_ok=True)
files = ['summary.csv','health.csv','settings.csv','run.cmd','trace.png','init1.R','init2.R','init3.R','summary_inputs.csv']
for name in files:
    shutil.copyfile(work/name,output/name)
for directory in ['jags_pilot','jags_original_schedule']:
    old = root/'build'/directory
    if not old.exists():continue
    dest = output/'attempts'/directory
    dest.mkdir(parents=True,exist_ok=True)
    for name in ['health.csv','summary.csv','settings.csv','run.cmd']:
        shutil.copyfile(old/name,dest/name)
runtime = root/'build/runtime_manifest.json'
if runtime.exists():
    metadata = json.loads(runtime.read_text())
    metadata['configure'] = metadata['configure'].replace(str(root),'<example>')
    metadata['path_note'] = 'Project-root paths normalized to <example> for portability.'
    (output/'runtime_manifest.json').write_text(json.dumps(metadata,indent=2)+'\n')
inputs = ['reference/source_manifest.json','scripts/prepare.R','scripts/prepare_reference.R',
          'scripts/summarize_reference.R','scripts/record_reference.py','scripts/build_runtime.py']
raw = ['codaindex.txt','codachain1.txt','codachain2.txt','codachain3.txt','draws.rds','data.R']
manifest = {'scope':'Original generated JABBA/JAGS model only. Native evaluator and fit checks are recorded separately.',
 'model_sha256':sha(root/'build/JABBA.jags'),
 'source_sha256':{p:sha(root/p) for p in inputs},
 'raw_artifacts_sha256':{p:sha(work/p) for p in raw},
 'artifact_sha256':{str(p.relative_to(output)):sha(p) for p in output.rglob('*') if p.is_file() and p.name!='manifest.json'}}
(output/'manifest.json').write_text(json.dumps(manifest,indent=2)+'\n')
print('Archived converged original-backend Deep 7 reference')

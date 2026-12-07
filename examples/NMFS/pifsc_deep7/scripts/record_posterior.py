"""Archive accepted Deep 7 NUTS/JAGS posterior comparisons and target replays."""
import csv
import hashlib
import json
import math
import shutil
import subprocess
from pathlib import Path

root = Path(__file__).resolve().parents[1]
subprocess.run(['python3',str(root/'scripts/check_posterior_inputs.py')],check=True)
work = root/'build'
out = root/'reference/posterior'
def rows(path):
    with (work/path).open() as stream:
        return list(csv.DictReader(stream))
for stage in ['posterior_comparison','posterior_replay']:
    snapshot=json.loads((work/stage/'input_manifest.json').read_text())
    for section in ['input_sha256','output_sha256']:
        for name,digest in snapshot[section].items():
            if hashlib.sha256((root/name).read_bytes()).hexdigest()!=digest:
                raise SystemExit(f'Stale posterior {stage} evidence: {name}')
health = rows('posterior_comparison/health.csv')
comparison = rows('posterior_comparison/comparison.csv')
validation = rows('posterior_comparison/validation.csv')
replays = rows('posterior_replay/comparison.csv')
settings = rows('posterior/settings.csv')[0]
if not (len(health)==2 and len(comparison)==313 and len(replays)==25
        and all(r['passed']=='TRUE' for r in health+comparison+validation)
        and all(math.isfinite(float(r['max_JAGS_residual'])) and float(r['max_JAGS_residual'])<1e-7 for r in replays)):
    raise SystemExit('Posterior comparison or density replay incomplete/failed')
for r in health:
    if not (float(r['max_rhat'])<1.01 and float(r['min_bulk_ess'])>500 and float(r['min_tail_ess'])>500):
        raise SystemExit('Posterior chain health failed')
quadra = next(r for r in health if r['engine']=='Quadra')
if not (float(quadra['min_bfmi'])>.3 and all(float(quadra[k])==0 for k in
        ['divergences','depth_hits','mass_update_failures'])):
    raise SystemExit('NUTS health failed')
for group in range(5):
    for chain in range(5):
        path = f'posterior/probes/group_{group}/build/point_fit_{chain}.csv'
        point = rows(path)
        if not (len(point)==159 and all(math.isfinite(float(r['gradient'])) and
                math.isfinite(float(r['numerical'])) and
                abs(float(r['gradient'])-float(r['numerical']))<=3e-4*(1+abs(float(r['numerical']))) for r in point)):
            raise SystemExit('Posterior derivative replay failed')
files = {}
for name in ['quadra_summary.csv','comparison.csv','health.csv','validation.csv',
             'parameter_intervals.png','native_traces.png','relative_trajectories.png']:
    files['posterior_comparison/'+name] = name
for name in ['parameter_diagnostics.csv','chain_diagnostics.csv','nuts_summary.csv',
             'settings.csv','initial_states.csv']:
    files['posterior/'+name] = 'quadra/'+name
files['posterior_replay/comparison.csv'] = 'target_replay.csv'
files['posterior_comparison/input_manifest.json'] = 'verification/comparison_inputs.json'
files['posterior_replay/input_manifest.json'] = 'verification/replay_inputs.json'
for group in range(5):
    for chain in range(5):
        files[f'posterior/probes/group_{group}/build/point_fit_{chain}.csv'] = f'probes/group_{group}_chain_{chain+1}.csv'
# Keep exploratory failures separate from accepted results.
for directory,names in {
 'posterior_pilot':['nuts_summary.csv','chain_diagnostics.csv','settings.csv'],
 'posterior_pilot_comparison':['health.csv','validation.csv']}.items():
    for name in names:
        if (work/directory/name).exists():files[directory+'/'+name]='attempts/'+directory+'/'+name
for source,destination in files.items():
    target=out/destination;target.parent.mkdir(parents=True,exist_ok=True)
    shutil.copyfile(work/source,target)
shutil.copyfile(root/'reference/baseline/summary.csv',out/'JAGS_summary.csv')
sha = lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
sources = ['src/sample.cpp','include/model.hpp','scripts/check_posterior_inputs.py',
           'scripts/compare_posterior.R','scripts/replay_posterior.R','scripts/record_posterior.py',
           'scripts/posterior_snapshot.py',
           'scripts/check_native.R','scripts/prepare_reference.R',
           'reference/baseline/manifest.json','reference/native/manifest.json']
repo=root.parents[2]
framework=['core/sampling/nuts.hpp','core/sampling/multi_chain.hpp','core/sampling/workflow.hpp',
           'core/sampling/serialization.hpp','core/had_quadra.hpp','core/autodiff/model_gradient.hpp']
manifest = {
 'scope':'Native posterior validation for the representative public 2024 Deep 7 base case. '
         'No sensitivity ensemble, posterior-predictive validation or projection validation.',
 'native_settings':settings,'JAGS_reference':'reference/baseline/manifest.json',
 'comparison':'313 means within five combined MCSE and relative SD differences below 15%; '
              'quantile differences reported. Numerical checks do not prove equality of all posterior features.',
 'gates':{'max_rhat':1.01,'min_bulk_ess':500,'min_tail_ess':500,'min_bfmi':.3,
          'max_divergences':0,'max_depth_hits':0,'max_mass_update_failures':0,
          'max_JAGS_density_residual':1e-7},
 'posterior_density_probes':25,'posterior_gradient_checks':3975,
 'source_sha256':{p:sha(root/p) for p in sources},
 'framework_sha256':{p:sha(repo/p) for p in framework},
 'artifact_sha256':{str(p.relative_to(out)):sha(p) for p in out.rglob('*') if p.is_file() and p.name!='manifest.json'},
 'raw_draws_sha256':sha(work/'posterior/draws.csv'),
 'raw_policy':'Full native draws and generated JAGS probe models remain ignored under build.',
 'R':subprocess.check_output(['Rscript','-e',
     'cat(R.version.string,"; posterior ",as.character(packageVersion("posterior")))'],text=True)
}
(out/'manifest.json').write_text(json.dumps(manifest,indent=2)+'\n')
print('Archived accepted native posterior, 313 JAGS comparisons and 25 density/gradient replays')

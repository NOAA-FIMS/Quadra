"""Archive accepted posterior diagnostics and provenance, excluding large raw draws."""
import csv
import hashlib
import json
import shutil
import subprocess
from pathlib import Path

root = Path(__file__).resolve().parents[1]
build = root / 'build'
out = root / 'reference/posterior'

def rows(path):
    with path.open() as stream:
        return list(csv.DictReader(stream))

health = rows(build / 'posterior_comparison/health.csv')
comparison = rows(build / 'posterior_comparison/comparison.csv')
validation = rows(build / 'posterior_comparison/validation.csv')
replay = rows(build / 'posterior_comparison/target_replay.csv')
if not (len(health) == 2 and len(comparison) == 127 and len(replay) == 25
        and all(x['passed'] == 'TRUE' for x in health + comparison + validation)
        and max(float(x['error']) for x in replay) < 1e-8):
    raise SystemExit('Posterior validation incomplete or failed')

artifacts = []
def copy(source, destination):
    target = out / destination
    target.parent.mkdir(parents=True, exist_ok=True)
    shutil.copyfile(build / source, target)
    artifacts.append(destination)

for name in ['quadra_summary.csv', 'stan_summary.csv', 'health.csv', 'comparison.csv',
             'validation.csv', 'target_replay.csv', 'predictive_summary.csv',
             'posterior_predictive.png', 'parameter_posteriors.png']:
    copy('posterior_comparison/' + name, name)
for name in ['parameter_diagnostics.csv', 'chain_diagnostics.csv', 'nuts_summary.csv',
             'settings.csv', 'initial_states.csv']:
    copy('posterior/' + name, 'quadra/' + name)
copy('stan_posterior/settings.csv', 'stan/settings.csv')
# Retain diagnostics from exploratory failures when present, without treating them
# as accepted runs or requiring historical attempts on a clean reproduction.
for directory, names in {
    'posterior_pilot': ['settings.csv', 'nuts_summary.csv', 'chain_diagnostics.csv'],
    'posterior_comparison_099': ['health.csv'],
    'stan_posterior_099': ['settings.csv'],
}.items():
    for name in names:
        if (build / directory / name).exists():
            copy(directory + '/' + name, 'attempts/' + directory + '/' + name)

sources = ['src/sample.cpp', 'include/model.hpp', 'scripts/sample_stan.R',
           'scripts/compare_posterior.R', 'scripts/record_posterior.py',
           'reference/source_manifest.json', 'build/model_input.txt',
           'build/fit/parameters_0.csv']
repo = root.parents[2]
framework = ['core/sampling/nuts.hpp', 'core/sampling/multi_chain.hpp',
             'core/sampling/workflow.hpp', 'core/sampling/serialization.hpp',
             'core/had_quadra.hpp']
sha = lambda p: hashlib.sha256(p.read_bytes()).hexdigest()
manifest = {
    'scope': 'Representative 2024 scenario only: five chains per engine, 2000 warmup '
             'and 2000 retained draws per chain; conditional posterior-predictive checks. '
             'Not the full assessment ensemble or a forecast.',
    'initialization': {'quadra_seed': 321, 'stan_seed': 97531,
                       'unconstrained_jitter_sd': .3,
                       'center': 'build/fit/parameters_0.csv'},
    'gates': {'max_rhat': 1.01, 'min_bulk_ess': 500, 'min_tail_ess': 500,
              'min_bfmi': .3, 'max_divergences': 0, 'max_depth_hits': 0,
              'max_mean_difference_combined_mcse': 5, 'max_relative_sd_difference': .15},
    'source_sha256': {p: sha(root / p) for p in sources},
    'framework_sha256': {p: sha(repo / p) for p in framework},
    'artifact_sha256': {p: sha(out / p) for p in artifacts},
    'raw_artifacts_sha256': {p: sha(build / p) for p in
                             ['posterior/draws.csv', 'stan_posterior/fit.rds']},
    'raw_artifacts_policy': 'Raw draws and fitted Stan object remain ignored under build; '
                            'regenerate with make posterior-check.',
    'R': subprocess.check_output(['Rscript', '-e',
        'cat(R.version.string,"; rstan ",as.character(packageVersion("rstan")), '
        '"; posterior ",as.character(packageVersion("posterior")))'], text=True)
}
(out / 'manifest.json').write_text(json.dumps(manifest, indent=2) + '\n')
print('Archived accepted five-chain posterior comparison and predictive figures')

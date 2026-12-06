"""Archive validated numerical uncertainty in probabilities and nested projections."""
import csv
import hashlib
import json
import math
import shutil
import subprocess
from pathlib import Path

root = Path(__file__).resolve().parents[1]
work = root/'build/projection_uncertainty'
out = root/'reference/projection_uncertainty'
def read(name):
    with (work/name).open() as stream:
        return list(csv.DictReader(stream))

validation = read('validation.csv')
probabilities = read('probabilities.csv')
comparisons = read('probability_comparison.csv')
components = read('variance_components.csv')
if not (len(validation)==1 and validation[0]['passed']=='TRUE'
        and int(validation[0]['kernel_forecasts'])==400000
        and float(validation[0]['max_kernel_error'])<1e-10
        and float(validation[0]['max_anova_error'])<1e-10
        and len(probabilities)==80 and len(comparisons)==40 and len(components)==40
        and all(r['passed']=='TRUE' for r in comparisons)):
    raise SystemExit('Projection uncertainty validation failed or incomplete')
for r in probabilities:
    if not (0 <= float(r['probability']) <= 1 and math.isfinite(float(r['mcse']))
            and float(r['mcse'])>=0 and float(r['rhat'])<1.01 and float(r['mean_ess'])>500):
        raise SystemExit('Invalid or unconverged probability estimate')
    if r['kind']=='nested_future' and float(r['mcse'])>=.01:
        raise SystemExit('Nested probability MCSE exceeds 0.01')
for r in components:
    fractions = [float(r[k]) for k in ['posterior_state_fraction','terminal_catch_fraction','future_process_fraction']]
    if not (all(math.isfinite(x) and x>=0 for x in fractions) and abs(sum(fractions)-1)<1e-10):
        raise SystemExit('Variance components fail closure')

# A within-engine check of the original single trajectory per posterior draw
# against the independently simulated nested futures, with conservative combined MCSE.
lookup = {(r['engine'],r['catch_scalar'],r['year'],r['kind']):r for r in probabilities}
within = []
for r in probabilities:
    if r['kind']!='single_future':
        continue
    other = lookup[(r['engine'],r['catch_scalar'],r['year'],'nested_future')]
    difference = abs(float(r['probability'])-float(other['probability']))
    error = math.hypot(float(r['mcse']),float(other['mcse']))
    z = difference/error if error else (0 if difference==0 else math.inf)
    if not z<5:
        raise SystemExit('Single-future and nested-future probabilities disagree')
    within.append({'engine':r['engine'],'catch_scalar':r['catch_scalar'],'year':r['year'],
                   'difference_combined_mcse':z,'passed':True})
with (work/'single_nested_comparison.csv').open('w') as stream:
    writer = csv.DictWriter(stream, fieldnames=list(within[0]), lineterminator="\n")
    writer.writeheader();writer.writerows(within)
files = ['validation.csv','kernel_replay.csv','probabilities.csv','variance_components.csv',
         'fixed_future_summary.csv','probability_comparison.csv','single_nested_comparison.csv',
         'uncertainty_components.png','risk_probabilities.png']
out.mkdir(parents=True,exist_ok=True)
for name in files:
    shutil.copyfile(work/name,out/name)
sha = lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
sources = ['scripts/projection_uncertainty.R','scripts/check_extensions.py',
           'scripts/record_projection_uncertainty.py','scripts/check_sources.py',
           'reference/extensions/manifest.json','build/model_input.txt']
manifest = {
    'scope':'Assessment-vintage source-convention forecasts for the representative scenario only.',
    'nested_design':{'posterior_draws_per_engine':10000,'terminal_catch_replicates':16,
                     'process_replicates_per_terminal_catch':16,'seed':20261206},
    'variance_method':'Nested law of total variance; finite inner-replication noise subtracted '
                      'from between-terminal-catch and between-posterior estimates. '
                      'Exact pooled-sample ANOVA identity checked separately.',
    'probability_error':'Chain-aware mean MCSE; 1.96-MCSE numerical error bars, clipped to [0,1]. '
                        'Not credible intervals for stock status. Discrete event means use '
                        'mean ESS and Rhat; quantile tail ESS is not meaningful for binary draws.',
    'gates':{'max_rhat':1.01,'min_mean_ess':500,'max_nested_probability_mcse':.01,
             'max_probability_difference_combined_mcse':5,'max_kernel_relative_error':1e-10,
             'max_anova_relative_error':1e-10},
    'source_sha256':{p:sha(root/p) for p in sources},
    'artifact_sha256':{p:sha(out/p) for p in files},
    'R':subprocess.check_output(['Rscript','-e',
        'cat(R.version.string,"; posterior ",as.character(packageVersion("posterior")))'],text=True)
}
(out/'manifest.json').write_text(json.dumps(manifest,indent=2)+'\n')
print('Archived probability precision and nested projection uncertainty checks')

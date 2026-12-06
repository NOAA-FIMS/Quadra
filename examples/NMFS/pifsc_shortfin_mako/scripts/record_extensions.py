"""Archive checked source-convention reference quantities and projection summaries."""
import csv
import hashlib
import json
import shutil
from pathlib import Path

root = Path(__file__).resolve().parents[1]
work = root / 'build/extensions'
out = root / 'reference/extensions'
def rows(name):
    with (work / name).open() as stream:
        return list(csv.DictReader(stream))

validation = rows('validation.csv')
refs = rows('reference_comparison.csv')
projections = rows('projection_comparison.csv')
if not (len(validation) == 1 and validation[0]['passed'] == 'TRUE'
        and int(validation[0]['forecast_cases']) == 640
        and float(validation[0]['reference_max_relative_error']) < 1e-10
        and float(validation[0]['forecast_max_relative_error']) < 1e-10
        and validation[0]['stress_rejected'] == 'TRUE'
        and int(validation[0]['source_stress_invalid_states']) > 0
        and len(refs) == 9 and len(projections) == 40
        and all(x['passed'] == 'TRUE' for x in refs + projections)):
    raise SystemExit('Extensions failed or checks are incomplete')
files = ['quadra_reference_summary.csv', 'stan_reference_summary.csv',
         'reference_comparison.csv', 'projection_comparison.csv',
         'forecast_source_replay.csv', 'reference_source_replay.csv',
         'oracle_innovations.csv', 'oracle_coordinates.csv', 'oracle_source_draws.csv',
         'projection_summary.csv', 'validation.csv', 'stress_rejection.txt', 'projections.png']
out.mkdir(parents=True, exist_ok=True)
for name in files:
    shutil.copyfile(work / name, out / name)
sha = lambda p: hashlib.sha256(p.read_bytes()).hexdigest()
sources = ['src/extensions.cpp', 'include/source_quantities.hpp', 'include/model.hpp',
           'scripts/run_extensions.R', 'scripts/record_extensions.py',
           'scripts/check_sources.py', 'reference/extensions_source_manifest.json',
           'reference/posterior/manifest.json', 'build/model_input.txt']
manifest = {
    'scope': 'Source-convention reference quantities and 2023-2027 assessment-vintage '
             'catch-policy projections for one posterior scenario; not current stock advice.',
    'projection_seed': 20261205,
    'process_model': 'Independent normal innovations with mean-one lognormal multipliers; '
                     'shared across catch policies and paired across engines.',
    'terminal_bridge': '2022 catch drawn lognormally around unused observed terminal catch; '
                       'used to propagate fitted 2022 population into 2023 for every policy.',
    'source_replay': '32 Stan posterior draws; four policy multipliers and rejection of a 1000x stress case; '
                     'source helper RNG is intercepted to inject identical native innovations.',
    'source_sha256': {p: sha(root / p) for p in sources},
    'artifact_sha256': {p: sha(out / p) for p in files},
    'raw_artifact_sha256': {f'{engine}/{name}': sha(work / engine / name)
                           for engine in ['quadra', 'stan']
                           for name in ['reference_draws.csv', 'projection_draws.csv', 'innovations.csv']}
}
(out / 'manifest.json').write_text(json.dumps(manifest, indent=2) + '\n')
print('Archived reference points, forecast replays and posterior/process projection summaries')

"""Tie posterior-analysis outputs to their exact inputs to reject stale evidence."""
import argparse
import hashlib
import json
from pathlib import Path
root=Path(__file__).resolve().parents[1]
parser=argparse.ArgumentParser()
parser.add_argument('stage',choices=['comparison','replay'])
parser.add_argument('input');parser.add_argument('output')
args=parser.parse_args()
input_path=(root/args.input).resolve();output=(root/args.output).resolve()
files=[input_path/'draws.csv',input_path/'settings.csv',
       root/'reference/baseline/manifest.json',root/'reference/native/manifest.json',
       root/'scripts/posterior_snapshot.py',root/'src/sample.cpp',root/'include/model.hpp']
if args.stage=='comparison':
    files += [input_path/name for name in ['chain_diagnostics.csv','parameter_diagnostics.csv','nuts_summary.csv','initial_states.csv']]
    files += [root/'reference/baseline/summary.csv',root/'scripts/compare_posterior.R']
else:
    files += list((input_path/'probes').glob('group_*/build/point_fit_*.csv'))
    files += list((input_path/'probes').glob('group_*/build/objective_fit_*.txt'))
    files += [root/p for p in ['build/jbinput.rds','build/JABBA.jags','scripts/replay_posterior.R',
                              'scripts/check_native.R','scripts/prepare_reference.R']]
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
relative=lambda p:str(p.relative_to(root))
manifest={'stage':args.stage,'input_sha256':{relative(p):sha(p) for p in files},
          'output_sha256':{relative(p):sha(p) for p in output.iterdir() if p.suffix in ['.csv','.png']}}
(output/'input_manifest.json').write_text(json.dumps(manifest,indent=2)+'\n')

#!/usr/bin/env python3
"""Rebuild checked local uncertainty, alternate starts and predictive experiments."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
import hashlib
import json
from pathlib import Path
import subprocess
import sys
from intake import ROOT, require


def digest(p):return hashlib.sha256(p.read_bytes()).hexdigest()


def verify_curvature():
    identity=json.loads((ROOT/'build/extensions/curvature/identity.json').read_text())
    for key,p in [('fit_sha256',ROOT/'reference/validation/fitted_parameters.csv'),('model_input_sha256',ROOT/'build/model_input.txt'),('worker_sha256',ROOT/'build/curvature_worker')]:
        require(identity[key]==digest(p),f'stale curvature: {p}')
    require(json.loads((ROOT/'build/extensions/curvature/curvature_summary.json').read_text())['accepted'],'unaccepted curvature')


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('mode',choices=['all','starts','uncertainty']);a=p.parse_args()
    work=ROOT/'build/extensions';work.mkdir(parents=True,exist_ok=True)
    def run(*args):subprocess.run([str(x) for x in args],cwd=ROOT,check=True)
    executables={'all':['curvature_worker','management','local_start','predictive'],'starts':['curvature_worker','local_start'],'uncertainty':['curvature_worker','management','predictive']}[a.mode]
    inputs=[ROOT/'reference/validation/fitted_parameters.csv',ROOT/'build/model_input.txt']+[ROOT/'build'/n for n in executables]
    before={str(p.relative_to(ROOT)):digest(p) for p in inputs}
    if a.mode=='all':
        run(sys.executable,'scripts/run_curvature.py','--fit',ROOT/'reference/validation/fitted_parameters.csv','--output',work/'curvature')
        run('Rscript','scripts/analyze_curvature.R',work/'curvature')
    verify_curvature()
    if a.mode in ['all','starts']:
        directory=work/'starts';directory.mkdir(exist_ok=True)
        def start(seed):
            with (directory/f'seed{seed}.log').open('w') as log:subprocess.run(['./build/local_start',str(seed)],cwd=ROOT,stdout=log,stderr=subprocess.STDOUT,check=True)
        with ThreadPoolExecutor(max_workers=3) as pool:list(pool.map(start,[17,41,93]))
        with (work/'alternate_starts.csv').open('w') as f:
            entries=[]
            for seed in [17,41,93]:
                with (directory/f'seed{seed}_summary.csv').open() as s:row,=csv.DictReader(s)
                require(row['accepted']=='1' and row['agrees_with_reference']=='1',f'failed local robustness gate: {seed}');entries.append(row)
            w=csv.DictWriter(f,fieldnames=list(entries[0]),lineterminator='\n');w.writeheader();w.writerows(entries)
    if a.mode in ['all','uncertainty']:
        run('./build/management','report');run('./build/management','reference','build/extensions/ss3_management');run('./build/management','test');run('./build/management','jacobian')
        run(sys.executable,'scripts/check_management.py');run('Rscript','scripts/uncertainty.R');run('./build/predictive')
    if a.mode=='all':
        with (work/'local_uncertainty.csv').open() as f:base={r['quantity']:r for r in csv.DictReader(f)}
        sensitivity=[]
        for seed in [17,41,93]:
            with (work/f'starts/seed{seed}_management.csv').open() as f:
                for r in csv.DictReader(f):
                    q=base[r['quantity']];delta=abs(float(r['estimate'])-float(q['estimate']));se=float(q['se']);change=delta/se if se>1e-10 else delta
                    require(change<.01,f'alternate derived prediction changed: {seed}:{r["quantity"]}')
                    sensitivity.append(dict(seed=seed,quantity=r['quantity'],change_in_reference_se=change))
        with (work/'alternate_derived_sensitivity.csv').open('w') as f:
            w=csv.DictWriter(f,fieldnames=list(sensitivity[0]),lineterminator='\n');w.writeheader();w.writerows(sensitivity)
    require(before=={str(p.relative_to(ROOT)):digest(p) for p in inputs},'extension inputs/executables changed during calculation')
    (work/f'run_identity_{a.mode}.json').write_text(json.dumps(before,indent=2)+'\n')
    if a.mode=='all':
        run(sys.executable,'scripts/test_extensions.py')
        run(sys.executable,'scripts/record_extensions.py')


if __name__=='__main__':main()

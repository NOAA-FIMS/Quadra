#!/usr/bin/env python3
"""Independent-process finite differences of fresh AD gradients at a named fit."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
import hashlib
import json
from pathlib import Path
import subprocess
from intake import ROOT


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--fit',type=Path,required=True)
    parser.add_argument('--output',type=Path,required=True)
    parser.add_argument('--step',type=float,default=1e-6)
    parser.add_argument('--coordinates',type=Path)
    args=parser.parse_args();fit=args.fit.resolve();output=args.output.resolve();output.mkdir(parents=True,exist_ok=True)
    before=hashlib.sha256(fit.read_bytes()).hexdigest()
    coordinates_before=hashlib.sha256(args.coordinates.read_bytes()).hexdigest() if args.coordinates else None
    model_before=hashlib.sha256((ROOT/'build/model_input.txt').read_bytes()).hexdigest()
    worker_before=hashlib.sha256((ROOT/'build/curvature_worker').read_bytes()).hexdigest()
    work=[]
    for label,step in [('coarse',args.step),('fine',args.step/2)]:
        for k in range(4):
            first,last=465*k//4,465*(k+1)//4
            work.append((label,step,k,first,last))
    def run(item):
        label,step,k,first,last=item
        with (output/f'{label}_{k}.log').open('w') as log:
            subprocess.run(['./build/curvature_worker',str(fit),str(step),str(first),str(last),str(output/f'{label}_{k}.csv'),str(output/f'coordinates_{label}.csv')]+([str(args.coordinates.resolve())] if args.coordinates else []),cwd=ROOT,stdout=log,stderr=subprocess.STDOUT,check=True)
        print(f'{label} columns {first}–{last-1} complete',flush=True)
    with ThreadPoolExecutor(max_workers=4) as pool:list(pool.map(run,work))
    for label in ['coarse','fine']:
        parts=[]
        for k in range(4):
            with (output/f'{label}_{k}.csv').open() as f:
                reader=csv.reader(f);header=next(reader);parts.extend(list(reader))
        names=header[1:]
        if len(parts)!=465 or [r[0] for r in parts]!=names:raise ValueError('Hessian column identity/order mismatch')
        # Workers serialize columns; the conventional artifact has rows.
        with (output/f'hessian_{label}.csv').open('w') as f:
            writer=csv.writer(f,lineterminator="\n");writer.writerow(['parameter']+names)
            for i,name in enumerate(names):writer.writerow([name]+[row[i+1] for row in parts])
    if hashlib.sha256(fit.read_bytes()).hexdigest()!=before:raise ValueError('fit changed during curvature')
    if args.coordinates and hashlib.sha256(args.coordinates.read_bytes()).hexdigest()!=coordinates_before:raise ValueError('coordinates changed during curvature')
    if hashlib.sha256((ROOT/'build/model_input.txt').read_bytes()).hexdigest()!=model_before:raise ValueError('input changed during curvature')
    if hashlib.sha256((ROOT/'build/curvature_worker').read_bytes()).hexdigest()!=worker_before:raise ValueError('worker changed during curvature')
    manifest={'fit':str(fit.relative_to(ROOT)),'fit_sha256':before,'steps':[args.step,args.step/2],
              'coordinates_sha256':hashlib.sha256(args.coordinates.read_bytes()).hexdigest() if args.coordinates else None,
              'worker_sha256':hashlib.sha256((ROOT/'build/curvature_worker').read_bytes()).hexdigest(),
              'model_input_sha256':hashlib.sha256((ROOT/'build/model_input.txt').read_bytes()).hexdigest()}
    (output/'identity.json').write_text(json.dumps(manifest,indent=2)+'\n')


if __name__=='__main__':main()

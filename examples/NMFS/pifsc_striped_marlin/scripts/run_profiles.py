#!/usr/bin/env python3
"""Penalized-likelihood profiles with all remaining fitted coordinates reoptimized."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
import hashlib
import json
from pathlib import Path
import subprocess
from intake import ROOT


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--fit',type=Path,required=True);p.add_argument('--covariance',type=Path,required=True);p.add_argument('--output',type=Path,required=True);p.add_argument('--coordinates',type=Path);p.add_argument('--endpoint-positive',action='store_true')
    a=p.parse_args();fit=a.fit.resolve();cov=a.covariance.resolve();out=a.output.resolve();out.mkdir(parents=True,exist_ok=True)
    digest=lambda path:hashlib.sha256(path.read_bytes()).hexdigest()
    before={'fit_sha256':digest(fit),'covariance_sha256':digest(cov)}
    grids=[('survey_top','Size_DblN_top_logit_S01_INDEX.1-4(16)',[-3,-2,-1.75,-1,0]),
           ('fleet2_descending','Size_DblN_descend_se_F02_LL.JP.2(2)',[-4,-2.9,-2,0,2]),
           ('fleet3_endpoint','Size_DblN_end_logit_F03_LL.JP.3(3)',[-900,-500,-100,-10,0])]
    grids = [('fleet3_positive','Size_DblN_end_logit_F03_LL.JP.3(3)',[2,4,6.7,8])] if a.endpoint_positive else [grids[2], grids[0], grids[1]]
    jobs=[(label,name,index,value) for label,name,grid in grids for index,value in enumerate(grid)]
    def run(job):
        label,name,index,value=job;prefix=out/f'{label}_{index}'
        with Path(str(prefix)+'.log').open('w') as log:
            result=subprocess.run(['./build/refine_fit','profile',str(fit),str(cov),str(prefix),name,str(value)]+([str(a.coordinates.resolve())] if a.coordinates else []),cwd=ROOT,stdout=log,stderr=subprocess.STDOUT)
        if result.returncode not in [0,2]:raise RuntimeError(f'profile failed: {prefix}')
        with Path(str(prefix)+'_profile.csv').open() as f:row,=csv.DictReader(f)
        row={'profile':label,**row};print(f'{label}={value}: objective {row["objective"]}, accepted {row["accepted"]}',flush=True);return row
    with ThreadPoolExecutor(max_workers=4) as pool:rows=list(pool.map(run,jobs))
    if before!={'fit_sha256':digest(fit),'covariance_sha256':digest(cov)}:raise ValueError('profile inputs changed')
    with (out/'profiles.csv').open('w') as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0]));writer.writeheader();writer.writerows(rows)
    manifest={**before,'grids':grids,'nuisance_gradient_tolerance':1e-4,'all_points_converged':all(row['accepted']=='1' for row in rows)}
    (out/'profile_identity.json').write_text(json.dumps(manifest,indent=2)+'\n')


if __name__=='__main__':main()

#!/usr/bin/env python3
"""Optional SS3 replay/import; routine Quadra builds use the retained reference."""
import argparse
import hashlib
import json
from pathlib import Path
import re
import shutil
import subprocess
import sys
from intake import ROOT, require, verify


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--executable',type=Path,required=True)
    p.add_argument('--run',type=Path,help='Import an existing completed run instead of executing SS3')
    p.add_argument('--record',action='store_true',help='Replace the retained reference with the checked replay')
    a=p.parse_args();exe=a.executable.resolve()
    raw=ROOT/'data/raw';manifest=json.loads((ROOT/'reference/source_manifest.json').read_text());verify(raw,manifest)
    expected=json.loads((ROOT/'reference/ss3_executable.json').read_text())
    digest=lambda path:hashlib.sha256(path.read_bytes()).hexdigest()
    require(digest(exe)==expected['sha256'],'reference executable hash mismatch')
    run=a.run.resolve() if a.run else ROOT/'build/ss3_replay'
    if not a.run:
        require(not run.exists(),'replay directory exists; choose a new workspace or remove it explicitly')
        run.mkdir(parents=True)
        for name in ['data.ss','control.ss','starter.ss','forecast.ss']:shutil.copy2(raw/name,run/name)
        starter=(run/'starter.ss').read_text().splitlines();starter[3]='0 # explicit control-file start; upstream ss.par is absent'
        (run/'starter.ss').write_text('\n'.join(starter)+'\n')
        with (run/'ss3_run.log').open('w') as log:subprocess.run([str(exe),'-nohess'],cwd=run,stdout=log,stderr=subprocess.STDOUT,check=True)
    for name in ['data.ss','control.ss','forecast.ss']:require(digest(run/name)==digest(raw/name),f'replay/source mismatch: {name}')
    require((run/'starter.ss').read_text().splitlines()[3].split('#')[0].strip()=='0','replay must start from control values')
    require('Run has completed' in (run/'ss3_run.log').read_text(),'SS3 run incomplete')
    require((run/'Report.sso').read_text().startswith('#V3.30.19.01;'),'wrong reference SS3 version')
    summary=re.fullmatch(r'# Number of parameters = (\d+) Objective function value = (\S+)  Maximum gradient component = (\S+)',(run/'ss.par').read_text().splitlines()[0]);require(summary is not None and int(summary[1])==466,'SS3 checkpoint header')
    output=ROOT/'build/reference_import'
    subprocess.run([sys.executable,'scripts/prepare_model.py','--reference',str(run),'--output',str(output)],cwd=ROOT,check=True)
    if not a.record:
        print(f'Replay imported into {output}; retained reference unchanged.');return
    dest=ROOT/'reference/ss3';dest.mkdir(parents=True,exist_ok=True)
    for path in output.glob('reference_*.csv'):shutil.copy2(path,dest/path.name)
    shutil.copy2(output/'parameters.json',dest/'parameters.json');shutil.copy2(run/'ss.par',dest/'ss.par')
    metadata={'ss3_version':'3.30.19.01','executable_sha256':digest(exe),'source_commit':manifest['commit'],
              'objective':float(summary[2]),'maximum_gradient_component':float(summary[3]),'active_parameters_reported':466,
              'ss3_gradient_criterion_passed':abs(float(summary[3]))<=1e-4,'hessian_requested':False,
              'command':['SS3','-nohess'],'starter_override':'init_values_src changed from 1 to 0; no ss.par supplied upstream',
              'working_inputs':{name:digest(run/name) for name in ['data.ss','control.ss','starter.ss','forecast.ss']},
              'source_outputs':{name:digest(run/name) for name in ['ss.par','Report.sso','CompReport.sso','warning.sso','ss3_run.log']},
              'artifacts':{path.name:digest(path) for path in sorted(dest.iterdir()) if path.is_file() and path.name!='provenance.json'}}
    (dest/'provenance.json').write_text(json.dumps(metadata,indent=2)+'\n');print(f'Retained checked SS3 reference: {dest}')


if __name__=='__main__':main()

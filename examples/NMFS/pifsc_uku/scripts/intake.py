#!/usr/bin/env python3
"""Strict intake of the pinned public 2024 Hawaii uku SS3 base-case inputs."""
import argparse
import hashlib
import json
import math
from pathlib import Path
import subprocess
import tempfile
from urllib.parse import quote

ROOT=Path(__file__).resolve().parents[1]


def require(test, message):
    if not test: raise ValueError(message)


class Reader:
    def __init__(self,path):
        self.path=Path(path);self.rows=[];self.i=0
        for line,text in enumerate(self.path.read_text().splitlines(),1):
            code=text.split('#',1)[0].strip()
            if code and code!='ENDDATA':self.rows.append((line,code.split()))
    def take(self,n=None,numeric=True):
        require(self.i<len(self.rows),f'{self.path}: unexpected EOF')
        line,t=self.rows[self.i];self.i+=1
        require(n is None or len(t)==n,f'{self.path}:{line}: expected {n} columns, got {len(t)}')
        if not numeric:return t
        v=list(map(float,t));require(all(map(math.isfinite,v)),f'{self.path}:{line}: nonfinite input');return v
    def scalar(self):return self.take(1)[0]
    def expect(self,v):require(self.scalar()==v,f'{self.path}: unsupported setting, expected {v}')
    def table(self,n):
        out=[]
        while True:
            v=self.take(n)
            if v[0]==-9999:return out
            out.append(v)
    def end(self):require(self.i==len(self.rows),f'{self.path}: trailing input')


def parse_data(path):
    r=Reader(path);r.expect(1948);r.expect(2023);r.expect(1);r.expect(12);r.expect(2)
    r.expect(1);r.expect(-1);r.expect(32);r.expect(1);r.expect(7)
    fleets=[r.take(6,False) for _ in range(7)]
    require(all(v[:5]==['1','-1','1','1','0'] for v in fleets),'unsupported fleet setup')
    catches=r.table(5);index_controls=[r.take(4) for _ in range(7)];indices=r.table(5)
    for v in [0,0,2,1,1,113,0,0,0,0,1,32,2,1,1e-9,76]:r.expect(v)
    bins=r.take(32);weights=[r.take(39) for _ in range(76)]
    for v in [0,0,0,999]:r.expect(v)
    r.end()
    require(all(a<b for a,b in zip(bins,bins[1:])),'weight bins must increase')
    for row in catches:
        y,s,f,c,se=row
        require(y==int(y) and (y==-999 or 1948<=y<=2023) and s==1 and f==int(f) and 1<=f<=7 and c>=0 and se>0,'invalid catch')
    require(len({tuple(v[:3]) for v in catches})==len(catches),'duplicate catch key')
    for y,m,f,value,se in indices:
        require(y==int(y) and 1948<=abs(y)<=2023 and m==1 and f in [1,2,3,4,7] and value>0 and se>0,'invalid index')
    for row in weights:
        require(row[:1]==[1] and 1948<=row[1]<=2023 and row[2:6]==[1,1,0,2] and row[6]>0 and min(row[7:])>=0 and sum(row[7:])>0,'invalid weight composition')
    require([int(v[1]) for v in weights]==list(range(1948,2024)),'weight years missing or duplicated')
    return dict(fleets=fleets,catches=catches,index_controls=index_controls,indices=indices,weight_bins=bins,weights=weights)


def parse_control(path):
    r=Reader(path)
    for v in [0,1,1,4,1,1,0]:r.expect(v)
    require(r.take(4)==[1,1,1,0],'recruitment settlement')
    for v in [0,1]:r.expect(v)
    require(r.take(5)==[1]*5,'time-varying controls')
    for v in [0,1,3,32,-999,0,0,0,1,2,1,0,1]:r.expect(v)
    mg=[r.take(14) for _ in range(14)]
    require(r.take(10)==[0]*10,'seasonal biology')
    for v in [3,0,0]:r.expect(v)
    sr=[r.take(14) for _ in range(5)]
    for v in [1,1948,2022,2,1]:r.expect(v)
    rec=[r.scalar() for _ in range(13)]
    require(rec==[-10,1,0,1,1932.6,1982.,1987.5,2012.3,.5241,0,-10,10,0],'recruitment options')
    for v in [.1,-1948,2,4]:r.expect(v)
    require(r.take(3)==[.05,4,0],'F method settings')
    initial_f=r.take(7);q_controls=r.table(6);q=[r.take(14) for _ in range(5)]
    size=[r.take(4) for _ in range(7)];age=[r.take(4) for _ in range(7)]
    require(size==[[1,0,0,0],[5,0,0,1],[1,0,0,0],[1,0,0,0],[1,0,0,0],[1,0,0,0],[5,0,0,4]],'size selection patterns')
    require(age==[[0,0,0,0]]*7,'age selection patterns')
    selection=[r.take(14) for _ in range(14)]
    for v in [0,0]:r.expect(v)
    variance=r.table(3)
    require(variance==[[1,1,.1],[1,2,.1],[1,3,.1],[1,4,.1],[1,7,.1]],'variance adjustments')
    r.expect(5);r.expect(1);lambdas=r.table(5)
    require(not lambdas,'unexpected likelihood weights')
    r.expect(0);r.expect(999);r.end()
    return dict(mg=mg,sr=sr,rec=rec,initial_f=initial_f,q_controls=q_controls,q=q,selection=selection,variance=variance)


def verify(raw,manifest):
    for spec in manifest['files']:
        b=(raw/spec['local']).read_bytes()
        require(len(b)==spec['bytes'] and hashlib.sha256(b).hexdigest()==spec['sha256'],f'source mismatch: {spec["local"]}')


def fetch(raw,manifest):
    raw.mkdir(parents=True,exist_ok=True)
    for spec in manifest['files']:
        p=raw/spec['local']
        if p.exists():
            require(hashlib.sha256(p.read_bytes()).hexdigest()==spec['sha256'],f'refusing to overwrite {p}');continue
        url=manifest['repository'].replace('https://github.com/','https://raw.githubusercontent.com/')+'/'+manifest['commit']+'/'+quote(spec['path'],safe='/')
        b=subprocess.run(['curl','--fail','--location','--silent','--show-error','--max-time','60',url],check=True,capture_output=True).stdout
        require(hashlib.sha256(b).hexdigest()==spec['sha256'],f'download hash mismatch: {url}')
        with tempfile.NamedTemporaryFile(dir=raw,delete=False) as f:f.write(b);tmp=Path(f.name)
        tmp.replace(p)
    verify(raw,manifest)


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--fetch',action='store_true');a=p.parse_args()
    manifest=json.loads((ROOT/'reference/source_manifest.json').read_text());raw=ROOT/'data/raw'
    if a.fetch:fetch(raw,manifest)
    verify(raw,manifest)
    data=parse_data(raw/'data.ss');control=parse_control(raw/'control.ss')
    out=ROOT/'build';out.mkdir(exist_ok=True)
    (out/'observations.json').write_text(json.dumps(data,indent=2)+'\n')
    (out/'controls.json').write_text(json.dumps(control,indent=2)+'\n')
    summary={'status':'inputs_verified','source_commit':manifest['commit'],'model':manifest['model'],
             'years':[1948,2023],'ages':[0,32],'seasons':1,'areas':1,'sexes':1,
             'counts':{k:len(data[k]) for k in ['fleets','catches','indices','weights']},
             'initialization_note':'Upstream starter selects ss.par, which is absent; reference replay explicitly starts from control values.'}
    (out/'intake.json').write_text(json.dumps(summary,indent=2)+'\n');print(json.dumps(summary,indent=2))


if __name__=='__main__':main()

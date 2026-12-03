#!/usr/bin/env python3
"""Normalize observations/controls and an explicitly selected SS3 parameter checkpoint."""
import argparse
import csv
import hashlib
import json
import re
import shutil
from pathlib import Path
from intake import ROOT, require, parse_data, parse_control, verify


def parameters(directory):
    report=(directory/'Report.sso').read_text();lines=report.splitlines()
    start=next(i for i,l in enumerate(lines) if l.startswith('PARAMETERS report:'))+2
    metadata=[]
    for l in lines[start:]:
        t=l.split()
        if not t or not t[0].isdigit():break
        require(len(t)>=8,'parameter metadata width')
        metadata.append(dict(name=t[1],value=float(t[2]),phase=int(t[4]),lower=float(t[5]),upper=float(t[6]),initial=float(t[7])))
    blocks={};key=None
    for l in (directory/'ss.par').read_text().splitlines()[1:]:
        if l.startswith('# '):key=l[2:].rstrip(':');blocks[key]=[]
        elif l.strip():blocks[key].extend(map(float,l.split()))
    values=[x for key,items in blocks.items() if key not in ['dummy_parm','checksum999'] for x in items]
    require(len(values)==len(metadata)==496,'parameter count')
    for m,v in zip(metadata,values):
        require(abs(m['value']-v)<1e-4*(1+abs(v)),f'parameter mapping: {m["name"]}')
        m['value']=v
    require(metadata[103]['name']=='Main_RecrDev_2022' and metadata[106]['name'].startswith('InitF_') and metadata[482]['name'].startswith('Size_inflection_'),'parameter roles changed')
    return metadata,report


def table(report,marker,header):
    lines=report.splitlines();start=next(i for i,l in enumerate(lines) if l.startswith(marker+' '))
    k=next(i for i in range(start+1,len(lines)) if lines[i].startswith(header));names=lines[k].split();rows=[]
    for l in lines[k+1:]:
        t=l.split()
        if len(t)!=len(names):break
        rows.append(dict(zip(names,t)))
    require(rows,f'empty reference table {marker}');return rows


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--reference',type=Path);p.add_argument('--output',type=Path,default=ROOT/'build');a=p.parse_args()
    raw=ROOT/'data/raw';verify(raw,json.loads((ROOT/'reference/source_manifest.json').read_text()))
    d=parse_data(raw/'data.ss');c=parse_control(raw/'control.ss')
    if a.reference:
        params,report=parameters(a.reference)
    else:
        source=ROOT/'reference/ss3';identity=json.loads((source/'provenance.json').read_text())
        for name,expected in identity['artifacts'].items():
            require(hashlib.sha256((source/name).read_bytes()).hexdigest()==expected,f'reference artifact mismatch: {name}')
        params=json.loads((source/'parameters.json').read_text());report=None
    for i,spec in enumerate(c['mg']+c['sr']):
        if spec[6]<0:require(params[i]['value']==spec[2],f'fixed biology/SR mapping {i}')
    expected={(int(row[0]),int(row[2])) for row in d['catches'] if row[0]>0 and row[3]>0}
    actual=set()
    for m in params[107:477]:
        match=re.fullmatch(r'F_fleet_(\d+)_YR_(\d+)_s_1',m['name']);require(match is not None,'F parameter label')
        actual.add((int(match[2]),int(match[1])))
    require(actual==expected,'catch/F parameter mapping')
    a.output.mkdir(parents=True,exist_ok=True)
    with (a.output/'model_input.txt').open('w') as f:
        def row(v):f.write(' '.join(str(x) for x in v)+'\n')
        row(['UKU1',496])
        for m in params:row([m['name'],m['lower'],m['upper'],m['value'],m['phase']])
        for key in ['catches','indices','weights']:
            row([key,len(d[key])])
            for v in d[key]:row(v)
        row(['weight_bins',32]);row(d['weight_bins'])
    if report is None:
        for path in source.glob('reference_*.csv'):shutil.copy2(path,a.output/path.name)
        (a.output/'parameters.json').write_text(json.dumps(params,indent=2)+'\n')
        print(f'Prepared {len(params)} native parameters from the retained SS3 checkpoint.');return
    # Prediction fixtures never enter the native model input.
    for marker,header,name in [('TIME_SERIES','Area Yr','annual'),('Biology_at_age_in_endyr','Seas Morph','biology'),('BIOLOGY','GP Bin','length_biology'),('INDEX_2','Fleet Fleet_name','indices'),('NUMBERS_AT_AGE','Area Bio_Pattern','numbers'),('FIT_SIZE_COMPS','Fleet Fleet_Name','weight_fits')]:
        items=table(report,marker,header)
        with (a.output/f'reference_{name}.csv').open('w') as f:
            w=csv.DictWriter(f,fieldnames=list(items[0]),lineterminator="\n");w.writeheader();w.writerows(items)
    lines=report.splitlines();i=next(i for i,l in enumerate(lines) if l.startswith('LIKELIHOOD report:'))+2;items=[]
    for l in lines[i:]:
        t=l.split()
        if len(t)!=3 or t[0].startswith('#'):break
        items.append(dict(component=t[0],value=t[1]))
    with (a.output/'reference_likelihood.csv').open('w') as f:
        w=csv.DictWriter(f,fieldnames=['component','value'],lineterminator='\n');w.writeheader();w.writerows(items)
    (a.output/'parameters.json').write_text(json.dumps(params,indent=2)+'\n')
    # Generalized-weight translation is checked separately from the fitted predictions.
    lines=report.splitlines();start=next(i for i,l in enumerate(lines) if l.startswith('SIZEFREQ_TRANSLATION report:'))
    matrix=[]
    for line in lines[start+4:start+4+113]:
        values=list(map(float,line.split()));require(len(values)==38,'weight transition width');matrix.append(values)
    with (a.output/'reference_transition.csv').open('w') as f:
        w=csv.writer(f,lineterminator="\n");w.writerow(['bin']+[str(i) for i in range(32)])
        for i,row in enumerate(matrix):w.writerow([i]+row[6:])
    lines=(a.reference/'CompReport.sso').read_text().splitlines();k=next(i for i,l in enumerate(lines) if l.startswith('Yr Month Seas'));names=lines[k].split();items=[]
    for line in lines[k+1:]:
        t=line.split()
        if not t or t[0]=='End_comp_data':break
        if len(t)==15 and t[9]=='SIZE':continue # SS3's empty second-sex marker in a one-sex model
        if len(t)==27 and t[9]=='-1':continue # SS3 end marker
        require(len(t)==len(names),'composition output width');items.append(dict(zip(names,t)))
    require(len(items)==76*32,'composition output count')
    with (a.output/'reference_weights.csv').open('w') as f:
        w=csv.DictWriter(f,fieldnames=names,lineterminator="\n");w.writeheader();w.writerows(items)
    print(f'Prepared {len(params)} native parameters and separate reference fixtures.')


if __name__=='__main__':main()

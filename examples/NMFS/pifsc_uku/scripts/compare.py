#!/usr/bin/env python3
"""Check independent Quadra predictions against SS3's printed reference precision."""
import csv
import json
import math
from collections import defaultdict
from intake import ROOT


def rows(name):
    with (ROOT/'build'/name).open() as f:return list(csv.DictReader(f))


def main():
    counts=defaultdict(int);failures=[];worst=defaultdict(float)
    def check(kind,key,value,expected):
        value=float(value);expected=float(expected)
        tolerance=6e-6*abs(expected)+1e-8 # SS3 emits six significant digits, with a small CDF allowance.
        error=abs(value-expected);counts[kind]+=1;worst[kind]=max(worst[kind],error/tolerance)
        if not math.isfinite(value) or error>tolerance:failures.append(dict(kind=kind,key=key,actual=value,expected=expected,error=error,tolerance=tolerance))
    reference={r['component']:r['value'] for r in rows('reference_likelihood.csv')}
    for r in rows('evaluated_likelihood.csv'):check('likelihood',r['component'],r['value'],reference[r['component']])
    ss={int(r['Yr']):r for r in rows('reference_annual.csv') if r['Era']=='TIME'}
    for r in rows('evaluated_annual.csv'):
        year=int(r['year']);ref=ss[year]
        for q,k in [('ssb','SpawnBio'),('recruitment','Recruit_0'),('biomass','Bio_smry')]:check('annual',f'{year}:{q}',r[q],ref[k])
        for f in range(1,8):
            check('annual',f'{year}:catch{f}',r[f'catch_{f}'],ref[f'dead(B):_{f}'])
            check('annual',f'{year}:F{f}',r[f'F_{f}'],ref[f'F:_{f}'])
    for r,ref in zip(rows('evaluated_biology.csv'),rows('reference_biology.csv')):
        for q,k in [('length_begin','Len_Beg'),('length_mid','Len_Mid'),('weight_begin','Wt_Beg'),('weight_mid','Wt_Mid')]:check('biology',f'{r["age"]}:{q}',r[q],ref[k])
        check('biology',f'{r["age"]}:fecundity',r['fecundity'],float(ref['Mat*Fecund'])*.5)
    for r,ref in zip(rows('evaluated_indices.csv'),rows('reference_indices.csv')):check('indices',r['row'],r['prediction'],ref['Exp'])
    for r,ref in zip(rows('evaluated_weights.csv'),rows('reference_weights.csv')):check('weight_predictions',f'{r["row"]}:{r["bin"]}',r['prediction'],ref['Exp'])
    for r,ref in zip(rows('evaluated_weight_fits.csv'),rows('reference_weight_fits.csv')):check('weight_likelihood',r['year'],r['value'],ref['Like'])
    for r,ref in zip(rows('evaluated_transition.csv'),rows('reference_transition.csv')):
        for j in range(32):check('weight_transition',f'{r["bin"]}:{j}',r[str(j)],ref[str(j)])
    ss={(int(r['Yr']),r['Beg/Mid']):r for r in rows('reference_numbers.csv') if r['Era']=='TIME'}
    for r in rows('evaluated_numbers.csv'):
        for q,k in [('beginning','B'),('midpoint','M')]:check('numbers',f'{r["year"]}:{r["age"]}:{q}',r[q],ss[(int(r['year']),k)][r['age']])
    init={r['quantity']:r['value'] for r in rows('evaluated_initialization.csv')};annual=rows('reference_annual.csv')
    check('initialization','virgin_ssb',init['virgin_ssb'],next(r['SpawnBio'] for r in annual if r['Era']=='VIRG'))
    check('initialization','initial_ssb',init['initial_ssb'],next(r['SpawnBio'] for r in annual if r['Era']=='INIT'))
    check('initialization','equilibrium_catch',init['equilibrium_catch'],next(r['dead(B):_1'] for r in annual if r['Era']=='INIT'))
    expected={'likelihood':8,'annual':1292,'biology':165,'indices':125,'weight_predictions':2432,'weight_likelihood':76,'weight_transition':3616,'numbers':5016,'initialization':3}
    if dict(counts)!=expected:raise ValueError(f'comparison dimensions changed: {dict(counts)}')
    summary={'passed':not failures,'comparisons':sum(counts.values()),'counts':dict(counts),'worst_tolerance_fraction':dict(worst),'failures':failures}
    (ROOT/'build/comparison.json').write_text(json.dumps(summary,indent=2)+'\n')
    print(json.dumps(summary,indent=2))
    if failures:raise SystemExit(1)


if __name__=='__main__':main()

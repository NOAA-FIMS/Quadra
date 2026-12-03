#!/usr/bin/env python3
import csv
import json
from intake import ROOT


def read(path):
    with path.open() as f:return list(csv.DictReader(f))


def main():
    work=ROOT/'build/extensions';refs={r['reference']:r for r in read(work/'ss3_management/reference_points.csv')}
    failures=[];checks=[]
    for r in read(ROOT/'reference/extensions/reference_ss3.csv'):
        actual=float(refs[r['reference']][r['quantity']]);expected=float(r['expected']);rel=2e-5 if r['reference']=='MSY' else 6e-6
        tolerance=rel*abs(expected)+1e-8;check={**r,'actual':actual,'tolerance':tolerance,'error':abs(actual-expected)};checks.append(check)
        if check['error']>tolerance:failures.append(check)
    forecasts=read(work/'ss3_management/projections.csv');first=next(r for r in forecasts if r['scenario']=='2018_F' and r['year']=='2024')
    checks.append({'quantity':'ForeCatch_2024','expected':106.559,'actual':float(first['yield']),'tolerance':.001})
    if abs(float(first['yield'])-106.559)>.001:failures.append(checks[-1])
    summary={'passed':not failures,'checks':checks,'failures':failures,'MSY_note':'Independent converged yield maximum; 2e-5 relative tolerance for SS3 finite-iteration MSY output.'}
    (work/'management_comparison.json').write_text(json.dumps(summary,indent=2)+'\n')
    print(f'Management comparisons: {len(checks)}; failures {len(failures)}')
    if failures:raise SystemExit(1)


if __name__=='__main__':main()

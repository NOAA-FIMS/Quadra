#!/usr/bin/env python3
"""Generate typed inputs and separate SS3 comparison fixtures for the pinned model."""
import csv
import json
import re
from pathlib import Path
from intake import ROOT, Reader, parse_data, source_text, verify, require


def table(report, marker, header_prefix):
    lines = report.splitlines()
    start = next(i for i, line in enumerate(lines) if line.startswith(marker + ' '))
    head = next(i for i in range(start + 1, len(lines)) if lines[i].startswith(header_prefix))
    names = lines[head].split()
    result = []
    for line in lines[head + 1:]:
        tokens = line.split()
        if not tokens or len(tokens) != len(names):
            break
        result.append(dict(zip(names, tokens)))
    require(result, f'empty report section {marker}')
    return result


def control(path):
    r = Reader(path)
    for val in (0, 1, 1, 4, 1, 1, 0): r.expect(val)
    require(r.take(4)['values'] == [1, 1, 1, 0], 'settlement layout')
    r.expect(1); r.expect(1)
    require(r.take(2)['values'] == [1951, 1951], 'block pattern')
    r.expect(1)
    require(r.take(5)['values'] == [1] * 5, 'timevary autogen')
    r.expect(4)
    out = {'mortality': r.take(11)['values']}
    for val in (1, 0, 10, -999, 0, 0, 2, 1, 1, 3, 0, 1): r.expect(val)
    out['mg'] = [r.take(14)['values'] for _ in range(13)]
    require(r.take(10)['values'] == [0] * 10, 'seasonal biology')
    for val in (3, 0, 0): r.expect(val)
    out['sr'] = [r.take(14)['values'] for _ in range(5)]
    for val in (1, 1952, 2021, 1, 1): r.expect(val)
    out['rec_options'] = [r.scalar() for _ in range(13)]
    for val in (.2, -2010, 4, 20): r.expect(val)
    out['f_controls'] = [x['values'] for x in r.table(3)]
    r.expect(4)
    out['q_controls'] = [x['values'] for x in r.table(6)]
    out['q'] = [r.take(14)['values'] for _ in range(2)]
    out['size_patterns'] = [r.take(4)['values'] for _ in range(16)]
    out['age_patterns'] = [r.take(4)['values'] for _ in range(16)]
    nsel = sum(6 if p[0] == 24 else 2 for p in out['size_patterns'])
    out['size_parameters'] = [r.take(14)['values'] for _ in range(nsel)]
    out['age_parameters'] = [r.take(14)['values'] for _ in range(32)]
    r.expect(0); r.expect(0)
    out['variance'] = [x['values'] for x in r.table(3)]
    r.expect(1); r.expect(1)
    out['lambdas'] = [x['values'] for x in r.table(5)]
    r.expect(0); r.expect(999)
    require(r.i == len(r.rows), 'trailing control rows')
    return out


def prepare():
    raw, build = ROOT / 'data/raw', ROOT / 'build'
    build.mkdir(exist_ok=True)
    manifest = json.loads((ROOT / 'reference/source_manifest.json').read_text())
    verify(raw, manifest)
    data, ctl = parse_data(raw / 'data.ss'), control(raw / 'control.ss')
    report = source_text(raw / 'Report.sso')
    lines = report.splitlines()
    start = next(i for i, x in enumerate(lines) if x == 'PARAMETERS report:5')
    pars = []
    for line in lines[start + 2:]:
        t = line.split()
        if not t or not t[0].isdigit(): break
        pars.append(t)
    require(len(pars) == 2605, 'parameter count')
    blocks = {m[1]: list(map(float, m[2].split())) for m in re.finditer(
        r'^# ([^\n:]+):\s*\n([^#]+)', source_text(raw / 'ss3.par'), re.M)}
    seed = []
    for prefix, n in [('MGparm', 13), ('SR_parm', 5)]:
        seed.extend(blocks[f'{prefix}[{i}]'][0] for i in range(1, n + 1))
    seed += blocks['recdev_early'] + blocks['recdev1'] + blocks['Fcast_recruitments']
    seed.extend(blocks[f'F_rate[{i}]'][0] for i in range(1, 2408))
    seed.extend(blocks[f'Q_parm[{i}]'][0] for i in (1, 2))
    seed.extend(blocks[f'selparm[{i}]'][0] for i in range(1, 97))
    require(len(seed) == len(pars), 'par file mapping count')
    specs = ctl['mg'] + ctl['sr'] + [None] * (82 + 2407) + ctl['q'] + ctl['size_parameters'] + ctl['age_parameters']
    require(len(specs) == len(pars), 'control/report mapping count')
    mapping = []
    for i, (row, value, spec) in enumerate(zip(pars, seed, specs)):
        require(int(row[0]) == i + 1, 'parameter order')
        require(abs(float(row[2]) - value) <= 6e-6 * max(1, abs(value)), f'parameter value mismatch {row[1]}')
        if spec:
            require(float(row[5]) == spec[0] and float(row[6]) == spec[1] and float(row[4]) == spec[6], f'control/report bounds or phase mismatch {row[1]}')
        phase = int(row[4]) if row[4] != '_' else -99
        lo, hi = (float(row[5]), float(row[6])) if row[5] != '_' else (0, 20)
        mapping.append([row[1], value, lo, hi, phase])
    with (build / 'parameter_mapping.csv').open('w') as f:
        w = csv.writer(f); w.writerow(['name', 'saved_par_value', 'lower', 'upper', 'phase']); w.writerows(mapping)
    # Compact C++ generated input: observations and comparison targets remain separate.
    def num(x): return format(float(x), '.17g')
    def vec(xs): return '{' + ','.join(num(x) for x in xs) + '}'
    tokens = ['MARLIN_INPUT_V1', str(len(mapping))]
    tokens += [' '.join([n, num(v), num(lo), num(hi), str(phase)]) for n,v,lo,hi,phase in mapping]
    def emit(values):
        tokens.append(str(len(values)))
        tokens.append(' '.join(num(x) for x in values))
    for values in (ctl['mortality'], ctl['rec_options'], data['length_bins'], data['size_frequency']['bins']): emit(values)
    offset = 2509
    for pat in ctl['size_patterns']:
        tokens.append(f'{int(pat[0])} {int(pat[3])} {offset}')
        offset += 6 if pat[0] == 24 else 2
    require(offset == 2573, 'selectivity offsets')
    tokens.append('2407')
    for row in pars[100:2507]:
        m = re.fullmatch(r'F_fleet_(\d+)_YR_(\d+)_s_(\d+)', row[1])
        require(m is not None, 'F mapping')
        f,y,season=map(int,m.groups())
        tokens.append(f'{y} {season} {f} {int(row[0])-1}')
    groups = [data['catches'], data['indices'], data['length_compositions'], data['age_compositions'],
              data['size_frequency']['observations'], data['length_controls'], data['age_controls'], data['ageing_error'][0]]
    for group in groups:
        tokens.append(str(len(group)))
        for row in group: emit(row['values'])
    tokens.append(str(len(ctl['variance'])))
    for row in ctl['variance']: emit(row)
    tokens.append('999')
    native_path = build / 'model_input.txt'
    native_text = '\n'.join(tokens) + '\n'
    if not native_path.exists() or native_path.read_text() != native_text:
        native_path.write_text(native_text)
    # Row-oriented report tables with original labels and printed precision.
    sections = [('biology', 'Biology_at_age_in_endyr', 'Seas Morph'),
                ('series', 'TIME_SERIES', 'Area Yr'), ('numbers', 'NUMBERS_AT_AGE', 'Area Bio_Pattern'),
                ('length_selectivity', 'LEN_SELEX', 'Factor Fleet Yr Sex'),
                ('age_selectivity', 'AGE_SELEX', 'Factor Fleet Yr Seas')]
    for name, marker, head in sections:
        rows = table(report, marker, head)
        with (build / f'reference_{name}.csv').open('w') as f:
            w = csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
    (build / 'model_controls.json').write_text(json.dumps(ctl, indent=2) + '\n')
    print(f'Prepared {len(mapping)} mapped parameters and five separate comparison tables.')


if __name__ == '__main__': prepare()

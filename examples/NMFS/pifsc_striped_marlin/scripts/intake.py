#!/usr/bin/env python3
"""Pinned SWPO striped marlin SS3 intake; no SS3 executable or R required.

This is an input/benchmark importer, not a Quadra population model. Never use
report-derived predictions as observations. Unimplemented data sections fail.
"""
import argparse
import csv
import hashlib
import io
import json
import math
import re
import ssl
import subprocess
from pathlib import Path
import tempfile
import urllib.request
import urllib.error

ROOT = Path(__file__).resolve().parents[1]


def source_text(path):
    # Upstream r4ss exports contain literal escaped CRLFs as well as real ones.
    return Path(path).read_text(encoding='utf-8-sig').replace('\\r\\n', '\n')


def require(condition, message):
    if not condition:
        raise ValueError(message)


class Reader:
    def __init__(self, path):
        self.path = Path(path)
        self.rows = []
        for line, text in enumerate(source_text(path).splitlines(), 1):
            tokens = text.partition('#')[0].split()
            if tokens:
                self.rows.append({'line': line, 'tokens': tokens})
        self.i = 0

    def take(self, width=None, numeric=True):
        require(self.i < len(self.rows), f'{self.path}: unexpected EOF')
        row = self.rows[self.i]
        self.i += 1
        tokens = row['tokens']
        where = f'{self.path}:{row["line"]}'
        require(width is None or len(tokens) == width, f'{where}: expected width {width}, got {len(tokens)}')
        if numeric:
            values = list(map(float, tokens))
            require(all(map(math.isfinite, values)), f'{where}: nonfinite data')
        else:
            values = tokens
        return {'line': row['line'], 'values': values}

    def scalar(self, integer=False):
        value = self.take(1)['values'][0]
        require(not integer or value == int(value), f'{self.path}: expected integer')
        return int(value) if integer else value

    def expect(self, value):
        got = self.scalar()
        require(got == value, f'{self.path}: unsupported setting {got}; expected {value}')

    def table(self, width):
        rows = []
        while True:
            row = self.take(width)
            if row['values'][0] == -9999:
                return rows
            rows.append(row)


def parse_data(path):
    r = Reader(path)
    d = {'schema': 'quadra.striped_marlin.ss3_intake.v1', 'kind': 'observations_and_data_controls'}
    for key in ('start_year', 'end_year', 'nseasons'):
        d[key] = r.scalar(True)
    require(d['nseasons'] == 4, 'only the pinned four-season layout is supported')
    d['months_per_season'] = r.take(d['nseasons'])['values']
    d['subseasons'] = r.scalar(True)
    d['spawn_month'] = r.scalar()
    d['nsexes'] = r.scalar(True)
    d['max_age'] = r.scalar(True)
    d['nareas'] = r.scalar(True)
    require(d['nsexes'] == d['nareas'] == 1, 'single sex and area required')
    nf = r.scalar(True)
    d['fleets'] = [r.take(6, False) for _ in range(nf)]
    d['catches'] = r.table(5)
    d['index_controls'] = [r.take(4) for _ in range(nf)]
    d['indices'] = r.table(5)
    r.expect(0)  # discard fleets
    r.expect(0)  # mean body weight
    r.expect(2)  # generated population length bins
    d['population_length_grid'] = [r.scalar() for _ in range(3)]
    r.expect(1)  # length compositions present
    d['length_controls'] = [r.take(7) for _ in range(nf)]
    nl = r.scalar(True)
    d['length_bins'] = r.take(nl)['values']
    d['length_compositions'] = r.table(6 + nl)
    na = r.scalar(True)
    d['age_bins'] = r.take(na)['values']
    ne = r.scalar(True)
    d['ageing_error'] = [[r.take(d['max_age'] + 1) for _ in range(2)] for _ in range(ne)]
    d['age_controls'] = [r.take(7) for _ in range(nf)]
    d['conditional_length_bin_method'] = r.scalar(True)
    require(d['conditional_length_bin_method'] == 1, 'CAAL must refer to population length bins')
    d['age_compositions'] = r.table(9 + na)
    r.expect(0)  # mean size at age
    r.expect(0)  # environment
    r.expect(1)  # one generalized size-frequency method
    nb = r.scalar(True)
    d['size_frequency'] = {'units': r.scalar(True), 'scale': r.scalar(True),
                           'mincomp': r.scalar(), 'nobs': r.scalar(True)}
    sf = d['size_frequency']
    require(sf['units'] == 2 and sf['scale'] == 1, 'expected weight compositions in kg')
    sf['bins'] = r.take(nb)['values']
    sf['observations'] = [r.take(7 + nb) for _ in range(sf['nobs'])]
    for _ in range(3):
        r.expect(0)  # tags, morph compositions, selectivity priors
    r.expect(999)
    require(r.i == len(r.rows), 'unconsumed data after 999')
    require(sum(d['months_per_season']) == 12, 'season durations must total 12 months')
    for bins in (d['length_bins'], d['age_bins'], sf['bins']):
        require(all(a < b for a, b in zip(bins, bins[1:])), 'bins must increase')
    for key, fleet_col in [('catches', 2), ('indices', 2), ('length_compositions', 2), ('age_compositions', 2)]:
        for row in d[key]:
            v = row['values']
            require(v[fleet_col] == int(v[fleet_col]) and 1 <= v[fleet_col] <= nf,
                    f'{key}:{row["line"]}: invalid fleet')
    for rows, prefix, sample_col in [(d['length_compositions'], 6, 5),
                                    (d['age_compositions'], 9, 8), (sf['observations'], 7, 6)]:
        for row in rows:
            v = row['values']
            require(v[sample_col] > 0 and all(x >= 0 for x in v[prefix:]) and sum(v[prefix:]) > 0,
                    f'composition:{row["line"]}: invalid sample size or frequencies')
    # Negative years are SS3 excluded rows; retain their signed values verbatim.
    return d


def verify(raw, manifest):
    for name, spec in manifest['files'].items():
        b = (raw / name).read_bytes()
        require(len(b) == spec['bytes'] and hashlib.sha256(b).hexdigest() == spec['sha256'],
                f'{raw / name}: source hash mismatch')


def fetch(raw, manifest):
    raw.mkdir(parents=True, exist_ok=True)
    for name, spec in manifest['files'].items():
        dest = raw / name
        if dest.exists():
            require(hashlib.sha256(dest.read_bytes()).hexdigest() == spec['sha256'],
                    f'{dest}: refusing to overwrite differing source')
            continue
        url = manifest['repository'].replace('https://github.com/', 'https://raw.githubusercontent.com/')
        url += '/' + manifest['commit'] + '/' + spec['path']
        try:
            with urllib.request.urlopen(url, timeout=60) as response:
                b = response.read()
        except urllib.error.URLError as exc:
            if not isinstance(exc.reason, ssl.SSLCertVerificationError):
                raise
            # Some macOS Python distributions lack the platform CA store.
            # curl still verifies TLS using its configured trust store.
            b = subprocess.run(['curl', '--fail', '--location', '--silent', '--show-error',
                                '--max-time', '60', url], check=True, capture_output=True).stdout
        require(hashlib.sha256(b).hexdigest() == spec['sha256'], f'{url}: source hash mismatch')
        # Publish each file only after checking the complete response.
        with tempfile.NamedTemporaryFile(dir=raw, delete=False) as f:
            f.write(b)
            tmp = Path(f.name)
        tmp.replace(dest)
    verify(raw, manifest)


def csv_rows(path):
    rows = list(csv.DictReader(io.StringIO(source_text(path))))
    require(rows and all(None not in row and None not in row.values() for row in rows),
            f'{path}: malformed CSV')
    return rows


def prepare(raw, output, manifest):
    verify(raw, manifest)
    data = parse_data(raw / 'data.ss')
    # Preserve all controls and saved parameters as line-numbered active tokens.
    # These have NOT been interpreted as a supported native model schema.
    controls = {name: Reader(raw / name).rows for name in ('control.ss', 'starter.ss', 'forecast.ss', 'ss3.par')}
    summary, = csv_rows(raw / 'summary.csv')
    require(summary['id'] == manifest['model'], 'wrong benchmark model')
    for key, expected in [('startyr', data['start_year']), ('endyr', data['end_year']),
                          ('n_seasons', data['nseasons']), ('nfleets', len(data['fleets']))]:
        require(float(summary[key]) == expected, f'benchmark/data disagreement: {key}')
    likelihood = csv_rows(raw / 'lik_tbl.csv')
    total, = [float(row['values']) for row in likelihood if row['Label'] == 'TOTAL']
    require(total == float(summary['nll']), 'benchmark objective mismatch')
    report = source_text(raw / 'Report.sso')
    require(report.startswith('#V3.30.23.1;'), 'unexpected SS3 report version')
    report_total = float(report.split('LIKELIHOOD report:2 ')[1].split()[0])
    require(total == report_total, 'Report.sso objective mismatch')
    ssb = csv_rows(raw / 'ssb.csv')
    historical = [row for row in ssb if data['start_year'] <= float(row['yr']) <= data['end_year']]
    years = [int(row['yr']) for row in historical]
    require(sorted(years) == list(range(data['start_year'], data['end_year'] + 1)), 'SSB years missing/duplicated')
    terminal, = [float(row['Value']) for row in historical if int(row['yr']) == data['end_year']]
    require(terminal == float(summary['SSB_2022']), 'terminal SSB mismatch')
    require('N_iterations: 1' in report and 'Hessian: Not requested.' in report,
            'benchmark run metadata changed')
    require('Start_parm_values_from_SS.PAR' in report and controls['starter.ss'][2]['tokens'] == ['0'],
            'benchmark initialization metadata changed')
    par_header = source_text(raw / 'ss3.par').splitlines()[0]
    par_match = re.fullmatch(r'# Number of parameters = (\d+) Objective function value = (\S+)  Maximum gradient component = (\S+)', par_header)
    require(par_match is not None, 'unrecognized saved parameter header')
    require(abs(float(par_match[2]) - total) < .001, 'saved parameter objective mismatch')
    audit = {'status': 'intake_only_not_a_quadra_fit', 'source_commit': manifest['commit'],
             'source_model': manifest['model'], 'ss3_version': '3.30.23.1',
             'dimensions': {key: data[key] for key in ('start_year', 'end_year', 'nseasons', 'nsexes', 'max_age', 'nareas')},
             'counts': {key: len(data[key]) for key in ('fleets', 'catches', 'indices', 'length_compositions', 'age_compositions')},
             'weight_compositions': len(data['size_frequency']['observations']),
             'excluded_length_rows': sum(row['values'][0] < 0 for row in data['length_compositions']),
             'benchmark': {'objective': total, 'terminal_ssb': terminal,
                           'active_parameters': int(summary['n_par_active']), 'warnings': int(summary['n_warn']),
                           'saved_parameter_objective': float(par_match[2]),
                           'saved_parameter_max_gradient': float(par_match[3]),
                           'report_iterations': 1, 'report_hessian_requested': False,
                           'initialization_conflict': 'starter selects control values; report says SS.PAR'}}
    output.mkdir(parents=True, exist_ok=True)
    for name, value in [('observations.json', data), ('uninterpreted_controls.json', controls),
                        ('intake.json', audit), ('source_manifest.json', manifest)]:
        (output / name).write_text(json.dumps(value, indent=2, allow_nan=False) + '\n')
    for name in ('summary.csv', 'lik_tbl.csv', 'ssb.csv', 'rec.csv', 'bio_age.csv'):
        csv_rows(raw / name)
        (output / ('ss3_' + name)).write_text(source_text(raw / name))
    return audit


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--fetch', action='store_true', help='fetch hash-pinned public sources')
    parser.add_argument('--source', type=Path, default=ROOT / 'data/raw')
    parser.add_argument('--output', type=Path, default=ROOT / 'build/intake')
    args = parser.parse_args()
    manifest = json.loads((ROOT / 'reference/source_manifest.json').read_text())
    if args.fetch:
        fetch(args.source, manifest)
    print(json.dumps(prepare(args.source, args.output, manifest), indent=2))


if __name__ == '__main__':
    main()

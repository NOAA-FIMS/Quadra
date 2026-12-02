#!/usr/bin/env python3
"""Compare independent predictions to SS3 printed precision; fail closed."""
import csv
import json
import math
from pathlib import Path
from intake import ROOT, csv_rows

BUILD = ROOT / 'build'


def compare():
    results = {}
    failures = []
    def check(group, predicted, token, context):
        pred, expected = float(predicted), float(token)
        # SS3 streams six significant digits and strips trailing zeros, so
        # "219" represents a rounded 219.000, not an exact integer length.
        rounding = .55 * 10 ** (math.floor(math.log10(abs(expected))) - 5) if expected else 0
        tolerance = rounding + 1e-8 + 2e-7 * abs(expected)
        error = abs(pred - expected)
        score = error / tolerance
        entry = results.setdefault(group, {'comparisons': 0, 'max_absolute_error': 0, 'max_tolerance_fraction': 0, 'worst_context': ''})
        entry['comparisons'] += 1
        entry['max_absolute_error'] = max(entry['max_absolute_error'], error)
        if score > entry['max_tolerance_fraction']:
            entry['max_tolerance_fraction'], entry['worst_context'] = score, context
        if not math.isfinite(pred) or score > 1:
            failures.append((group, context, pred, expected, tolerance))
    biology = {(r['Seas'], r['int_Age']): r for r in csv_rows(BUILD / 'reference_biology.csv')}
    for row in csv_rows(BUILD / 'biology.csv'):
        key = row['Seas'], row['int_Age']
        for name, value in row.items():
            if name not in ('Seas', 'int_Age'):
                check('biology', value, biology[key][name], f'{key}:{name}')
    curves = {(r['fleet'], r['bin']): r['predicted'] for r in csv_rows(BUILD / 'length_selectivity.csv')}
    for row in csv_rows(BUILD / 'reference_length_selectivity.csv'):
        if row['Yr'] == '2022' and row['Factor'] == 'Lsel':
            for bin in [str(5.5 + b) for b in range(331)]:
                check('length_selectivity', curves[row['Fleet'], bin], row[bin], f'{row["Fleet"]}:{bin}')
    selectivity = {(r['season'], r['fleet'], r['age']): r['predicted'] for r in csv_rows(BUILD / 'age_selectivity.csv')}
    for row in csv_rows(BUILD / 'reference_age_selectivity.csv'):
        if row['Yr'] == '2022' and row['Factor'] == 'Asel2':
            for age in range(11):
                key = row['Seas'], row['Fleet'], str(age)
                check('age_selectivity', selectivity[key], row[str(age)], str(key))
    series = {(r['Yr'], r['Seas']): r for r in csv_rows(BUILD / 'reference_series.csv') if r['Era'] == 'TIME'}
    for row in csv_rows(BUILD / 'population.csv'):
        key = row['Yr'], row['Seas']
        for name, value in row.items():
            if name not in ('Yr', 'Seas') and series[key][name] != '_':
                check('population', value, series[key][name], f'{key}:{name}')
    numbers = {(r['Yr'], r['Seas'], r['Beg/Mid']): r for r in csv_rows(BUILD / 'reference_numbers.csv') if r['Era'] == 'TIME'}
    for row in csv_rows(BUILD / 'numbers.csv'):
        key = row['Yr'], row['Seas'], row['Beg/Mid']
        for age in range(11):
            check('numbers', row[str(age)], numbers[key][str(age)], f'{key}:{age}')
    likelihood = {r['Label']: r['values'] for r in csv_rows(ROOT / 'data/raw/lik_tbl.csv')}
    for row in csv_rows(BUILD / 'likelihood.csv'):
        check('likelihood', row['predicted'], likelihood[row['component']], row['component'])
    results['passed'] = not failures
    results['failures'] = len(failures)
    (BUILD / 'comparison.json').write_text(json.dumps(results, indent=2) + '\n')
    print(json.dumps(results, indent=2))
    if failures:
        raise ValueError(f'{len(failures)} failed comparisons; first ten: {failures[:10]}')


if __name__ == '__main__': compare()

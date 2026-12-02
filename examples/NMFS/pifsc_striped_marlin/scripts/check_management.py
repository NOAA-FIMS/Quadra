#!/usr/bin/env python3
"""Compare management predictions to the pinned source, keeping MSY root precision explicit."""
import csv
import json
from intake import ROOT, source_text


def check():
    report = source_text(ROOT / 'data/raw/Report.sso')
    section = report.split('\nDERIVED_QUANTITIES report:6\n')[1]
    target = {}
    for line in section.splitlines():
        tokens = line.split()
        if len(tokens) > 1:
            try: target[tokens[0]] = float(tokens[1])
            except ValueError: pass
    references = {row['reference']: row for row in csv.DictReader((ROOT / 'build/reference_points.csv').open())}
    cases = [('unfished', 'ssb', 'SSB_unfished'), ('Btgt30', 'ssb', 'SSB_Btgt'),
             ('Btgt30', 'spr', 'SPR_Btgt'), ('Btgt30', 'annual_f', 'annF_Btgt'),
             ('Btgt30', 'yield', 'Dead_Catch_Btgt'), ('SPR30', 'ssb', 'SSB_SPR'),
             ('SPR30', 'annual_f', 'annF_SPR'), ('SPR30', 'yield', 'Dead_Catch_SPR'),
             ('MSY', 'ssb', 'SSB_MSY'), ('MSY', 'spr', 'SPR_MSY'),
             ('MSY', 'annual_f', 'annF_MSY'), ('MSY', 'yield', 'Dead_Catch_MSY')]
    comparisons = []
    for ref, key, label in cases:
        predicted, expected = float(references[ref][key]), target[label]
        # The independently converged yield-derivative root differs slightly
        # from SS3's finite Newton search. Do not disguise that as print rounding.
        rtol = 1e-5 if ref == 'MSY' else 6e-6
        error = abs(predicted - expected)
        tolerance = rtol * abs(expected) + 1e-8
        comparisons.append({'quantity': label, 'quadra': predicted, 'ss3_printed': expected,
                            'relative_tolerance': rtol, 'passed': error <= tolerance})
    row, = [r for r in csv.DictReader((ROOT / 'build/projections.csv').open()) if r['scenario'] == '2022_F' and r['year'] == '2023']
    for field, label in [('ssb', 'SSB_2023'), ('yield', 'ForeCatch_2023')]:
        predicted, expected = float(row[field]), target[label]
        comparisons.append({'quantity': label, 'quadra': predicted, 'ss3_printed': expected,
                            'relative_tolerance': 6e-6, 'passed': abs(predicted - expected) < 6e-6 * abs(expected)})
    result = {'passed': all(r['passed'] for r in comparisons), 'comparisons': comparisons,
              'benchmark_mixture_years': [2012, 2021], 'future_deviations': 0,
              'msy_note': 'independent converged yield derivative root vs SS3 finite Newton search'}
    (ROOT / 'build/management_comparison.json').write_text(json.dumps(result, indent=2) + '\n')
    if not result['passed']:
        raise ValueError([r for r in comparisons if not r['passed']])
    print(f'{len(comparisons)} reference/forecast comparisons passed.')


if __name__ == '__main__': check()

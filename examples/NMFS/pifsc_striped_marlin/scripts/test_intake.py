#!/usr/bin/env python3
"""Scientific-input safeguards and consistency checks on the pinned model."""
import copy
import json
from pathlib import Path
import tempfile
import unittest

from intake import ROOT, parse_data, prepare, source_text, verify


class IntakeTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.raw = ROOT / 'data/raw'
        cls.manifest = json.loads((ROOT / 'reference/source_manifest.json').read_text())

    def mutate(self, change):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / 'data.ss'
            path.write_text(change(source_text(self.raw / 'data.ss')))
            return parse_data(path)

    def test_pinned_intake_and_benchmark(self):
        with tempfile.TemporaryDirectory() as tmp:
            result = prepare(self.raw, Path(tmp), self.manifest)
            self.assertEqual(result['counts'], {'fleets': 16, 'catches': 4320, 'indices': 44,
                                               'length_compositions': 460, 'age_compositions': 75})
            self.assertEqual(result['weight_compositions'], 296)
            self.assertEqual(result['benchmark']['objective'], 837.225)
            self.assertEqual(result['benchmark']['terminal_ssb'], 1087.54)

    def test_hash_mismatch(self):
        manifest = copy.deepcopy(self.manifest)
        manifest['files']['data.ss']['sha256'] = '0' * 64
        with self.assertRaisesRegex(ValueError, 'hash mismatch'):
            verify(self.raw, manifest)

    def test_unimplemented_feature_rejected(self):
        with self.assertRaisesRegex(ValueError, 'unsupported setting'):
            self.mutate(lambda s: s.replace('0 #_do_tags', '1 #_do_tags'))

    def test_trailing_rows_rejected(self):
        with self.assertRaisesRegex(ValueError, 'unconsumed'):
            self.mutate(lambda s: s + '\n123\n')

    def test_truncated_composition_rejected(self):
        def change(s):
            lines = s.splitlines()
            for i, line in enumerate(lines):
                tokens = line.partition('#')[0].split()
                if len(tokens) == 69 and tokens[0] != '-9999':
                    lines[i] = ' '.join(tokens[:-1])
                    break
            return '\n'.join(lines)
        with self.assertRaisesRegex(ValueError, 'expected width 69'):
            self.mutate(change)

    def test_nonfinite_rejected(self):
        with self.assertRaisesRegex(ValueError, 'nonfinite'):
            self.mutate(lambda s: s.replace('3 3 3 3', 'nan 3 3 3', 1))

    def test_excluded_rows_and_ageing_error_preserved(self):
        d = parse_data(self.raw / 'data.ss')
        self.assertEqual(sum(r['values'][0] < 0 for r in d['length_compositions']), 311)
        self.assertEqual(d['ageing_error'][0][0]['values'], [a + .5 for a in range(11)])
        self.assertEqual(len(d['size_frequency']['bins']), 95)
        self.assertEqual(d['fleets'][14]['values'][-1], 'F16_LL.JP.2_early')


if __name__ == '__main__':
    unittest.main()

#!/usr/bin/env python3
"""Reject stale uncertainty inputs before consuming saved covariance."""
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch
import extension_runtime


class ProvenanceTests(unittest.TestCase):
    def test_current_and_stale_inputs(self):
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            (root / 'build').mkdir()
            inputs = {'fit': 'accepted-fit-hash', 'code': 'original-code-hash'}
            with patch.object(extension_runtime, 'ROOT', root), patch.object(extension_runtime, 'identity', return_value=inputs.copy()):
                extension_runtime.write_identity('uncertainty_identity.json')
                self.assertEqual(extension_runtime.verify_identity('uncertainty_identity.json'), inputs)
            for changed in ('fit', 'code'):
                stale = inputs.copy()
                stale[changed] = 'changed'
                with patch.object(extension_runtime, 'ROOT', root), patch.object(extension_runtime, 'identity', return_value=stale):
                    with self.assertRaisesRegex(ValueError, 'stale uncertainty inputs'):
                        extension_runtime.verify_identity('uncertainty_identity.json')

    def test_missing_identity(self):
        with tempfile.TemporaryDirectory() as temp:
            with patch.object(extension_runtime, 'ROOT', Path(temp)):
                with self.assertRaises(FileNotFoundError):
                    extension_runtime.verify_identity('uncertainty_identity.json')


if __name__ == '__main__': unittest.main()

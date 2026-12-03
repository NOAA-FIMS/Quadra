#!/usr/bin/env python3
import unittest
from unittest.mock import patch
from run_extensions import digest, verify_curvature


class IdentityTests(unittest.TestCase):
    def test_current_identity(self):verify_curvature()
    def reject(self,match):
        with patch('run_extensions.digest',side_effect=lambda p:'changed' if match(p) else digest(p)):
            with self.assertRaises(ValueError):verify_curvature()
    def test_changed_fit(self):self.reject(lambda p:p.name=='fitted_parameters.csv')
    def test_changed_input(self):self.reject(lambda p:p.name=='model_input.txt')
    def test_changed_worker(self):self.reject(lambda p:p.name=='curvature_worker')


if __name__=='__main__':unittest.main()

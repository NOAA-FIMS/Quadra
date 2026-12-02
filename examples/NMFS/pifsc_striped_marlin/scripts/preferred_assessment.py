#!/usr/bin/env python3
"""Revalidate the retained preferred checkpoint; rebuild covariance and forecasts."""
import hashlib
import json
from pathlib import Path
import subprocess
from intake import ROOT


def main():
    source = ROOT / 'reference/refinement/preferred'
    output = ROOT / 'build/preferred_assessment'
    output.mkdir(parents=True, exist_ok=True)
    fit, coordinates = source / 'parameters.csv', source / 'coordinates.csv'
    covariance = output / 'covariance.csv'
    def run(*args):
        subprocess.run([str(a) for a in args], cwd=ROOT, check=True)
    run('python3', 'scripts/refinement_curvature.py', '--fit', fit,
        '--coordinates', coordinates, '--output', output)
    run('Rscript', 'scripts/analyze_refinement.R', output)
    run('./build/refine_fit', 'verify', fit, covariance, output / 'verified', coordinates)
    run('./build/forecast_uncertainty', fit, covariance, output, 20000, coordinates)
    run('Rscript', 'scripts/check_refinement.R', output, output)
    inputs = [fit, coordinates, covariance, ROOT / 'build/model_input.txt']
    identity = {str(p.relative_to(ROOT)): hashlib.sha256(p.read_bytes()).hexdigest() for p in inputs}
    (output / 'assessment_identity.json').write_text(json.dumps(identity, indent=2) + '\n')
    print(f'Preferred checkpoint, curvature and predictive checks passed: {output}')


if __name__ == '__main__':
    main()

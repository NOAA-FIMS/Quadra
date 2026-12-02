#!/usr/bin/env python3
"""Optional base-R chart with an input identity to prevent retaining stale plots."""
import json
import subprocess
from intake import ROOT
from extension_runtime import digest


def main():
    before = digest(ROOT / 'build/projections.csv')
    subprocess.run(['Rscript', 'scripts/plot_projections.R'], cwd=ROOT, check=True)
    if before != digest(ROOT / 'build/projections.csv'):
        raise ValueError('projection data changed while plotting')
    identity = {'projections': before, 'plot_source': digest(ROOT / 'scripts/plot_projections.R')}
    (ROOT / 'build/plot_identity.json').write_text(json.dumps(identity, indent=2) + '\n')


if __name__ == '__main__': main()

#!/usr/bin/env python3
"""Calculate and validate both Hessian steps against one unchanged fitted model."""
import subprocess
from intake import ROOT
from extension_runtime import identity, write_identity, verify_identity


def main():
    (ROOT / 'build/uncertainty_identity.json').unlink(missing_ok=True)
    before = identity()
    write_identity('curvature_started_identity.json', before)
    subprocess.run(['./build/diagnostics', 'curvature'], cwd=ROOT, check=True)
    verify_identity('curvature_started_identity.json')
    subprocess.run(['./build/diagnostics', 'analyze'], cwd=ROOT, check=True)
    verify_identity('curvature_started_identity.json')
    write_identity('uncertainty_identity.json', before)


if __name__ == '__main__': main()

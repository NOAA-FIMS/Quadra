#!/usr/bin/env python3
"""Check value/gradient invariance of the alternate-start coordinate map."""
from concurrent.futures import ThreadPoolExecutor
import json
import re
import subprocess
from intake import ROOT
from extension_runtime import digest, verify_identity


def main():
    verify_identity('uncertainty_identity.json')
    def check(seed):
        result = subprocess.run(['./build/local_start', str(seed), 'check'], cwd=ROOT,
                                text=True, capture_output=True, check=True)
        match = re.search(r'Rescaling chain-rule error (\S+)', result.stdout)
        if not match:
            raise ValueError('missing rescaling test result')
        return {'seed': seed, 'gradient_chain_error_norm': float(match[1])}
    with ThreadPoolExecutor(max_workers=3) as pool:
        rows = list(pool.map(check, [17, 41, 93]))
    result = {'passed': True, 'checks': rows, 'covariance_sha256': digest(ROOT / 'build/coordinate_covariance.csv')}
    verify_identity('uncertainty_identity.json')
    (ROOT / 'build/scaling_check.json').write_text(json.dumps(result, indent=2) + '\n')
    print(json.dumps(result, indent=2))


if __name__ == '__main__': main()

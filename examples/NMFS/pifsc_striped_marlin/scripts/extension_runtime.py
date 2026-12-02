"""Content identities for local curvature, starts, and derived uncertainty."""
import hashlib
import json
from pathlib import Path
from intake import ROOT


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def identity():
    repo = ROOT.parents[2]
    files = [ROOT / 'build/model_input.txt', ROOT / 'build/fitted_parameters.csv',
             ROOT / 'build/fit_attempt.json', ROOT / 'build/diagnostics']
    files += sorted((ROOT / 'include/marlin').glob('*.hpp'))
    files += [ROOT / 'src/diagnostics.cpp', repo / 'core/optimizer.hpp',
              repo / 'core/had_quadra.hpp', repo / 'core/autodiff/model_gradient.hpp']
    return {str(path.relative_to(repo)): digest(path) for path in files}


def write_identity(name, value=None):
    (ROOT / 'build' / name).write_text(json.dumps(identity() if value is None else value, indent=2) + '\n')


def verify_identity(name):
    recorded = json.loads((ROOT / 'build' / name).read_text())
    current = identity()
    if recorded != current:
        changed = sorted(k for k in current if current[k] != recorded.get(k))
        raise ValueError(f'stale uncertainty inputs: {changed}')
    return recorded

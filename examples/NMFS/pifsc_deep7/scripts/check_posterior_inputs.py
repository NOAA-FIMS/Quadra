"""Require the accepted model, mode and original-backend reference before sampling."""
import hashlib
import json
import sys
from pathlib import Path
root = Path(__file__).resolve().parents[1]
for phase in ['intake','baseline','native']:
    directory = root/'reference'/phase
    manifest = json.loads((directory/'manifest.json').read_text())
    for key,base in [('source_sha256',root),('artifact_sha256',directory)]:
        for name,digest in manifest[key].items():
            path = base/name
            if not path.exists() or hashlib.sha256(path.read_bytes()).hexdigest()!=digest:
                raise SystemExit(f'Accepted {phase} input changed or missing: {name}')
if '--oracle' in sys.argv:
    intake = json.loads((root/'reference/intake/manifest.json').read_text())
    for path,digest in [(root/'build/jbinput.rds',intake['jbinput_sha256']),
                        (root/'build/JABBA.jags',intake['generated_model_sha256'])]:
        if not path.exists() or hashlib.sha256(path.read_bytes()).hexdigest()!=digest:
            raise SystemExit(f'Original oracle input changed or missing: {path}; run make prepare')
print('Verified accepted intake, JAGS reference and native fit artifacts')

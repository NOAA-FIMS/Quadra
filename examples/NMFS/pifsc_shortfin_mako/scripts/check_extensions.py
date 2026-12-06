"""Require exactly the inputs accepted by the recorded extension validation."""
import hashlib
import json
from pathlib import Path
root = Path(__file__).resolve().parents[1]
manifest = json.loads((root/'reference/extensions/manifest.json').read_text())
for section, base in [('source_sha256', root), ('raw_artifact_sha256', root/'build/extensions')]:
    for name, digest in manifest[section].items():
        p = base/name
        if not p.exists() or hashlib.sha256(p.read_bytes()).hexdigest() != digest:
            raise SystemExit(f'Extension input changed or missing: {name}; run make record-extensions')
print('Verified accepted extension inputs')

"""Verify immutable upstream snapshots and, optionally, accepted posterior inputs."""
import hashlib
import json
import sys
from pathlib import Path

root = Path(__file__).resolve().parents[1]
count = 0
for name in ['source_manifest.json', 'extensions_source_manifest.json']:
    path = root / 'reference' / name
    if not path.exists():
        continue
    for item in json.loads(path.read_text())['files']:
        source = root / 'reference/upstream' / item['path']
        if hashlib.sha256(source.read_bytes()).hexdigest() != item['sha256']:
            raise SystemExit(f'Upstream checksum mismatch: {item["path"]}')
        count += 1
if '--posterior' in sys.argv:
    manifest = json.loads((root / 'reference/posterior/manifest.json').read_text())
    for name, expected in manifest['raw_artifacts_sha256'].items():
        path = root / 'build' / name
        if not path.exists() or hashlib.sha256(path.read_bytes()).hexdigest() != expected:
            raise SystemExit(f'Accepted posterior input missing or changed: {name}; '
                             'run make record-posterior before extending new draws')
    path = root / 'build/model_input.txt'
    if hashlib.sha256(path.read_bytes()).hexdigest() != manifest['source_sha256']['build/model_input.txt']:
        raise SystemExit('Prepared model input differs from the accepted posterior')
print(f'Verified {count} upstream source files')

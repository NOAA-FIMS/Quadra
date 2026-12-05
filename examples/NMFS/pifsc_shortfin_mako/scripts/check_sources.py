"""Verify the immutable upstream snapshots before preparing observations."""
import hashlib
import json
from pathlib import Path
root = Path(__file__).resolve().parents[1]
manifest = json.loads((root / 'reference/source_manifest.json').read_text())
for item in manifest['files']:
    path = root / 'reference/upstream' / item['path']
    if hashlib.sha256(path.read_bytes()).hexdigest() != item['sha256']:
        raise SystemExit(f'Upstream checksum mismatch: {item["path"]}')
print(f'Verified {len(manifest["files"])} upstream source files')

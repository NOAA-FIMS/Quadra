"""Fetch pinned public Deep 7/JABBA sources, preserving bytes and verifying hashes."""
import argparse
import hashlib
import json
import subprocess
from pathlib import Path

root = Path(__file__).resolve().parents[1]
parser = argparse.ArgumentParser()
parser.add_argument('--fetch', action='store_true')
args = parser.parse_args()
manifest = json.loads((root/'reference/source_manifest.json').read_text())
count = 0
for source in manifest['sources']:
    for item in source['files']:
        path = root/'data/raw'/source['namespace']/item['path']
        if path.exists():
            if hashlib.sha256(path.read_bytes()).hexdigest() != item['sha256']:
                raise SystemExit(f'Refusing changed upstream file: {path}')
        elif args.fetch:
            url = source['repository'].replace('https://github.com/', 'https://raw.githubusercontent.com/')
            url += '/'+source['commit']+'/'+item['path']
            result = subprocess.run(['curl','--fail','--location','--silent','--show-error',url],
                                    check=True,capture_output=True)
            if hashlib.sha256(result.stdout).hexdigest() != item['sha256']:
                raise SystemExit(f'Download checksum mismatch: {item["path"]}')
            path.parent.mkdir(parents=True,exist_ok=True)
            path.write_bytes(result.stdout)
        else:
            raise SystemExit(f'Missing upstream input: {path}; run make fetch')
        count += 1
print(f'Verified {count} pinned upstream files')

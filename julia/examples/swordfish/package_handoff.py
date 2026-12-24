#!/usr/bin/env python3
"""Make a local source-and-input ZIP for a recipient; does not send or publish it."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess
import zipfile

ROOT = Path(__file__).resolve().parents[3]
PAYLOAD = ["Project.toml","src","julia/native","julia/examples/swordfish","core","external","include",
           "interface","math","model","LICENSE","NOAA_NOTICE.md","THIRD_PARTY_NOTICE.md",
           "README.md","CHANGELOG.md","examples/NMFS/pifsc_swordfish/include",
           "examples/NMFS/pifsc_swordfish/docs","examples/NMFS/pifsc_swordfish/README.md"]
SKIP_DIRS = {"__pycache__","node_modules","CMakeFiles","build"}
SKIP_SUFFIXES = {".pyc",".pyo",".o",".so",".dylib",".dll",".exe",".a"}
BINARY_MAGIC = {b'\x7fELF',b'\xcf\xfa\xed\xfe',b'\xfe\xed\xfa\xcf',b'\xce\xfa\xed\xfe',b'\xca\xfe\xba\xbe'}


def build(input_path, output, reference):
    input_path,output = input_path.resolve(),output.resolve()
    if output.exists(): raise ValueError("Use a new ZIP filename; existing handoffs are not overwritten")
    data = input_path.read_bytes()
    document = json.loads(data)
    if document.get("schema") != "quadra.swordfish.v1": raise ValueError("Expected normalized swordfish JSON")
    files = {}
    for entry in PAYLOAD:
        source = ROOT / entry
        if not source.exists(): raise ValueError(f"Missing source payload: {entry}")
        candidates = [source] if source.is_file() else sorted(p for p in source.rglob('*') if p.is_file())
        for path in candidates:
            relative = path.relative_to(ROOT)
            if any(part.startswith('.') or part in SKIP_DIRS for part in relative.parts): continue
            if path.suffix.lower() in SKIP_SUFFIXES: continue
            if not path.resolve().is_relative_to(ROOT): raise ValueError(f"Payload leaves source tree: {relative}")
            content = path.read_bytes()
            if content[:4] in BINARY_MAGIC or content[:2] == b'MZ': continue
            files[relative.as_posix()] = content
    files['README_FIRST.md'] = (ROOT/'julia/examples/swordfish/QUICKSTART.md').read_bytes().replace(
        b'[example guide](README.md)', b'[example guide](julia/examples/swordfish/README.md)')
    files['examples/NMFS/pifsc_swordfish/build/native/swordfish.json'] = data
    reference_included = False
    if reference is not None:
        reference = reference.resolve()
        original = (reference/'model_input.json').read_bytes()
        if hashlib.sha256(original).digest() != hashlib.sha256(data).digest():
            raise ValueError("Reference report used a different input; select matching reference or omit it")
        for name in ['assessment.pdf','assessment.html','report_checks.json']:
            files['reference/'+name] = (reference/name).read_bytes()
        reference_included = True
    try:
        revision = subprocess.check_output(['git','-C',str(ROOT),'rev-parse','HEAD'],stderr=subprocess.DEVNULL,text=True).strip()
        dirty = bool(subprocess.check_output(['git','-C',str(ROOT),'status','--porcelain'],text=True).strip())
    except (OSError,subprocess.CalledProcessError): revision,dirty = 'unavailable',True
    manifest = {'format':'quadra.swordfish.source-handoff.v1','source_base_commit':revision,
        'includes_local_working_tree_changes':dirty,'input_sha256':hashlib.sha256(data).hexdigest(),
        'input_schema':document['schema'],'reference_reports_included':reference_included,
        'entry_point':'julia/examples/swordfish/run.jl',
        'files':{name:hashlib.sha256(content).hexdigest() for name,content in sorted(files.items())},
        'notes':'Focused source snapshot; no .git, virtual environments, precompiled libraries or dependency downloads included.'}
    files['HANDOFF_MANIFEST.json'] = (json.dumps(manifest,indent=2)+'\n').encode()
    output.parent.mkdir(parents=True,exist_ok=True)
    with zipfile.ZipFile(output,'x',compression=zipfile.ZIP_DEFLATED,compresslevel=6) as archive:
        for name,content in sorted(files.items()): archive.writestr('QuadraSwordfish/'+name,content)
    print(f'Created {output} ({output.stat().st_size/1024/1024:.1f} MiB; {len(files)} files)')
    return output


if __name__ == '__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input',type=Path,default=ROOT/'examples/NMFS/pifsc_swordfish/build/native/swordfish.json')
    parser.add_argument('--output',type=Path,required=True)
    parser.add_argument('--reference',type=Path,help='Optional completed bundle with matching input')
    args=parser.parse_args();build(args.input,args.output,args.reference)

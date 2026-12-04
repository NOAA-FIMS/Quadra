#!/usr/bin/env python3
"""Record completed native CLI and model regression checks without replacing historical fits."""
import csv
import hashlib
import json
from pathlib import Path
import shutil

REPO=Path(__file__).resolve().parents[1]


def main():
    shared=[REPO/'utilities'/name for name in ['assessment_cli.hpp','ss3_reader.hpp','test_ss3_converters.py','record_ss3_conversion_checks.py','third_party/picosha2.h']]
    digest=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
    for case,executable,npar in [('pifsc_striped_marlin','striped_marlin',223),('pifsc_uku','uku',465)]:
        root=REPO/'examples/NMFS'/case;build=root/'build';out=root/'reference/native_conversion';out.mkdir(parents=True,exist_ok=True)
        cli=json.loads((build/'native_cli_check.json').read_text());regression=json.loads((build/'comparison.json').read_text())
        assert cli['passed'] and cli['count']==31 and regression['passed']
        with (build/'gradient_check.csv').open() as f:g=list(csv.DictReader(f))
        assert len(g)==npar and all(float(r['error'])<=float(r['tolerance']) for r in g)
        comparisons=regression.get('comparisons') or sum(v.get('comparisons',0) for v in regression.values() if isinstance(v,dict))
        summary={'passed':True,'standalone_cli_checks':cli['count'],'model_comparisons':comparisons,'derivative_checks':len(g),'native_cli':cli,
                 'build_note':'Also built from source-only temporary directories, with no data/reference/build files and PYTHON=/nonexistent.'}
        (out/'validation.json').write_text(json.dumps(summary,indent=2)+'\n')
        (out/'README.md').write_text(f'''# Native conversion validation

The standalone C++ converter passed **31 CLI checks**. The original model
regression also passed **{comparisons:,} SS3 comparisons** and **{npar} centered
derivative checks**. Both executables were additionally built from source-only
temporary directories with no input/reference files and `PYTHON=/nonexistent`.

The CLI harness copies the executable into an isolated directory with an empty
PATH and renamed SS3 sources. It checks complete native parity against the
independent Python preparation, saved-checkpoint evaluation/gradients/fitting,
literal-control starts, source removal and native relocation, input/output hashes,
overwrite guards, malformed saved blocks, unsupported control settings, changed
observations, and rejected-fit publication. Source inputs remain unchanged.

Reproduce from the repository root with:

```bash
make -C examples/NMFS/{case} test test-native-cli
```

These tests need the complete benchmark bundle for their independent oracle.
The production converter and native evaluator do not need Python, SS3 reports,
reference fixtures, or the repository tree. See [NATIVE_INPUT.md](../../NATIVE_INPUT.md)
for the supported layout, native text schema and initialization semantics.

Prior fit, covariance and projection reports remain historical numerical evidence
for their recorded implementation versions. This directory records the new
conversion interface separately; mathematical model kernels are unchanged.
`provenance.json` binds the converter sources, model sources, original inputs,
compiled executable and this validation summary by SHA-256.
''')
        code=shared+[root/'src'/f'{executable}.cpp',root/'Makefile']+list((root/'include').rglob('*.hpp'))
        sources=[root/'data/raw/data.ss',root/'data/raw/control.ss',root/('data/raw/ss3.par' if npar==223 else 'reference/ss3/ss.par')]
        manifest={'implementation':{str(p.relative_to(REPO)):digest(p) for p in sorted(code)},
                  'inputs':{str(p.relative_to(REPO)):digest(p) for p in sources},'executable_sha256':digest(build/executable),
                  'artifacts':{p.name:digest(p) for p in out.iterdir() if p.name!='provenance.json'},
                  'regression_result_sha256':digest(build/'comparison.json'),'gradient_result_sha256':digest(build/'gradient_check.csv')}
        (out/'provenance.json').write_text(json.dumps(manifest,indent=2)+'\n');print(f'Recorded native conversion checks: {out}')


if __name__=='__main__':main()

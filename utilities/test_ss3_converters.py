#!/usr/bin/env python3
"""Independent parity and isolated CLI checks for the marlin/uku C++ converters."""
import argparse
import hashlib
import json
import math
import os
from pathlib import Path
import re
import shutil
import subprocess
import tempfile

REPO=Path(__file__).resolve().parents[1]


def native(path,case):
    tokens=iter(path.read_text().split())
    def take(n):return [next(tokens) for _ in range(n)]
    def scalar():return int(next(tokens))
    def vector():return list(map(float,take(scalar())))
    magic=next(tokens);count=scalar();params=[]
    for _ in range(count):
        name=next(tokens);v=list(map(float,take(4)))
        params.append([name,*v] if case=='marlin' else [name,v[2],v[0],v[1],v[3]])
    out={'parameters':params,'schema':magic}
    if case=='marlin':
        for key in ['mortality','recruitment','length_bins','weight_bins']:out[key]=vector()
        out['selection']=[list(map(int,take(3))) for _ in range(16)]
        out['f_mapping']=sorted([list(map(int,take(4))) for _ in range(scalar())])
        for key in ['catches','indices','lengths','ages','weights','length_controls','age_controls','age_error','variance']:out[key]=[vector() for _ in range(scalar())]
        assert scalar()==999
    else:
        for key,width in [('catches',5),('indices',5),('weights',39)]:
            assert next(tokens)==key;out[key]=[list(map(float,take(width))) for _ in range(scalar())]
        assert next(tokens)=='weight_bins';out['weight_bins']=list(map(float,take(scalar())))
    assert list(tokens)==[]
    return out


def main():
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('case',choices=['marlin','uku']);a=parser.parse_args()
    root=REPO/'examples/NMFS'/('pifsc_striped_marlin' if a.case=='marlin' else 'pifsc_uku')
    program=root/'build'/('striped_marlin' if a.case=='marlin' else 'uku')
    par=root/('data/raw/ss3.par' if a.case=='marlin' else 'reference/ss3/ss.par')
    expected=837.224994227317 if a.case=='marlin' else 359.196157505893
    tests=[]
    def passed(name):tests.append(name)
    with tempfile.TemporaryDirectory(prefix='quadra converter ') as directory:
        work=Path(directory);binary=work/'assessment';shutil.copy2(program,binary)
        data=work/'renamed data.dat';control=work/'renamed control.ctl';saved=work/'renamed parameters.par'
        shutil.copy2(root/'data/raw/data.ss',data);shutil.copy2(root/'data/raw/control.ss',control);shutil.copy2(par,saved)
        env={**os.environ,'PATH':'','PYTHONPATH':''}
        def run(*args,code=0):
            r=subprocess.run([str(binary),*map(str,args)],cwd=work,env=env,capture_output=True,text=True,timeout=180)
            assert r.returncode==code,(args,r.returncode,r.stdout[-1200:],r.stderr[-1200:])
            return r
        def conversion(output,*,d=data,c=control,p=saved,code=0,extra=()):
            argv=['--data',d,'--control',c,'--output',output,'--convert-ss3']
            if p is not None:argv+=['--parameters',p]
            return run(*argv,*extra,code=code)
        run('--help');passed('help_without_runtime_dependencies')
        output=work/'saved.native';conversion(output);passed('renamed_sources_arbitrary_option_order')
        converted=native(output,a.case);oracle=native(root/'build/model_input.txt',a.case)
        assert converted==oracle;passed('complete_native_parity_with_independent_python_preparation')
        meta=json.loads(Path(str(output)+'.provenance.json').read_text())
        assert meta['native_sha256']==hashlib.sha256(output.read_bytes()).hexdigest()
        for key,path in [('data',data),('control',control),('parameters',saved)]:assert meta['sources'][key]['sha256']==hashlib.sha256(path.read_bytes()).hexdigest()
        passed('source_and_output_sha256')
        source_bytes={p:p.read_bytes() for p in [data,control,saved]}
        for mode in ['evaluate','gradient','fit']:
            prefix=work/('saved_'+mode);run('--mode',mode,'--input',output,'--output',prefix)
            result=json.loads(Path(str(prefix)+'.result.json').read_text());assert result['accepted'] and abs(result['objective']-expected)<2e-6
            if mode=='fit':assert result['gradient_norm']<=1e-4
            passed('isolated_native_'+mode)
        # Native input alone is sufficient: move it away and remove every SS3 source.
        relocated=work/'relocated';relocated.mkdir();shutil.copy2(output,relocated/'only.native')
        for p in [data,control,saved]:p.unlink()
        run('--input',relocated/'only.native','--mode','evaluate','--output',relocated/'result')
        assert not (work/'build').exists();passed('native_evaluation_without_sources_reports_python_or_benchmark')
        for p,contents in source_bytes.items():p.write_bytes(contents)
        literal=work/'control.native';conversion(literal,p=None);cp=native(literal,a.case)['parameters'];lo,hi=(18,100) if a.case=='marlin' else (19,106)
        assert all(r[1]==0 for r in cp[lo:hi]);assert all(math.isfinite(r[1]) for r in cp)
        assert json.loads(Path(str(literal)+'.provenance.json').read_text())['initialization']=='control_values_zero_deviations'
        run('--input',literal,'--mode','evaluate','--output',work/'literal_eval');passed('literal_control_starts_and_zero_deviations')
        before=output.read_bytes();conversion(output,code=1);assert output.read_bytes()==before;passed('conversion_output_overwrite_rejected')
        prefix=work/'saved_evaluate';before=Path(str(prefix)+'.result.json').read_bytes();run('--input',output,'--output',prefix,'--mode','evaluate',code=1);assert Path(str(prefix)+'.result.json').read_bytes()==before;passed('runtime_output_overwrite_rejected')
        bad=work/'bad_input';bad.write_text('UKU1 496\n');run('--input',bad,'--output',work/'bad_eval','--mode','evaluate',code=1);assert not (work/'bad_eval.result.json').exists();passed('malformed_native_input_rejected_before_output')
        for name,args in [('missing_value',['--input']),('unknown',['--unknown','x']),('duplicate',['--input',output,'--input',output,'--output',work/'dup']),('nonfinite_limit',['--input',output,'--output',work/'nan','--gradient-tolerance','nan']),('fractional_iterations',['--input',output,'--output',work/'frac','--max-iterations','1.5']),('mixed_modes',['--convert-ss3','--data',data,'--control',control,'--input',output,'--output',work/'mix'])]:
            run(*args,code=1);passed('invalid_cli_'+name)
        def option(text,marker,column,value):
            lines=text.splitlines()
            for i,line in enumerate(lines):
                if marker.lower() in line.lower():
                    tokens=line.split('#')[0].split()
                    if len(tokens)>column:
                        tokens[column]=str(value);lines[i]=' '.join(tokens);return '\n'.join(lines)+'\n'
            raise AssertionError('test control marker missing: '+marker)
        for name,which,alter in [
            ('truncated_data',data,lambda t:t[:t.rfind('999')]),
            ('nonfinite_data',data,lambda t:t.replace('1952' if a.case=='marlin' else '1948','nan',1)),
            ('trailing_data',data,lambda t:t+'\n42\n'),
            ('trailing_control',control,lambda t:t+'\n42\n'),
            ('unsupported_maturity',control,lambda t:option(t,'maturity_option',0,2)),
            ('unsupported_active_prior',control,lambda t:option(t,'#_SR_LN(R0)' if a.case=='marlin' else '# SR_LN(R0)',5,6)),
            ('missing_saved_block',saved,lambda t:t.replace('# F_rate[1]:','# missing_rate[1]:',1)),
            ('duplicate_saved_block',saved,lambda t:t+'\n# MGparm[1]:\n1\n'),
            ('extra_saved_block',saved,lambda t:t+'\n# unexpected_block:\n1\n'),
            ('bad_checksum',saved,lambda t:re.sub(r'(# checksum999:\s*\n)[^\n]+',lambda m:m[1]+'998',t)),
        ]:
            altered=work/('altered_'+name);altered.write_text(alter(which.read_text()))
            dest=work/(name+'.native');kwargs={'d' if which==data else 'c' if which==control else 'p':altered}
            conversion(dest,code=1,**kwargs);assert not dest.exists() and not Path(str(dest)+'.provenance.json').exists();passed('reject_'+name)
        # Changed observations are converted from the supplied source, not a pinned fixture.
        lines=data.read_text().splitlines();changed=False
        for i,line in enumerate(lines):
            tokens=line.split('#')[0].split()
            if len(tokens)==5:
                try:v=list(map(float,tokens))
                except ValueError:continue
                if v[0]>=1952 and v[0]<=2022 and v[1]==1 and v[2]==1 and v[3]>0:
                    v[3]*=1.1;lines[i]=' '.join(format(x,'.17g') for x in v);changed=True;break
        assert changed
        changed_data=work/'changed.dat';changed_data.write_text('\n'.join(lines)+'\n');dest=work/'changed.native';conversion(dest,d=changed_data)
        run('--input',dest,'--output',work/'changed_eval','--mode','evaluate');result=json.loads((work/'changed_eval.result.json').read_text());assert abs(result['objective']-expected)>1e-6;passed('changed_observation_changes_objective')
        failure=work/'failed_fit';run('--input',output,'--output',failure,'--mode','fit','--max-iterations','1','--gradient-tolerance','1e-14',code=2)
        assert not Path(str(failure)+'.parameters.csv').exists() and not json.loads(Path(str(failure)+'.result.json').read_text())['accepted'];passed('unsuccessful_fit_does_not_publish_parameters')
        assert all(p.read_bytes()==contents for p,contents in source_bytes.items());passed('source_files_unchanged')
    result={'passed':True,'case':a.case,'checks':tests,'count':len(tests),'saved_checkpoint_objective':expected}
    (root/'build/native_cli_check.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result,indent=2))


if __name__=='__main__':main()

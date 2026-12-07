"""Build an isolated macOS JAGS 4.3.2 CLI; no system installation or R packages."""
import argparse
import hashlib
import json
import os
import platform
import subprocess
from pathlib import Path

parser = argparse.ArgumentParser()
parser.add_argument('--inspect-existing', action='store_true')
args = parser.parse_args()
root = Path(__file__).resolve().parents[1]
if platform.system() != 'Darwin':
    raise SystemExit('This helper targets macOS; provide an installed JAGS using make JAGS=/path/to/jags')
url = 'https://downloads.sourceforge.net/project/mcmc-jags/JAGS/4.x/Source/JAGS-4.3.2.tar.gz'
expected = '871f556af403a7c2ce6a0f02f15cf85a572763e093d26658ebac55c4ab472fc8'
work = root/'build/tools-src';work.mkdir(parents=True,exist_ok=True)
archive = work/'JAGS-4.3.2.tar.gz'
if not archive.exists():
    download = subprocess.run(['curl','--fail','--location','--silent','--show-error',url],check=True,capture_output=True)
    if hashlib.sha256(download.stdout).hexdigest()!=expected:
        raise SystemExit('JAGS download checksum mismatch')
    archive.write_bytes(download.stdout)
if hashlib.sha256(archive.read_bytes()).hexdigest()!=expected:
    raise SystemExit('JAGS archive checksum mismatch')
src = work/'JAGS-4.3.2'
if not src.exists():
    subprocess.run(['/usr/bin/tar','-xzf',str(archive),'-C',str(work)],check=True)
prefix = (root/'build/tools').resolve()
env = dict(os.environ,CC='/usr/bin/clang',CXX='/usr/bin/clang++',
           ac_cv_f77_mangling='lower case, underscore, no extra underscore')
configure = ['./configure','--prefix='+str(prefix),
             '--with-blas=-framework Accelerate','--with-lapack=-framework Accelerate']
if not args.inspect_existing:
    with (work/'configure.log').open('w') as log:
        subprocess.run(configure,cwd=src,env=env,stdout=log,stderr=subprocess.STDOUT,check=True)
    # GLM is optional and requires a Fortran compiler. The Deep 7 baseline uses
    # only the unmodified default basemod and bugs modules; omit GLM from the build.
    p = src/'src/modules/Makefile'
    p.write_text(p.read_text().replace('SUBDIRS = base bugs msm mix lecuyer glm dic',
                                      'SUBDIRS = base bugs msm mix lecuyer dic'))
    p = src/'src/terminal/Makefile'
    p.write_text(''.join(line for line in p.read_text().splitlines(keepends=True)
                         if '/modules/glm/glm.la' not in line))
    for command,name in [(['make','-j4'],'build.log'),(['make','install'],'install.log')]:
        with (work/name).open('w') as log:
            subprocess.run(command,cwd=src,env=env,stdout=log,stderr=subprocess.STDOUT,check=True)
probe = subprocess.run([str(prefix/'bin/jags')],input='exit\n',capture_output=True,text=True,check=True)
if not all(x in probe.stdout for x in ['JAGS 4.3.2','basemod: ok','bugs: ok']):
    raise SystemExit('JAGS runtime probe failed')
actual_configure = subprocess.check_output([str(src/'config.status'),'--config'],cwd=src,text=True).strip()
manifest = {'version':'4.3.2','source_url':url,'source_sha256':expected,
            'configure':actual_configure,'runtime_probe':probe.stdout,'fortran_symbol_convention':env['ac_cv_f77_mangling'],
            'excluded_optional_module':'glm','default_loaded_modules':['basemod','bugs'],
            'platform':platform.platform(),
            'runtime_sha256':{p:hashlib.sha256((prefix/p).read_bytes()).hexdigest() for p in
            ['bin/jags','libexec/jags-terminal','lib/libjags.4.dylib','lib/JAGS/modules-4/basemod.so','lib/JAGS/modules-4/bugs.so']}}
(root/'build/runtime_manifest.json').write_text(json.dumps(manifest,indent=2)+'\n')
print('Verified isolated JAGS reference CLI at',prefix/'bin/jags')

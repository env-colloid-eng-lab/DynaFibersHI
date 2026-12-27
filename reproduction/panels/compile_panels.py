"""Add orientation and event observers to the original vector build in a temporary directory."""
from pathlib import Path
import argparse, subprocess, sys, tempfile, shutil
HERE = Path(__file__).resolve().parent
PREV = HERE.parent
sys.path.insert(0,str(PREV))
from build import change

def compile_panels(exe, fast=False, check=False, verify=False):
    with tempfile.TemporaryDirectory() as t:
        repo=Path(t)
        scripts=repo/'reproduction'
        scripts.mkdir()
        dyn=repo/'DynaColloids'
        shutil.copytree(PREV.parent/'DynaColloids'/'src',dyn/'src')
        shutil.copy(PREV.parent/'DynaColloids'/'Makefile',dyn)
        for name in ('build.py','row.inc'):
            shutil.copy(PREV/name,scripts/name)
        obs=(PREV/'observe.inc').read_text()
        obs=change(obs,'        state=0d0','        prev=0d0\n        state=0d0')
        obs=change(obs,'        q=q+', '        call collect_panel(j,p,prev(j,:),state(j))\n        q=q+')
        (scripts/'observe.inc').write_text(obs+'\n'+(HERE/'collect.inc').read_text())
        if verify:
            (dyn/'verify').touch()
        if fast or verify:
            from accelerated import install
            install(dyn, scripts)
        subprocess.run([sys.executable,str(scripts/'build.py'),str(exe.resolve()),'vector']
                       +(['--check'] if check else []),check=True)

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('exe',type=Path)
    p.add_argument('--fast',action='store_true')
    p.add_argument('--check',action='store_true')
    p.add_argument('--verify',action='store_true')
    compile_panels(**vars(p.parse_args()))

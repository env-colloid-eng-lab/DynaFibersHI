"""Build the previous vector profile in a private directory, with extra observers."""
import argparse
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
PREV = HERE.parent
sys.path.insert(0, str(PREV))
from build import change


def compile_observer(exe, check=False):
    with tempfile.TemporaryDirectory() as tmp:
        repo = Path(tmp)
        stage = repo / 'reproduction'
        stage.mkdir()
        for f in ('build.py', 'row.inc', 'observe.inc'):
            shutil.copy(PREV/f, stage/f)
        dyn = repo/'DynaColloids'
        shutil.copytree(PREV.parent/'DynaColloids'/'src', dyn/'src')
        shutil.copy(PREV.parent/'DynaColloids'/'Makefile', dyn)
        path = dyn/'src'/'main.f90'
        src = path.read_text()
        src = change(src, 'integer :: i         ! auxiliary integer',
                     'real*8 :: stress_before(3)\ninteger :: i         ! auxiliary integer')
        src = change(src, 't_dump = 0.0d0; t_plt_freq', """open(975,file='initial.bin',form='unformatted',access='stream',status='new')
write(975) x,x_rod
close(975)
t_dump = 0.0d0; t_plt_freq""")
        src = change(src, '    ! + STOCHASTICITY AND HI', """    call comp_stress()
    stress_before=[Sigma(1,3)/gamma, Sigma(1,1)-Sigma(3,3), Sigma(2,2)-Sigma(3,3)]
    ! + STOCHASTICITY AND HI""")
        path.write_text(src)
        obs = stage/'observe.inc'
        src = change(obs.read_text(), 'end subroutine measure_step',
                     '    call extra_step()\nend subroutine measure_step')
        obs.write_text(src + '\n' + (HERE/'extra.inc').read_text())
        subprocess.run([sys.executable, str(stage/'build.py'), str(exe.resolve()), 'vector']
                       + (['--check'] if check else []), check=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('exe', type=Path)
    parser.add_argument('--check', action='store_true')
    arg = parser.parse_args()
    compile_observer(arg.exe, arg.check)

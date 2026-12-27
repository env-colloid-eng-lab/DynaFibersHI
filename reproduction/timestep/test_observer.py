"""Regression against pristine and prior instrumented builds; test all resolutions."""
from pathlib import Path
import subprocess
import tempfile
import numpy as np

from simulate import prepare, config
from compile import compile_observer
from build import build


def run(root):
    build(root/'stock', 'original')
    build(root/'previous', 'vector')
    compile_observer(root/'new')
    compile_observer(root/'bounds', check=True)
    for factor in (1, 2, 4):
        cfg = config(5510, factor, .2)
        cfg['parameters'].update(plt_freq=20, dump=20)
        for name in ('stock', 'previous', 'new','bounds'):
            work = root/f'{factor}_{name}'
            prepare(work, cfg)
            subprocess.run([str(root/name)],cwd=work,stdout=subprocess.DEVNULL,check=True)
            case, = work.glob('case-*')
            out = [(case/file).read_bytes() for file in
                   ('stress.txt','rod_geo.ovt','output.ovt','execution.log')]
            if name == 'stock':
                ref = out
                assert all(ref)
            elif name != 'bounds':
                assert ref == out
            if name == 'previous':
                check = (work/'blocks.tsv').read_bytes()
            if name == 'new':
                assert check == (work/'blocks.tsv').read_bytes()
                initial = (work/'initial.bin').read_bytes()
                if factor == 1:
                    coords = initial
                assert coords == initial
            if name in ('new', 'bounds'):
                a = np.loadtxt(work/'extra.tsv', skiprows=1)
                assert np.isfinite(a).all()
                assert 247 < a[2] < 251
        print('PASS',factor,'stock outputs, previous blocks, initial positions, bounds',flush=True)


if __name__ == '__main__':
    with tempfile.TemporaryDirectory() as tmp:
        run(Path(tmp))

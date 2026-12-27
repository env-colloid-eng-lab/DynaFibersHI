"""Check the pair list, force/noise responses and user-facing input switch."""
from pathlib import Path
import argparse
import os
import subprocess
import sys
import tempfile

HERE = Path(__file__).resolve().parent
REPRO = HERE.parent
sys.path.insert(0, str(REPRO))
sys.path.insert(0, str(REPRO / 'panels'))
from build import build
from conditions import namelist, params
from compile_panels import compile_panels
from jobs import run


def pair_test(root):
    # Compile the ordinary (dense) Fortran modules with bounds checking.
    src = REPRO.parent / 'DynaColloids' / 'src'
    modules = ['global', 'periodic', 'forces', 'routine', 'ngbbox', 'hydrodynamic', 'set']
    subprocess.run(['gfortran', '-O1', '-fcheck=all', '-ffpe-trap=invalid,zero,overflow',
                    *(src / (name + '_mod.f90') for name in modules),
                    HERE / 'probe.f90', '-o', 'probe'], cwd=root, check=True)
    (root / 'input.txt').write_text(namelist(dict(nrods=2, bprod=4)))
    subprocess.run([root / 'probe'], cwd=root, check=True)


def outputs(root, exe, tag, mode, n=30, **changes):
    folder = root / tag
    folder.mkdir()
    cfg = params(n, 1.e6, mode, 5510, .10)
    cfg.update(plt_freq=20, dump=20, **changes)
    (folder / 'input.txt').write_text(namelist(cfg))
    subprocess.run([exe], cwd=folder, check=True, stdout=subprocess.DEVNULL)
    case, = folder.glob('case-*')
    files = ('output.ovt', 'rod_geo.ovt', 'stress.txt', 'execution.log')
    data = tuple((case / f).read_bytes() for f in files)
    assert all(data)
    return data


def run_checks(root, baseline):
    pair_test(root)
    exe = root / 'original'
    build(exe, 'original')
    full = outputs(root, exe, 'default', 'HI')
    fd = outputs(root, exe, 'fd', 'FD')
    intra = outputs(root, exe, 'intra', 'INTRA')
    assert full == outputs(root, exe, 'explicit', 'HI', interrod_hi='.true.')
    assert fd == outputs(root, exe, 'fd_off', 'FD', interrod_hi='.false.')
    assert len({full[0], fd[0], intra[0]}) == 3
    assert outputs(root, exe, 'one', 'HI', 1) == outputs(root, exe, 'one_off', 'INTRA', 1)
    # An empty interrod list is a second way to construct the same mobility.
    assert intra == outputs(root, exe, 'empty', 'HI', Hr_ngb=-1.)
    print('Default, FD, isolated rod and empty interrod list comparisons PASS')
    if baseline:
        assert full == outputs(root, baseline, 'before', 'HI')
        assert fd == outputs(root, baseline, 'before_fd', 'FD')
        print('HI and FD match the previous executable byte for byte')
    verify = root / 'verify'
    compile_panels(verify, verify=True)
    run(verify, root, 'check', 30, 1.e6, .10, 0., 5510, 'INTRA')
    log = (root / 'check' / 'run.log').read_text().splitlines()
    print([line for line in log if 'maxerrors' in line][-1])
    print('Paired vs vector INTRA comparison PASS')


def test_intrarod():
    with tempfile.TemporaryDirectory() as tmp:
        run_checks(Path(tmp), None)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--baseline', type=Path, help='original executable built before this change')
    args = parser.parse_args()
    os.environ['OMP_NUM_THREADS'] = '1'
    with tempfile.TemporaryDirectory() as tmp:
        run_checks(Path(tmp), args.baseline.resolve() if args.baseline else None)

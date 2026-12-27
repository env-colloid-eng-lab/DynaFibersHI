"""Compare the instrumented builds against a clean build at equal seed."""
import argparse
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory
import numpy as np
from conditions import params, namelist
from build import build


def test(directory, binaries):
    for rods, pe, mode in [(1, 10000, 'HI'), (30, 10000, 'HI'),
                           (30, 100000, 'FD'), (30, 0, 'NB')]:
        cfg = params(rods, pe, mode, 237, 2)
        # Save frequently to exercise the interaction of the observer and standard output.
        cfg.update(plt_freq=101, dump=101)
        outputs = {}
        for name, binary in binaries.items():
            if name == 'athermal' and mode != 'NB':
                continue
            wd = directory / f'{name}_{mode}{rods}'
            wd.mkdir()
            (wd / 'input.txt').write_text(namelist(cfg))
            subprocess.run([str(binary)], cwd=wd, check=True, stdout=subprocess.DEVNULL)
            case, = wd.glob('case-*')
            outputs[name] = {f: (case / f).read_bytes() for f in
                             ['output.ovt', 'stress.txt', 'rod_geo.ovt', 'execution.log']}
            assert all(outputs[name].values())
            assert outputs[name] == outputs['original'], (mode, rods, name)
            if name != 'original':
                data = (wd / 'blocks.tsv').read_bytes()
                if name == 'measure':
                    reference = data
                assert data == reference, (mode, rods, name, 'blocks')
                block = np.loadtxt(wd / 'blocks.tsv', skiprows=1)
                assert np.isfinite(block).all() and abs(sum(block[8:11]) - 1) < 1e-9
        print(mode, rods, 'rods, seed 237, strain 2:', ', '.join(outputs), 'identical')


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--bin', type=Path, help='use existing builds from this directory')
    p.add_argument('--bounds', action='store_true', help='also test a debug build')
    args = p.parse_args()
    with TemporaryDirectory() as tmp:
        root = Path(tmp)
        exes = {}
        for profile in ['original', 'measure', 'vector', 'athermal']:
            exes[profile] = ((args.bin or root) / profile).resolve()
            if args.bin is None:
                build(exes[profile], profile)
        test(root, exes)
        if args.bounds:
            build(root / 'debug', 'vector', check=True)
            for mode in ['HI', 'FD', 'NB']:
                (root / 'input.txt').write_text(namelist(params(30, 10000, mode, 237, 2)))
                subprocess.run([str(root / 'debug')], cwd=root, check=True,
                               stdout=subprocess.DEVNULL)
                print(mode, 'bounds check OK')

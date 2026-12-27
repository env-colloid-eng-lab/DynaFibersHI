"""HI step-size study, writing a new directory and preserving previous runs."""
from pathlib import Path
import argparse
from concurrent.futures import ThreadPoolExecutor
import json
import subprocess
import sys
import time

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from conditions import namelist, params
from run import plan


def config(seed, factor, end=800):
    rods, pe, duration, burn, _, cut = plan['H6']
    if duration != 800 or end > duration or factor not in (1, 2, 4):
        raise ValueError('unexpected H6 plan')
    args = params(rods, pe, 'HI', seed, end, cut, factor)
    args.update(plt_freq=10000, dump=10000)
    return dict(code='H6', mode='HI', rods=rods, Pe=pe, Pe_label=pe, burn=burn,
                end=end, seed=seed, cut=cut, divisor=factor, parameters=args)


def prepare(target, cfg):
    target.mkdir(parents=True, exist_ok=False)
    (target/'params.json').write_text(json.dumps(cfg, indent=2)+'\n')
    (target/'input.txt').write_text(namelist(cfg['parameters']))
    (target/'stride.txt').write_text(str(cfg['divisor'])+'\n')


def simulate_seed(seed, exe, root, baseline):
    initial = None
    for factor in (1, 2, 4):
        cfg = config(seed, factor)
        work = root/'runs'/f'd{factor}_{seed}'
        prepare(work, cfg)
        previous = baseline/'runs'/f'H6_{seed}' if baseline else None
        if previous and factor == 1 and (work/'input.txt').read_bytes() != (previous/'input.txt').read_bytes():
            raise ValueError(f'Mismatched previous condition {work}')
        start = time.monotonic()
        print('start', work.name, flush=True)
        with (work/'run.log').open('w') as log:
            subprocess.run([str(exe)], cwd=work, stdout=log, stderr=subprocess.STDOUT, check=True)
        for name in ('blocks.tsv','extra.tsv'):
            rows = (work/name).read_text().splitlines()
            stop = float(rows[-1].split()[1])
            if len(rows) != 161 or abs(stop-cfg['end']) > .001:
                raise ValueError(f'Unexpected output in {work/name}')
        if factor == 1:
            initial = (work/'initial.bin').read_bytes()
            if previous and (work/'blocks.tsv').read_bytes() != (previous/'blocks.tsv').read_bytes():
                raise ValueError(f'Original run differs at {seed}')
        if (work/'initial.bin').read_bytes() != initial:
            raise ValueError(f'Initial positions differ at {work}')
        print('complete',work.name,round(time.monotonic()-start,1),'s',flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('exe', type=Path)
    parser.add_argument('root', type=Path)
    parser.add_argument('--baseline', type=Path, help='require byte-identical old inputs and blocks')
    parser.add_argument('-j', type=int, default=5)
    arg = parser.parse_args()
    (arg.root/'runs').mkdir(parents=True,exist_ok=False)
    with ThreadPoolExecutor(arg.j) as pool:
        list(pool.map(lambda i: simulate_seed(5510+97*i,arg.exe.resolve(),arg.root,arg.baseline),
                      range(plan['H6'][4])))

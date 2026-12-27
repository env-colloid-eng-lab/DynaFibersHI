"""Replay D4 with the same random streams, measure event sampling effects."""
from pathlib import Path
from tempfile import TemporaryDirectory
import argparse, json, subprocess
import numpy as np
import pandas as pd


def rates(p, strain, first, pe, stride):
    # Include the last pre-window observation, as in the continuous counter.
    x, y = p[::stride, :2].T
    time = strain[::stride]
    i = np.searchsorted(time, first, side='right') - 1
    span = time[-1]-time[i]
    prod = x*y
    cross = (prod[:-1] < 0) & (prod[1:] > 0)
    plane = x[:-1]*x[1:] < 0
    events = dict(sign=cross[i:].sum(), forward=(cross & plane)[i:].sum(),
                  any=plane[i:].sum())
    events['net'] = 2*events['forward']-events['any']
    for cap in [.3, .5, .7]:
        take = np.flatnonzero(np.abs(x) >= cap)
        changed = (take[1:] > i) & (x[take[1:]]*x[take[:-1]] < 0)
        events[f'flip{int(10*cap)}'] = changed.sum()
    return dict(stride=stride, spacing=span/(len(time)-1-i),
                **{k:v*pe/span for k,v in events.items()})


def replay(exe, run):
    with TemporaryDirectory() as wd:
        root = Path(wd)
        (root/'input.txt').write_bytes((run/'input.txt').read_bytes())
        meta = json.loads((run/'params.json').read_text())
        subprocess.run([str(exe.resolve())], cwd=wd, check=True, stdout=subprocess.DEVNULL)
        if (root/'blocks.tsv').read_bytes() != (run/'blocks.tsv').read_bytes():
            raise ValueError('Replay did not match: '+run.name)
        sample = np.fromfile(root/'samples.bin', dtype=np.float64).reshape(-1, 7)
    seed = meta['seed']
    strain, p = sample[:,0], sample[:,1:4]
    blocks = pd.read_csv(run/'blocks.tsv', sep=r'\s+')
    after = blocks[blocks.begin >= meta['burn']-1e-7]
    first = after.begin.iloc[0]
    start = int(blocks.steps.sum()-after.steps.sum())
    assert np.isclose(strain[start-1], first) and len(strain)==blocks.steps.sum()
    first = strain[start-1]
    points = [dict(seed=seed, **rates(p,strain,first,meta['Pe'],s))
              for s in (1, 10, 100, 1000, 10000, 25000, 50000)]
    for key, count in [('sign','sign'), ('flip5','flip'), ('any','px_any')]:
        expected = after[count].sum()*meta['Pe']/(strain[-1]-first)
        assert np.isclose(points[0][key], expected)
    simultaneous = np.average(sample[start:,4:], axis=0, weights=np.diff(strain[start-1:]))
    default = np.average(after[['eta_xy','N1','minusN2']],axis=0,weights=after.end-after.begin)
    stress = [dict(seed=seed, metric=m, original=a, simultaneous=b) for m,a,b in
              zip(['eta_star','N1','minusN2'], default, simultaneous)]
    return points, stress


if __name__ == '__main__':
    arg = argparse.ArgumentParser(description=__doc__)
    arg.add_argument('exe',type=Path)
    arg.add_argument('root',type=Path)
    args = arg.parse_args()
    points, stress = [], []
    for directory in sorted((args.root/'runs').glob('D4_*')):
        r, v = replay(args.exe,directory)
        points.extend(r)
        stress.extend(v)
        print('identical blocks:', directory.name, flush=True)
    if not points:
        raise ValueError('No D4 simulations')
    pd.DataFrame(points).to_csv(args.root/'sampling.csv', index=False, float_format='%.11g')
    pd.DataFrame(stress).to_csv(args.root/'stress_timing.csv', index=False, float_format='%.11g')

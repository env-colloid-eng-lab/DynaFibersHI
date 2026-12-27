"""Compare the three HI settings on matched strain windows at Pe = 1e6."""
import argparse
import math
from pathlib import Path
import sys
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from analyse import read_run, reduce_run
from conditions import params
from run import SCALE

MODES = {'HI': 'H120p6', 'INTRA': 'I120p6', 'FD': 'F120p6'}
WINDOWS = [(150, 350), (150, 250), (250, 350)]
KEY = ['mode', 'seed', 'start', 'end']
COUNTS = ['steps', 'flips']
REFERENCE = HERE / 'results' / 'summary.csv'
RTOL, ATOL = 1e-10, 1e-12


def compare(root, modes=tuple(MODES)):
    rows = []
    for mode in modes:
        tag = MODES[mode]
        meta, data = read_run(root / tag / 'params.json')
        if (meta['mode'], meta['rods'], meta['Pe_label'], meta['seed']) != (mode, 120, 1e6, 5510):
            raise ValueError(f'Unexpected condition in {tag}')
        expected = params(120, 1e6 * (SCALE if mode == 'FD' else 1), mode, 5510, meta['end'])
        actual = meta['parameters']
        for key, val in expected.items():
            if key in ('plt_freq', 'dump'):
                continue
            if isinstance(val, float):
                match = math.isclose(val, actual[key], rel_tol=1e-12)
            else:
                match = val == actual[key]
            if not match:
                raise ValueError(f'Mismatched {key} in {tag}')
        if actual.get('interrod_hi', '.true.') != expected.get('interrod_hi', '.true.'):
            raise ValueError(f'Mismatched interrod_hi in {tag}')
        # Start and stop at the first block boundaries past nominal strains.
        for start, end in WINDOWS:
            window = data[(data.begin >= start - 1e-7) & (data.begin < end - 1e-7)]
            if (meta['burn'] > start or len(window) != (end-start)//5 or
                    abs(window.begin.iloc[0]-start) > .001 or abs(window.end.iloc[-1]-end) > .001):
                raise ValueError(f'Incomplete observation window in {tag}')
            v = reduce_run(meta, window)
            rows.append(dict(mode=mode, seed=meta['seed'], start=start, end=end,
                             actual_start=window.begin.iloc[0], actual_end=window.end.iloc[-1],
                             steps=window.steps.sum(), flips=window.flip.sum(),
                             rho_gamma=v['flip_over_gamma'],
                             rho_Dr=v['flip_over_gamma']*meta['Pe_label'],
                             sign_Dr=v['sign_over_gamma']*meta['Pe_label'],
                             **{k:v[k] for k in ['Qxx','Qyy','Qzz','S','B','eta_star']}))
    return pd.DataFrame(rows)


def check_summary(actual, reference, modes):
    """Strict regression check for this seed, not a statistical comparison."""
    expected = reference if set(modes) == set(MODES) else reference[reference['mode'].isin(modes)]
    keys = {(m, 5510, a, b) for m in modes for a, b in WINDOWS}
    if set(actual.columns) != set(reference.columns):
        raise ValueError('Summary columns differ from the reference')
    actual = actual.set_index(KEY, verify_integrity=True)
    expected = expected.set_index(KEY, verify_integrity=True)
    for label, data in [('computed', actual), ('reference', expected)]:
        if set(data.index) != keys:
            raise ValueError(f'{label} windows differ: {keys.symmetric_difference(data.index)}')
    errors = []
    for key in expected.index:
        for field in actual.columns:
            got, ref = actual.at[key, field], expected.at[key, field]
            if field in COUNTS:
                ok = got == ref and float(got).is_integer()
            else:
                ok = (math.isfinite(got) and math.isfinite(ref) and
                      math.isclose(got, ref, rel_tol=RTOL, abs_tol=ATOL))
            if not ok:
                errors.append(f'{key} {field}: computed {got}, expected {ref}')
    if errors:
        raise ValueError(f'{len(errors)} mismatches\n' + '\n'.join(errors[:8]) +
                         '\nCheck compiler, CPU and library versions. Small rounding changes '
                         'can alter long stochastic trajectories.')


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('runs', type=Path, help='path to the generated runs directory')
    selection = p.add_mutually_exclusive_group()
    selection.add_argument('--intra-only', action='store_true', help='only read I120p6')
    selection.add_argument('--all', action='store_true', help='read all three modes (default)')
    p.add_argument('--check', action='store_true', help='check the selected rows of results/summary.csv')
    args = p.parse_args()
    modes = ('INTRA',) if args.intra_only else tuple(MODES)
    summary = compare(args.runs, modes)
    summary.to_csv(sys.stdout, index=False, float_format='%.11g')
    if args.check:
        try:
            check_summary(summary, pd.read_csv(REFERENCE), modes)
        except ValueError as exc:
            sys.exit(f'Summary check FAILED: {exc}')
        print(f'Summary check PASS ({", ".join(modes)}, {len(summary)} rows)', file=sys.stderr)

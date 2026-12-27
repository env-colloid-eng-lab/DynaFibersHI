"""Rebuild from source, integrate fresh trajectories, and check numerical references."""
import argparse
import os
from pathlib import Path
import subprocess
import sys
import tempfile

import pandas as pd

HERE = Path(__file__).resolve().parent
PANELS = HERE / 'panels'
PYTHON = sys.executable
TABLES = {
    HERE / 'results': ('figures', 'paired', 'replicas', 'sampling', 'scaling',
                       'stress_timing', 'summary'),
    HERE / 'timestep/results': ('contrasts', 'drift', 'summary'),
    PANELS / 'results': ('consistency', 'fig1a_stats', 'fig2c', 'fig2e',
                         'fig2e_stats', 'weighting'),
}


def run(*args, stdout=None):
    print('+', *args, flush=True)
    subprocess.run(args, cwd=HERE, check=True, stdout=stdout)


def check_rows(computed, reference, label):
    """Allow decimal rounding of published CSVs. This is a regression test."""
    if reference.empty:
        raise ValueError(f'Empty reference for {label}')
    try:
        pd.testing.assert_frame_equal(computed.reset_index(drop=True),
                                      reference.reset_index(drop=True),
                                      check_dtype=False, check_exact=False,
                                      rtol=1e-8, atol=1e-10)
    except AssertionError as error:
        raise ValueError(f'{label} differs from the reference. Check the build, '
                         f'CPU and numerical libraries.\n{error}') from error
    print(f'PASS {label} ({len(reference)} rows)', flush=True)


def check_tables(reference_dir, actual_dir):
    # A missing reference must fail the check, even if its whole directory is absent.
    for name in TABLES[reference_dir]:
        target = reference_dir / f'{name}.csv'
        check_rows(pd.read_csv(actual_dir / target.name), pd.read_csv(target),
                   str(target.relative_to(HERE)))


def quick(root, jobs):
    # Reuse production plans, integrators, observers and reducers at full duration.
    run(PYTHON, 'timestep/test_analysis.py')
    run(PYTHON, 'panels/check_panels.py')
    run(PYTHON, 'intrarod/test_intrarod.py')
    plan = root / 'selected.plan'
    lines = (PANELS / 'dilute.plan').read_text().splitlines()
    selected = [s for s in lines if s.startswith(('D3_', 'D4_5510 '))]
    if len(selected) != 6:
        raise ValueError('Expected five D3 trials and one D4 trial')
    plan.write_text('\n'.join(selected) + '\n')
    run(PYTHON, 'panels/compile_panels.py', root / 'stock')
    run(PYTHON, 'panels/jobs.py', root / 'stock', root / 'runs', plan, '-j', str(jobs))
    dest = root / 'results'
    run(PYTHON, 'panels/analyse_panels.py', root, dest, '--partial')

    actual = pd.read_csv(dest / 'replicas.csv').query("source == 'replay'").sort_values('tag')
    expected = pd.read_csv(HERE / 'results/replicas.csv')
    expected['tag'] = expected.code + '_' + expected.seed.astype(str)
    expected = expected[expected.tag.isin([line.split()[0] for line in selected])].sort_values('tag')
    metrics = ['tag', 'steps', 'Qxx', 'Qyy', 'Qzz', 'S', 'B', 'flip_over_gamma',
               'sign_over_gamma', 'eta_star', 'N1', 'minusN2']
    check_rows(actual[metrics], expected[metrics], 'six simulations')
    for name in ('fig1a_stats.csv', 'fig2c.csv'):
        def dilute(path):
            return pd.read_csv(path / name).query('Pe == 1000 and nL3 == 0')
        check_rows(dilute(dest), dilute(PANELS / 'results'), name)
    intervals = pd.read_csv(dest / 'intervals.csv').query("clock == 'strain'")
    count = int(actual.loc[actual.tag == 'D4_5510', 'flips'].item())
    if (count < 2 or len(intervals) != count or intervals.observed.sum() != count - 1
            or set(intervals.tag) != {'D4_5510'}):
        raise ValueError('Expected one final censored interval in the D4 trajectory')
    print(f'PASS D4_5510: {count - 1} complete intervals and one censored interval')


def compare_modes(intra, panels):
    # Reuse the freshly simulated HI and FD controls, including their original windows.
    for tag in ('H120p6', 'F120p6'):
        link = intra / 'runs' / tag
        link.symlink_to(os.path.relpath(panels / 'runs' / tag, link.parent),
                        target_is_directory=True)
    with (intra / 'all_modes.csv').open('x') as stream:
        run(PYTHON, 'intrarod/compare.py', intra / 'runs', '--all', '--check', stdout=stream)


def full(root, jobs):
    base, steps, panels, intra = [root / name for name in ('base', 'steps', 'panels', 'intra')]
    run('bash', 'reproduce.sh', base)
    check_tables(HERE / 'results', base)
    run('bash', 'timestep/reproduce.sh', steps, base)
    check_tables(HERE / 'timestep/results', steps)
    run('bash', 'panels/reproduce.sh', panels, str(jobs), base)
    check_tables(PANELS / 'results', panels / 'results')
    run('bash', 'intrarod/reproduce.sh', intra, '--intra-only')
    compare_modes(intra, panels)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--full', type=Path, metavar='NEW_DIRECTORY',
                        help='run every plan, including the multi-hour high-density series')
    parser.add_argument('-j', type=int, default=2, help='parallel simulations')
    args = parser.parse_args()
    if args.j < 1:
        parser.error('job count must be positive')
    if not __debug__ or os.environ.get('PYTHONOPTIMIZE'):
        parser.error('run with Python assertions enabled')
    os.environ.update(OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1',
                      PYTHONDONTWRITEBYTECODE='1', JOBS=str(args.j))
    if args.full:
        args.full.mkdir(parents=True, exist_ok=False)
        full(args.full.resolve(), args.j)
    else:
        with tempfile.TemporaryDirectory() as tmp:
            quick(Path(tmp), args.j)
    print('PASS full reproduction' if args.full else 'PASS quick reproduction')

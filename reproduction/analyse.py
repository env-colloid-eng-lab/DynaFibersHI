"""Recompute the comparisons from the strain integrals, without running Fortran."""
import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import t as student

from run import plan

HERE = Path(__file__).resolve().parent
CODES = ('D2', 'D3', 'D4', 'D5', 'D6', 'F4', 'F6', 'H4', 'H6', 'F4half', 'F6half', 'N')
Q = ['Qxx', 'Qyy', 'Qzz', 'Qxy', 'Qxz', 'Qyz']
EVENTS = ['sign', 'px_forward', 'px_any', 'flip']
FIELDS = Q + ['eta_xy', 'eta_yx', 'N1', 'minusN2', 'cont_xy', 'length']
INFO = ['code', 'seed', 'rods', 'mode', 'Pe_label', 'Pe', 'cut', 'burn', 'end']


def order(q):
    x, y, z, a, b, c = q
    lo, mid, hi = np.linalg.eigvalsh([[x, a, b], [a, y, c], [b, c, z]])
    if lo < -1e-8 or abs(x+y+z-1) > 1e-8:
        raise ValueError('Invalid orientation tensor')
    return dict(S=(3*hi-1)/2, B=(mid-lo)/hi)


def read_run(file):
    meta = json.loads(file.read_text())
    frame = pd.read_csv(file.with_name('blocks.tsv'), sep=r'\s+')
    if list(frame) != ['begin', 'end', 'steps', 'adaptive'] + EVENTS + FIELDS:
        raise ValueError(f'Bad header for {file}')
    start, stop = frame.begin.to_numpy(), frame.end.to_numpy()
    if (frame.empty or not np.isfinite(frame.values).all() or start[0] != 0 or
            not np.array_equal(start[1:], stop[:-1]) or np.any(start >= stop)
            or not meta['end'] - 1e-7 <= stop[-1] < meta['end'] + .01
            or (frame.steps < 1).any() or (frame.adaptive > frame.steps).any()
            or (frame.px_forward > frame.px_any).any()
            or not np.allclose(frame[Q[:3]].sum(axis=1), 1, atol=1e-8, rtol=0)):
        raise ValueError(f'Incomplete or invalid trajectory in {file.parent}')
    return meta, frame


def reduce_run(meta, frame):
    duration = frame.end - frame.begin
    span = duration.sum()
    values = dict(zip(FIELDS, np.average(frame[FIELDS], axis=0, weights=duration)))
    values.update(order([values[c] for c in Q]))
    values['Qzz_minus_Qyy'] = values['Qzz'] - values['Qyy']
    values['adaptive_pct'] = 100 * frame.adaptive.sum() / frame.steps.sum()
    counts = frame[EVENTS].sum().to_dict()
    # Net signed crossings of the x=0 plane, positive for forward rotation.
    counts['net'] = 2 * counts['px_forward'] - counts['px_any']
    for key, count in counts.items():
        r = count / (span * meta['rods'])
        values[key+'_over_gamma'] = r
        # Use the respective model's D_r (D_r* for FD). Undefined at T=0.
        values[key+'_over_Dr'] = r*meta['Pe'] if meta['Pe'] else np.nan
    values['eta_star'] = values.pop('eta_xy')
    if meta['mode'] == 'NB':
        # The normalization by n kBT used in Fig. 4 is undefined.
        values['N1'] = values['minusN2'] = np.nan
    return values


def uncertainty(x):
    x = np.array(x)
    n = len(x)
    if n < 2:
        return np.nan, np.nan
    sd = x.std(ddof=1)
    return sd, sd / np.sqrt(n) * student.ppf(.975, n-1)


def summary(frame, metrics):
    """Point estimates from equal-replica Q. Leave-one-seed-out SE for S and B."""
    rows = []
    for code, group in frame.groupby('code'):
        n = len(group)
        q = group[Q].to_numpy()
        pooled = order(q.mean(axis=0))
        leave = [order((q.sum(axis=0)-qi)/(n-1)) for qi in q] if n > 1 else []
        for metric in metrics:
            vals = group[metric].to_numpy()
            if np.isnan(vals).all():
                continue
            value = pooled.get(metric, vals.mean())
            sd, half = uncertainty(vals)
            if metric in pooled and n > 1:
                half = (n-1)*uncertainty([d[metric] for d in leave])[1]
            rows.append(dict(code=code, replicas=n, metric=metric, estimate=value,
                             seed_mean=vals.mean(), seed_sd=sd, low95=value-half,
                             high95=value+half))
    return pd.DataFrame(rows)


def differences(runs):
    rows = []
    for k in ['4', '6']:
        h, f, half = 'H'+k, 'F'+k, 'F'+k+'half'
        for a, b in [(h, f), (h, half), (half, f)]:
            pair = runs[runs.code == a].merge(runs[runs.code == b], on='seed')
            if not len(pair):
                continue
            for metric in Q[:3] + ['S', 'B', 'eta_star', 'flip_over_gamma', 'net_over_gamma',
                                   'sign_over_gamma', 'N1', 'minusN2', 'adaptive_pct']:
                diff = pair[metric+'_x']-pair[metric+'_y']
                avg = diff.mean()
                sd, halfwidth = uncertainty(diff)
                rows.append(dict(first=a, second=b, metric=metric, pairs=len(diff),
                                 mean_diff=avg, sd_diff=sd, low95=avg-halfwidth,
                                 high95=avg+halfwidth))
    return pd.DataFrame(rows)


def comparisons(aggregate, runs):
    r12 = pd.read_csv(HERE/'ref12.csv')
    r4 = pd.read_csv(HERE/'ref4.csv').rename(columns={'series':'model', 'panel':'figure'})
    r4['metric'] = r4.metric.replace({'-N2':'minusN2'})
    refs = pd.concat([r12, r4], ignore_index=True)
    nb = pd.read_csv(HERE/'ref5.csv')
    rows = []
    for _, run in runs.drop_duplicates('code').iterrows():
        code = run.code
        if run['mode'] == 'NB':
            r, = nb[(nb.nrods == run.rods) & (nb.rc_over_L == run.cut)].to_dict('records')
            widths = [.001, .00014, .001, .00010, .24]
            targets = [dict(figure='5'+panel, metric=m, value=r[m], status='direct',
                            read_low=r[m]-w, read_high=r[m]+w, bar_half=bar)
                       for m, panel, w, bar in zip(Q[:3]+['rho_over_gamma','eta_star'],
                                                  'abcde', widths, [.004,.0011,.004,.00053,2.2])]
        else:
            model = 'dilute' if run.rods == 1 else run['mode']
            density = 0 if run.rods == 1 else round(run.rods/27, 2)
            targets = refs[(refs.Pe == run.Pe_label) & (refs.nL3 == density) &
                           (refs.model == model)].to_dict('records')
        for ref in targets:
            m = ref['metric']
            metrics = [m] if 'rho' not in m else [m.replace('rho', e) for e in ['sign','net','flip']]
            for metric in metrics:
                calc, = aggregate[(aggregate.metric == metric) &
                                  (aggregate.code == code)].to_dict('records')
                comparable = ref['status'] not in ('obscured', 'pooled')
                delta = calc['estimate']-ref['value'] if comparable else np.nan
                rows.append(dict(figure=ref['figure'], **calc,
                                 Pe_axis=run.Pe or np.nan, paper=ref['value'],
                                 read_low=ref['read_low'], read_high=ref['read_high'],
                                 paper_bar_half=ref.get('bar_half', np.nan),
                                 status=ref['status'], diff=delta, percent=100*delta/ref['value'],
                                 alternative_count=metric.startswith(('net_', 'flip_')),
                                 half_step=code.endswith('half')))
    return pd.DataFrame(rows)


def scaling(runs):
    records = []
    dilute = runs[runs.code.str.startswith('D')]
    for label in ['sign', 'net', 'flip']:
        key = label + '_over_Dr'
        groups = dilute.groupby('Pe')[key].mean()
        if len(groups) < 2 or groups.min() <= 0:
            continue
        logpe, logrho = np.log(groups.index), np.log(groups)
        slope, intercept = np.polyfit(logpe, logrho, 1)
        records.append(dict(counter=label, points=len(groups), exponent=slope,
                            prefactor=np.exp(intercept),
                            coefficient_at_two_thirds=np.exp((logrho-2*logpe/3).mean())))
    return pd.DataFrame(records)


def analyse(root, dest, full):
    rows, halves, late = [], [], []
    for file in sorted((root/'runs').glob('*/params.json')):
        meta, data = read_run(file)
        info = {k:meta[k] for k in INFO}
        frame = data[data.begin >= meta['burn'] - 1e-7]
        result = reduce_run(meta, frame)
        rows.append(dict(**info, steps=data.steps.sum(), used_steps=frame.steps.sum(),
                         begin_actual=frame.begin.iloc[0], end_actual=frame.end.iloc[-1], **result))
        for part, window in [('first', frame.iloc[:len(frame)//2]),
                             ('second', frame.iloc[len(frame)//2:])]:
            halves.append(dict(code=meta['code'], seed=meta['seed'], part=part,
                               **reduce_run(meta, window)))
        if meta['mode'] == 'NB' and meta['end'] > 1000:
            late.append(dict(**info, **reduce_run(meta, data[data.begin >= 1000-1e-7])))
    runs = pd.DataFrame(rows)
    if runs.empty or runs.duplicated(['code', 'seed']).any():
        raise ValueError('No data or repeated run IDs')
    if full:
        want = {(c, 5510 + j*97) for c in CODES for j in range(plan[c][4])}
        diff = want.symmetric_difference(zip(runs.code, runs.seed))
        if diff:
            raise ValueError(f'Missing or unexpected runs {diff}')
    agg = summary(runs, result.keys())
    tables = dict(replicas=runs, summary=agg, figures=comparisons(agg,runs),
                  paired=differences(runs), scaling=scaling(runs), split=pd.DataFrame(halves))
    if late:
        tables['after1000'] = summary(pd.DataFrame(late), result.keys())
    dest.mkdir(exist_ok=True, parents=True)
    for name, table in tables.items():
        table.to_csv(dest/(name+'.csv'), index=False, float_format='%.11g')
    print(f'{len(runs)} runs, {runs.steps.sum():,} steps. Results in {dest}')


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('root', type=Path)
    p.add_argument('--dest', type=Path)
    p.add_argument('--full', action='store_true', help='require all scheduled conditions and seeds')
    a = p.parse_args()
    analyse(a.root, a.dest or a.root, a.full)

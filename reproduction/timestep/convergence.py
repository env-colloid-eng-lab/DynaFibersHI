"""Paired ensemble step-size comparisons for the H6 experiment.

Every independent unit is a seed. No inference uses the 30 rods or 5-strain
blocks as independent observations.
"""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import t as student

from simulate import HERE, config, namelist, plan
from analyse import read_run, order, Q, reduce_run

DIV = (1, 2, 4)
SEEDS = tuple(5510+i*97 for i in range(plan['H6'][4]))
WINDOWS = {'full':(150,800), 'early':(150,475), 'late':(475,800)}
SYNC = ['eta_sync','N1_sync','minusN2_sync']
EVENTS = ['sign_fixed','net_fixed','flip_fixed']
EXTRA = ['begin','end','samples'] + EVENTS + SYNC
REFERENCES = pd.read_csv(HERE.parent/'results'/'figures.csv')
REFERENCES = REFERENCES[REFERENCES.code == 'H6'].set_index('metric')
SAME_UNIT = {'eta_sync':'eta_star','N1_sync':'N1','minusN2_sync':'minusN2'}
SAME_UNIT.update({k+'_over_Dr':k.replace('_fixed','')+'_over_Dr' for k in EVENTS})
# Illustrative practical tolerances, not thresholds stated by the authors.
# Use an absolute 0.01 on S, 0.005 on B, and 10% of the figure's value for
# the other three units. This avoids division by a noisy measurement near zero.
LIMITS = {k:abs(ref.paper)*.1 for k,ref in REFERENCES.iterrows()}
LIMITS.update(S=.01, B=.005)


def get_run(folder, seed, divisor, baseline=None):
    meta, data = read_run(folder/'params.json')
    if (config(seed,divisor) != meta or
        (folder/'input.txt').read_text() != namelist(meta['parameters']) or
        int((folder/'stride.txt').read_text()) != divisor):
        raise ValueError(f'Unexpected condition {folder}')
    if baseline is not None and divisor == 1:
        prior = baseline/'runs'/f'H6_{seed}'
        for name in ['input.txt','blocks.tsv']:
            if (folder/name).read_bytes() != (prior/name).read_bytes():
                raise ValueError(f'Baseline mismatch in {name}, seed {seed}')
    other = pd.read_csv(folder/'extra.tsv',sep=r'\s+')
    interval = meta['parameters']['dt']*meta['parameters']['gamma']*divisor
    if (list(other) != EXTRA or not np.isfinite(other.to_numpy()).all()
            or len(data) != 160 or len(other) != len(data)
            or not np.array_equal(data[['begin','end']],other[['begin','end']])
            or (np.abs(data.end - np.arange(5,801,5)) > interval/divisor+1e-7).any()
            or (abs(other.samples.cumsum()-other.end/interval)>1.001).any()):
        raise ValueError(f'Invalid observations in {folder}')
    return meta, data.join(other.drop(columns=['begin','end']))


def summary_at(meta, blocks):
    result = reduce_run(meta,blocks)
    spans = blocks.end - blocks.begin
    for k in EVENTS:
        result[k+'_over_Dr'] = blocks[k].sum()*meta['Pe']/meta['rods']/spans.sum()
    for k in SYNC:
        result[k] = np.average(blocks[k],weights=spans)
        result[k+'_shift'] = result[k]-result[SAME_UNIT[k]]
    return result


def collect(root, divisors, baseline):
    rows, trajectories, checks = [], [], []
    for seed in SEEDS:
        for div in divisors:
            folder = root/'runs'/f'd{div}_{seed}'
            meta, data = get_run(folder,seed,div,baseline)
            xyz = np.fromfile(folder/'initial.bin',dtype=np.float64)
            if div == 1:
                ref = xyz
            if xyz.size != 2*3*30*10 or not np.isfinite(xyz).all() or not np.array_equal(ref,xyz):
                raise ValueError(f'Initial coordinates changed for {folder}')
            tags = dict(divisor=div,seed=seed)
            obs = data.iloc[30:]
            checks.append(dict(**tags,dt=meta['parameters']['dt'],
                strain_step=meta['parameters']['dt']*meta['parameters']['gamma'],
                first=obs.begin.iloc[0],last=obs.end.iloc[-1],
                steps=data.steps.sum(),adaptive=data.adaptive.sum(),
                production_steps=obs.steps.sum(),production_adaptive=obs.adaptive.sum(),
                observations=obs.samples.sum(),initial_positions_identical=True,
                max_trace_error=abs(data[Q[:3]].sum(axis=1)-1).max()))
            for window,(start,stop) in WINDOWS.items():
                chunk=data.iloc[start//5:stop//5]
                rows.append(dict(**tags,window=window,**summary_at(meta,chunk)))
            for idx in range(0,160,10):
                chunk=data.iloc[idx:idx+10]
                trajectories.append(dict(**tags,mid_strain=5*idx+25,**summary_at(meta,chunk)))
    return pd.DataFrame(rows), pd.DataFrame(trajectories), pd.DataFrame(checks)


def pooled(observations):
    aggregate = observations.mean(axis=0)
    for k,v in order(aggregate[Q].to_numpy()).items():
        aggregate[k] = v
    return aggregate


def estimates(frame):
    """Compute pooled estimate and all matched delete-one-seed replicates."""
    frame = frame.sort_index()
    if list(frame.index) != list(SEEDS) or not np.isfinite(frame.to_numpy()).all():
        raise ValueError('Need the five matched seeds and finite values')
    levels = pd.DataFrame([pooled(frame.drop(i)) for i in SEEDS], index=SEEDS)
    return pooled(frame),levels


def interval(mean, leave):
    n = len(leave)
    se = np.sqrt((n-1)/n*((leave-leave.mean())**2).sum())
    hw = student.ppf(.975,n-1)*se
    return pd.DataFrame(dict(estimate=mean, se=se, low95=mean-hw, high95=mean+hw,
                             loo_min=leave.min(),loo_max=leave.max())).rename_axis('metric')


def compare(levels, fine, coarse):
    mean1,jack1 = levels[fine]
    mean0,jack0 = levels[coarse]
    table = interval(mean1-mean0, jack1-jack0)
    table['abs_bound95'] = table[['low95','high95']].abs().max(axis=1)
    table['margin'] = [LIMITS.get(SAME_UNIT.get(k,k),np.nan) for k in table.index]
    table['within_margin'] = np.where(table.margin.isna(),'',
        np.where(table.abs_bound95 <= table.margin, 'yes','no'))
    return table.reset_index()


def summarise(data, divisors):
    stats, diffs, drift = [], [], []
    levels = {}
    for (window,div), group in data.groupby(['window','divisor']):
        sample = group.drop(columns=['window','divisor']).set_index('seed')
        levels[window,div] = estimates(sample)
        summary = interval(*levels[window,div])
        summary['seed_sd'] = sample.std()
        summary['paper'] = [REFERENCES.loc[SAME_UNIT.get(k,k),'paper']
                            if SAME_UNIT.get(k,k) in REFERENCES.index else np.nan
                            for k in summary.index]
        summary['paper_difference'] = summary.estimate-summary.paper
        stats.append(summary.reset_index().assign(window=window,divisor=div))
    for a,b in [(2,1),(4,2),(4,1)]:
        if a not in divisors:
            continue
        for w in WINDOWS:
            c = compare(levels,(w,a),(w,b))
            diffs.append(c.assign(window=w,finer=a,coarser=b))
    for div in divisors:
        change = compare(levels,('late',div),('early',div))
        drift.append(change.drop(columns=['margin','within_margin']).assign(divisor=div))
    return (pd.concat(stats,ignore_index=True),
            pd.concat(diffs,ignore_index=True) if diffs else None,
            pd.concat(drift,ignore_index=True))


def analyze(root, dest, baseline=None, max_divisor=4):
    divisors = [d for d in DIV if d <= max_divisor]
    data,series,checks = collect(root,divisors,baseline)
    stats,diffs,drift = summarise(data,divisors)
    files = dict(summary=stats,replicas=data,drift=drift,history=series,validation=checks)
    if diffs is not None:
        files['contrasts'] = diffs
    dest.mkdir(exist_ok=True,parents=True)
    for name in set(files) | {'contrasts'}:
        target = dest/(name+'.csv')
        if target.exists():
            raise FileExistsError(f'Use --dest to select a fresh directory: {target}')
    for name,frame in files.items():
        frame.to_csv(dest/(name+'.csv'),index=False,float_format='%.12g',mode='x')
    print(f'{len(checks)} runs, {checks.steps.sum():,} integration steps, all initial configurations verified')
    if baseline:
        print('5 old H6 inputs and block files reproduced byte for byte')


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root',type=Path)
    parser.add_argument('--baseline',type=Path)
    parser.add_argument('--dest',type=Path)
    parser.add_argument('--max-divisor', type=int,choices=DIV,default=4)
    args = parser.parse_args()
    analyze(args.root, args.dest or args.root, args.baseline, args.max_divisor)

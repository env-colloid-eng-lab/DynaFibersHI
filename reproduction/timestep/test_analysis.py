"""Check pooled and matched uncertainty against explicit independent calculations."""
import numpy as np
import pandas as pd

from convergence import SEEDS, Q, estimates, compare, interval
from simulate import HERE


def check():
    data = pd.read_csv(HERE.parent/'results'/'replicas.csv')
    levels = {}
    for code in ('H4','H6'):
        sub = data[data.code==code].set_index('seed')[Q+['eta_star','N1','minusN2','S','B']]
        levels[code] = estimates(sub.iloc[::-1])
        for key in ('eta_star','N1','minusN2'):
            table = interval(*levels[code])
            np.testing.assert_allclose(table.loc[key,'se'],sub[key].sem())
    contrast = compare(levels,'H6','H4').set_index('metric')
    matched = data.pivot(index='seed',columns='code',values='N1')
    np.testing.assert_allclose(contrast.loc['N1','se'],(matched.H6-matched.H4).sem())
    d = []
    for omit in [None,*SEEDS]:
        v = []
        for code in ('H4','H6'):
            rows = data[(data.code==code)&(data.seed!=omit)]
            x,y,z,p,q,r = rows[Q].mean()
            vals = np.linalg.eigvalsh([[x,p,q],[p,y,r],[q,r,z]])
            v.append((3*vals[-1]-1)/2)
        d.append(v[1]-v[0])
    np.testing.assert_allclose(contrast.loc['S','estimate'],d[0])
    np.testing.assert_allclose(contrast.loc['S','se'],2*np.std(d[1:]))
    identical = compare(levels,'H6','H6')
    assert (identical.abs_bound95==0).all()
    print('PASS previous H4/H6 comparison, direct paired SE, pooled S jackknife, zero contrast')


if __name__=='__main__':
    check()

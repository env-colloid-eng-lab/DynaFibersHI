"""Check statistics on known examples, then optionally check a complete result set."""
import sys
from pathlib import Path
import unittest
import numpy as np
import pandas as pd
from analyse_panels import (lag_rows, km, spreading, frequency, theta, requested, HERE,
                            estimate_sphere, A_N, A_PE, E_PE, DENSITIES)


class Statistics(unittest.TestCase):
    def test_clocks_and_censoring(self):
        e=pd.DataFrame([[1,1,2,.6],[2,1,2,1.9],[3,2,2,2.8],[4,1,-1,4],
                        [5,2,2,4.6],[6,1,2,5.6],[7,2,2,6.9]],
            columns=['strain','rod','type','last_cross'])
        data=lag_rows(e,'test',1,30,1e4,1,6)
        cap=[(row[5],row[9],row[10]) for row in data if row[6]=='strain']
        self.assertEqual(cap,[(1,True,4),(1,False,0),(2,True,2),(2,False,1)])
        np.testing.assert_allclose([r[10] for r in data if r[6]=='last_cross'],[3.7,.4,1.8,1.4])
        np.testing.assert_allclose([r[11] for r in data],np.array([r[10] for r in data])*frequency(1e4,30)/1e4)

    def test_km(self):
        t,m=km(np.array([3.,1.,1.,2.]),np.array([0,1,0,1]))
        np.testing.assert_array_equal(t,[1,2,3])
        np.testing.assert_allclose(m,[.25,.375,0.])
        self.assertAlmostEqual(1-sum(m),.375)
        t,m=km(np.array([1.,1.,2.,3.]),np.ones(4,bool))
        np.testing.assert_allclose(m,[.5,.25,.25])
        mu,sd=spreading(t,m)
        self.assertAlmostEqual(mu,1.75)
        self.assertAlmostEqual(sd,np.std([1,1,2,3]))

    def test_normalization(self):
        self.assertAlmostEqual(frequency(1e6,1),2150.)
        self.assertAlmostEqual(theta(240),(240/27)/np.log(5))
        self.assertTrue(3.8e4 < frequency(1e6,240) < 4e4)
        d=np.load(HERE/'paper1a.npz')
        np.testing.assert_allclose(d['basis']@d['basis'].T,np.eye(3),atol=1e-12)
        self.assertTrue((np.isfinite(d['psi']).sum(axis=(-1,-2))==2661).all())
        xyz=np.array([[[1.,0.,0.],[-1.,0.,0.],[0.,1.,0.],[np.nan]*3]])
        a=estimate_sphere(np.array([[1.,0.,0.]]),xyz,5.,grid=32)
        np.testing.assert_allclose(a,[[1.,1.,0.,np.nan]],atol=1e-12)

    def test_conditions(self):
        plan=requested()
        self.assertEqual(len(plan),109)
        self.assertEqual(len(set(plan.values())),len(plan))
        self.assertTrue(all(0<=b<e and b%5==e%5==0 for n,p,e,b,seed,mode in plan.values()))
        for pe,counts in [(p,(1,30,120)) for p in A_PE]+[(p,(1,30,60,120,240)) for p in E_PE]:
            self.assertTrue(set(counts).issubset({n for n,p,e,b,s,mode in plan.values()
                                                  if p==pe and mode=='HI'}))


def validate(folder):
    r=pd.read_csv(folder/'replicas.csv')
    c=pd.read_csv(folder/'fig2c.csv')
    gaps=pd.read_csv(folder/'intervals.csv')
    summary=pd.read_csv(folder/'fig2e_stats.csv')
    a=pd.read_csv(folder/'fig1a_stats.csv')
    assert len(r)==128 and r.tag.nunique()==len(r)
    assert len(c)==49 and not c.duplicated(['model','nL3','Pe']).any()
    for pe in 10**np.arange(2,7):
        assert len(c[c.Pe==pe])==9
    assert c[c.status=='pooled'].percent.isna().all()
    assert np.isfinite(c[['rho_Dr','net_Dr','sign_Dr','S','B']]).all().all()
    assert len(a)==27 and np.isfinite(a.log10_corr).all()
    assert not a.duplicated(['nL3','Pe','bandwidth_deg']).any()
    np.testing.assert_allclose(a.Qxx+a.Qyy+a.Qzz,1.,atol=2e-6)
    assert len(summary)==30 and (summary.pairs>0).all()
    assert set(summary[summary.clock=='strain'].set_index(['Pe','nL3']).index)=={
        (p,n) for p in E_PE for n in DENSITIES}
    assert (summary.shown_mass<=1.000001).all() and (summary.shown_mass>=0).all()
    for row in r[(r.model.isin(['HI','dilute']))&r.Pe.isin(E_PE)].itertuples():
        sub=gaps[(gaps.tag==row.tag)&(gaps.clock=='strain')]
        assert len(sub)==row.flips
        assert (~sub.observed).sum()==sub.rod.nunique()
        assert np.allclose(sub.stop-sub.start,sub.strain_gap,atol=1e-6)
        assert np.allclose(sub.tau_star,sub.strain_gap*frequency(row.Pe,row.rods)/row.Pe)
    for row in c.itertuples():
        sub=r[(r.model==row.model)&(r.nL3==row.nL3)&(r.Pe==row.Pe)]
        np.testing.assert_allclose(row.rho_Dr,(sub.flips*sub.Pe/(sub.rods*(sub.stop-sub.start))).mean(),rtol=2.e-7)
        if row.model!='FD':
            np.testing.assert_allclose(row.F,frequency(row.Pe,row.rods))
    print('Verified records, figure grids, rates and interval counts')


if __name__=='__main__':
    suite=unittest.defaultTestLoader.loadTestsFromTestCase(Statistics)
    if not unittest.TextTestRunner(verbosity=2).run(suite).wasSuccessful():
        raise SystemExit(1)
    if len(sys.argv)>1:
        validate(Path(sys.argv[1]))

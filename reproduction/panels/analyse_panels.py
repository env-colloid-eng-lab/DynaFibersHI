"""From saved trajectories to independent Fig. 1a, 2c and 2e statistics."""
from pathlib import Path
import argparse
import json
from collections import defaultdict

import numpy as np
import pandas as pd
from scipy.ndimage import gaussian_filter, map_coordinates
from jobs import HERE
from analyse import read_run, reduce_run, order, Q

CONC = {1:0.,30:1.11,60:2.22,120:4.44,240:8.89}
DENSITIES = tuple(CONC.values())
PLANS = ('dilute','large','main','replay','sweep','fd','statistics','fd_more')
A_PE = (10,1000,1000000)
E_PE = (100,10000,1000000)
A_N = (0.,1.11,4.44)


def theta(n):
    return (0 if n == 1 else n/27)/np.log(5.)


def frequency(pe,n):
    # Eq. (2), coefficients reported by the authors; no fit to our data.
    m = 1.5
    th = theta(n)
    return ((.215*pe**(2/3))**m + (.010*th*pe/(1+.078*th))**m)**(1/m)


def requested():
    want = {}
    for plan in PLANS:
        for line in (HERE/(plan+'.plan')).read_text().splitlines():
            fields = line.split('#')[0].split()
            if not fields:
                continue
            tag,n,pe,end,burn,seed,*mode = fields
            if tag in want:
                raise ValueError('Duplicate task '+tag)
            want[tag]=(int(n),float(pe),float(end),float(burn),int(seed),*(mode or ['HI']))
    return want


def lag_rows(events,tag,seed,n,pe,start,stop):
    """Every start inside the window contributes one completed or censored gap."""
    out=[]
    factor=frequency(pe,n)/pe
    for rod,g in events[events.type==2].groupby('rod'):
        for key in ['strain','last_cross']:
            s=g[key].to_numpy()
            s=s[(s>start)&(s<=stop)]
            if len(s)==0:
                continue
            for t,t2 in zip(s,np.r_[s[1:],np.nan]):
                observed=np.isfinite(t2)
                duration=(t2 if observed else stop)-t
                if duration<0 or (observed and duration==0):
                    raise ValueError(f'Non-increasing event timestamps: {tag}')
                out.append((tag,seed,n,CONC[n],pe,rod,key,t,t+duration,observed,duration,duration*factor))
    return out


def load_simulations(root,baseline=None,partial=False):
    records,intervals,paths = [],[],defaultdict(list)
    for name,spec in requested().items():
        folder=root/'runs'/name
        if partial and (not (folder/'run.log').exists() or
                        ' time:' not in (folder/'run.log').read_text()[-150:]):
            continue
        meta,d=read_run(folder/'params.json')
        if tuple(meta[k] for k in ['rods','Pe_label','end','burn','seed','mode'])!=spec:
            raise ValueError(f'Incorrect input for {name}')
        n,pe,end,burn,seed,mode=spec
        e=pd.read_csv(folder/'events.tsv',sep=r'\s+')
        if (not e.strain.is_monotonic_increasing or not e.rod.between(1,n).all() or
            not e.type.isin([-1,1,2]).all() or not np.isfinite(e.values).all() or
            ((e.type==2)&(e.last_cross<0)).any()):
            raise ValueError(f'Invalid events: {name}')
        d=d[d.begin>=burn-1e-7]
        start,stop=d.begin.iloc[0],d.end.iloc[-1]
        if (e.strain>stop).any() or (e.last_cross>e.strain).any():
            raise ValueError(f'Inconsistent event times: {name}')
        obs=e[(e.strain>start)&(e.strain<=stop)]
        if (len(obs[obs.type==2])!=d.flip.sum() or len(obs[obs.type==1])!=d.px_forward.sum()
                or len(obs[obs.type!=2])!=d.px_any.sum()):
            raise ValueError(f'Events differ from the block totals: {name}')
        match=False
        if baseline is not None and (baseline/'runs'/name).is_dir():
            if (baseline/'runs'/name/'blocks.tsv').read_bytes() != (folder/'blocks.tsv').read_bytes():
                raise ValueError(f'Previous trajectory differs: {name}')
            match=True
        model = 'dilute' if n==1 else mode
        values=reduce_run(meta,d)
        # For FD keep both normalizations, since Fig. 2c uses D_r on the ordinate.
        values['rho_Dr']=values['flip_over_gamma']*pe
        values['sign_Dr']=values['sign_over_gamma']*pe
        values['net_Dr']=values['net_over_gamma']*pe
        values['rho_Dr_model']=values['flip_over_Dr']
        # Non-overlapping portions of the retained blocks, not independent replicas.
        for key,part in [('early',d.iloc[:len(d)//2]),('late',d.iloc[len(d)//2:])]:
            window=reduce_run(meta,part)
            values[key+'_rho_Dr']=window['flip_over_gamma']*pe
            values[key+'_S']=window['S']
            values[key+'_end']=part.end.iloc[-1]
        records.append(dict(tag=name,model=model,seed=seed,rods=n,nL3=CONC[n],Pe=pe,
                         Pe_axis=meta['Pe'],start=start,stop=stop,steps=int(pd.read_csv(
                         folder/'blocks.tsv',sep=r'\s+').steps.sum()),flips=d.flip.sum(),
                         matched_previous=match,source='replay' if '_' in name
                         and name[:2] in ['D2','D3','D4','D6','H4','H6'] else 'new',**values))
        count=(folder/'directions.f32').stat().st_size/(12*n)
        if not count.is_integer() or abs(count-stop/meta['spacing'])>1.001:
            raise ValueError(f'Incomplete orientation sample in {name}')
        if mode=='HI' and pe in E_PE:
            intervals.extend(lag_rows(e,name,seed,n,pe,start,stop))
        if mode=='HI' and pe in A_PE and CONC[n] in A_N:
            paths[CONC[n],pe].append((folder/'directions.f32',meta))
    columns='tag seed rods nL3 Pe rod clock start stop observed strain_gap tau_star'.split()
    return pd.DataFrame(records),pd.DataFrame(intervals,columns=columns),paths


def previous_cases(baseline=None):
    """Reuse prior measured conditions not requiring additional time stamps."""
    source = baseline if baseline is not None else HERE.parent/'results'
    old=pd.read_csv(source/'replicas.csv')
    out=[]
    for _,r in old[old.code.isin(['D5','F4','F6','N'])].iterrows():
        pe=r.Pe_label
        out.append(dict(tag=f'{r.code}_{int(r.seed)}',seed=int(r.seed),model={'D':'dilute','F':'FD','N':'NB'}[r.code[0]],
            rods=int(r.rods),nL3=CONC[r.rods],Pe=pe,Pe_axis=r.Pe,start=r.begin_actual,
            stop=r.end_actual,steps=r.steps,flips=round(r.flip_over_gamma*r.rods*(r.end_actual-r.begin_actual)),
            source='saved',rho_Dr=r.flip_over_gamma*pe if pe else np.nan,rho_Dr_model=r.flip_over_Dr,
            net_Dr=r.net_over_gamma*pe if pe else np.nan,sign_Dr=r.sign_over_gamma*pe if pe else np.nan,
            flip_over_gamma=r.flip_over_gamma,**{k:r[k] for k in Q}))
    return pd.DataFrame(out)


def comparison_2c(runs):
    ref=pd.read_csv(HERE/'paper2c.csv')
    out=[]
    for (model,pe,nl),g in runs.groupby(['model','Pe','nL3']):
        if model=='NB':
            continue
        r=ref[(ref.model==model)&(ref.Pe==pe)&(ref.nL3==nl)].iloc[0]
        n=int(g.rods.iloc[0])
        avg=g.rho_Dr.mean()
        out.append(dict(model=model,Pe=pe,Pe_axis=g.Pe_axis.iloc[0],rods=n,nL3=nl,
            runs=len(g),flips=g.flips.sum(),theta=theta(n),F=frequency(pe,n if model!='FD' else 1),
            rho_Dr=avg,seed_sd=g.rho_Dr.std(),rho_Dr_model=g.rho_Dr_model.mean(),
            sign_Dr=g.sign_Dr.mean(),net_Dr=g.net_Dr.mean(),rho_gamma=g.flip_over_gamma.mean(),
            paper=r.value,read_low=r.read_low,read_high=r.read_high,status=r.status,
            percent=(avg/r.value-1)*100 if r.status!='pooled' else np.nan,
            early_rho_Dr=g.early_rho_Dr.mean(),late_rho_Dr=g.late_rho_Dr.mean(),
            source='+'.join(sorted(set(g.source))),**order(g[Q].mean().values)))
    return pd.DataFrame(out)


def km(times,complete):
    """Nonparametric mass with ties at the same time handled together."""
    nodes,inv,count=np.unique(times,return_inverse=True,return_counts=True)
    risk=len(times)-np.r_[0,np.cumsum(count[:-1])]
    hazard=np.bincount(inv,weights=complete.astype(float))/risk
    mass=np.r_[1.,np.cumprod(1.-hazard)[:-1]]*hazard
    return nodes,mass


def spreading(t,prob):
    total=prob.sum()
    if total<=0:
        return np.nan,np.nan
    mu=np.sum(t*prob)/total
    return mu,np.sqrt(np.sum((t-mu)**2*prob)/total)


def comparison_2e(intervals):
    ref=pd.read_csv(HERE/'paper2e.csv')
    rows,summary=[],[]
    for (pe,nl,clock),g in intervals.groupby(['Pe','nL3','clock']):
        t=g.tau_star.to_numpy()
        complete=g.observed.to_numpy()
        points,mass=km(t,complete)
        r=ref[(ref.Pe==pe)&(ref.nL3==nl)].sort_values('tau_star')
        width=r.bin_width.iloc[0]
        edges=np.arange(len(r)+1)*width
        x=(edges[:-1]+edges[1:])/2
        if not np.allclose(x,r.tau_star,atol=2.e-5):
            raise ValueError(f'Histogram spacing mismatch: {nl}, {pe}')
        counts=np.histogram(t[complete],edges)[0]
        raw=counts/(complete.sum()*width) if complete.any() else np.full(len(x),np.nan)
        p=np.histogram(points,edges,weights=mass)[0]/width
        # Comparison is limited to the published, readable bins. No extrapolation.
        finite=r.pdf.notna().values
        p0=r.pdf.to_numpy()
        paper_mu,paper_sd=spreading(x[finite],p0[finite])
        sim_mu,sim_sd=spreading(x[finite],p[finite])
        cumul=mass.cumsum()
        q=[points[np.searchsorted(cumul,v)] if cumul[-1]>=v else np.nan for v in (.25,.5,.75)]
        summary.append(dict(Pe=pe,nL3=nl,clock=clock,runs=g.tag.nunique(),
            pairs=complete.sum(),censored=(~complete).sum(),width=width,
            median=q[1],iqr=q[2]-q[0],unresolved_mass=max(0.,1-mass.sum()),
            shown_mass=sum(p*width),matched_mass=sum(p[finite]*width),read_mass=sum(p0[finite]*width),
            mode_read=x[np.nanargmax(p0)],mode_sim=x[p.argmax()],
            peak_read=np.nanmax(p0),peak_sim=p.max(),
            mean_read=paper_mu,sd_read=paper_sd,mean_sim=sim_mu,sd_sim=sim_sd,
            integral_abs_error=sum(abs(p[finite]-p0[finite])*width),
            integral_abs_error_raw=sum(abs(raw[finite]-p0[finite])*width),
            conventional_mean=t[complete].mean() if complete.any() else np.nan,
            conventional_sd=t[complete].std() if complete.any() else np.nan))
        for i,(_,row) in enumerate(r.iterrows()):
            rows.append(dict(Pe=pe,nL3=nl,clock=clock,tau_star=x[i],pdf=p[i],
                pdf_uncorrected=raw[i],observed_count=counts[i],bin_width=width,
                paper_pdf=row.pdf,status=row.status))
    return pd.DataFrame(rows),pd.DataFrame(summary)


def weighting(gaps, runs):
    """Use identical complete intervals for event- and rod-weighted means.

    A rod with fewer than two events has no estimable complete-gap mean.
    The first half of the retained span is a nested sensitivity check.
    """
    x=gaps[gaps.clock=='strain'].copy()
    lookup=runs.set_index('tag')
    rows=[]
    for (pe,nl),g in x.groupby(['Pe','nL3']):
        r=lookup[(lookup.Pe==pe)&(lookup.nL3==nl)&lookup.model.isin(['dilute','HI'])]
        for share in (.5,1.):
            end=r.start+share*(r.stop-r.start)
            if share==1.:
                end=r.stop
            a=g[g.observed & (g.stop<=g.tag.map(end)+1e-9)]
            means=a.groupby(['tag','rod']).tau_star.mean()
            rows.append(dict(Pe=pe,nL3=nl,window_fraction=share,runs=len(r),rods=r.rods.sum(),
                             rods_with_pairs=len(means),pairs=len(a),
                             event_weighted=a.tau_star.mean(),rod_weighted=means.mean()))
    return pd.DataFrame(rows)


def consistency(summary, rates):
    """Check the stationary, pooled-event prediction mean(gap*) = F / (rho/Dr).

    Histograms give conditional means over the matched readable bins. No
    scaling correction or estimate of the missing tails is applied here.
    """
    r=rates[rates.model.isin(['HI','dilute'])]
    table=summary[summary.clock=='strain'].merge(
        r[['Pe','nL3','F','rho_Dr','paper','status']],on=['Pe','nL3'],validate='one_to_one')
    table['implied_read']=(table.F/table.paper).where(table.status!='pooled')
    table['implied_sim']=table.F/table.rho_Dr
    for label in ['read','sim']:
        table['cv_'+label]=table['sd_'+label]/table['mean_'+label]
        table['mean_over_implied_'+label]=table['mean_'+label]/table['implied_'+label]
    return table[['Pe','nL3','F','status','implied_read','mean_read','mean_over_implied_read',
                  'implied_sim','mean_sim','mean_over_implied_sim','cv_read','cv_sim',
                  'read_mass','matched_mass']]


def estimate_sphere(samples,xyz,bandwidth,grid=64):
    """3D Gaussian convolution, evaluated on S². Equivalent in the continuum
    to exp[(p·q-1)/sigma²]. Use both ends and the vorticity reflection.
    """
    side=2*grid+1
    pos=np.rint(samples*grid).astype(np.int32)+grid
    index=(pos[:,0]*side+pos[:,1])*side+pos[:,2]
    vox=np.bincount(index,minlength=side**3).reshape((side,)*3).astype(float)
    vox+=vox[::-1,::-1,::-1].copy()
    vox+=vox[:,:,::-1].copy()
    smooth=gaussian_filter(vox,grid*np.radians(bandwidth),mode='constant',truncate=5)
    valid=np.all(np.isfinite(xyz),axis=-1)
    psi=np.full(xyz.shape[:2],np.nan)
    psi[valid]=map_coordinates(smooth,((xyz[valid]+1)*grid).T,order=1)
    return psi/np.nanmax(psi)


def sample_directions(paths):
    vectors=[]
    for file,meta in paths:
        n=meta['rods']
        raw=np.fromfile(file,dtype=np.float32).reshape(-1,n,3)
        after=(np.arange(len(raw))+1)*meta['spacing']>meta['burn']
        vectors.append(raw[after].reshape(-1,3))
    x=np.concatenate(vectors).astype(float)
    err=np.max(abs(np.linalg.norm(x,axis=1)-1))
    if not err<2e-6:
        raise ValueError('Non-unit rod direction')
    return x


def comparison_1a(paths,dest):
    d=np.load(HERE/'paper1a.npz')
    u,v=np.meshgrid(*[np.linspace(-1.,1.,241)]*2)
    xyz=np.dstack((u,v,np.sqrt(np.maximum(0.,1-u*u-v*v))))@d['basis']
    xyz[u*u+v*v>1]=np.nan
    images=np.full((3,3,*u.shape),np.nan,dtype=np.float32)
    rows=[]
    for i,nl in enumerate(A_N):
        for j,pe in enumerate(A_PE):
            cases=paths[nl,pe]
            if not cases:
                continue
            samples=sample_directions(cases)
            tensor=samples.T@samples/len(samples)
            director=np.linalg.eigh(tensor)[1][:,-1]
            angle=np.degrees(np.arccos(min(1.,abs(director[0]))))
            ref=d['psi'][i,j]
            valid=np.isfinite(ref)
            paper=ref[valid]/np.nanmax(ref)
            for width in (3.,5.,8.):
                sphere=estimate_sphere(samples,xyz,width)
                if width==5.:
                    images[i,j]=sphere
                projected=sphere[::4,::4][valid]
                projected/=projected.max()
                lr=np.log10(paper.clip(1e-3))
                ls=np.log10(projected.clip(1e-3))
                rows.append(dict(nL3=nl,Pe=pe,runs=len(cases),samples=len(samples),
                    bandwidth_deg=width,director_from_flow_deg=angle,log10_mae=np.mean(abs(ls-lr)),
                    log10_rms=np.sqrt(np.mean((ls-lr)**2)),log10_corr=np.corrcoef(lr,ls)[0,1],
                    fraction_above_01=(projected>=.1).mean(),paper_fraction_above_01=(paper>=.1).mean(),
                    Qxx=tensor[0,0],Qyy=tensor[1,1],Qzz=tensor[2,2],
                    **order(tensor[np.triu_indices(3)][[0,3,5,1,2,4]])))
    np.savez_compressed(dest/'orientation.npz',psi=images,Pe=A_PE,nL3=A_N,
                        bandwidth_deg=5.,basis=d['basis'],u=u[0,:],v=v[:,0])
    return pd.DataFrame(rows)


def build_tables(root,dest,baseline=None,partial=False):
    runs,gaps,paths=load_simulations(root,baseline,partial)
    if not len(runs):
        raise ValueError('No complete trajectories')
    dest.mkdir(exist_ok=False,parents=True)
    if baseline is not None and not partial and runs.matched_previous.sum()!=30:
        raise ValueError('Expected 30 matching trajectories in the baseline')
    all_runs=pd.concat([runs,previous_cases(baseline)],ignore_index=True)
    panel_c=comparison_2c(all_runs)
    panel_e,stats_e=comparison_2e(gaps)
    panel_a=comparison_1a(paths,dest)
    if not partial and (len(panel_a)!=27 or len(stats_e)!=30):
        raise ValueError('Missing conditions')
    figs={'replicas':all_runs,'intervals':gaps,'fig2c':panel_c,'fig2e':panel_e,
          'fig2e_stats':stats_e,'fig1a_stats':panel_a,'consistency':consistency(stats_e,panel_c),
          'weighting':weighting(gaps,all_runs)}
    for name,result in figs.items():
        result.to_csv(dest/(name+'.csv'),index=False,float_format='%.11g')
    print(f'Completed {len(runs)} trajectories, {runs.steps.sum():,} steps')
    if baseline:
        print('Previous trajectories with identical blocks:',int(runs.matched_previous.sum()))
    print('Fig. 2(c) conditions:',len(panel_c))
    print('Fig. 1(a) panels:',len(panel_a)//3)
    print('Fig. 2(e) distributions:',len(stats_e)//2)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root',type=Path)
    parser.add_argument('dest',type=Path)
    parser.add_argument('--baseline',type=Path)
    parser.add_argument('--partial',action='store_true',help='diagnostic while running')
    build_tables(**vars(parser.parse_args()))

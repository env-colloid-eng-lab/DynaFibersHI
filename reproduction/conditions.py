"""Dimensionless conditions in arXiv:2605.16723v1 pp. 1, 2, 8–9."""
import math, re
from pathlib import Path

N=10
def params(rods,pe,mode,seed,strains,cut=1.0,substeps=1):
    assert mode in ('HI','INTRA','FD','NB') and rods>=1
    temp=0. if mode=='NB' else 1.
    dr=(4 if mode=='FD' else 3*math.log(N/2))/(math.pi*(2*N)**3)
    gamma=1. if mode=='NB' else pe*dr
    kb=max(250*N*temp,4*gamma*N**4/math.log(N/2))
    ks=max(0.4*kb,16*gamma*N**2/math.log(N/2))
    dt=math.log(N/2)/(2*gamma*N**3)
    if temp:dt=min(.0025/temp,dt)
    # kc is unspecified in the text. The repository sets kc = ks.
    result=dict(nrods=rods,bprod=N,Hr_ngb=20*cut,ks=ks,kb=kb,kc=ks,temp=temp,
                aligned='.false.',hydrodynamic='.false.' if mode=='FD' else '.true.',
                BD_method=1,jeffery='.false.',gamma=gamma,t_end=strains/gamma,
                dt=dt/substeps,plt_freq=1000,dump=1000,seed_in=seed)
    if mode=='INTRA':
        result['interrod_hi']='.false.'
    return result

def namelist(args):
    src=Path(__file__).resolve().parent.parent/'DynaColloids'/'input.txt'
    txt=src.read_text()
    # Keep the original template and legacy namelists byte-for-byte unchanged.
    if 'interrod_hi' in args and not re.search(r'(?m)^interrod_hi\s*=',txt):
        txt=txt.replace('&rods_paramaters','&rods_paramaters\ninterrod_hi = .true.',1)
    for k,v in args.items():
        txt,n=re.subn(r'(?m)^('+k+r'\s*=\s*)[^\s!]+',lambda m:m[1]+str(v),txt)
        assert n==1,k
    return txt

"""Run a fixed count of rods in the original 60a box. All paths must be new."""
from pathlib import Path
import argparse, subprocess, sys, json, time
from concurrent.futures import ThreadPoolExecutor

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent))
from conditions import params, namelist
from run import SCALE


def prepare(d,n,pe,end,burn,seed,mode,exe):
    d.mkdir(parents=True,exist_ok=False)
    axis=pe*SCALE if mode=='FD' else pe
    p=params(n,axis,mode,seed,end)
    p.update(plt_freq=10000,dump=10000)
    spacing=max({10:.001,100:.005,1000:.01}.get(pe,.025),end*n/350000)
    meta=dict(rods=n,Pe=axis,Pe_label=pe,burn=burn,end=end,seed=seed,mode=mode,
              spacing=spacing,exe=exe.name,parameters=p)
    (d/'params.json').write_text(json.dumps(meta,indent=2))
    (d/'input.txt').write_text(namelist(p))
    (d/'spacing.txt').write_text(str(spacing)+'\n')
    return meta


def run(exe,root,name,n,pe,end,burn,seed,mode='HI'):
    d=root/name
    meta=prepare(d,n,pe,end,burn,seed,mode,exe)
    start=time.monotonic()
    print('start',name,flush=True)
    with (d/'run.log').open('w') as log:
        subprocess.run([str(exe.resolve())],cwd=d,stdout=log,stderr=subprocess.STDOUT,check=True)
    stop=float((d/'blocks.tsv').read_text().splitlines()[-1].split()[1])
    if abs(stop-end)>.001:
        raise ValueError(f'Incomplete calculation {name}')
    print('done',name,round(time.monotonic()-start,2),'seconds',flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('exe',type=Path)
    p.add_argument('root',type=Path)
    p.add_argument('plan',type=Path,help='name n Pe strain burn seed [mode]')
    p.add_argument('-j',type=int,default=4)
    args=p.parse_args()
    def submit(line):
        name,n,pe,end,burn,seed,*mode=line.split()
        run(args.exe,args.root,name,int(n),float(pe),float(end),float(burn),int(seed),*mode)
    with ThreadPoolExecutor(args.j) as pool:
        list(pool.map(submit,[line.split('#')[0] for line in args.plan.read_text().splitlines()
                              if line.split('#')[0].strip()]))

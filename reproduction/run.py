"""Run one independent simulation per subdirectory. Existing data are protected."""
from pathlib import Path
import argparse,json,subprocess,math,time
from concurrent.futures import ThreadPoolExecutor
from conditions import params,namelist
SCALE=3*math.log(5)/4
# Prefix, rod count, shear-rate index (HI Pe), strain, burn-in, replicas, cutoff
plan={
 'D2':(1,100,500,50,5,1.),
 'D3':(1,1000,1200,150,5,1.),
 'D4':(1,10000,2500,300,5,1.),
 'D5':(1,100000,4000,500,5,1.),
 'D6':(1,1000000,6000,650,5,1.),
 'F4':(30,10000,350,70,5,1.),
 'F5':(30,100000,500,100,5,1.),
 'F6':(30,1000000,800,150,5,1.),
 'H4':(30,10000,350,70,5,1.),
 'H5':(30,100000,500,100,5,1.),
 'H6':(30,1000000,800,150,5,1.),
 'F4half':(30,10000,350,70,5,1.),
 'F6half':(30,1000000,800,150,5,1.),
 'H4half':(30,10000,350,70,5,1.),
 'N':(30,0,5000,0,4,1.)}

def run(job):
    exe,root,code,seed=job
    rods,index,end,burn,_,cut=plan[code]
    mode={'F':'FD','H':'HI','D':'HI','N':'NB'}[code[0]]
    pe=index*SCALE if mode=='FD' else index
    tags=dict(code=code,seed=seed,rods=rods,mode=mode,Pe=pe,Pe_label=index,cut=cut,end=end,burn=burn,executable=exe.name)
    args=params(rods,pe,mode,seed,end,cut,2 if code.endswith('half') else 1)
    args.update(plt_freq=10000,dump=10000)
    target=root/f'{code}_{seed}'
    target.mkdir(parents=True,exist_ok=False)
    (target/'input.txt').write_text(namelist(args))
    (target/'params.json').write_text(json.dumps(dict(**tags,parameters=args),indent=2))
    t=time.monotonic()
    print('start',target.name,flush=True)
    with (target/'run.log').open('w') as log:
        subprocess.run([str(exe)],cwd=target,stdout=log,stderr=subprocess.STDOUT,check=True)
    last=(target/'blocks.tsv').read_text().splitlines()[-1].split()
    assert float(last[1])>=end-1e-7 and float(last[1])<end+.01
    print('finished',target.name,'%.1f s'%(time.monotonic()-t),flush=True)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('exe',type=Path)
    p.add_argument('root',type=Path)
    p.add_argument('codes',nargs='+',choices=plan)
    p.add_argument('-j',type=int,default=4)
    p.add_argument('--first',type=int,default=0)
    p.add_argument('--last',type=int,default=5)
    a=p.parse_args()
    jobs=[(a.exe.resolve(),a.root,c,5510+97*j) for j in range(a.first,a.last)
              for c in a.codes if j<plan[c][4]]
    with ThreadPoolExecutor(a.j) as pool:list(pool.map(run,jobs))

"""Build in an empty temporary directory. Never write into the Fortran tree."""
import argparse, re, subprocess, shutil, tempfile
from pathlib import Path
src=Path(__file__).resolve().parent
orig=src.parent/'DynaColloids'

def change(s,old,new):
    if s.count(old)!=1:raise ValueError(f'expected one occurrence of {old}')
    return s.replace(old,new)

def build(exe,profile,check=False):
    one=Path(exe).resolve()
    if one.exists():raise FileExistsError(one)
    with tempfile.TemporaryDirectory() as tmp:
        root=Path(tmp)
        shutil.copyfile(orig/'Makefile',root/'Makefile')
        (root/'src').mkdir()
        for file in (orig/'src').glob('*.f90'):
            f=file.name
            s=file.read_text()
            if f=='main.f90' and profile!='original':
                s=change(s,'    call print_config()', '    call measure_step()\n    call print_config()')
                s=change(s,'end program main','contains\n'+(src/'observe.inc').read_text()+'\nend program main')
                if profile=='diagnostic':
                    s=change(s,'integer :: i         ! auxiliary integer', 'real*8 :: old_stress(3)\ninteger :: i         ! auxiliary integer')
                    s=change(s,'    ! + STOCHASTICITY AND HI', '''    call comp_stress()
    old_stress=[Sigma(1,3)/gamma, Sigma(1,1)-Sigma(3,3), Sigma(2,2)-Sigma(3,3)]
    ! + STOCHASTICITY AND HI''')
                    s=change(s,'    call measure_step()', '    call measure_step()\n    call save_one()')
                    s=change(s,'end program main',(src/'diagnostic.inc').read_text()+'\nend program main')
            if profile in ('vector','athermal'):
                # Only self and the current Hngb blocks are ever read.
                # Store M(slot,alpha,beta,i) with self in slot 1, neighbour p
                # in slot p+1. Unused entries need no dense zero-fill.
                if f=='hydrodynamic_mod.f90':
                    begin=s.index('subroutine mobility_matrix_ngb()')
                    end=s.index('end subroutine mobility_matrix_ngb',begin)+len('end subroutine mobility_matrix_ngb')
                    h=s[:begin]
                    # The all-pairs alternative is not called by this program.
                    h=re.sub(r'Mob\(i,j,([:123]+),([:123]+)\)',r'Mob(j,\1,\2,i)',h)
                    s=h+(src/'row.inc').read_text()+s[end:]
                if f=='set_mod.f90':
                    s=change(s,'Mob(1:np,1:np,1:3,1:3)','Mob(1:np,1:3,1:3,1:np)')
                for slot,col in [('i','1'),('1','1'),('j','p+1'),('k[+]1','k+1')]:
                    s=re.sub(r'Mob\(i,'+slot+r',([:123]+),([:123]+)\)',r'Mob('+col+r',\1,\2,i)',s)
                s=re.sub(r'Hngb\(i,(m\+1|p|k|cnt)\)',r'Hngb(\1,i)',s)
                if f=='main.f90' and profile=='athermal':
                    # Initialization, including its full random sequence, is unchanged.
                    start=s.index('    call RANDOM_NUMBER(rand_vec)')
                    end=s.index('    ! + EVOLVE BEADS IN TIME',start)
                    s=s[:start]+"""    if(temp/=0d0.or..not.hydrodynamic) error stop 'expected non-Brownian HI'
    call mobility_matrix_ngb()
    noise=0d0
"""+s[end:]
            (root/'src'/f).write_text(s)
        flags='-O3 -march=native -funroll-loops -flto -fopenmp -ffp-contract=off -Jmod'
        if profile in ('vector','athermal'):
            flags+=' -fno-math-errno -fno-trapping-math'
            if 'avx512f' in Path('/proc/cpuinfo').read_text():
                flags+=' -mprefer-vector-width=512'
        if check:flags='-O1 -ffp-contract=off -g -fcheck=all -fbacktrace -Jmod'
        subprocess.run(['make','-j1','FFLAGS='+flags],cwd=root,check=True)
        shutil.copy2(root/'DynaColloids.exe',one)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('exe',type=Path)
    p.add_argument('profile',choices=['original','measure','vector','athermal','diagnostic'])
    p.add_argument('--check',action='store_true')
    v=p.parse_args();build(v.exe,v.profile,v.check)

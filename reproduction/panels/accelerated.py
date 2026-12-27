"""Enable the paired RPY kernel in a temporary copy. Verify against the original."""
import re
from pathlib import Path
from build import change
HERE=Path(__file__).resolve().parent

def install(dyn,scripts):
    checked = (dyn/'verify').exists()
    p=dyn/'src'/'main.f90'
    text=p.read_text()
    if not checked:
        text=text.replace('call hydro_ngb_list()', 'continue')
    start=text.index('    if(hydrodynamic)then    ! if hydrodynamic interactions are on, we need to compute the mobility')
    stop=text.index('    call evolve_x()',start)
    if checked:
        text=text[:stop]+(HERE/'verify.inc').read_text()+'\n'+text[stop:]
    else:
        text=text[:start]+'    call paired_rpy()\n'+text[stop:]
    p.write_text(text)
    loop=(HERE/'inner.inc').read_text()
    no_update=re.sub(r'! BEGIN TEA.*?! END TEA','',loop,flags=re.S)
    source=change((HERE/'pairs.inc').read_text(),'            ! INSERT PAIR LOOPS',
                  '            if(refresh)then\n'+loop+'            else\n'+no_update+'            endif')
    with (scripts/'observe.inc').open('a') as f:
        f.write('\n'+source)

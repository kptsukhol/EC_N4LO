"""Direct FORCER reduction after mapping scalar products to i1,...,i14."""
from pathlib import Path
import re
import subprocess
if __package__:
    from .backend import FORM, FORCER, templates
else:
    from backend import FORM, FORCER, templates


def direct_header():
    # The input already contains the loop order and the result of ToForcer.
    text=(FORCER/'forcer.h').read_text()
    start='#procedure ForcerImpl()'
    stop='* Compute the integrals.'
    assert text.count(start)==text.count(stop)==1
    front,rest=text.split(start)
    skipped,tail=rest.split(stop)
    for token in ['#call matchTopologies(1)','#call ToForcer()','#call loadTopologies()']:
        assert skipped.count(token)==1
    assert tail.count('#call DoForcer()')==1
    return front+start+'\n'+stop+tail


def reduce_isp(work,files,*,scheme='msbar',depth=4):
    """Reduce {topology: filename} and sum. Each file is a FORM polynomial with no semicolon."""
    work=Path(work)
    work.mkdir(parents=True,exist_ok=True)
    if scheme not in ('msbar','gscheme') or depth not in range(10) or not files:
        raise ValueError('unsupported FORCER option or empty input')
    loops={}
    for family in templates().values():
        for free,_,name,_,_ in family:
            assert loops.setdefault(name,len(free)-1)==len(free)-1
    opts=f'{scheme}expand={depth},polyratfunexpand=off'+(',keepzeta2' if scheme=='msbar' else '')
    lines=['#-','Off Statistics;','#include direct.h','S d,lab;','L DIS=0']
    for name,source in files.items():
        path=Path(source).resolve(strict=True)
        if not path.stat().st_size:
            raise ValueError(f'empty {path}')
        lines.extend([f'+order^{loops[name]}*{name}*(',f'#include {path}',')'])
    lines.extend([';','.sort','PolyRatFun rat;','id d^n?=rat((4-2*ep)^n,1);','.sort','PolyRatFun;','.sort',f'#call Forcer({opts})','.sort',
                  '#write <answer.txt> "%E",DIS','.end'])
    (work/'reduce.frm').write_text('\n'.join(lines)+'\n')
    (work/'direct.h').write_text(direct_header())
    (work/'answer.txt').unlink(missing_ok=True)
    with (work/'reduce.log').open('w') as log:
        ret=subprocess.run([FORM,'-p',f'{FORCER}:{FORCER}/forcer','-t','.', 'reduce.frm'],cwd=work,stdout=log,stderr=subprocess.STDOUT)
    if ret.returncode or 'WARNING:' in (work/'reduce.log').read_text():
        raise RuntimeError(f'FORCER failed, see {work}/reduce.log')
    ans=re.sub(r'[\s\\]+','',(work/'answer.txt').read_text())
    if not re.fullmatch(r'(?:[0-9+*/^()-]|ep|lab|z)+',ans):
        raise RuntimeError(f'incomplete reduction, see {work}/answer.txt')
    return ans

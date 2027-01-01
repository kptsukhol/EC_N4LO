"""Compare raw graph and pre-mapped reductions with independent FORM labels."""
from pathlib import Path
import json
import re
import subprocess
import sys

from backend import FORM
from packed import reduce_isp
from verify import census
from maps import graphs
from compact import sectors


def main(work,maps,reference):
    work.mkdir(parents=True,exist_ok=True)
    _,pilots=census()
    ref=json.loads(reference.read_text())
    assert pilots.keys()==ref.keys()
    files={}
    vx=graphs()
    total=kept=0
    for i,(name,expr) in enumerate(pilots.items()):
        squares={}
        for line in (maps/f'{name}.txt').read_text().splitlines():
            a,b,*c=map(int,line.split())
            if a==b:
                squares[a]=c.index(2)
        powers=re.findall(r'\(p(\d+)\.p\1\)\^\((-?\d+)\)',expr)
        factors=[f'i{squares[int(v)]}^({p})' for v,p in powers]
        mask=sum(1<<(squares[int(v)]-1) for v,p in powers if int(p)<0)
        flags=(maps/f'{name}.masks').read_text().strip()
        assert flags[mask]=='1'
        active={i for i,c in enumerate(flags) if c=='1'}
        assert set(sectors(vx[name],maps/f'{name}.txt'))==active
        total+=len(flags)
        kept+=len(active)
        path=work/f'{name}.inc'
        path.write_text(f'+rat(128,128)*lab^{i}*'+'*'.join(factors)+'\n')
        files[name]=path
    assert (total,kept)==(56196,6781)
    ans=reduce_isp(work,files)
    expected='-'.join(f'lab^{i}*({ref[k]})' for i,k in enumerate(pilots))
    (work/'check.frm').write_text(f"""Off Statistics;
S ep,lab,z2,...,z12,z5z3;
L Diff={ans}-{expected};
.sort
#if termsin(Diff)!=0
 #message ISP mismatch
 #terminate
#endif
.end
""")
    subprocess.run([FORM,'-q','check.frm'],cwd=work,check=True)


if __name__=='__main__':
    assert __debug__
    main(*map(Path,sys.argv[1:]))

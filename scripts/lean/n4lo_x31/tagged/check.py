"""Low-cost checks of the stored stripped moments (no ancillary files needed)."""
from pathlib import Path
import sys

import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from tagged import dx, table, values


def check():
    t=table()
    assert sorted(t)==list(range(23,694))
    assert {i for i,e in t.items() if e.get('projected')}=={383,386,398,408,462,653}
    for i,e in t.items():
        if e.get('shift')==0:
            assert 'depth' in e and max(map(int,e['coeff']))<=e['depth']
        else:
            try:
                values(i)
            except ValueError:
                continue
            raise AssertionError(i)
    # Q^2=1. Nested mass and energy beta integrals, independent of the GPLs.
    ep=sp.Symbol('ep')
    m=(3-4*ep)*(4-5*ep)/((1-2*ep)*(2-3*ep))
    s=(3-5*ep)/(1-3*ep)
    y=(2-3*ep)/(1-2*ep)
    for lhs,rhs in [(values(69),(4-5*ep)/(1-2*ep)), (dx(70),m), (values(70),m*s*y)]:
        assert sp.series(rhs,ep,0,2).removeO()==lhs[0]+lhs[1]*ep
    # Dirichlet weights in the 3-body nonplanar form factor cut.
    for i,c,d in [(229,5,-4),(215,-5,2)]:
        assert dx(215)==dx(229)
        v=dx(i)
        reference={j:sp.expand(sum(u*c*d**(j-k-1) for k,u in v.items() if k<j))
                   for j in range(min(v)+1,4)}
        assert reference==values(i)
    # Regression check for the choice of (1-x)^k and restored moments.
    a,b,c=sp.symbols('gccedcb gcecdcb gcedccb')
    for i in (383,386,398,408,462,653):
        j=5-t[i]['n']
        for m,v in values(i,j).items():
            mixed={s:0 for s in v.free_symbols if str(s).startswith('g')}
            expected=288*(1 if j else 24)*(2*a+b+2*c) if m==j else 0
            assert (v-v.xreplace(mixed)-expected).expand()==0
    print('Passed 69, 70, 215, 229, projected GPLs and missing-input guards')


if __name__=='__main__':
    check()

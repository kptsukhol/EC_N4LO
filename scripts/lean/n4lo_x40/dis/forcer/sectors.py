"""Eliminate scaleless pinches from integer propagator integrals before FORM."""
from pathlib import Path
import sys

from backend import templates,code
from maps import graphs


def connected(n,vectors):
    # Network incidence matrices give regular matroids. All ranks and fundamental
    # circuit supports agree over F_2 and Q. Q is the first basis element.
    basis={1:(1,1)}
    linked=[1<<i for i in range(n)]
    for v in vectors:
        support=0
        while v:
            pivot=v&-v
            if pivot not in basis:
                basis[pivot]=(v,support^(1<<len(basis)))
                break
            x,y=basis[pivot]
            v^=x
            support^=y
        if not v:
            for i in range(n):
                if support&(1<<i):
                    linked[i]|=support
    if len(basis)<n:
        return False
    seen=1
    for _ in range(n):
        for i in range(n):
            if seen&(1<<i):
                seen|=linked[i]
    return seen==(1<<n)-1


def support(n,labels,path):
    rows={}
    for line in path.read_text().splitlines():
        i,j,*coeff=map(int,line.split())
        if i!=j:
            continue
        k=coeff.index(2)
        v=code(labels[i])
        assert rows.setdefault(k,v)==v
    assert rows.pop(0)==1
    assert len(rows)<=11
    assert max(rows)==len(rows)
    assert len(set(rows.values()))==len(rows)
    m=len(rows)
    out=[]
    for mask in range(1<<m):
        active=[v for k,v in rows.items() if mask&(1<<(k-1))]
        out.append(len(active)>=n and connected(n,active))
    assert out[-1]
    return out


def generate(root,rows=None):
    coord={vx:(len(free),out) for family in templates().values() for free,out,_,vx,_ in family}
    sectors={}
    for topo,vx in (graphs() if rows is None else rows).items():
        allow=support(*coord[vx],root/f'{topo}.txt')
        sectors[topo]=allow
        (root/f'{topo}.masks').write_text(''.join(str(int(x)) for x in allow)+'\n')
    return sectors


if __name__=='__main__':
    assert __debug__
    generate(Path(sys.argv[1]))

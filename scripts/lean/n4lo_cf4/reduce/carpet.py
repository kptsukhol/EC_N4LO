"""Exchange the fixed momentum with a carpet momentum by homogeneity."""
from itertools import product
from fractions import Fraction
from bubble import _project,_pair,_coords,write_bubble
from triangle import layout,canon_lib


def find(rows,mask):
    L=len(rows[0])-1
    for v in product((0,1,-1),repeat=L):
        # Changing p while compensating the loops by v changes one edge.
        f=[(i,sum(x*y for x,y in zip(r,(*v,1)))) for i,r in enumerate(rows) if mask>>i&1]
        a=[(i,s) for i,s in f if s]
        if len(a)==1 and abs(a[0][1])==1:
            i,s=a[0]
            q=tuple(-s*x for x in rows[i][:-1])
            assert any(q)
            return i,s,v,q


def exchange(basis,shifts,mask,op):
    rows,coords,matrix=layout(basis)
    L=len(rows[0])-1
    i,s,v,q=op
    j=next(i for i,a in enumerate(q) if abs(a)==1)
    # Old loops = y + v t, t = old p. Trade y_j for Q=q.y and put Q²=1.
    unit=tuple(tuple(int(i==j) for j in range(L+1)) for i in range(L+1))
    free=[k for k in range(L) if k!=j]
    y={k:unit[t+1] for t,k in enumerate(free)}
    y[j]=tuple(q[j]*(unit[L][h]-sum(q[k]*y[k][h] for k in free)) for h in range(L+1))
    T=tuple((v[k],*y[k][1:]) for k in range(L))+(unit[0],)
    assert abs(canon_lib.det_int(T))==1
    physical=tuple(_project(r,T) for r in rows)+(unit[0],)
    assert physical[i]==(s,)+(0,)*(L-1)+(-s,)
    # Keep the old 14 coordinates and insert t² as an extra, dependent
    # denominator. Bubble reduction needs a forward map only.
    C=_coords(L)
    transform=tuple(tuple(a*b for a,b in ((T[i][h],T[i][k]) for h,k in C))
                    if i==j else _pair(T[i],T[j],C) for i,j in coords)
    new=[_project(r,transform) for r in matrix]
    new.insert(len(rows),new.pop())
    for r,f in zip(physical,new):
        assert f==tuple(r[a]*r[b] for a,b in C)
    config=(physical,C,tuple(new)+(unit_row(len(C)),))
    beta=-L-1-sum(shifts)
    return config,[*shifts,beta],mask|(1<<len(rows)),(len(rows),i,s,unit[0][:-1])


def unit_row(n):
    return (0,)*(n-1)+(1,)


def census(root):
    import json
    from collections import Counter
    out=Counter()
    for key,d in json.loads((root/'index.json').read_text()).items():
        for m,kind in json.loads((root/(key+'.cuts')).read_text())['classes'].items():
            if not kind.startswith('irreducible'):continue
            op=find(d['basis']['physical'],int(m))
            out['all']+=1
            if op:
                out['carpet']+=1
                out[str(int(m).bit_count())+' lines']+=1
                out['outer shift']+=d['powers'][op[0]] if op[0]<8 else 0
            if (key,m) in [('10','2042'),('25','2038')]:print(key,m,op)
    return out


if __name__=='__main__':
    from pathlib import Path
    import sys
    print(census(Path(sys.argv[1])))

"""Euler IBP on an active triangle, including nonhomogeneous numerator slots."""
from fractions import Fraction as Q
from functools import lru_cache
from pathlib import Path
import sys

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'families'))
from shared import canon_lib


def layout(basis):
    if 'physical' in basis:
        rows=tuple(tuple(map(int,v)) for v in basis['physical'])
        coords=tuple(map(tuple,basis['coordinates']))
        matrix=tuple(tuple(map(Q,row)) for row in basis['matrix'])
    else:
        rows=tuple(tuple(map(int,v)) for v in basis['physical_momentum_rows'])
        names=list(basis['loop_basis'])+['p']
        coords=tuple(tuple(map(names.index,key.split('.'))) for key in basis['scalar_product_coordinates'])
        matrix=tuple(tuple(Q(x)/(1+(a!=b)) for x,(a,b) in zip(r,coords,strict=True))+(Q(c),)
                     for r,c in zip(basis['matrix'],basis['p2_offsets'],strict=True))
    loop=len(rows[0])-1
    sz=len(coords)
    assert len(matrix)==sz and all(len(r)==sz+1 for r in matrix)
    for v,r in zip(rows,matrix):
        assert r==tuple(v[i]*v[j] for i,j in coords)+(v[-1]**2,)
    return rows,coords+((loop,loop),),matrix+((0,)*sz+(1,),)


@lru_cache(None)
def inverse(matrix):
    return canon_lib.mat_inv(matrix)


@lru_cache(None)
def euler(coords,matrix,k,v):
    """Rows E such that k d/dk D_i = sum_j E[i,j] D_j, including D_last=1."""
    lookup={pair:i for i,pair in enumerate(coords)}
    v=tuple(v)+(0,)
    assert sum(x*y for x,y in zip(k,v,strict=True))==1
    inv=inverse(matrix)
    out=[]
    for row in matrix:
        t=[0]*len(coords)
        for (a,b),c in zip(coords,row,strict=True):
            if not c:continue
            for i,j in ((a,b),(b,a)):
                if not v[i]:continue
                for l,z in enumerate(k):
                    if z:
                        fact=(1+(a!=b))*(1+(j==l))
                        t[lookup[min(l,j),max(l,j)]]+=Q(fact,2)*c*v[i]*z
        y=[0]*len(coords)
        for h,c in enumerate(t):
            if c:
                for j,u in enumerate(inv[h]):
                    if u:y[j]+=c*u
        out.append(tuple(y))
    return tuple(out)


def operator(info,mask,op):
    rows,coords,matrix=info
    a,b,c,u,v,direction=op
    E=euler(coords,matrix,rows[a],tuple(direction))
    for i in range(len(rows)):
        if not mask>>i&1:continue
        y=[0]*len(coords)
        if i==a:y[i]=2
        elif i in (b,c):
            y[i]=y[a]=1
            y[u if i==b else v]=-1
        assert tuple(y)==E[i]
    inactive={i for i in range(len(E)-1) if not mask>>i&1}
    order=[]
    while inactive:
        ready={i for i in inactive if all(i==j or not E[i][j] for j in inactive)}
        if not ready:break
        inactive-=ready
        order.extend(sorted(ready))
    return E,order,inactive


def analyze(info,shifts,mask,op):
    rows,coords,_=info
    a,b,c,u,v,_=op
    n=len(coords)-1
    assert len(shifts)==len(rows) and mask>>len(rows)==0
    assert all(mask>>i&1 for i in (a,b,c,u,v)) and len({a,b,c,u,v})==5
    assert not any(shifts[i] for i in (a,u,v))
    assert all(not s or mask>>i&1 for i,s in enumerate(shifts))
    E,order,rest=operator(info,mask,op)
    if rest:return None
    # Grade g = n_a+n_u+n_v-sum_i rank_i*n_i (sum over inactive slots).
    # Every active triangle term lowers g by 1. An inactive numerator
    # derivative lowers g by at least 1, even if it inserts another ISP.
    grade=[0]*(n+1)
    grade[a]=grade[u]=grade[v]=1
    deriv=[]
    for i in order:
        diag=E[i][i]
        assert diag in (0,1)
        terms=[(j,y) for j,y in enumerate(E[i]) if j!=i and y]
        grade[i]=min([0]+[grade[j]-1 for j,_ in terms])
        if diag or terms:
            deriv.append((i,int(diag),terms))
    return grade,deriv


def choose_triangle(basis,shifts,mask,ops):
    """Prefer fewer and shorter off-diagonal chains and unshifted arms."""
    info=layout(basis)
    def score(op):
        ans=analyze(info,shifts,mask,op)
        if not ans:return (1,)
        grade,deriv=ans
        return (0,sum(len(row) for i,d,row in deriv),-sum(grade),
                sum(bool(shifts[i]) for i in op[1:3]),len(deriv))
    op=min(ops,key=score)
    if score(op)[0]:raise ValueError('no acyclic Euler operation in this sector')
    return op


def write_triangle(out,basis,shifts,mask,op):
    """Serialize a native Euler recurrence for cf4::Triangle. Slots are zero-based.

    For a cyclic choice, use an acyclic operation in the same sector when
    possible. Return the actual operation used. The 5L basis may be passed
    directly from registry.json or in the same format as shifted 4L.
    """
    if not __debug__:raise RuntimeError('keep assertions enabled')
    info=layout(basis)
    ans=analyze(info,shifts,mask,op)
    if not ans:
        from cuts import cuts
        cls,ops=cuts(info[0],mask,shifts)
        if cls!='triangle':raise ValueError('no triangle in sector')
        op=choose_triangle(basis,shifts,mask,ops)
        ans=analyze(info,shifts,mask,op)
    grade,deriv=ans
    print('tri1',len(grade)-1,len(shifts),mask,*op[:5],file=out)
    print(*shifts,file=out)
    print(*grade,file=out)
    print(len(deriv),file=out)
    for i,diag,terms in deriv:
        print(i,diag,len(terms),*(t for j,y in terms for t in (j,y.numerator,y.denominator)),file=out)
    return op

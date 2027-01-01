"""Prepare one exact tensor-bubble step. See bubble.h for the weighted kernel."""
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations
from triangle import layout, inverse


def _coords(L):
    return tuple((i,i) for i in range(L))+tuple(combinations(range(L+1),2))+((L,L),)


def _pair(x,y,coords):
    # Coefficients of 2*x.y in (z_i², 2*z_i.z_j, p²).
    return tuple(x[i]*y[j]+x[j]*y[i] for i,j in coords)


def _project(row,matrix):
    r=[0]*len(matrix[0])
    for v,m in zip(row,matrix,strict=True):
        if v:
            for j,c in enumerate(m):
                if c:r[j]+=v*c
    return tuple(r)


def _extend(rows,n):
    """Complete independent rows by unit vectors. Return matrix + unit IDs."""
    pivots={}
    result=[]
    ids=[]
    for j,x in enumerate([*rows,*[tuple(int(i==j) for i in range(n)) for j in range(n)]]):
        a=list(x)
        for k,v in pivots.items():
            if a[k]:
                c=a[k]
                a=[b-c*d for b,d in zip(a,v)]
        if any(a):
            i=next(i for i,c in enumerate(a) if c)
            pivots[i]=tuple(Q(c,a[i]) for c in a) if a[i]!=1 else a
            result.append(x)
            if j>=len(rows):ids.append(j-len(rows))
            if len(result)==n:break
        else:
            assert j>=len(rows)
    assert len(result)==n
    return result,ids


@lru_cache(16384)
def _reduced_basis(physical):
    L=len(physical[0])-1
    coords=_coords(L)
    unit=(0,)*(len(coords)-1)+(1,)
    squares=[tuple(v[i]*v[j] for i,j in coords) for v in physical]
    mat,ids=_extend([unit,*squares],len(coords))
    forms=[f'D{i+1}' for i in range(len(physical))]
    for i in ids:
        s,t=coords[i]
        forms.append(f'2*{s}.{t}' if s!=t else f'{s}^2')
    basis=dict(physical=list(map(list,physical)),coordinates=list(map(list,coords[:-1])),
               matrix=list(map(list,mat[1:])),forms=forms)
    im=inverse(tuple(mat[1:]+[unit]))
    return basis,coords,tuple(tuple(int(x) if x.denominator==1 else x for x in r) for r in im)


@lru_cache(256)
def _split(rows,coords,matrix,x,y,s,direction):
    """Adapt u=q_x, y_i=z_i-dir_i*u with one redundant y_j eliminated."""
    L=len(rows[0])-1
    a=rows[x]
    d=tuple(direction)+(0,)
    assert sum(c*t for c,t in zip(a,d))==1
    assert sum(c*t for c,t in zip(rows[y],d))==s and abs(s)==1
    # Eliminate y_j from a.y=0 with a_j = +/-1. Choose a pivot on the
    # direction too, so all surviving physical rows remain network rows.
    j=next(j for j in range(L) if a[j]*d[j]==1)
    free=[k for k in range(L+1) if k!=j]
    T=tuple(tuple(-a[j]*a[k] if i==j else int(i==k) for k in free) for i in range(L+1))
    M=tuple((v,*r) for v,r in zip(d,T))
    assert _project(a,M)==(1,)+(0,)*L
    # Exact inverse z_i = d_i*u+y_i on all retained components.
    back=(a,*[tuple(int(k==i)-d[i]*a[k] for k in range(L+1)) for i in free])
    assert all(_project(r,back)==tuple(int(i==j) for j in range(L+1))
               for i,r in enumerate(M))
    reduced=tuple(_project(row,M) for row in rows)
    q=tuple(-s*t for t in reduced[y][1:])
    assert any(q)
    cnew=_coords(L-1)
    split=[]
    for row in matrix[:-1]:
        # F=A*u²+2*u.v+W. Only v contains a possible attached tensor index.
        A=0
        v=[0]*L
        W=[0]*len(cnew)
        for c,(i,k) in zip(row,coords,strict=True):
            if not c:continue
            c=Q(c,2) if i==k else c
            A+=c*2*d[i]*d[k]
            for h in range(L):
                v[h]+=c*(T[i][h]*d[k]+T[k][h]*d[i])
            for h,g in enumerate(_pair(T[i],T[k],cnew)):
                W[h]+=c*g
        def simplify(t):
            return int(t) if t.denominator==1 else t
        split.append((simplify(A),tuple(map(simplify,v)),tuple(map(simplify,W))))
    return reduced,q,tuple(split)


def _oriented(v):
    a=next(q for q in v if q)
    return tuple(v) if a>0 else tuple(-z for z in v)


@lru_cache(8192)
def _transformed_inverse(physical,phi):
    """Original lower scalar coordinates in the grouped slot basis."""
    _,coords,inv=_reduced_basis(physical)
    mapped=[]
    for i,j in coords:
        if i==j:
            row=tuple(phi[i][u]*phi[i][v] for u,v in coords)
        else:
            row=_pair(phi[i],phi[j],coords)
        mapped.append(_project(row,inv))
    return tuple(mapped)


def write_bubble(out,basis,shifts,mask,op,*,_group=None):
    """Write one Bubble config. Return lower basis, epsilon slopes, ka, kb.

    All active input lines are specified by mask, including shifted lines
    with nonpositive integer parts. A line proportional to p carries unit
    square and is dropped. Coincident powers on the lower graph are added.
    """
    rows,coords,matrix=basis if isinstance(basis,tuple) else layout(basis)
    x,y,s,direction=op
    assert len(shifts)==len(rows) and (mask>>x)&(mask>>y)&1
    reduced,q,split=_split(rows,coords,matrix,x,y,s,tuple(direction))
    ka,kb=shifts[x],shifts[y]
    n=len(split)
    direct=[-1]*n
    physical=[]
    slopes=[]

    def physical_slot(v,k):
        assert any(v)
        if not any(v[:-1]):
            assert abs(v[-1])==1
            return -2
        key=_oriented(v)
        if key not in physical:
            physical.append(key)
            slopes.append(0)
        i=physical.index(key)
        slopes[i]+=k
        return i

    for j,r in enumerate(reduced):
        if j in (x,y):continue
        if not mask>>j&1:
            assert not shifts[j]
            continue
        assert r[0]==0
        direct[j]=physical_slot(r[1:],shifts[j])
    qslot=physical_slot(q,ka+kb+1)
    assert physical
    physical=tuple(physical)
    if _group is not None:
        physical,slopes,phi,pm=_group(physical,tuple(slopes),ka,kb)
        direct=[abs(pm[i])-1 if i>=0 else i for i in direct]
        if qslot>=0:qslot=abs(pm[qslot])-1
    target,rc,inv=_reduced_basis(physical)
    if _group is not None:
        inv=_transformed_inverse(physical,phi)
    m=len(rc)-1
    dyn=[]
    for j,(A,v,W) in enumerate(split):
        if j in (x,y) or direct[j]!=-1:continue
        w=_project(W,inv)
        if A==0 and not any(v) and w.count(0)==m and 1 in w:
            pos=w.index(1)
            direct[j]=pos if pos<m else -2
        else:
            dyn.append((j,A,v,w))

    def form(vec):
        entries=[(i,a.numerator,a.denominator) for i,a in enumerate(vec) if a]
        print(len(entries),*(x for t in entries for x in t),file=out)

    print(n,m,x,y,qslot,ka,kb,len(dyn),file=out)
    print(*direct,file=out)
    for j,A,v,w in dyn:
        print(j,A.numerator,A.denominator,file=out)
        form(w)
        form(_project(_pair(v,q,rc),inv))
    for i,(_,_,v,_) in enumerate(dyn):
        for _,_,u,_ in dyn[:i+1]:
            form(_project(tuple(2*k for k in _pair(v,u,rc)),inv))
    return target,slopes,ka,kb

"""Cancel propagators, descend and collect equal physical RRR/VRR integrals."""
from collections import Counter, defaultdict
from functools import cache
from itertools import combinations, permutations
import gzip
import json
import lzma
from pathlib import Path
import sys

from flint import fmpq_mpoly_ctx, fmpq_mpoly, fmpq
from sympy import Matrix

U = tuple(tuple(int(j == i) for j in range(5)) for i in range(5))
X = (0,)*5   # x1 = 2 q.p1
def plus(v,w):
    return tuple(a+b for a,b in zip(v,w))

def orient(v):
    return v if (v[-1] or next((a for a in v if a),0))>0 else tuple(-a for a in v)


@cache
def canonical(n,ds):
    # Choose any virtual propagator as the origin. Preserve positive energies.
    fixed = int(X in ds)
    virtual = sorted({v for v in ds if n==4 and v[4]})
    if n==4:
        assert all(v[4]==1 for v in virtual)
        if len(virtual)<2 or all(sum(a!=b for a,b in zip(v,w))<=1
                                for v,w in combinations(virtual,2)):
            return None  # vacuum tadpole or massless on-shell bubble
    best = None
    for order in permutations(range(fixed,n)):
        perm = tuple(range(fixed))+order
        base = tuple(U[perm.index(i)] for i in range(n))
        for origin in virtual or [X]:
            for sign in ((1,-1) if virtual else (1,)):
                mat = base+((tuple(-origin[i] for i in perm)+(sign,)),) if virtual else base
                mapped = tuple(sorted(orient(tuple(v[i]-v[-1]*origin[i] for i in perm)
                                          + ((v[-1]*sign,) if virtual else ())) for v in ds))
                if best is None or mapped<best[0]:
                    best = mapped,mat
    den,mat=best
    assert set(mat[:n])==set(U[:n]) and (n==5 or abs(mat[-1][-1])==1)
    assert not fixed or mat[0]==U[0]
    assert den==tuple(sorted(orient(tuple(sum(a*b for a,b in zip(v,col))
                                         for col in zip(*mat))) for v in ds))
    return best


class Sectors:
    def __init__(self,n):
        assert n in (4,5)
        self.n=n
        self.pairs=list(combinations(range(5),2))+[(i,i) for i in range(n,5)]
        names=[f's{i+1}{j+1}' if j<n else f't{i+1}' if i<n else 'u' for i,j in self.pairs]
        self.ctx=fmpq_mpoly_ctx.get(names+['d'])
        self.v=self.ctx.gens()
        self.q=tuple(int(i<n) for i in range(5))
        self.coords=tuple(plus(U[i],U[j]) if i!=j else U[i] for i,j in self.pairs)
        self.levels=defaultdict(lambda:defaultdict(int))
        self.sources=[]
        self.zero=0

    def sq(self,v):
        if v==X:
            return tuple(int(i==0 and j<self.n) for i,j in self.pairs)
        return tuple(v[i]*v[j] for i,j in self.pairs)

    def linear(self,row):
        return sum((fmpq(int(a.p),int(a.q))*v if hasattr(a,'p') else a*v)
                   for a,v in zip(row,self.v) if a)

    @cache
    def change(self,mat):
        def square(v):
            return self.linear(self.sq(v))
        return tuple(square(mat[i]) if i==j else
                     square(plus(mat[i],mat[j]))-square(mat[i])-square(mat[j])
                     for i,j in self.pairs)+(self.v[-1],)

    @cache
    def basis(self,den):
        props=(self.q,)+den
        cols=Matrix([self.sq(v) for v in props+self.coords]).T
        piv=cols.rref()[1]
        if tuple(piv[:len(props)])!=tuple(range(len(props))):
            # c0*q^2 + sum(c_i D_i) = 0, including homogeneous relations.
            rel=cols[:,:len(props)].nullspace()[0]
            assert cols[:,:len(props)]*rel==Matrix.zeros(cols.rows,1)
            k=next(i for i,c in enumerate(rel) if c)
            return k,[(i,fmpq(int(v.p),int(v.q))) for i,v in
                      enumerate(-rel/rel[k]) if v and i!=k]
        matrix=cols[:,piv]
        inv=matrix.T.inv()
        assert matrix.T*inv==Matrix.eye(len(piv))
        extra=tuple((props+self.coords)[i] for i in piv[len(props):])
        subst=tuple(self.ctx.constant(int(row[0].p))/int(row[0].q)+self.linear(row[1:])
                    for row in inv.tolist())+(self.v[-1],)
        for i,v in enumerate(props+extra):
            assert self.linear(self.sq(v)).compose(*subst)==(self.v[i-1] if i else 1)
        return None,(extra,subst)

    def put(self,ds,num):
        if not num: return
        mapping=canonical(self.n,tuple(sorted(ds)))
        if mapping is None:
            self.zero+=1
            return
        den,mat=mapping
        if mat!=U: num=num.compose(*self.change(mat))
        self.levels[len(ds)][den]+=num

    def load(self,path):
        opener={'.gz':gzip.open,'.xz':lzma.open}.get(path.suffix,open)
        with opener(path,'rt') as f:
            data=json.load(f)
        if self.n==5:
            assert all(group.startswith('x1,') for group in data)
            data=[dict(den=[X if key=='x1' else tuple(int(str(i+1) in key) for i in range(5))
                            for key in group.split(',')[1:]],num=num,tag=1)
                  for group,num in data.items()]
        for i,row in enumerate(data):
            assert row['tag']==1
            ds=[orient(tuple(v)) for v in row['den']]+[X]
            self.sources.append((path.name,i))
            self.put(ds,fmpq_mpoly(row['num'],self.ctx))

    def split(self,ds,num):
        den=tuple(dict.fromkeys(ds))
        k,info=self.basis(den)
        if k is not None:
            for i,c in info:
                new=list(ds)
                new.remove(den[i-1])
                if k: new.append(den[k-1])
                self.put(new,c*num)
            return
        extra,subst=info
        mapped=num.compose(*subst)
        pinches=defaultdict(dict)
        powers=tuple(ds.count(v) for v in den)
        terms=defaultdict(dict)
        for raw,coef in mapped.terms():
            ex=tuple(map(int,raw))
            left=tuple(a-b for a,b in zip(powers,ex))
            if left==powers:
                terms[ex[len(den):-2]][ex[-1]]=str(coef)
                assert ex[-2]==0
            else:
                sub=tuple(v for v,a in zip(den,left) for _ in range(a))
                p=tuple(max(0,-a) for a in left)+ex[len(den):]
                pinches[sub][p]=coef
        # Restore all canceled factors and compare the whole polynomial at generic d.
        restored=self.ctx.from_dict({(0,)*len(den)+p+(0,k):fmpq(c)
                                     for p,cs in terms.items() for k,c in cs.items()})
        if pinches:
            back=tuple(self.linear(self.sq(v)) for v in den+extra)+(self.ctx.constant(0),self.v[-1])
            for sub,poly in pinches.items():
                reduced=self.ctx.from_dict(poly)
                factor=tuple(m-sub.count(v) for v,m in zip(den,powers))
                restored+=reduced*self.ctx.from_dict({factor+(0,)*(len(self.v)-len(den)):1})
                self.put(sub,reduced.compose(*back))
        assert restored==mapped
        if terms:
            yield dict(den=den,pow=powers,extra=extra,terms=[(p,c) for p,c in terms.items()])

    def collect(self):
        while self.levels:
            lev=max(self.levels)
            groups=self.levels.pop(lev)
            for ds,num in groups.items():
                if num: yield from self.split(ds,num)


def report(data):
    print('sectors',len(data),'terms',sum(len(a['terms']) for a in data))
    print('counts by #propagators,dots,maxrank')
    print(sorted(Counter((len(a['den']),sum(a['pow'])-len(a['den']),
                          max(sum(p) for p,c in a['terms'])) for a in data).items()))


if __name__=='__main__':
    sectors=Sectors(int(sys.argv[1]))
    for path in sys.argv[3:]: sectors.load(Path(path))
    data=list(sectors.collect())
    print('source groups',len(sectors.sources),'scaleless groups',sectors.zero)
    report(data)
    Path(sys.argv[2]).write_text(json.dumps(data,separators=(',',':'))+'\n')

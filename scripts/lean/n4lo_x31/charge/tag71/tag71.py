"""Five-body inverse moment 71, extending the exact angular recurrence of rrr/tag71.wls."""
from collections import Counter
from functools import cache
from itertools import product
from pathlib import Path
from time import monotonic
from math import lcm
import json,os,sys
from flint import nmod_mat, fmpz_mat, fmpq_mpoly_ctx, fmpq_mpoly

degs=[(2,),(3,),(5,),(7,),(9,),(11,),(5,3),(7,3),(5,3,3),
      (9,3),(6,4,1,1),(13,),(7,3,3),(5,5,3)]
names=['z'+str(x[0]) if len(x)==1 else 'mz'+''.join(map(str,x)) for x in degs]
K=fmpq_mpoly_ctx.get(names)
seed=dict(zip(degs,K.gens()))
zero=K.constant(0)
one=K.constant(1)
@cache
def words(n):
    return [(0,)+v+(1,) for v in product((0,1),repeat=n-2)]
@cache
def dual(w):return tuple(1-i for i in w[::-1])
@cache
def can(w):return min(w,dual(w))
@cache
def comp(w):
    last=-1; out=[]
    for i,k in enumerate(w):
        if k:out.append(i-last);last=i
    return tuple(out)
@cache
def binary(t):return sum(((0,)*(j-1)+(1,) for j in t),())
@cache
def sh(u,v,stuff=False):
    if not u or not v:return {u+v:1}
    row=Counter()
    for a,b in [(u,v),(v,u)]:
        for w,t in sh(a[1:],b,stuff).items():row[(a[0],)+w]+=t
    if stuff:
        for w,t in sh(u[1:],v[1:],stuff).items():row[(u[0]+v[0],)+w]+=t
    return row
red={}
def make(n):
    start=monotonic()
    cols=sorted(set(map(can,words(n))))
    idx={w:i for i,w in enumerate(cols)}
    def add(row,u,v,stuffle=False,reg=False):
        source=sh(comp(u),comp(v),True) if stuffle else sh(u,v)
        for w,r in source.items():
            a=binary(w) if stuffle else w
            if reg and a[0]==1:
                assert a==(1,)+v and r==1
                continue
            row[idx[can(a)]]+=r if not (stuffle and reg) else -r
    eq=[]
    for k,t in seed.items():
        if sum(k)==n:eq.append(({idx[can(binary(k))]:1},t))
    for i in range(2,n//2+1):
        for u,v in product(words(i),words(n-i)):
            rhs=red[u]*red[v]
            for stuffle in [False,True]:
                row=Counter()
                add(row,u,v,stuffle)
                eq.append((row,rhs))
    if n>2:
        for v in words(n-1):
            row=Counter()
            for stuffle in [False,True]:add(row,(1,),v,stuffle,True)
            eq.append((row,zero))
    sh.cache_clear()
    eq.sort(key=lambda z:len(z[0]))
    N=len(cols)
    print(n,len(eq),N,'equations',round(monotonic()-start,2))
    A=nmod_mat(N,len(eq),1000003)
    for j,(row,_) in enumerate(eq):
        for i,t in row.items():A[i,j]=t
    A,rank=A.rref(inplace=True)
    assert rank==N,(n,rank,N)
    piv=[];j=0
    for i in range(N):
        while not A[i,j]:j+=1
        piv.append(j);j+=1
    del A
    B=fmpz_mat(N,N)
    mon=sorted(set(k for _,p in eq for k,_ in p.terms()))
    ds=lcm(*(int(t.q) for _,p in eq for _,t in p.terms()))
    M=fmpz_mat(N,len(mon))
    for i,k in enumerate(piv):
        row,p=eq[k]
        for j,t in row.items():B[i,j]=t
        for m,t in p.terms():M[i,mon.index(m)]=(ds*t).p
    print(n,'pivots',piv[-1],len(mon),round(monotonic()-start,2))
    sol=B.solve(M)
    x=[K.from_dict({m:sol[i,j]/ds for j,m in enumerate(mon)}) for i in range(N)]
    assert all(sum((a*x[k] for k,a in row.items()),zero)==p for row,p in eq)
    for w in words(n):red[w]=x[idx[can(w)]]
    print(n,red[binary((n,))],round(monotonic()-start,2))
@cache
def c(b,w):
    if w==(1,):return 1
    return (b-w[0])*c(b,w[1:])+int(all(w))
def angular(n):
    return sum((red[w]*sum(c(4,dual(w[:j]))*c(3,w[j+1:]) for j in range(1,n-1)) for w in words(n)),zero)
def series(k):
    for n in range(2,k+5):make(n)
    ang=[angular(n) for n in range(3,k+5)]
    # e*rat= -2(4e-3)(5e-4)(5e-3)(5e-2)
    p=[-2]
    for a,b in ((4,-3),(5,-4),(5,-3),(5,-2)):
        p=[a*t+b*s for t,s in zip([0]+p,p+[0])]
    exp=[one]
    for n in range(1,k+2):
        exp.append(sum(((2**j-2)*red[binary((j,))]*exp[n-j] for j in range(2,n+1)),zero)/n)
    product0=[sum((ang[j]*exp[n-j] for j in range(n+1)),zero) for n in range(k+2)]
    ans=[sum((t*product0[n-j] for j,t in enumerate(p[:n+1])),zero) for n in range(k+2)]
    raw=json.loads((Path(os.environ.get('EC_HOME',Path.home()/'EC_N4LO'))/'results/lean/n4lo_x31/rrr/tag71.json').read_text())
    for j,v in raw.items():
        assert ans[int(j)+1]==fmpq_mpoly(v.replace('**','^'),K),(j,ans[int(j)+1])
    for n in range(8,k+1):raw[str(n)]=str(ans[n+1]).replace('^','**').replace(' ','')
    Path('tag71.json').write_text(json.dumps(raw,indent=2)+'\n')
    print(raw[str(k)])
if __name__=='__main__':series(int(sys.argv[1]))

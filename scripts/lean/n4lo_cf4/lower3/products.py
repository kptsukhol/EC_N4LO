"""Simplify normalized Int × gamma products by repeated scalar bubble contractions."""
from collections import Counter,defaultdict
from functools import lru_cache
from pathlib import Path
import sys
import json
from point import F,e,product,powers_diff,relative
from solve import pade
from placements import library,Support,match
from assemble import MASTERS,DEPTH,expand,coeff,valuation
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'reduce'))
from cuts import cuts

X=((-3,-1),(-2,2),(-1,-1),(1,-2),(2,1))


def canonical(u):
    s=next(x for x in u if x)
    assert abs(s)==1
    return tuple(s*x for x in u)


def contract(lines,op):
    i,j,s,d=op
    a=lines[i][0]
    h=next(k for k,t in enumerate(a[:-1]) if abs(t)==1 and abs(d[k])==1)
    assert sum(t*x for t,x in zip(a,d))==1
    # Use q_a and L-1 coordinates of l-d q_a. Evaluating at q_a=0
    # expresses all spectators and q_b-s q_a in these L-1 loop variables.
    reduced={}
    for k,(v,n,t) in enumerate(lines):
        if k==i:continue
        assert sum(u*w for u,w in zip(v,d))==(s if k==j else 0)
        u=canonical(tuple(x-a[h]*v[h]*y for r,(x,y) in enumerate(zip(v,a)) if h!=r))
        if k==j:
            n+=lines[i][1]-2
            t+=lines[i][2]+1
        if not any(u[:-1]):
            assert u[-1]==1
            continue
        w,b=reduced.get(u,(0,0))
        reduced[u]=w+n,b+t
    return tuple(sorted((v,n,t) for v,(n,t) in reduced.items() if n or t))


@lru_cache(None)
def strip(lines):
    if not lines:return (),()
    kind,ops=cuts(tuple(v for v,n,t in lines),(1<<len(lines))-1,[k for v,n,k in lines])
    assert kind!='zero'
    if kind!='bubble':return lines,()
    op=ops[0]
    i,j=op[:2]
    reduction,args=strip(contract(lines,op))
    return reduction,((lines[i][1:],lines[j][1:]),)+args


def lines_of(m):
    db,_=library()
    item=db.lib['int'][str(m)]
    sector=db.sectors[item['sector']]
    rows=db.families[sector['family']]['physical_momentum_rows']
    assert all(n>=0 for n in item['index']) and not any(item['index'][14:])
    return tuple((canonical(tuple(map(int,rows[t-1]))),item['index'][t-1],0) for t in sector['slots'])


@lru_cache(None)
def factors(m):
    core,args=strip(lines_of(m))
    r,k=product([(n+h*e,s+t*e) for (n,h),(s,t) in args])
    return core,r,k


def add(a,b):
    ans=Counter(dict(a))
    ans.update(dict(b))
    return tuple(sorted((k,v) for k,v in ans.items() if v))



@lru_cache(None)
def pure():
    db,_=library()
    return tuple(int(m) for m,entry in db.lib['int'].items()
                 if entry and all(n>=0 for n in entry['index']) and not factors(int(m))[0])


@lru_cache(None)
def image(m,gamma):
    core,r,p=factors(m)
    if core:return m,gamma,F.one
    full=add(p,gamma)
    images=[]
    for t in pure():
        _,s,h=factors(t)
        powers=powers_diff(full,h)
        images.append(((sum(abs(v) for k,v in powers),len(powers),t),t,powers,r/s))
    _,t,k,c=min(images)
    return t,k,c


@lru_cache(None)
def rules():
    def poly(seq):
        return sum((F(int(v))*e**i for i,v in enumerate(seq)),F.zero)
    data=json.loads(Path(__file__).with_name('products_rules.json').read_text())
    return {int(m):[(t,(),poly(a)/poly(b)) for t,a,b in terms] for m,terms in data.items()}


@lru_cache(None)
def carpets():
    kinds={relative(((-6,k),),0,(1,1,1,1))[1]:k for k in (0,1)}
    # A B11 at the external scale followed by an unshifted 4L carpet.
    kinds[relative(((0,0),(-5,0)),0,(1,1,1,1))[1]]=-1
    return kinds


@lru_cache(None)
def carpet_image(m,gamma):
    # Strip 1+abs(k) external B11 factors and integrate the old external
    # momentum Q. Restore one outer line or a bubble carrying Q-P.
    k=carpets()[gamma]
    lines=lines_of(m)
    for _ in range(1+abs(k)):
        assert all((n,h)==(1,0) for v,n,h in lines)
        kind,ops=cuts(tuple(v for v,n,t in lines),(1<<len(lines))-1,[0]*len(lines))
        assert kind=='bubble'
        i,j,s,d=next((i,j,s,d) for i,j,s,d in ops
                     if all(x==s*y for x,y in zip(lines[i][0][:-1],lines[j][0][:-1])))
        lines=contract(lines,(i,j,s,d))
    assert all((n,h)==(1,0) for v,n,h in lines)
    rows=[v+(0,)*(1+abs(k)) for v,n,h in lines]
    if k==-1:
        # The second B11 is restored at the external momentum P.
        rows.extend([(0,0,0,1,0,-1),(0,0,0,0,1,0),(0,0,0,0,-1,1)])
    elif k:rows.extend([(0,0,0,0,1,0),(0,0,0,1,-1,-1)])
    else:rows.append((0,0,0,0,1,-1))
    support=Support(tuple(rows))
    db,buckets=library()
    found={t for cid,dst in buckets[support.key] if next(match(support,dst),None)
           for t,nu in db.by_sector[cid] if all(n in (0,1) for n in nu)}
    target,=found
    base,h=product([(1,1)])
    beta=len(lines)-(4-abs(k))*(2-e)
    outer,w=product([(e if k==1 else 1,beta)])
    assert powers_diff(w,h)==gamma
    return target,(),base/outer


def images(m,gamma):
    if gamma==X and m in rules():return rules()[m]
    if gamma in carpets():return [carpet_image(m,gamma)]
    return [image(m,gamma)]


@lru_cache(None)
def taylor(c,p,d,n):
    from math import comb
    h=pow(2,-1,p)
    ep0=(4-d)*h%p
    def polynomial(poly):
        out=defaultdict(int)
        for (a,),b in poly.items():
            m=int(b.numerator)*pow(int(b.denominator),-1,p)%p
            for j in range(min(n,a+1)):
                z=m*comb(a,j)*pow(ep0,a-j,p)*pow(-h,j,p)
                out[j]=(out[j]+z)%p
        return out
    num,den=map(polynomial,(c.numer,c.denom))
    inv=pow(den[0],-1,p)
    series=[]
    for i in range(n):
        prior=sum(a*series[i-j] for j,a in den.items() if 0<j<=i)
        series.append((num[i]-prior)*inv%p)
    return series


def merge(data):
    p,d,n=data['p'],data['d'],data['N']
    table=defaultdict(lambda:[0]*n)
    for m,k,v in data['normalized']:
        assert len(v)==n
        for t,h,c in images(m,tuple(map(tuple,k))):
            a=table[t,h]
            if c==F.one:
                for i in range(n):a[i]=(a[i]+v[i])%p
            else:
                w=taylor(c,p,d,n)
                for i in range(n):
                    a[i]=(a[i]+sum(v[j]*w[i-j] for j in range(i+1)))%p
    return [[m,[list(z) for z in k],v] for (m,k),v in sorted(table.items()) if any(v)]


def census(data):
    for m,k,v in merge(data):
        try:good=list(map(len,pade(v,data['p'],data['d'])))
        except AssertionError:good=False
        print(m,k,good)


if __name__=='__main__':
    census(json.loads(Path(sys.argv[1]).read_text()))

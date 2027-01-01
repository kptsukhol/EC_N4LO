"""Recover a modular maximal-sector image from a shifted Taylor series.

The first N-8 coefficients are used for Padé reconstruction by the Euclidean
algorithm. Reserve the final eight coefficients and optionally compare the
result to independent direct reductions at other points.
"""
from math import comb
from pathlib import Path
import json
import sys


def clean(a):
    while a and a[-1]==0:
        a.pop()
    return a


def subtract(a,b,k,c,p):
    x=a+[0]*max(len(b)+k-len(a),0)
    for i,t in enumerate(b):
        x[i+k]=(x[i+k]-t*c)%p
    return clean(x)


def shift(x,s,p):
    return [sum(c*comb(i,j)*pow(s,i-j,p) for i,c in enumerate(x) if i>=j)%p
            for j in range(len(x))]


def pade(coeff,p,d):
    m=len(coeff)-8
    assert m>0 and not m%2
    a,b=[0]*m+[1],clean(coeff[:m])
    u,v=[],[1]
    while 2*len(b)>m:
        while len(a)>=len(b):
            k=len(a)-len(b)
            c=a[-1]*pow(b[-1],-1,p)%p
            a=subtract(a,b,k,c,p)
            u=subtract(u,v,k,c,p)
        a,b,u,v=b,a,v,u
    assert v and v[0] and 2*(len(v)-1)<=m
    for i in range(len(coeff)):
        assert sum(c*coeff[i-j] for j,c in enumerate(v[:i+1]))%p == (b[i] if i<len(b) else 0),i
    scale=pow(v[-1],-1,p)
    return [[a*scale%p for a in shift(poly,-d,p)] for poly in [b,v]]


def evaluate(rf,x,p):
    a,b=[sum(c*pow(x,i,p) for i,c in enumerate(poly))%p for poly in rf]
    return a*pow(b,-1,p)%p


def fit(path,p,d):
    rows=[list(map(int,l.split())) for l in path.read_text().splitlines()]
    assert all(len(row)==2 and all(0<=x<p for x in row) for row in rows)
    return [pade(list(v),p,d) for v in zip(*rows)]


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Keep assertions enabled')
    path,p,d=Path(sys.argv[1]),int(sys.argv[2]),int(sys.argv[3])
    result=fit(path,p,d)
    for pair in sys.argv[4:]:
        x,source=pair.split('=',1)
        assert [evaluate(r,int(x),p) for r in result]==list(map(int,Path(source).read_text().split()))
    print(json.dumps(dict(prime=p,center=d,series=str(path),known=sys.argv[4:],images=result)))

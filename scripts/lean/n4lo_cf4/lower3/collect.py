"""Normalize lower Taylor rows once to the restored five-loop library."""
from collections import defaultdict
from functools import lru_cache
import json
from math import comb
from pathlib import Path
import sys

from point import Chart,relative,normalize,sha


@lru_cache(None)
def factor(history,nested,indices,p,d,N):
    r,k=relative(history,nested,indices)
    h=pow(2,-1,p)
    ep0=(4-d)*h%p
    def polynomial(poly):
        out=defaultdict(int)
        for (n,),a in poly.items():
            m=int(a.numerator)*pow(int(a.denominator),-1,p)%p
            for j in range(min(N,n+1)):
                z=m*comb(n,j)*pow(ep0,n-j,p)*pow(-h,j,p)
                out[j]=(out[j]+z)%p
        return out
    num,den=map(polynomial,(r.numer,r.denom))
    inv=pow(den[0],-1,p)
    series=[]
    for i in range(N):
        prior=sum(a*series[i-j] for j,a in den.items() if 0<j<=i)
        series.append((num[i]-prior)*inv%p)
    assert (series[0],k)==normalize(history,nested,indices,p,d)
    return series,k


def factor4(history,indices,p,d,N):
    """Return (Taylor coefficients, gamma powers) for a direct m4 image.

    The same B(1,1) is inserted above and below so the two-bubble
    normalization applies with the m4 source denominator 1024.
    """
    pair,=history
    pair=tuple(sorted(pair))
    assert pair in ((0,0),(-6,0))
    a,b=indices
    return factor((pair,(0,0)),0,(a,b,1,1),p,d,N)


def collect(registry,files,p,d,N):
    records=json.loads(registry.read_text())
    @lru_cache(None)
    def pref(gid):
        return Chart(records[gid]).preferred

    total=defaultdict(lambda:[0]*N)
    used=set()
    for path in files:
        for line in path.read_text().splitlines():
            gid,*numbers=map(int,line.split())
            nu=tuple(numbers[:9])
            w=numbers[9:]
            assert len(w)==N and all(0<=c<p for c in w)
            assert (gid,nu) not in used
            used.add((gid,nu))
            images=pref(gid)[nu]
            m,nested,indices=images[0]
            history=tuple(map(tuple,records[gid]['history']))
            v,k=factor(history,nested,indices,p,d,N)
            a=total[m,k]
            for i in range(N):
                a[i]=(a[i]+sum(w[j]*v[i-j] for j in range(i+1)))%p
    return dict(p=p,d=d,N=N,registry=sha(registry),files={str(path):sha(path) for path in files},
                gids=sorted({gid for gid,nu in used}),terms=len(used),
                normalized=[[m,k,v] for (m,k),v in sorted(total.items()) if any(v)])


if __name__=='__main__':
    assert __debug__
    registry,p,d,N,out,*paths=sys.argv[1:]
    result=collect(Path(registry),list(map(Path,paths)),int(p),int(d),int(N))
    Path(out).write_text(json.dumps(result,separators=(',',':'))+'\n')
    print(len(result['gids']),'gids',result['terms'],'restored rows',len(result['normalized']),'nonzero masters/gamma pairs')

"""Published P46 extra relation for the undotted corner of sector 1373.

Source: arXiv:2104.08272, ancillary ExtraRelation.m, via families/extras.wls
and families/extras.py. All integrals have the same five-loop normalization.
Raw residual tuples keep their original families. Coefficients are Taylor
series in d - d0 modulo p. Three RHS terms are level-11 masters, so callers
must add overlapping coefficients without routing these back into descent.
Only the three unmatched lower dotted tuples need further reductions.
"""
from functools import lru_cache
import gzip
import json
from math import comb
from pathlib import Path

EXTRAS=Path(__file__).resolve().parents[4]/'results/lean/n4lo_cf4/families/extras.json.gz'
SID=1373
FID='F4_J3_P023'
CORNER=(1,1,1,1,0,1,1,1,1,0,1,0,1,1,0,0,0,0,0,0)


@lru_cache(None)
def relation():
    data=json.loads(gzip.decompress(EXTRAS.read_bytes()))['P46']
    lhs=data['lhs_map']
    if ((lhs['sector'],lhs['family'],tuple(lhs['index']))!=(SID,FID,CORNER)
            or len(data['terms'])!=40):
        raise ValueError('unexpected published P46 input')
    return data


def _shift(poly,p,d0,n):
    return [sum(c*comb(k,j)*pow(d0,k-j,p) for k,c in enumerate(poly) if k>=j)%p
            for j in range(min(n,len(poly)))]


def _product(a,b,n,j):
    return sum(a[k]*b[j-k] for k in range(max(0,j-len(b)+1),min(n,j+1,len(a))))


def _taylor(term,p,d0,n,weight):
    a=_shift(term['num_d'],p,d0,n)
    b=_shift(term['den_d'],p,d0,n)
    if not b[0]:raise ZeroDivisionError('singular P46 coefficient at modular d0')
    inv=pow(b[0],-1,p)
    q=[]
    for j in range(n):
        # Solve den(d0+x) q(x) = weight(x) num(d0+x).
        q.append(((_product(a,weight,n,j)-_product(b,q,n,j))*inv)%p)
    return q


def terms(p,d0,n,weight=None):
    """Return ({int_label: coefficients}, {(family, tuple20): coefficients}).

    Optional incoming weight is the length-n series for the coefficient of
    CORNER. Add all contributions to the other masters and lower sectors.
    """
    p,d0,n=map(int,(p,d0,n))
    if n<1 or p<3:raise ValueError('positive Taylor order and odd prime required')
    if weight is None:weight=(1,)
    else:
        if len(weight)!=n:raise ValueError('wrong P46 weight length')
        weight=tuple(int(v)%p for v in weight)
    masters,other={},{}
    for t in relation()['terms']:
        m=t['map']
        key=m['int']
        target=masters
        if key is None:
            key=(m['family'],tuple(m['index']))
            target=other
        q=_taylor(t,p,d0,n,weight)
        if key in target:q=[(u+v)%p for u,v in zip(target[key],q)]
        target[key]=q
    return masters,other

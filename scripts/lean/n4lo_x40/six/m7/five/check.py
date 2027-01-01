"""Check the zero-mass sum against the original 509 numerators in rational arithmetic."""
from itertools import permutations,combinations
from math import prod
from flint import fmpq
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import gzip
import json
import sys
from project import extract,PAIRS,ctx,fmpq_mpoly


# A five-point weighted interpolation rule on the tag at d=8.
h=3
nodes=[fmpq(i,6) for i in range(1,6)]
weights=[fmpq(i,28) for i in [3,6,10,6,3]]
assignment=dict(zip(combinations('12345',2),[6*i for i in (2,7,3,8,4,11,6,5,10,9)]))


def value(item):
    key,num,pair=item
    f=fmpq_mpoly(num,ctx)
    slots=key.split(',')[1:]
    if pair:
        f=f.derivative(PAIRS.index(pair))
        slots=[s for s in slots if s!='s'+pair]
    total=fmpq(0)
    for order in permutations('2345'):
        labels=list('1'+''.join(order))
        if pair:
            labels.insert(int(pair[1])-1,labels[int(pair[0])-1])
        def inv(pair):
            if any(int(i)>len(labels) for i in pair):
                return 0
            ij=tuple(sorted(labels[int(i)-1] for i in pair))
            return assignment.get(ij,0)
        coords=[inv(p) for p in PAIRS]
        den=prod(sum(assignment[p] for p in combinations(sorted(set(labels[int(i)-1] for i in s[1:])),2))
                 for s in slots)
        den*=sum(assignment['1',j] for j in '2345')
        if pair=='12':
            for z,w in zip(nodes,weights):
                c=[x*(z if '1' in p else 1-z if '2' in p else 1) for x,p in zip(coords,PAIRS)]
                total+=w*f(*c,8)/(den*z)
        else:
            if pair:
                coords=[x//2 if set(p)&set(pair) else x for x,p in zip(coords,PAIRS)]
            total+=f(*coords,8)/den
    return str(total)


if __name__=='__main__':
    assert __debug__
    for k in range(5):
        assert sum(w*z**k for z,w in zip(nodes,weights))==prod(fmpq(h+i,2*h+i) for i in range(k))
    root,work=map(Path,sys.argv[1:])
    inputs=extract(root)
    collected=json.load(gzip.open(work/'five.json.gz'))
    with ProcessPoolExecutor(4) as pool:
        first=sum(map(fmpq,pool.map(value,[(k,v,pair) for k,(_,pair,v) in inputs.items()],chunksize=4)))
        last=sum(map(fmpq,pool.map(value,[(k,v,'') for k,v in collected.items()],chunksize=4)))
    assert first*prod(range(6,10))==last
    print(first/24)

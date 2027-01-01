"""Compare exact reduction at d=12 with the full unintegrated six-body source."""
from pathlib import Path
from itertools import permutations
import json
import sys

import numpy as np
import sympy as sp

from binary import read
from nested import ctx,fmpq_mpoly,PAIRS
from check import sample
from combine import outer,d as dimension
import catalog


def matrix(rows,d):
    # Sample each distinct monomial once, retaining the original x1 and all masses.
    ids={}
    entries=[]
    for i,f in enumerate(rows.values()):
        poly=fmpq_mpoly(f,ctx).subs({len(PAIRS):d})
        for t,c in poly.terms():
            assert t[-1]==0 and sum(t)==6 and c.denominator==1 and abs(c)<2**53
            j=ids.setdefault(tuple('s'+p for p,n in zip(PAIRS,t) for _ in range(n)),len(ids))
            entries.append((i,j,int(c)))
    C=np.zeros((len(rows),len(ids)))
    for i,j,c in entries:
        C[i,j]=c
    return C,list(ids)


def check(work):
    d,batches,size=12,64,2048
    plan,rows=read(work)
    C,mon=matrix(rows,d)
    print(C.shape,flush=True)
    data=json.loads((work/'binary.json').read_text())
    assert data['plan']==plan
    weights={k:float(sp.sympify(v).subs(sp.Symbol('d'),d)) for k,v in data['coefficients'].items()}
    masters={}
    for key,cut,den,_ in catalog.inclusive_rows():
        if key not in weights:
            continue
        vecs=[catalog.apply(v,catalog.inverse(cut)) for v in den]
        assert all(set(v)<={0,1} or set(v)<={0,-1} for v in vecs)
        # Uniform five-body phase space permits averaging over the full S5 orbit.
        masters[key]=sorted({tuple(sorted('s'+''.join(sorted(p[i] for i,v in enumerate(row) if v))
                                         for row in vecs)) for p in permutations('12345')})
    assert masters.keys()==weights.keys()
    rng=np.random.default_rng(174913)
    # Evaluate the spectator reduction before IBP as a lower-variance cross-check.
    pref=float(outer(5,1,-3,0).subs(dimension,d))
    def evaluate(row,vars):
        for j,factors in enumerate(mon):
            M[j]=np.prod([row[k] for k in factors],axis=0)
        return sum(np.mean(v/np.prod([row[l] for l in ds],axis=0))
                   for ds,v in zip(vars,C@M,strict=True))
    terms=[k.split(',') for k in rows]
    inside=[[p for p in ds if p not in ('x1','s12345')] for ds in terms]
    assert all(len(ds)==6 for ds in inside)
    runs=[]
    M=np.empty((len(mon),size))
    for _ in range(batches):
        six=sample(6,rng,d,size)
        five=sample(5,rng,d,size)
        direct=evaluate(six,terms)
        inner=pref*evaluate(five|{'s16':np.ones(size)},inside)
        reduced=sum(weights[key]*np.mean([np.mean(1/np.prod([five[k] for k in ds],axis=0))
                                         for ds in orbit]) for key,orbit in masters.items())
        runs.append((direct,inner,reduced))
    a,inner,reduced=np.transpose(runs)
    def compare(b):
        err=float(np.std(a-b,ddof=1)/np.sqrt(batches))
        assert abs(np.mean(a-b))<5*err
        return dict(mean=float(b.mean()),standard_error=float(b.std(ddof=1)/np.sqrt(batches)),
                    difference_se=err,pull=float(abs(np.mean(a-b))/err))
    report=dict(d=d,events=batches*size,direct=float(a.mean()),direct_se=float(a.std(ddof=1)/np.sqrt(batches)),
                spectator=compare(inner),masters=compare(reduced))
    print(report)
    (work/'sample.json').write_text(json.dumps(report,indent=2)+'\n')


if __name__=='__main__':
    assert __debug__
    check(Path(sys.argv[1]))

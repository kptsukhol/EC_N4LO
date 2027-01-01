"""Independent Lorentz projection and unweighted d=16 phase-space integration."""
import json
from itertools import combinations
from math import prod
from pathlib import Path
import sys
import numpy as np

d,eps=16,-6
rng=np.random.default_rng(31415)

def events(n):
    # As for ../rrr/sample.py, the radial exponential depends only on the total energy.
    unit=rng.normal(size=(4,d-1,n))
    unit/=np.linalg.norm(unit,axis=1,keepdims=True)
    E=rng.gamma(d-2,size=(4,n))
    s=2*E[:,None]*E[None,:]*(1-np.einsum('ian,jan->ijn',unit,unit))
    for i in range(4): s[i,i]=0
    return s/(s.sum(axis=(0,1))/2)

def legs(v): return tuple(i for i in range(4) if v[i])

def average(g,s):
    def inv(v): return sum(s[i,j] for i,j in combinations(legs(v),2)) if any(v) else s[0].sum(axis=0)
    loop=[legs(v) for v in g['den'] if v[-1]]
    a,b,*_=loop[0]
    scale=inv(g['den'][0])
    def tensor(indices):
        if not indices:return 1
        i=indices[0]
        if len(loop)==2: return sum(s[i,k] for k in loop[0])/2
        assert loop[1]==(a,)
        # u=2l.p_a/s_ab. Pinching (l-p_a)^2 gives <u>=h and <u^2>=h/2.
        h=-eps/(1-2*eps)
        if len(indices)==1:return (1-h)*s[a,i]+h*s[b,i]
        j=indices[1]
        xy=s[a,i]*s[b,j]+s[b,i]*s[a,j]
        return ((1-1.5*h)*s[a,i]*s[a,j]+h/2*(xy+s[b,i]*s[b,j])
                -h/(d-2)*(scale*s[i,j]-xy))
    total=0
    for powers,coef in g['terms']:
        indices=[]
        val=sum(float(c)*d**int(k) for k,c in coef.items())
        for p,v in zip(powers,g['extra'],strict=True):
            if v[-1]: indices.extend(legs(v)*p)
            elif p: val=val*inv(v)**p
        total+=val*tensor(indices)
    den=prod(inv(v)**k for v,k in zip(g['den'],g['pow'],strict=True) if not v[-1])
    return np.mean(total/den*scale**(-eps)*((1-2*eps)/(eps*scale) if len(loop)==3 else 1))

if __name__=='__main__':
    source,folder=map(Path,sys.argv[1:])
    groups=json.loads(source.read_text())
    ids=json.loads((folder/'covered.json').read_text())
    target=np.array(json.loads((folder/'d16.json').read_text()))
    batches=[]
    for _ in range(32):
        s=events(8192)
        batches.append([average(groups[i],s) for i in ids])
    err=np.std(batches,axis=0,ddof=1)/np.sqrt(len(batches))
    z=abs(np.mean(batches,axis=0)-target)/np.maximum(err,1e-13)
    print(len(ids),'groups, max standard errors',max(z),'at group',ids[np.argmax(z)])
    assert max(z)<5

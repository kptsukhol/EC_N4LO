"""Unweighted d=10 check of the nine separate four-body beta averages."""
from pathlib import Path
import json,sys
import numpy as np

d=10
eps=(4-d)/2
rng=np.random.default_rng(317)


def trial(n):
    # Boost-invariant ratios of products of four null vectors with thermal weights.
    p=rng.normal(size=(4,d-1,n))
    p/=np.linalg.norm(p,axis=1,keepdims=True)
    e=rng.gamma(d-2,size=(4,n))
    s=2*e[:,None]*e[None,:]*(1-np.einsum('ian,jan->ijn',p,p))
    for i in range(4):s[i,i]=0
    s/=s.sum(axis=(0,1))/2
    a,b,c=s[0,2],s[0,3],s[2,3]
    u=a+b+c
    # Trace before any chart substitution, times -4.
    t=np.array([s[0,1]*c*((d-4)*b*(a+b)+2*a*a),
                s[1,2]*b*((d-4)*c*(a+c)+2*a*a),
                s[1,3]*a*(2*(b*b+c*c)-(d-8)*b*c)])*8*(d-2)
    tree=t/(u*u*b*c*s.sum(axis=0)[[0,2,3]])
    return np.array([np.mean(tree*u**((m-2)*eps)*c**(-m*eps),axis=1)for m in (0,1,2)])


if __name__=='__main__':
    target=np.array(json.loads((Path(sys.argv[1])/'d10.json').read_text()))
    batches=np.array([trial(8192)for _ in range(64)])
    err=np.std(batches,axis=0,ddof=1)/np.sqrt(len(batches))
    z=(np.mean(batches,axis=0)-target)/err
    print('d=10 moment differences in standard errors',z)
    assert abs(z).max()<5

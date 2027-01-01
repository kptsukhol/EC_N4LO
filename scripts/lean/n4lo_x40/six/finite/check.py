"""Independent 4D six-body test. Two complementary triple decays with a tagged leg."""
import gzip
import hashlib
import json
from pathlib import Path
import sys

import numpy as np
from flint import fmpz_poly


def select(path):
    src = Path(__file__).resolve().parents[5]/'results/lean/n4lo_x40/six'
    raw = gzip.decompress(path.read_bytes())
    assert hashlib.sha256(raw).hexdigest() == json.loads((src/'top.json').read_text())['transfer_sha256']
    data = json.loads(raw)
    den = fmpz_poly(data['denominator'])
    terms = []
    for p,num in data['terms']:
        if any(p[i]>0 for i in (3,4,5,7)):
            continue
        q,r = divmod(fmpz_poly(num),den)
        assert not r
        powers = [int(i in (0,1,2,6,8))-n for i,n in enumerate(p)]
        assert min(powers)>=0 and sum(powers)<=2
        terms.append((int(q(4)),[k for k,n in zip(data['basis'],powers) for _ in range(n)]))
    assert len(terms)==45
    return terms


def sample(rng,n,terms):
    # Split q into 123 and 456. Draw sqrt(A),sqrt(B),1-sqrt(A)-sqrt(B) ~ Dir(1/2,1/2,1).
    r,t = rng.random((2,n))
    a,b = r*np.cos(t*np.pi/2)**2,r*np.sin(t*np.pi/2)**2
    A,B = a*a,b*b
    V = (1+A-B)/2
    Z = np.sqrt((1-r*r)*(1-(a-b)**2))/2
    logratio = 2*np.log((V+Z)/a)
    boost = (V+Z)*np.exp(-rng.random(n)*logratio)
    # In the first rest frame the tag's fractional energy is uniform and
    # its directional Doppler factor log-uniform after reweighting by 1/x1.
    y = rng.random(n)
    x1 = y*boost
    e = np.zeros(n)
    def decay(m,energy,long,z,vec):
        h = np.array([energy,e,e,long])-vec
        # Boost two back-to-back momenta into the recoil system.
        az = 2*np.pi*rng.random(n)
        ct = 2*rng.random(n)-1
        st = np.sqrt(1-ct*ct)
        axis = np.array([st*np.cos(az),st*np.sin(az),ct])
        dot = (h[1:]*axis).sum(axis=0)
        mass = m*np.sqrt(1-z)
        other = np.empty_like(h)
        other[0] = (h[0]+dot)/2
        other[1:] = (mass*axis+h[1:]*(1+dot/(h[0]+mass)))/2
        return vec,other,h-other

    # Evaluate the tag directly in the lab frame, even when V-Z rounds to zero.
    transverse = a*np.sqrt((boost-A/(V+Z))*(V+Z-boost))/Z
    tag = y/2*np.array([boost,transverse,e,(V*boost-A)/Z])
    first = decay(a,V,Z,y,tag)
    z = np.sqrt(rng.random(n))
    c = 2*rng.random(n)-1
    phi = 2*np.pi*rng.random(n)
    tr = b*np.sqrt(1-c*c)
    fourth = z/2*np.array([1-V-Z*c,tr*np.cos(phi),tr*np.sin(phi),(1-V)*c-Z])
    p = [None,*first,*decay(b,1-V,-Z,z,fourth)]
    def pair(i,j):
        # Chord distance avoids loss of precision for nearly parallel legs.
        u,v = p[i],p[j]
        return u[0]*v[0]*((u[1:]/u[0]-v[1:]/v[0])**2).sum(axis=0)

    C = pair(1,2)+pair(1,4)+pair(2,4)
    D = pair(5,6)+pair(3,5)+pair(3,6)
    assert np.allclose(x1,2*p[1][0]) and np.allclose(A,pair(1,2)+pair(1,3)+pair(2,3))
    # Joint density relative to uniform phase space. Average the two
    # proposals by swapping 3 and 4, leaving tag 1 fixed.
    other_log = 2*np.arccosh(np.maximum(1,(1+C-D)/(2*np.sqrt(C))))
    density = ((A*B)**(-1.75)/logratio+(C*D)**(-1.75)/other_log)/(16*np.pi*720*x1)
    ss = dict(x1=x1,s12=pair(1,2),s25=pair(2,5),s26=pair(2,6),s34=pair(3,4))
    total = 0
    for i,j,u,v,w,t in ((3,4,A,C,D,B),(4,3,C,A,B,D)):
        ss.update(s123=u,s124=v,s356=w,s456=t,s23=pair(2,i),s24=pair(2,j))
        for coef,indices in terms:
            value = coef
            for key in indices:
                value = value*ss[key]
            total += value
    return np.array([np.mean(1/density),np.mean(x1/density),
                     np.mean(total/(2*x1*A*B*C*D*density))])


def main(path):
    terms = select(path)
    size,batches,seed = 8192,8192,78931
    rng = np.random.default_rng(seed)
    samples = np.array([sample(rng,size,terms) for _ in range(batches)])
    estimates = samples.mean(axis=0)
    errors = samples.std(axis=0,ddof=1)/np.sqrt(batches)
    assert np.isfinite(estimates).all() and np.all(abs(estimates[:2]-[1,1/3])<6*errors[:2])
    report = dict(seed=seed,batches=batches,size=size,terms=len(terms))
    for label,val,err in zip(['volume','x1','unit_volume_sum'],estimates,errors):
        report[label] = dict(mean=val,batch_standard_error=err)
    print(json.dumps(report,indent=2))


if __name__=='__main__':
    assert __debug__
    main(Path(sys.argv[1]))

"""Independent d=12 phase-space check of the Kira rows and signed sum."""
import sys
from pathlib import Path
import json
import gzip
import numpy as np
import sympy as sp

from prepare import labels
from collect import parse, contract, add
from itertools import combinations
import mpmath as mp
from flint import fmpz_poly


def sample(rng,d,size):
    n = rng.normal(size=(size,6,d-1))
    n /= np.linalg.norm(n,axis=2,keepdims=True)
    p = rng.gamma(d-2,size=(size,6,1))*np.concatenate((np.ones((size,6,1)),n),axis=2)
    def m2(tag):
        v = p[:,[int(t)-1 for t in tag]].sum(axis=1)
        return v[:,0]**2-(v[:,1:]**2).sum(axis=1)
    q2 = m2('123456')
    return {k:m2(k[1:])/q2 if k!='x1' else 1-m2('23456')/q2 for k in labels}


def exchange(k,swap):
    idx = k[4:-1].split(',')
    if swap&1:
        for i,j in ((6,7),(8,9),(11,12),(13,14)):
            idx[i],idx[j]=idx[j],idx[i]
    if swap&2:
        if any(idx[i]!='0' for i in (13,14,16)):
            return None   # the image would require a different ISP basis
        idx[17],idx[18]=idx[18],idx[17]
    return 'six['+','.join(idx)+']'


def identities(rules):
    tests = 0
    for k,r in rules.items():
        for swap in (1,2,3):
            other = exchange(k,swap)
            if other in rules and other<k:
                diff = {}
                for sign,row in ((1,r),(-1,rules[other])):
                    for j,(a,b) in row.items():
                        add(diff,min(j,exchange(j,1)),sign*a,b)
                assert not diff
                tests += 1
    assert tests==40
    return tests


def finite():
    edges = {'12':18,'13':12,'14':12,'15':6,'16':6,'23':18,'24':18,
             '35':10,'36':10,'45':10,'46':10,'56':20}
    for i in '123456':
        assert sum(v for k,v in edges.items() if i in k)<60
    for m in range(2,6):
        for subset in combinations('123456',m):
            assert sum(v for k,v in edges.items() if set(k)<=set(subset))<30*(m-1)
    with mp.workdps(50):
        for j,exact in enumerate([mp.zeta(2),2-mp.zeta(2)]):
            num=mp.quad(lambda t:t**j*mp.exp(t)*mp.e1(t)**2,[0,1,mp.inf])
            assert abs(num-exact)<mp.mpf('1e-42')


def check(transfer,work):
    rng = np.random.default_rng(421605)
    d = 12
    data = json.loads(gzip.decompress(transfer.read_bytes()))
    weighted = contract(work)['weighted']
    rows = json.loads((work/'weights.json').read_text())
    rules = parse((work/'results/six/kira_target.m').read_text())
    wl = {k:float(sp.sympify(w).subs({'d':d})) for k,w in weighted.items()}
    raw = {}
    for k,rec in rows.items():
        powers,n = data['terms'][rec['row']]
        raw[k]=(dict(zip(data['basis'],powers)),float(fmpz_poly(n)(d)/fmpz_poly(data['denominator'])(d)))
    rnums = {k:{t:float(a(d)/b(d)) for t,(a,b) in rhs.items()} for k,rhs in rules.items()}
    size = 4096
    results = []
    for _ in range(64):
        vals = sample(rng,d,size)
        def value(p):
            return np.prod([vals[name]**(-v) for name,v in p.items() if v],axis=0)
        def kira(k):
            idx = [int(i) for i in k[4:-1].split(',')]
            assert idx[:6]==[1]*6
            return (-1)**idx[10]*value(dict(zip(labels,idx[6:],strict=True)))
        master = {m:kira(m) for rhs in rnums.values() for m in rhs}
        lhs = sum(c*value(p) for p,c in raw.values())
        rhs = sum(c*kira(m) for m,c in wl.items())
        results.append([np.mean(lhs),np.mean(rhs),np.mean(lhs-rhs)]+[
            np.mean(kira(k)-sum(a*master[m] for m,a in row.items())) for k,row in rnums.items()])
    avg = np.mean(results,axis=0)
    err = np.std(results,axis=0,ddof=1)/np.sqrt(len(results))
    pulls = abs(avg[2:])/np.maximum(err[2:],1e-9)
    assert max(pulls)<5
    finite()
    return dict(d=d,count=size*len(results),permutations=identities(rules),
                source_mean=float(avg[0]),kira_mean=float(avg[1]),
                difference=float(avg[2]),standard_error=float(err[2]),
                worst_row_pull=float(max(pulls[1:])))


if __name__=='__main__':
    assert __debug__
    print(json.dumps(check(Path(sys.argv[1]),Path(sys.argv[2])),indent=2))

"""Archive compact denominator maps and checksums for regenerating all rows."""
from collections import Counter
from hashlib import sha256
from pathlib import Path
import gzip,json,sys
from math import prod
import numpy as np
from flint import fmpq
from source import X
from project import dump


def partial_check(den,families,expected):
    # Test each partial fraction after undoing its individual momentum map.
    # All six independent cut invariants sum to one.
    gram=np.array([[0,2,3,5,67,71],[2,0,7,11,73,79],
                   [3,7,0,-27,83,89],[5,11,-27,0,97,101],
                   [67,73,83,97,2*103,109],[71,79,89,101,109,2*107]])
    assert gram[:4,:4].sum()==2
    def value(v):
        if not any(v):return int(gram[0,:4].sum())
        return int(v@gram@v)//2
    check=[0]*len(den)
    for family in families:
        for i,m,c in family['src']:
            mat=np.array(m)
            inv=np.rint(np.linalg.inv(mat)).astype(int)
            assert (mat@inv==np.eye(6)).all()
            ds=np.array(family['den'])@inv
            if list(X) in family['den']:assert inv[0,0]==1
            check[i]+=fmpq(c)/prod(value(v)**n for v,n in zip(ds,family['pow'],strict=True))
    for i in expected:
        assert check[i]*prod(value(np.array(v)) for v in [X]+den[i])==1


def summary(w,out,ch):
    def load(key):
        blob=gzip.decompress((w/ch/(key+'.json.gz')).read_bytes())
        sums[key]=sha256(blob).hexdigest()
        return json.loads(blob)
    sums={}
    routing=load('routing')
    projected=load('projected')
    expected={i for i,row in enumerate(projected) if row['num']!='0'}
    assert {row['group'] for row in routing}==set(range(len(projected)))
    den=[r['den'] for r in projected]
    families=[]
    seen=set()
    digest=sha256()
    with gzip.open(w/ch/'families.jsonl.gz') as rows:
        for blob in rows:
            digest.update(blob)
            a=json.loads(blob)
            n=a.pop('num')
            a['sha256']=sha256(n.encode()).hexdigest()
            assert a['terms']>0
            assert 'unused' not in n and len(a['den'])+len(a['extra'])==16
            families.append(a)
            seen.update(i for i,_,_ in a['src'])
    assert seen==expected
    partial_check(den,families,expected)
    sums['families']=digest.hexdigest()
    dump(out/(ch+'.json.gz'),dict(routing=routing,den=den,families=families))
    return dict(tagged=len(routing),nilpotent=sum(r['nilpotent'] for r in routing),
                groups=len(den),nonzero=len(expected),families=len(families),
                sizes=dict(sorted(Counter(len(r['den']) for r in families).items())),
                terms=sum(r['terms'] for r in families),sha256=sums)


if __name__=='__main__':
    assert __debug__
    w,out=map(Path,sys.argv[1:])
    out.mkdir(exist_ok=True)
    info={ch:summary(w,out,ch) for ch in 'GE'}
    (out/'summary.json').write_text(json.dumps(info,indent=2)+'\n')
    print(info)

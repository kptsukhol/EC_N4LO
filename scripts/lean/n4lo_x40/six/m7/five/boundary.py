"""Five-body density at zero pair mass. The tag fraction must be averaged last."""
from itertools import permutations
from math import prod
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from hashlib import sha256
from pathlib import Path
import gzip
import json
import sys
from project import v,idx,PAIRS,fmpq_mpoly,ctx

d=v[-1]
D=prod(d-2+i for i in range(4))


def routing(key,pair):
    a,b=pair
    den=[x[1:].replace(b,'') for x in key.split(',')[1:] if x!='s'+pair]
    assert len(den)==len(set(den))==6 and all(2<=len(x)<=4 for x in den)
    legs='123456'.replace(b,'')
    def perm(order):
        mp=dict(zip(legs,order))
        ds=tuple(sorted(''.join(sorted(mp[i] for i in q)) for q in den))
        return ds,order
    masses,order=min(perm('1'+''.join(o)) for o in permutations('2345'))
    labels=dict(zip(legs,order))
    labels[b]=labels[a]
    change=[v[idx(labels[i],labels[j])] if i+j!=pair else ctx.constant(0) for i,j in PAIRS]+[d]
    return 'x1,'+','.join('s'+s for s in masses),change


def boundary(item):
    key,row=item
    pair=row['pair']
    name,route=routing(key,pair)
    f=fmpq_mpoly(row['numerator'],ctx)
    if pair!='12':
        return name,str(D*f.compose(*route))
    z=v[PAIRS.index('16')]
    for i,ij in enumerate(PAIRS):
        if ij[0]=='1':
            route[i]*=z
        elif ij[0]=='2':
            route[i]*=(1-z)
    p,rem=divmod(f.compose(*route),z)
    assert not rem and p.degrees()[PAIRS.index('16')]<=4
    # E[z^k]=(h)_k/(2h)_k.
    out=ctx.constant(0)
    for k in range(5):
        mult=prod((d/2-1+j if j<k else d-2+j) for j in range(4))
        p,coef=divmod(p,z)
        out+=mult*coef
    assert not p and (not out or not out.degrees()[PAIRS.index('16')])
    return name,str(out)


if __name__=='__main__':
    assert __debug__
    work=Path(sys.argv[1])
    raw=gzip.decompress((work/'projected.json.gz').read_bytes())
    assert sha256(raw).hexdigest()==json.loads((work/'plan.json').read_text())['sha256']
    rows=json.loads(raw)
    results=defaultdict(lambda:ctx.constant(0))
    mapping={}
    with ProcessPoolExecutor(3) as pool:
        for row,(k,t) in zip(rows.values(),pool.map(boundary,rows.items(),chunksize=4),strict=True):
            mapping[row['index']]=k if t!='0' else None
            results[k]+=fmpq_mpoly(t,ctx)
    out={k:str(p) for k,p in sorted(results.items()) if p}
    assert len(rows)==509 and sum(k is None for k in mapping.values())==46 and len(out)==121
    (work/'mapping.json').write_text(json.dumps(mapping,indent=2)+'\n')
    (work/'five.json.gz').write_bytes(gzip.compress(json.dumps(out).encode(),mtime=0))

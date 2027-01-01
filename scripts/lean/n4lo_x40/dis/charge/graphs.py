"""Connected charge moments. The two hard currents and open quark share a cycle."""
from collections import Counter
from fractions import Fraction
from functools import lru_cache
import gzip
from hashlib import sha256
import json
from pathlib import Path
import sys

DIS=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(DIS))
from colors import interaction as g, flavor_graphs as fg

DIV={**g.DIV, **{k:v for k,v in fg.DIV.items() if 'S' not in k}}
DATA=g.INPUTS.parent.parent/'charge'


def parents(n):
    raw=(g.DATA/'n4lo_cf4/reuse/pure68_scope.json.gz').read_bytes()
    assert sha256(raw).hexdigest()==g.PIN and 1<=n<=4
    tab=json.loads(gzip.decompress(raw))
    assert tab['basis']==list(g.COLORS)
    pure=tab['parents']
    for _ in range(n,4):
        pure={j:q for j,p in pure.items() if (q:=fg.strip(p))}
    assert len(pure)==(3,25,341,6150)[n-1]
    sea=fg.inputs(n) if n>=2 else {}
    assert not pure.keys() & sea.keys()
    for group,basis in [(pure,g.COLORS),(sea,fg.BASIS)]:
        for jj,p in group.items():
            if p['currents'][1] not in p['loops'][0]:
                continue
            weights={}
            for k,c in enumerate(basis):
                a=[-Fraction(p['signed_factor'])*Fraction(v[k]) for v in p['vectors']]
                if not any(a):continue
                assert c in DIV and all((x*DIV[c]).denominator==1 for x in a)
                assert c.startswith('F'*(4-n))
                weights[c]=' '.join(str(int(x*DIV[c])) for x in a)
            if weights:yield int(jj),p,weights


def build(n):
    ignored=Counter()
    table={}
    # Keep just the mu,nu order. Opening after nu on the first cycle
    # gives a single directed amplitude, with no factor of one half.
    for jj,p,weights in parents(n):
        geom=g.geometry(p,4)  # Adjacent pairs have already been stripped.
        loop,j,edges,ids,*_=geom
        selected=set(ids[j:len(p['loops'][0])])
        for key,top,vx,cut,body in g.open_lines(n,p,geom,ignored):
            if cut not in selected:continue
            assert key==str(n)+'q'
            group=table.setdefault(top,dict(vx=vx,rows=[]))
            assert group['vx']==vx
            group['rows'].append([jj,cut,body,weights])
    cuts=[(j,i) for v in table.values() for j,i,_,_ in v['rows']]
    assert len(cuts)==len(set(cuts))>0
    return table


def report(n,table):
    counts={}
    for c in DIV:
        nums=[sum(c in row[-1] for row in g['rows']) for g in table.values()]
        if sum(nums):counts[c[4-n:]]=(sum(nums),sum(map(bool,nums)))
    assert len(counts)==(1,3,6,12)[n-1]
    print(n,len(table),sum(len(g['rows']) for g in table.values()),counts,flush=True)


@lru_cache(maxsize=4)
def inputs(n=4):
    digests={1:'46dae38765f2e285238a01b664ee1177ce46b36736c7662023c51b7fe93f42ad',
             2:'0c5eebfd651b4b3cae59ac613362a7b962d9f71946dcca8d20dd800770f6b8a9',
             3:'5ad838d2a59f659206d8c5a991d50e1a820fbe160bb6cd0965b86a2777dd29f6',
             4:'66dcc053612ca8a769f84d6a53afa54534c91c776fbfe9447eec5155c7f04d65'}
    raw=gzip.decompress((DATA/f'{n}.json.gz').read_bytes())
    if sha256(raw).hexdigest()!=digests[n]:
        raise ValueError(f'wrong spin-one input at order {n}')
    return json.loads(raw)


def projection(key,top,color):
    mode,c=color[1],color[2:]
    assert key=='4q' and color[0]=='c' and mode in ('B','V')
    group=inputs()[top]
    ids,raw=g.encode(group,c)
    meta=dict(color=color,mode=mode,ids=ids,subset='charge',divisor=DIV[c],
              gluon_input=sha256(raw).hexdigest(),topology=top,key=key)
    return group['vx'],dict(**meta,source=sha256(json.dumps(meta,sort_keys=True).encode()).hexdigest()),raw


if __name__=='__main__':
    for i in map(int,sys.argv[1:]):
        table=build(i)
        report(i,table)
        raw=json.dumps(table,sort_keys=True,separators=(',',':')).encode()
        print(sha256(raw).hexdigest(),flush=True)
        Path(f'{i}.json.gz').write_bytes(gzip.compress(raw,mtime=0))

"""DIS singlet projection of JJ parents with more than one quark cycle."""
from collections import Counter,defaultdict
from fractions import Fraction
from functools import lru_cache
from hashlib import sha256
import gzip
import json
from pathlib import Path
import sys

if __package__:
    from . import flavor_graphs as fg, interaction as graphs
else:
    import flavor_graphs as fg, interaction as graphs

DIV = fg.DIV
PIN = {2: '894ee5178c76eba35c8ded5b318f26d7bff367227919dc29cfe015be858f8615', 3: 'e39616f7dd0bc349df89eab0f823411ab6880b94d780abd5954483fff144d775', 4: 'b008ffda4627d8c315ce17fabf28e9659b03daf932b4efe45eb3a64cc8e19cc2'}
DATA = graphs.INPUTS.with_name('flavor.json.gz')


def build(n):
    table=defaultdict(dict)
    omitted=Counter()
    parents=set()
    for jj,p in fg.inputs(n).items():
        weights={}
        for i,c in enumerate(fg.BASIS):
            vals=[-Fraction(p['signed_factor'])*Fraction(row[i])*DIV[c] for row in p['vectors']]
            assert all(t.denominator==1 for t in vals)
            if any(vals):weights[c]=' '.join(str(int(t)) for t in vals)
        if not weights:continue
        parents.add(int(jj))
        assert len(p['loops'])>=2
        geom=graphs.geometry(p,n)
        for key,top,vx,cut,body in graphs.open_lines(n,p,geom,omitted):
            group=table[key].setdefault(top,dict(vx=vx,rows=[]))
            assert group['vx']==vx
            group['rows'].append([int(jj),cut,body,weights])
    for k in 'qg':table[str(n)+k]
    ids=[(jj,cut) for d in table.values() for g in d.values() for jj,cut,_,_ in g['rows']]
    assert (len(parents),len(ids))=={2:(3,14),3:(89,672),4:(2512,25548)}[n]
    assert len(ids)==len(set(ids)) and {jj for jj,_ in ids}==parents
    print(n,len(parents),'parents',len(ids),'cuts',omitted)
    return dict(table)


def divisor(key,c):
    # Flavor-average the external quark and sum both current orders.
    # The common gluon projector already accounts for the two labels.
    return DIV[c]*(2 if key[1]=='q' else 1)


@lru_cache(maxsize=1)
def inputs(path=DATA,n=4):
    raw=gzip.decompress(path.read_bytes())
    if sha256(raw).hexdigest()!=PIN[n]:raise ValueError('wrong flavor graph input')
    return json.loads(raw)


def projection(key,top,color):
    c=color.removeprefix('sea')
    group=inputs()[key][top]
    ids,raw=graphs.encode(group,c)
    meta=dict(color=color,ids=ids,subset='flavor',divisor=divisor(key,c),jj=fg.PIN,
              gluon_input=sha256(raw).hexdigest(),topology=top,key=key)
    return group['vx'],dict(**meta,source=sha256(json.dumps(meta,sort_keys=True).encode()).hexdigest()),raw


if __name__=='__main__':
    assert __debug__
    n=int(sys.argv[1])
    table=build(n)
    for k,d in sorted(table.items()):
        for c in fg.BASIS:
            sizes={t:sum(c in w for *_,w in g['rows']) for t,g in d.items()}
            if sum(sizes.values()): print(k,c,sum(sizes.values()),sum(v>0 for v in sizes.values()))
    raw=json.dumps(table,sort_keys=True,separators=(',',':')).encode()
    print(sha256(raw).hexdigest())
    Path(sys.argv[2]).write_bytes(gzip.compress(raw,mtime=0))

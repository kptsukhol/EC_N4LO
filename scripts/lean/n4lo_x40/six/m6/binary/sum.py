"""Assemble the binary roots in the bare longitudinal normalization."""
from collections import defaultdict
from pathlib import Path
import json
import sys

import sympy as sp
from reduce import select
from combine import outer, expand, polynomial
from weight import unpack


def assemble(src,work):
    plan,groups=select(src)
    assert plan==json.loads((work/'plan.json').read_text())
    parts={}
    for label,scale in [('five',outer(5,1,-3,0)), ('four',outer(4,2,-2,-1)), ('pair',outer(2,4,0,-3))]:
        data=json.loads((work/(label+'.masters.json')).read_text())
        assert not data['ordinary']
        parts[label]={k:sp.factor(scale*polynomial(p)/polynomial(q)) for k,(p,q) in unpack(data['weights']).items()}
    assert parts['four'].keys()==parts['pair'].keys()
    assert all(sp.cancel(v-3*parts['pair'][k])==0 for k,v in parts['four'].items())
    raw=json.loads((work/'output.json').read_text())
    assert len(raw)==8
    pair=[sp.factor(sum(sp.sympify(v.replace('^','**')) for v in raw[i:i+4])) for i in [0,4]]
    parts['three']={'RRRR[1]':sp.factor(sum(pair))}
    parts['sum']={k:sp.factor(sum(p.get(k,0) for p in parts.values()))
                  for k in sorted(set().union(*parts.values()))}
    out=dict(plan=plan,three_averages=dict(zip(groups['three'],pair,strict=True)))
    check=defaultdict(int)
    for label,data in parts.items():
        need,series=expand(data)
        print(label,series,flush=True)
        for k,y in series.items():
            check[k]+=y if label!='sum' else -y
        out[label]=dict(coefficients=data,needed=need,B4=series)
    assert all(sp.expand(x)==0 for x in check.values())
    (work/'binary.json').write_text(json.dumps(out,default=str,indent=2)+'\n')


if __name__=='__main__':
    assert __debug__
    assemble(*map(Path,sys.argv[1:]))

"""Inclusive Kira reduction for an endpoint moment of a published tagged row."""
from collections import defaultdict
from contextlib import redirect_stdout
import json
from math import comb
from pathlib import Path
import sys

from flint import fmpq_poly
from sympy import factor
import batch
import catalog
from catalog.collect import collect
from sectors import Sectors, canonical, orient
from weight import rational_series, val


def project(row,power=0):
    _,cuts,den,tag = next(t for t in catalog.tagged_rows() if t[0]==row)
    n = len(cuts)
    if n not in (4,5):
        raise ValueError(n)
    _,inv = next(catalog.frames(cuts,den))
    ds = tuple(sorted(map(orient,catalog.signature(den,inv))))
    ds,mat = canonical(n,ds)
    tag = mat[tag-1].index(1)+1
    assert row in catalog.match(n,ds,tag)
    distinct = tuple(dict.fromkeys(ds))
    # x_i = q² - (q-p_i)² on the simple cut. Include the latter in the ISP basis.
    complement = tuple(int(i<n and i!=tag-1) for i in range(5))
    insert = (complement,) if power else ()
    k,info = Sectors(n).basis(distinct+insert)
    if k is not None:
        raise ValueError('dependent inclusive denominators')
    extra,_ = info
    src = dict(den=distinct, pow=[ds.count(v) for v in distinct], extra=insert+extra,
               terms=[[[i]*len(insert)+[0]*len(extra),{'0':str((-1)**i*comb(power,i))}]
                      for i in range(power+1)])
    return json.loads(json.dumps(src))


def expand(weights, depth):
    out = defaultdict(int)
    d = fmpq_poly([4,-2])
    for name,(p,q) in weights.items():
        if name[:4] not in ('VRRR','RRRR'):
            raise ValueError(f'Unmatched inclusive master {name}')
        a,b = p(d), q(d)
        master = catalog.values(name,depth+val(b)-val(a))
        if master:
            series = rational_series(a,b,depth-min(master))
            for i,c in master.items():
                for j,r in series.items():
                    if i+j<=depth:
                        out[i+j] += c*r
    return {k:v.expand() for k,v in sorted(out.items()) if v.expand()}


if __name__=='__main__':
    row,depth,cpu = map(int,sys.argv[1:4])
    out = Path(sys.argv[4])
    power = int(sys.argv[5]) if len(sys.argv)>5 else 0
    group = project(row,power)
    if not out.exists():
        with redirect_stdout(sys.stderr):
            batch.solve(out,[group],[0],cpu)
    assert json.loads((out/'status.json').read_text())['exported']
    assert json.loads((out/'group.json').read_text())['source']==group
    data = dict(group=group,weights={k:factor(v) for k,v in collect(out).items()},
                coeff=expand(collect(out,raw=True),depth))
    print(json.dumps(data,default=str,indent=2))

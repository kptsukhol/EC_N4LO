"""Integrate the repeated five-particle mass sector in the bare longitudinal convention."""
from hashlib import sha256
import json
from pathlib import Path
import sys

from source import here
sys.path.insert(0,str(here.parent/'near'))
from inclusive import one_leaf, collect
from combine import expand,outer,polynomial
from weight import unpack
from sympy import factor


def read(work):
    plan=json.loads((work/'plan.json').read_text())
    raw=(work/'source.json').read_bytes()
    assert sha256(raw).hexdigest()==plan['source_sha256']
    assert (plan['total'],plan['nonzero'],len(plan['indices']),len(plan['zeros']))==(928,736,167,37)
    rows=json.loads(raw)
    assert len(rows)==204
    for k,f in rows.items():
        den=k.split(',')[1:]
        assert den.count('s23456' if f=='0' else 's12345')==2
    return plan,{k:f for k,f in rows.items() if f!='0'}


def main(work):
    plan,rows=read(work)
    reduced={k:one_leaf(k,f) for k,f in rows.items()}
    assert len(reduced)==167
    collect(work,'five',reduced)
    data=json.loads((work/'five.masters.json').read_text())
    assert not data['ordinary']
    scale=outer(5,1,-3,0)
    coeff={k:factor(scale*polynomial(p)/polynomial(q)) for k,(p,q) in unpack(data['weights']).items()}
    need,series=expand(coeff)
    print(series,flush=True)
    out=dict(plan=plan,coefficients=coeff,needed=need,B4=series)
    (work/'binary.json').write_text(json.dumps(out,default=str,indent=2)+'\n')


if __name__=='__main__':
    assert __debug__
    main(Path(sys.argv[1]))

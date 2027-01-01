"""Four-body degree-zero scalar moments and inclusive exact five-cut coefficients."""
from pathlib import Path
import json
import math
import sys

from lift import six
sys.path.insert(0,str(six/'near'))
from inclusive import collect, Sectors, fmpq_mpoly
from tangent.__main__ import decode,dx
from combine import polynomial,d
from sympy import factor


def reduce(work):
    raw=json.loads((work/'source.json').read_text())
    indices=json.loads((work/'indices.json').read_text())
    rows=json.loads((work/'scalar.json').read_text())
    assert set(rows)=={k for k,f in raw.items() if f!='0'} and len(rows)==19
    out={}
    for key,num in rows.items():
        i=indices[key]
        inner='1234' if key.split(',').count('s1234')==2 else '3456'
        remap=str.maketrans(inner,'1234')
        factors=[s[1:].translate(remap) for s in key.split(',')[1:] if set(s[1:])<set(inner)]
        assert len(factors)==len(set(factors))==4
        f=fmpq_mpoly(num,Sectors(5).ctx)
        assert all(sum(e[:-1])==4 for e,v in f.terms())
        scale=math.lcm(*(int(v.denominator) for e,v in f.terms()))
        print(i,factors,scale,flush=True)
        name='row'+str(i)
        collect(work,name,{key:(factors,str(scale*f))})
        row=json.loads((work/(name+'.masters.json')).read_text())
        assert not row['ordinary']
        weights=decode(row['weights'])
        coeff={k:str(factor(polynomial(p)/polynomial(q)/scale)) for k,(p,q) in weights.items()}
        series={j:str(factor(z/scale)) for j,z in dx(weights,1).items()}
        out[key]=dict(index=i,tag_inside=inner=='1234',coefficients=coeff,series=series)
    (work/'integrated.json').write_text(json.dumps(out,indent=2)+'\n')


if __name__=='__main__':
    assert __debug__
    reduce(Path(sys.argv[1]))

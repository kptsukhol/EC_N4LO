"""Combine nested averages and literal five-particle inclusive masters."""
from collections import defaultdict
from pathlib import Path
import json
import sys

import sympy as sp
from flint import fmpq_poly,fmpq

from nested import here  # Load the five-particle modules.
from weight import unpack, rational_series, val
from catalog import values

d = sp.Symbol('d')
h = d/2-1


def moment(m,n,i,j,k):
    return (sp.rf((m-1)*h,i+k)*sp.rf(n*h,j)/sp.rf((m+n-1)*h,i+j+k)
            *sp.rf(m*h,i)*sp.rf((n-1)*h,j)/sp.rf((m+n)*h,i+j))


def outer(m,n,i,j):
    factor = moment(m,n,i,j,0)-moment(m,n,i,j,1)
    if 4 in (m,n):
        # The extra spectator converts the four-body average to a five-body one.
        factor /= 2*moment(4,1,i if m==4 else j,0,0)
    return sp.factor(factor)


def polynomial(p):
    return sum(sp.Rational(str(c))*d**i for i,c in enumerate(p.coeffs()))


def weights(work):
    def read(name):
        return json.loads((work/(name+'.json')).read_text())
    status,plan = read('status'),read('plan')
    rows = iter(read('output'))
    basis = {}
    for key,(mode,n) in status.items():
        if mode=='crossed':
            continue
        basis[key] = sp.factor(sum(sp.sympify(next(rows).replace('^','**')) for _ in range(n)))
    assert next(rows,None) is None and len(basis)==24
    covered = set(basis)
    out = {'nested':{'RRRR[1]':sp.factor(sum(basis.values()))}}
    scales = {'five':outer(5,1,-3,0),'four':outer(4,2,-2,-1),'pair':outer(2,4,0,-3)}
    for group,scale in scales.items():
        assert not covered.intersection(plan[group])
        covered.update(plan[group])
        data = unpack(read(group+'.masters')['weights'])
        out[group] = {name:sp.factor(scale*polynomial(p)/polynomial(q)) for name,(p,q) in data.items()}
    assert len(covered)==47 and set(status)-covered==set(plan['root'])
    return basis,out


def expand(data):
    x = fmpq_poly([4,-2])
    needed = {}
    total = defaultdict(int)
    for name,coeff in data.items():
        def to_poly(p):
            return fmpq_poly([fmpq(str(v)) for v in reversed(sp.Poly(p,d).all_coeffs())])(x)
        a,b = map(to_poly,sp.cancel(coeff/(d-2)).as_numer_denom())
        if not a:
            continue
        hi = val(b)-val(a)
        master = values(name,hi)
        needed[name] = hi
        if not master:
            continue
        series = rational_series(a,b,-min(master))
        for i,p in series.items():
            for j,q in master.items():
                if i+j<=0:
                    total[i+j]+=p*q
    # V6 after extracting all Euler constants.
    vol = [sp.Rational(1,2880)]
    for j in range(1,1-min(total)):
        def dl(k):
            y = sum(sp.Rational(i,n)**k for i in (5,6) for n in range(1,i))-2**k
            return y + ((5+2**k-5**k-6**k)*sp.zeta(k) if k>1 else 0)
        vol.append(sp.expand(sum(dl(k)*vol[j-k] for k in range(1,j+1))/j))
    series = {}
    replace = {sp.Symbol('z'+str(j)):sp.zeta(j) for j in range(2,13)}
    for i in range(min(total),1):
        term = sp.expand(sum(v*total[i-j] for j,v in enumerate(vol))).subs(replace).expand()
        assert not term.free_symbols,term
        if term:
            series[i]=term
    return needed,series


if __name__=='__main__':
    assert __debug__
    work = Path(sys.argv[1])
    basis,parts = weights(work)
    parts['sum']={k:sp.factor(sum(p.get(k,0) for p in parts.values()))
                  for k in sorted(set().union(*parts.values()))}
    result={'nested_averages':basis}
    check=defaultdict(int)
    for label,part in parts.items():
        depths,series=expand(part)
        print(label,series,flush=True)
        for k,y in series.items():
            check[k]+=y if label!='sum' else -y
        result[label]=dict(coefficients=part,needed=depths,B4=series)
    assert all(sp.expand(x)==0 for x in check.values())
    (work/'integrated.json').write_text(json.dumps(result,default=str,indent=2)+'\n')

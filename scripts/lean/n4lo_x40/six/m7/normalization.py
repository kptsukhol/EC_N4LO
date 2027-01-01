"""Check all Laurent terms by first normalizing the integral as a five-particle cut."""
from pathlib import Path
import json
import sys
import sympy as sp

from binary import read
from tangent.__main__ import integrate

work=Path(sys.argv[1])
assert __debug__
data=json.loads((work/'binary.json').read_text())
five=integrate(json.loads((work/'five.masters.json').read_text()))
assert not five['unresolved']
x=sp.Symbol('eps')
h=1-x
master={int(i):sp.sympify(v).subs({sp.Symbol(f'z{k}'):sp.zeta(k) for k in range(2,8)})
        for i,v in five['evaluated_part'].items()}
assert min(master)==-5
# V6/V5 times <t^-3 (1-z)>, with the three shifted gamma factors canceled explicitly.
r=h/(5*h-3)/((6*h-5)*(6*h-4))
# Equivalently h/(5h-3) exp(gamma eps) Gamma(h) Gamma(4h-3)/Gamma(6h-3).
e=sp.series(r,x,0,6).removeO()
g=sum((1+4**k-6**k)*sp.zeta(k)*x**k/k for k in range(2,6))
pref=sp.expand(e*(1+g+g*g/2))
for j in range(-5,1):
    exact=sum(master[k]*pref.coeff(x,j-k) for k in range(-5,j+1))
    assert sp.expand(exact-sp.sympify(data['B4'][str(j)]))==0
print('Five-body normalization agrees through the finite term.')

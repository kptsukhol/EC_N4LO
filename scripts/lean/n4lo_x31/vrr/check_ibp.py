"""Compare the physical group 347 via Kira and direct triangle integration."""
import json
from pathlib import Path
import re
import sys

import sympy as s

from assemble import ROOT, e
from catalog.collect import collect
from weight import evaluate, read


def direct():
    text=(ROOT/'vrr/bubble_moments.wl').read_text()
    term,=re.findall(r'\b347 -> ([^,]+)',text)
    # Combine the triangle moment's three Gamma functions with phase space
    # and the timelike bubble, stripping Gamma(1+ke) before expansion.
    term=term.replace('^','**')
    assert term.count('gm')==3 and 'gm[-3]**2' in term and 'gm[-5]*gm[-1]' in term
    r=s.sympify(re.sub(r'gm\[-\d\]','1',term))
    r/=e*(2-2*e)*(1-3*e)*(2-3*e)*(1-4*e)*(2-4*e)*(3-4*e)
    num,den=s.fraction(s.cancel(r*e**6))
    assert den.subs(e,0)!=0
    # d log of Gamma(1-e)^4 Gamma(1+e) Gamma(1-3e) cos(pi e)
    # / (Gamma(1-4e) Gamma(1-5e)), with Euler terms removed.
    gam,coeff=[1],[]
    for i in range(8):
        if i:
            def logder(j):
                if j==1: return 0
                c=4+(-1)**j+3**j-4**j-5**j
                if j%2: return c*s.Symbol(f'z{j}')
                return (c-2*(2**j-1))*(s.zeta(j)/s.pi**j)*(6*s.Symbol('z2'))**(j//2)
            gam.append(sum(logder(j)*gam[i-j] for j in range(1,i+1))/s.Integer(i))
        rhs=sum(gam[i-j]*num.coeff(e,j) for j in range(i+1))
        rhs-=sum(den.coeff(e,j)*coeff[i-j] for j in range(1,i+1))
        coeff.append((rhs/den.coeff(e,0)).expand())
    return dict(enumerate(coeff,-6))


if __name__=='__main__':
    root=Path(sys.argv[1])
    src=read(root/'vrr.json')
    checks={}
    for i in (347,18):
        project=root/f'vrr_{i}'
        g=read(project/'group.json')
        assert g['source']==src[i] and not g.get('also')
        value=evaluate(collect(project,raw=True),'VRR')
        assert not value['unresolved']
        checks[i]=value
    assert {i:s.sympify(v) for i,v in checks[347]['evaluated_part'].items()}==direct()
    print(json.dumps(checks,indent=2))

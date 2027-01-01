"""Coupling and rate corrections to the detector in units of a=alpha_s/(4 pi)."""
import json
from pathlib import Path

import sympy as s

import normalization

ROOT = Path(__file__).resolve().parents[3]/'results/lean/n4lo_x31'
e, CF, CA, f = s.symbols('e CF CA f')
z2, z3, z4, z5 = s.symbols('z2 z3 z4 z5')


def inputs():
    data = json.loads((ROOT/'inputs.json').read_text())
    b1, r1, r2 = (s.sympify(data[key]) for key in ('B1','R1','R2'))
    data = json.loads((ROOT/'lower/B2.json').read_text())
    colors = dict(FF=CF**2, FA=CF*CA, Ff=CF*f)
    def cut(name):
        assert data[name].keys()==({'FF','FA'} if name=='RV' else colors.keys())
        out=0
        for key in data[name]:
            row=data[name][key]
            assert set(map(int,row))==set(range(-2,3))
            out+=colors[key]*sum(e**int(i)*s.sympify(c.lower()) for i,c in row.items())
        return out.expand()
    b2=cut('B2')
    assert (cut('RR')+cut('RV')-b2).expand()==0
    return b1,b2,r1,r2


def series(expr, lo, hi):
    expr=expr.expand()
    assert (e**(-lo)*expr).expand().is_polynomial(e)
    return {j:expr.coeff(e,j) for j in range(lo,hi+1)}


def corrections():
    b1,b2,r1,r2=inputs()
    beta0=(11*CA-4*f)/3
    beta1=(34*CA**2-20*CA*f)/3-4*CF*f
    l2=b2-beta0*b1/e
    ell2=l2-b1*r1
    ct3=-2*beta0*b2/e+(beta0**2/e**2-beta1/(2*e))*b1
    rate3=-ell2*r1-b1*r2
    x1=series((2*e-3)*b1,0,3)
    x2=series((2*e-3)*ell2,0,2)
    ct=series(ct3,-2,1)
    rate=series(rate3,0,1)
    assert all(v.coeff(CF,3)==0 for v in ct.values())
    ref=json.loads((ROOT.parent/'n4lo_prepare/analytic_inputs.json').read_text())
    for j,v in ref['X_NLO_through_epsilon3'].items():
        assert (x1[int(j)]-CF*s.sympify(v)).expand()==0
    # Compare with the three independent slopes in one_point_ec_n3lo_complete.tex.
    check=(CF**2*s.sympify('3187/5+360*z2-696*z3/5-660*z4')
           +CF*CA*s.sympify('-154357/75-117*z2/2+6672*z3/25+1932*z4/5')
           +CF*f*s.sympify('10984/15-66*z2+216*z3/5'))
    assert (x2[1]-check).expand()==0
    b30,b31=s.symbols('B30 B31')
    x31=(2*(b30+ct[0]+rate[0])-3*(b31+ct[1]+rate[1])).expand()
    fff=b30*2-b31*3+x31.coeff(CF,3)
    assert (fff-normalization.assemble(b30,b31,z2,z3,z4,z5)['X31']).expand()==0
    return dict(L2=series(l2,0,2),ell2=series(ell2,0,2),X1=x1,X2=x2,
                L3_minus_B3=ct,ell3_minus_L3=rate,X31=x31,X31_FFF=fff)


if __name__=='__main__':
    print(json.dumps(corrections(),default=str,indent=2))

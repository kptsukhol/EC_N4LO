"""Known direct and critical shifts for the finite detector coefficient."""
import json
from pathlib import Path
import sys

import sympy as s

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'n4lo_x31'))
from assemble import CA, CF, ROOT, e, f, inputs, series, z2, z3, z4

S, QFA, QFF = s.symbols('S QFA QFF')
third = dict(FFF=CF**3, FFA=CF**2*CA, FAA=CF*CA**2, FFf=CF**2*f,
             FAf=CF*CA*f, Fff=CF*f**2, S=S)
fourth = dict(FFFF=CF**4, FFFA=CF**3*CA, FFAA=CF**2*CA**2, FAAA=CF*CA**3,
              FFFf=CF**3*f, FFAf=CF**2*CA*f, FAAf=CF*CA**2*f, FFff=CF**2*f**2,
              FAff=CF*CA*f**2, Ffff=CF*f**3, FS=CF*S, AS=CA*S, fS=f*S, QFA=QFA, QFF=QFF)
b0 = (11*CA-4*f)/3
b1 = (34*CA**2-20*CA*f)/3-4*CF*f
b2 = (2857*CA**3/54 + (2*CF**2-205*CF*CA/9-1415*CA**2/27)*f
      + (44*CF/9+158*CA/27)*f**2)


def read(path):
    return json.loads((ROOT.parent/path).read_text())


def norm(expr):
    return s.sympify(expr).subs(z4, 2*z2**2/5).expand()


def split(expr, colors=fourth):
    p = s.Poly(norm(expr), CF, CA, f, S, QFA, QFF)
    values = {k:p.coeff_monomial(v) for k,v in colors.items()}
    assert norm(expr-sum(colors[k]*v for k,v in values.items())) == 0
    return values


def rate(r1,r2):
    current = read('soft_nnnlo_other_colors/analytic_inputs.json')
    singlet = read('soft_nnnlo_singlet_prepare/analytic_inputs.json')
    g1,g2,g3,p1,p2 = (norm(current['normalized_current_intermediates'][k])
                      for k in ('g1','g2','g3','p1','p2'))
    si = s.sympify(singlet['CJ_v3_Dstd']).subs(s.zeta(3),z3)
    assert 16*si == s.sympify(singlet['CJ_v3_Dsym']).subs(s.zeta(3),z3)
    # The contour average of log^2 is -pi^2/3. The singlet first enters at a^3.
    r3 = g3 + b1*p1 + 2*b0*p2 - 2*z2*b0**2*g1 + S*si
    assert norm(r1.coeff(e,0)-g1) == norm(r2.coeff(e,0)-g2-b0*p1) == 0
    v3 = sum(third[k]*norm(v) for k,v in current['v3_star_by_color'].items()) + S*si
    assert norm(r3-b0*r2.coeff(e,1)-b1*r1.coeff(e,1)+b0**2*r1.coeff(e,2)-v3) == 0
    return r3


def calculate():
    B1,B2,r1,r2 = map(norm,inputs())
    r3 = rate(r1,r2)
    cuts = read('n4lo_x31/X31.json')
    lower = read('n4lo_x31/assembly.json')
    assert cuts.keys() == third.keys()
    def column(key):
        return sum(m*sum(e**int(j)*norm(v) for j,v in cuts[k][key].items())
                   for k,m in third.items()).expand()
    B3 = column('B3')
    Z1 = -b0/e
    Z2 = b0**2/e**2-b1/(2*e)
    Z3 = -b0**3/e**3+7*b0*b1/(6*e**2)-b2/(3*e)
    L2 = (B2+Z1*B1).expand()
    L3 = column('L3')
    ell2 = (L2-B1*r1).expand()
    ell3 = column('ell3')
    assert not any(series(L3-B3-2*Z1*B2-Z2*B1,-2,1).values())
    assert not any(series(ell3-L3+ell2*r1+B1*r2,0,1).values())

    ct = 3*Z1*B3 + (2*Z2+Z1**2)*B2 + Z3*B1
    ren = (-3*b0*L3/e - (3*b0**2/e**2+b1/e)*L2
           - (b0**3/e**3+4*b0*b1/(3*e**2)+b2/(3*e))*B1)
    assert not any(series(ct-ren,-3,0).values())
    ct4 = {j:split(v) for j,v in series(ct,-3,0).items()}
    div = -(ell3*r1+ell2*r2+B1*r3).subs(e,0)
    assert norm(div-(L3*(-r1)+L2*(r1**2-r2)+B1*(-r1**3+2*r1*r2-r3)).subs(e,0)) == 0

    # Re-evaluate X(a,epsilon_*) directly as a polynomial in a.
    a = s.Symbol('a')
    star = -b0*a-b1*a**2-b2*a**3
    x = {1:series((2*e-3)*B1,0,3), 2:series((2*e-3)*ell2,0,2), 3:series((2*e-3)*ell3,0,1)}
    for i in (1,2):
        assert x[i] == {int(j):norm(v) for j,v in lower[f'X{i}'].items()}
    for j,v in x[3].items():
        assert split(v,third) == {k:norm(row[f'X3{j}']) for k,row in cuts.items()}
    shift = -sum(c*(star**j).expand().coeff(a,4-i) for i,row in x.items() for j,c in row.items())
    sub = {f'x{i}{j}':v for i,row in x.items() for j,v in row.items()}
    sub.update(beta0=b0,beta1=b1,beta2=b2,rho4=0)
    assert norm(shift-s.sympify(read('n4lo_prepare/analytic_inputs.json')['physical_x40'],locals=sub)) == 0
    return dict(R30=split(r3,third),
                L4_minus_B4={k:{j:row[k] for j,row in ct4.items()} for k in fourth},
                ell40_minus_L40=split(div), X40_plus_3B40=split(-3*(div+ct.expand().coeff(e,0))),
                X40_minus_rho4=split(shift))


if __name__=='__main__':
    print(json.dumps(calculate(), default=str, indent=2))

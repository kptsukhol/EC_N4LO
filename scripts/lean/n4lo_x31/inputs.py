"""Direct CDR measurement at order a, and spectral R1,R2 for X31."""
import json
import sys
from pathlib import Path

import sympy as s

lean = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(lean / name) for name in
                ('nnlo_detector_rv_moment', 'soft_nnnlo_other_colors', 'n4lo_x31')]
from tensors import D, x, y, z, ps, p1, p2, p3, q, dot, plus, Term, bilinear
from gamma_series import e, z2, z3, z4, z5, normalized_gammas, Gargs, current_polarization
from normalization import assemble

F, A, f = s.symbols("CF CA f")  # f = TF nf
Q = s.Rational


def truncate(expr, hi, lo=0):
    p = s.series(expr, e, 0, hi + 1).removeO().expand()
    return sum(p.coeff(e, i)*e**i for i in range(lo, hi + 1)).expand()


def tree(w):
    return [Term(1/y, ('a', plus(p1, p3), w)),
            Term(-1/z, (w, plus(p2, p3), 'a'))]


def three_body():
    # Born trace = 2(d-2) for q^2=1. Gluon -g is in bilinear.
    assert bilinear(tree(q), tree(q)) == 0
    tags = [s.factor(bilinear(tree(p), tree(p))/(2*(D-2)*dot(q, p))) for p in ps]
    assert tags == [2*x/(x+y), 2*x/(x+z), 8*x/((D-2)*(y+z))]
    # (x,y,z) ~ Dirichlet(a,a,a). E[x/(x+y)] = 1/2,
    # E[x/(y+z)] = a/(2a-1) by a beta integral.
    a = 1-e
    volume = normalized_gammas([(a, 2), (3*a, -1)], 1, 4)
    b1 = truncate(volume*(2+8*a/((2-2*e)*(2*a-1))), 3)
    assert truncate(b1, 2) == (3 + 35*e/2 + (Q(293,4)-21*z2/2)*e**2).expand()

    trace = s.cancel(-bilinear(tree('mu'), tree('mu'))/(2*(D-2)))
    poly = s.Poly(s.cancel(trace*y*z).subs(D, 4-2*e), x, y, z)
    real = 0
    for (i, j, k), c in poly.terms():
        real += c*s.rf(a, i)*s.rf(a, j-1)*s.rf(a, k-1)/s.rf(3*a, i+j+k-2)
    real = truncate(volume*s.cancel(real), 2, -2)

    # hep-ph/0507061 eqs. (8),(12),(13), bubble times timelike phase.
    bub = normalized_gammas(Gargs(s.S.One, s.S.One), 1, 3)
    cos = 1-3*z2*e**2+Q(15,4)*z4*e**4
    virt = truncate(2*cos*bub*((D**2-7*D+16)/(D-4)).subs(D, 4-2*e), 2, -2)
    rate = (real+virt).expand().subs(z2**2, 5*z4/2)
    assert not s.denom(rate).has(e)
    return tags, b1, real, virt, rate


def spectral():
    # A_k multiplies exp[(k+1)e L], L = log(mu^2/(-q^2-i0)).
    pol = current_polarization()
    a0 = pol['born']
    a1 = (F*pol['pi1_bare']).expand()
    beta = (11*A-4*f)/3
    g0 = a0.coeff(e, -1)
    # 1206.1284, converted from alpha_s/pi, in the same units as a0,a1.
    g2 = g0*F*(-3*F/2+133*A/12-11*f/3)
    p2 = 16*F*(F*(-Q(143,72)-37*z3/6+10*z5)
               + A*(Q(44215,2592)-227*z3/18-5*z5/3)
               + f*(-Q(3701,648)+38*z3/9))
    # The MS source is local. At L=0, use d_L Pi2 = gamma2 + beta0 Pi1
    # at e=0 and [Pi2]_finite = p2 after coupling replacement.
    a2 = (2*beta*a1.coeff(e,-1)/(3*e**2) +
          (g2+3*beta*a1.coeff(e,0))/(3*e) + p2 + beta*a1.coeff(e,1))
    def disc(n):
        return n*(1-(n**2-1)*z2*e**2)  # sin(n pi e)/sin(pi e)
    r1 = truncate(disc(2)*a1/a0, 2)
    r2 = truncate((disc(3)*a2-beta*disc(2)*a1/e)/a0, 1, -1)
    assert r2.coeff(e, -1) == 0, r2
    return r1, r2


def calculate():
    tags, b1, real, virt, rate = three_body()
    r1, r2 = spectral()
    assert s.expand(r1-F*rate) == 0
    ref = assemble(0, 0, z2, z3, z4, z5)
    assert rate.coeff(e, 1) == ref['R11']
    assert r2.coeff(F, 2) == (-Q(3,2) + e*ref["R21"]).expand()
    return dict(tag_weights=tags, B1=F*b1, R1_real=F*real, R1_virtual=F*virt,
                R1=r1, R2=r2)


if __name__ == '__main__':
    print(json.dumps(calculate(), default=str, indent=2))

"""Replay master maps, normalization and a tagged nonplanar 3-body integral."""
import json
import sys
from pathlib import Path

import mpmath as mp
import sympy as s

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import catalog as c


def verify_map(cuts, den, tag, native, target, transform):
    n = len(cuts)
    assert abs(s.Matrix(transform).det()) == 1
    assert transform[4] == (1,)*n + (0,)*(5-n)
    legs = tuple(c.apply(v, transform) for v in cuts)
    assert sorted(legs) == sorted(c.UNIT[:n])
    if target is not None:
        assert legs[tag-1] == c.UNIT[target-1]
    assert c.signature(den, transform) == native


def overlap():
    tagged = {i:(cut, den, tag) for i, cut, den, tag in c.tagged_rows()}
    inc = {i:(cut, den, tag) for i, cut, den, tag in c.inclusive_rows()}
    assert len(tagged) == 671 and len(inc) == 97
    out = {}
    for key, (cuts, den, tag) in (tagged | inc).items():
        n = len(cuts)
        _, inv = next(c.frames(cuts, den))
        # Deliberately permute cuts and reroute loops before searching.
        basis = list(reversed(c.UNIT[:n])) + list(c.UNIT[n:])
        if n < 5:
            basis[-1] = (1,-1,0,int(n == 3),-1)
        native = c.signature(den, tuple(c.apply(v,basis) for v in inv))
        if tag:
            j = n+1-tag
            routes = c.maps(n,native,j)
            assert key in routes
            for i, mat in routes.items():
                verify_map(*tagged[i], native, j, mat)
        else:
            routes = c.inclusive(n,native)
            assert key in routes
            for i, mat in routes.items():
                verify_map(*inc[i], native, None, mat)
                assert c.values(key, 6) == c.values(i, 6)
            alias = c.maps(n,native)
            for i, mat in alias.items():
                verify_map(*tagged[i], native, None, mat)
            out[key] = sorted(alias)
    assert len({i for ids in out.values() for i in ids}) == 195
    assert sum(bool(ids) for ids in out.values()) == 91
    return out


def evaluate(expr):
    return mp.mpf(str(expr.subs({s.Symbol(f'z{j}'):s.zeta(j) for j in range(2,10)}).evalf(mp.mp.dps)))


def phase_check():
    e = mp.mpf('0.0000001')
    d = 4-2*e
    pi, g = mp.pi, mp.gamma
    def ps(n):
        return 2*pi/(4*pi)**(d*(n-1)/2)*g(1-e)**n/(g((n-1)*(1-e))*g(n*(1-e)))
    b = (mp.exp(mp.j*pi*e)*g(1-e)**2*g(e)/g(2-2*e))/(4*pi)**(d/2)
    factors = {'RRR':1, 'VRR':b.real, 'VVR':(b*b).real, 'VV*R':abs(b)**2}
    for cut, (n, _) in c.CUTS.items():
        ref = ((4*pi)**(2-e)*mp.exp(mp.euler*e))**3 * ps(n)/ps(2) * factors[cut]
        approx = sum(e**j*evaluate(v) for j,v in c.prefactor(cut, n+3).items())
        assert abs(approx/ref-1) < mp.mpf('1e-54')


def vertex():
    # hep-ph/0507061 (5), p2 there = p3 here. The two loop variables are k,l.
    den = [(0,0,0,1,0), (0,0,0,0,1), (1,0,1,-1,0),
           (0,0,0,1,-1), (0,0,1,-1,1), (1,0,0,0,-1)]
    assert list(c.inclusive(3,den)) == ['VVRR[8]']
    assert c.match(3,den,1) == [229] and c.match(3,den,2) == [215]
    # s13^(-2-2e) shifts one Dirichlet parameter. The 1/x1 moment
    # multiplies the inclusive result by 5e/(1+4e).
    p = c.prefactor('VVR',3)
    v = c.values('VVRR[8]',2)
    return {j:s.expand(sum(a*b*5*(-4)**(j-h-k-1) for h,a in p.items()
                           for k,b in v.items() if h+k < j)) for j in range(-4,2)}



def direct(e):
    # hep-ph/0507061v3 eq. (5), with (-i)^2 and e^4 included.
    def g(k):
        return mp.gamma(1+k*e)
    a6 = (g(-1)**3*g(1)*g(-2)**4*g(2)**3/(g(-4)**2*g(4))
          - g(-1)**4*g(1)*g(-2)*g(2)/(2*g(-3))*mp.hyper([1,-4*e,-2*e],[1-3*e,1-2*e],1)
          + 4*e**2*g(-1)**4*g(-2)*g(2)/((1+e)*(1+2*e)*g(-4))*mp.hyper([1,1,1+2*e],[2+e,2+2*e],1)
          + g(-1)**5*g(2)/(2*g(-3))*mp.hyper([1,1-e,-4*e,-2*e],[1-3*e,1-2*e,1-2*e],1))
    # x1 and s13/x1 are independent beta variables in three-body phase space.
    a, b = 1-e, -2-2*e
    return (a6*mp.exp(3*mp.euler*e)*mp.cos(2*mp.pi*e)/g(-1)**3
            * mp.beta(2*a+b-1,a)*mp.beta(a+b,a))


def numeric(column):
    mp.mp.dps = 98
    e = mp.mpf('1e-13')
    odd = (direct(e)-direct(-e))/2
    slope = (odd-e*evaluate(column[-3])-e**3*evaluate(column[-1]))/e**5
    error = abs(slope-evaluate(column[1]))
    assert error < mp.mpf('1e-21')
    print('A6 dx/x slope', mp.nstr(slope, 26), 'absolute error', mp.nstr(error, 4), file=sys.stderr)


if __name__ == '__main__':
    mp.mp.dps = 80
    phase_check()
    column = vertex()
    if '--numeric' in sys.argv:
        numeric(column)
    print(json.dumps(dict(inclusive_to_dx=overlap(), row229_dx_over_x_with_VVR_prefactor=column), default=str, indent=2))

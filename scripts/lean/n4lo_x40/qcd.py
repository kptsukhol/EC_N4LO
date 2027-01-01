"""Massless SU(3) specialization in a = alpha_s/(4 pi), rQ = (tr Q)^2 / tr(Q^2)."""
import json
import sympy as s
from shifts import CA, CF, f, S, QFA, QFF, fourth, read


def qcd(rows):
    if rows.keys() != fourth.keys():
        raise ValueError('all 15 checked color channels are required')
    nf, rQ = s.symbols('nf rQ')
    colors = {CF: s.Rational(4,3), CA: 3, f: nf/2, S: 40*rQ/9,
              QFA: s.Rational(5,2), QFF: 5*nf/36}
    values = {k: v.subs(colors) for k,v in fourth.items()}
    def project(field):
        return s.expand(sum(v*s.sympify(rows[k][field]) for k,v in values.items()))
    rho,x,a = map(project, ('rho4','X40','A4'))
    assert s.expand(x+2*a) == 0
    shifts = read('n4lo_x40/shifts.json')['X40_minus_rho4']
    assert s.expand(x-rho-sum(v*s.sympify(shifts[k]) for k,v in values.items())) == 0
    zetas = {s.Symbol(f'z{i}'):s.zeta(i) for i in range(2,8)}
    expressions = dict(rho4=rho, X40=x, A4=a)
    data = {}
    for name,expr in expressions.items():
        poly = s.Poly(expr,nf,rQ)
        assert set(poly.monoms()) == {(0,0),(1,0),(2,0),(3,0),(0,1),(1,1)}
        data[name] = {str(nf**i*rQ**j):str(z) for (i,j),z in poly.terms()}
    points = {}
    for n in (3,4,5):
        charges = [2,-1,-1,2,-1][:n]
        r = s.Rational(sum(charges)**2,sum(q*q for q in charges))
        points[n] = dict(rQ=str(r), **{k:str(v.subs({nf:n, rQ:r, **zetas}).evalf(20))
                                       for k,v in expressions.items()})
    return dict(SU3=data, electromagnetic=points)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('assertions required')
    print(json.dumps(qcd(read('n4lo_x40/dis/X40.json')),indent=1))

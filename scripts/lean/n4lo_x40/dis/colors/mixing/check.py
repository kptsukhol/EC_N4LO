"""Check downstream assembly on actual N=2 lower inputs and synthetic bare data."""
import json
from pathlib import Path
import sys
import sympy as s

from assemble import (DIS, assemble, bare, beta, canon, cut, d, data, detector, ep,
                      eps, lab, match, norm, read, stress, validate, y)


def template():
    # Use actual bare rows and multiply by Z inverse explicitly. The fourth
    # longitudinal Wilson row remains symbolic until its bare sums arrive.
    p, adj = read(DIS/'mixing/mixing.json'), data()
    inv = [s.Matrix(m).subs(eps,ep) for m in p['Zinv']]
    dinv = [s.Matrix(m).subs(eps,ep) for m in adj['Zinv']]
    q = bare(read(DIS/'raw.json'),1,4,3)
    raw = read(DIS/'colors/lower/raw.json')
    assert all(raw[k]==v for k,v in read(DIS/'colors/mixing/raw2.json').items())
    dq = bare(raw,2,4,3,through=3)
    rows = {}
    for key,a,b in zip(('CL','C2'),q,dq,strict=True):
        pure, linear = [],[]
        last = len(a)-1
        for n in range(4):
            if n >= 2:
                b[n] -= (n-1)*beta*a[n-1]/ep
            def project(series):
                row = sum(series,s.zeros(1,2)).applyfunc(lambda t:cut(t,last-n))
                assert all(z.is_polynomial(ep) for z in row)
                return row
            if n < last:
                pure.append(project(a[n-h]*inv[h] for h in range(n+1)))
            linear.append(project(b[n-h]*inv[h]+a[n-h]*dinv[h] for h in range(n+1)))
        rows[key] = pure,linear
    q4,g4 = s.symbols('L4q L4g')
    rows['CL'][1].append(s.Matrix([[q4,g4]]))
    v = detector(*(stress(*pair,p,adj) for pair in rows.values()))
    result = match(v)
    validate(rows,v,result)
    assert result[4]['X'].coeff(q4) == -s.Rational(9,4)
    assert result[4]['X'].coeff(g4) == -s.Rational(9,2)
    return result


def longitudinal4(pure_raw, adjoint_raw):
    """Independent fourth row by direct multiplication with both inverse matrices."""
    a,_ = bare(pure_raw,1,4,3)
    b,_ = bare(adjoint_raw,2,4,3)
    inv,dinv = ([s.Matrix(m).subs(eps,ep) for m in z['Zinv']]
                for z in (read(DIS/'mixing/mixing.json'),data()))
    row = s.zeros(1,2)
    for i in range(1,5):
        row += (b[i] - (i-1)*beta*a[i-1]/ep)*inv[4-i] + a[i]*dinv[4-i]
    row = row.applyfunc(lambda t:cut(t,0))
    assert all(t.is_polynomial(ep) for t in row)
    return row


def verify_four(raw, result):
    assert result['poles_cancelled']
    row = longitudinal4(read(DIS/'raw.json'),raw)
    assert list(row) == list(map(canon,result['CL'][4]))
    values = dict(zip(s.symbols('L4q L4g'),row,strict=True))
    predicted = read(DIS/'colors/mixing/matching.json')['4']
    for key,expr in predicted.items():
        assert canon(canon(expr).subs(values)-canon(result['detector']['4'][key])) == 0,key
    print('Direct fourth-order inverse mixing and detector checks passed.')


def synthetic():
    # Arbitrary Wilson rows, with nonzero epsilon terms and distinct two-column
    # coefficients. Multiply by Z and undo coupling renormalization for this test.
    p, adj = read(DIS/'mixing/mixing.json'), data()
    z = [s.Matrix(a).subs(eps,ep) for a in p['Z']]
    dz = [s.Matrix(a).subs(eps,ep) for a in adj['Z']]
    expected, raw = {}, [{},{}]
    for key,n in (('CL',4),('C2',3)):
        base, linear = [s.Matrix([[int(n==3),0]])], [s.zeros(1,2),s.zeros(1,2)]
        for i in range(1,n):
            base.append(s.Matrix([[sum((n+i+k+j)*ep**k for k in range(n-i+1))
                                    for j in range(2)]]))
        for i in range(2,n+1):
            linear.append(s.Matrix([[sum((2*n-i+3*k+2*j)*ep**k for k in range(n-i+1))
                                      for j in range(2)]]))
        expected[key] = base,linear
    def amplitudes(key,i,color):
        base, linear = expected[key]
        if not color:
            return sum((base[i-h]*z[h] for h in range(i+1)),s.zeros(1,2))
        r = linear[i] + (i-1)*beta*amplitudes(key,i-1,0)/ep
        for h in range(1,i+int(key=='C2')):
            r += linear[i-h]*z[h]+base[i-h]*dz[h]
        return r
    for color in (0,1):
        for i in range(1+color,4+color):
            L = amplitudes('CL',i,color)
            A = None
            if i < 3+color:
                A = (d-1)*((d-2)*amplitudes('C2',i,color)-(d-1)*L)
            for j,k in enumerate('qg'):
                value = cut((d**2-1)*L[j]/norm[j],4-i)
                if A is not None:
                    value += lab*cut(A[j]/norm[j],3-i)
                raw[color][f'{i}{k}'] = str(value)
    rows,_,v,result = assemble(*raw)
    assert rows == expected
    assert longitudinal4(*raw) == expected['CL'][1][4]
    # Substitute epsilon_* into the full tensor identity before extracting
    # the term linear in y. This also probes the last pure derivative.
    x = s.Symbol('x')
    rho = sum((canon(a)+y*b)*x**i for i,(a,b) in
              enumerate(zip(p['rho'],adj['rho'],strict=True)))
    def projected(key):
        base, linear = expected[key]
        def series(rows):
            return sum((r[0]+rho*r[1])*x**i for i,r in enumerate(rows))
        return series(base)+y*series(linear)
    L, F = projected('CL'),projected('C2')
    X = sum(r.subs({ep:0,y:0})*x**i for i,r in enumerate(v[:-1]))
    X += y*sum(r['critical']*x**i for i,r in result.items())
    identity = (X-1)*(2*(d-2)*F-(d-3)*L)+(d-1)**2*L
    linear = identity.subs(ep,-beta*x*y).diff(y).subs(y,0)
    assert all(canon(linear).coeff(x,i)==0 for i in range(5))
    raw[1]['4g'] += '+1/ep'
    try:
        assemble(*raw)
    except ValueError as exc:
        assert exc.args[0][:5] == ('CL',4,1,'g','uncancelled poles')
    else:
        raise AssertionError('perturbed gluon pole survived')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('assertions required')
    if len(sys.argv)==1:
        synthetic()
        print(json.dumps(template(),indent=1,default=str))
    else:
        raw, result = map(Path,sys.argv[1:])
        verify_four(read(raw),read(result))

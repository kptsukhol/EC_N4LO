"""Assemble [y] X from pure and single-adjoint bare N=2 DIS sums, x=a CF, y=CA/CF."""
import json
from pathlib import Path
import re
import sys

import sympy as s

from spin2 import DIS, beta, eps, data

ep, lab, y, z2, z4, z6 = s.symbols('ep lab y z2 z4 z6')
d = 4-2*ep
norm = (s.Rational(1,8), -1/(4*(d-2)))
X31 = DIS.parents[1]/'n4lo_x31'


def read(path):
    return json.loads(path.read_text())


def canon(v):
    return s.expand(s.sympify(v).subs({z4:2*z2**2/5, z6:8*z2**3/35}))


def cut(v, degree):
    return sum((term for term in canon(v).as_ordered_terms()
                if term.as_powers_dict()[ep] <= degree), s.S.Zero)


def bare(raw, first, last, trace, *, through=None):
    """Keep all coefficients that can reach the requested finite order."""
    tree = int(first==1)
    if through is None:
        through = last-tree
    assert {f'{i}{k}' for i in range(first,through+1) for k in 'qg'} <= raw.keys()
    L = [s.zeros(1,2) for _ in range(last+1)]
    F = [s.zeros(1,2) for _ in range(trace+1)]
    F[0][0] = tree
    def normseries(v):
        return s.series(v,ep,0,last+1).removeO()
    for j,k in enumerate('qg'):
        bL = normseries(norm[j]/(d**2-1))
        bA = normseries(norm[j]/((d-1)*(d-2)))
        bF = normseries((d-1)/(d-2))
        for i in range(first,through+1):
            text = re.sub(r'\s+', '', raw[f'{i}{k}'])
            if not re.fullmatch(r'(?:ep|lab|z[2-7]|[0-9*/^()+-])+',text):
                raise ValueError(f'invalid raw expression at {i}{k}')
            value = canon(text)
            assert value.free_symbols <= {ep,lab,*s.symbols('z2:8')}
            assert not value.has(s.Float) and value.is_polynomial(lab)
            assert s.expand(value*ep**i).is_polynomial(ep) and value.as_poly(lab).degree()<=1
            longitudinal, angular = (value.coeff(lab,it) for it in (0,1))
            assert s.degree(s.expand(longitudinal*ep**i),ep) >= last, ('L depth',first,i,k,last-i)
            L[i][j] = cut(bL*longitudinal,last-i)
            if i <= trace-tree:
                assert s.degree(s.expand(angular*ep**i),ep) >= trace, ('A depth',first,i,k,trace-i)
                F[i][j] = cut(bA*angular+bF*L[i][j],trace-i)
    return L,F


def wilson(rows, delta, pure, adj, long):
    """Rows at the last order require only the linear color projection."""
    z = [s.Matrix(m).subs(eps,ep) for m in pure['Z']]
    dz = [s.Matrix(m).subs(eps,ep) for m in adj['Z']]
    n = len(rows)-1
    base, linear = [rows[0]], [delta[0]]
    for i in range(1,n+1):
        # Single CA term of a_bare^k = a^k (1 - k beta_0 a/ep + ...).
        r = rows[i]
        dr = delta[i] - (i-1)*beta*rows[i-1]/ep
        for j in range(1,i+1-int(long)):
            if i < n:
                r -= base[i-j]*z[j]
            dr -= linear[i-j]*z[j]+base[i-j]*dz[j]
        if i < n:
            base.append(r.applyfunc(lambda t:cut(t,n-i)))
        linear.append(dr.applyfunc(lambda t:cut(t,n-i)))
        for color,row in enumerate((base[i] if i<n else (),linear[i])):
            for k,v in zip('qg',row):
                if not v.is_polynomial(ep):
                    raise ValueError(('CL' if long else 'C2',i,color,k,'uncancelled poles',cut(v,-1)))
    return base,linear


def stress(base, linear, pure, adj):
    """Retain pure terms to first order in epsilon and adjoint terms at epsilon zero."""
    rho, dr = ([s.sympify(v) for v in table['rho']] for table in (pure,adj))
    out = []
    for n in range(len(linear)):
        v = base[n][0] if n < len(base) else 0
        w = linear[n][0]
        for j in range(n):
            if n < len(base):
                v += rho[j]*base[n-j][1]
            w += rho[j]*linear[n-j][1]
            if j:
                w += dr[j]*base[n-j][1]
        out.append(cut(v,1)+y*cut(w,0))
    return out


def detector(L,F):
    # (X-1)D = -(d-1)^2 L, with 1/D_0 = (1+ep)/4 + O(ep^2).
    def jet(v):
        w = s.expand(v)
        return cut(w.coeff(y,0),1)+y*cut(w.coeff(y,1),0)
    den = [jet(2*(d-2)*f-(d-3)*l) for f,l in zip(F,L)]
    assert den[0] == 4-4*ep
    v = [s.S.One]
    for n in range(1,len(L)):
        num = jet(-(d-1)**2*L[n])
        num -= sum(den[j]*v[n-j] for j in range(1,n))
        v.append(jet((1+ep)*num/4))
    # The last pure coefficient would require a pure row one order higher.
    v[-1] = y*v[-1].coeff(y)
    return v


def match(v):
    lower = read(X31/'assembly.json')
    CF = s.Symbol('CF')
    slopes = [0,canon(lower['X1']['1']).coeff(CF),canon(lower['X2']['1']).coeff(CF,2)]
    if len(v)==5:
        slopes.append(canon(read(X31/'X31.json')['FFF']['X31']))
        assert canon(beta*slopes[3]-canon(read(DIS.parent/'shifts.json')['X40_minus_rho4']['FFFA']))==0
    out = {}
    for n in range(2,len(v)):
        fixed = canon(v[n].coeff(y))
        shift = -beta*v[n-1].coeff(ep)
        critical = canon(fixed+shift)
        physical = canon(critical+beta*slopes[n-1])
        out[n] = dict(DIS_at_ep0=fixed, critical_shift=shift, critical=critical,
                      physical_shift=beta*slopes[n-1], X=physical, energy=-physical/2)
    return out


def assemble(pure_raw, adjoint_raw):
    n = 1 + len(adjoint_raw)//2
    assert 2<=n<=4 and set(adjoint_raw)=={f'{i}{k}' for i in range(2,n+1) for k in 'qg'}
    trace = {'lab' in adjoint_raw[f'{n}{k}'] for k in 'qg'}
    assert len(trace)==1 and (n<4 or trace=={False})
    trace = n if trace.pop() else n-1
    pure, adj = read(DIS/'mixing/mixing.json'), data()
    p, q = bare(pure_raw,1,n,trace), bare(adjoint_raw,2,n,trace)
    rows = {name:wilson(p[j],q[j],pure,adj,j==0) for j,name in enumerate(('CL','C2'))}
    stress_rows = [stress(*pair,pure,adj) for pair in rows.values()]
    v = detector(*stress_rows)
    result = match(v)
    return rows, stress_rows, v, result


# Larin et al., hep-ph/9605317, N=2, pp. 34, 36, 38 and 41. The gluon column includes the conversion nf -> 2 f.
reference = {
    'CL': {2:['2878/135-32*z3/5','2*173/27'],
           3:['-41536/405+73504*z3/45-5248*z5/3','2*(-71657/1215-248*z3/5+80*z5/3)']},
    'C2': {2:['3677/135-128*z3/5','2*(115/324-2*z3)'],
           3:['-1013578/10935+30776*z3/45-32*z4-1552*z5/3',
              '2*(-161284/3645+274*z3/15-52*z4/3+40*z5)']},
}


def validate(rows,v,result):
    known = read(DIS/'coefficient.json')
    for key,(base,linear) in rows.items():
        for i,row in enumerate(base):
            assert list(row.subs(ep,0)) == list(map(canon,known[key][i])), (key,i,'pure')
        for i,row in enumerate(linear[2:4],2):
            assert list(row.subs(ep,0)) == list(map(canon,reference[key][i])), (key,i,'adjoint')
    for i,z in enumerate(v[:-1]):
        assert z.subs(ep,0).subs(y,0) == canon(known['X'][i]), ('pure X',i)
    assert result[2]['X']==canon(read(X31/'assembly.json')['X2']['0']).coeff(s.Symbol('CA')).coeff(s.Symbol('CF'))
    if 3 in result:
        assert result[3]['X']==canon(read(X31/'X31.json')['FFA']['X30'])


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('assertions required')
    src, delta = map(Path,sys.argv[1:])
    rows, stress_rows, v, result = assemble(read(src),read(delta))
    validate(rows,v,result)
    output = {name:[list(w) for w in linear] for name,(_,linear) in rows.items()}
    output.update(CLT=[r.coeff(y) for r in stress_rows[0]],C2T=[r.coeff(y) for r in stress_rows[1]],
                  detector=result, poles_cancelled=True)
    print(json.dumps(output,indent=1,default=str))

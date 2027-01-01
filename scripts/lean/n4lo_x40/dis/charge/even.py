"""Parity-even charged-current detector from the spin-one F1 Wilson coefficient."""
import json
from pathlib import Path
import re
import sys

import sympy as s

ep, F, A, f, QFA, QFF = s.symbols('ep F A f QFA QFF')
z2, z3, z4, z5, z6, z7 = s.symbols('z2:8')
COLORS = ((), ('F',), ('FF','FA','Ff'), ('FFF','FFA','FAA','FFf','FAf','Fff'),
          ('FFFF','FFFA','FFAA','FAAA','FFFf','FFAf','FAAf','FFff','FAff','Ffff','QFA','QFF'))
VARS = (F,A,f,QFA,QFF)
UNITS = {c: F**c.count('F') * A**c.count('A') * f**c.count('f')
         for row in COLORS for c in row}
UNITS.update(QFA=QFA,QFF=QFF)
b0 = (11*A-4*f)/3
b1 = (34*A**2-20*A*f)/3 - 4*F*f
b2 = 2857*A**3/54 + (2*F**2-205*F*A/9-1415*A**2/27)*f + (44*F/9+158*A/27)*f**2
Z1 = -b0/ep
Z2 = b0**2/ep**2-b1/(2*ep)
Z3 = -b0**3/ep**3+7*b0*b1/(6*ep**2)-b2/(3*ep)
# At order n, CT[n][i-1] multiplies the bare B_i. The vector current has Z=1.
CT = ((), (), (Z1,), (Z2,2*Z1), (Z3,2*Z2+Z1**2,3*Z1))


def parse(text):
    text = ''.join(text.split())
    if not re.fullmatch(r'(?:ep|z[2-7]|[0-9*/^()+-])+', text):
        raise ValueError('invalid Laurent expression')
    v = s.sympify(text)
    if v.has(s.Float,s.zoo,s.nan,s.oo) or v.free_symbols - {ep,z2,z3,z4,z5,z6,z7}:
        raise ValueError('expected exact coefficients')
    return s.expand(v.subs({z4:2*z2**2/5,z6:8*z2**3/35}))


def project(v, c):
    return s.Poly(v, *VARS).coeff_monomial(UNITS[c])


def critical(bare):
    """Apply MS coupling subtraction and epsilon* to the supplied color rows."""
    if not bare or bare.keys() - UNITS.keys():
        raise ValueError('empty input or unknown colors')
    depths, ren, out = {}, {}, {}
    for n in range(1,5):
        for c in COLORS[n]:
            if c not in bare:
                continue
            v = bare[c]
            if not s.expand(v*ep**n).is_polynomial(ep,z2,z3,z5,z7):
                raise ValueError((c,'unexpected Laurent form'))
            depth = min(4-n,s.degree(s.expand(v*ep**n),ep)-n)
            counter = s.S.Zero
            for j,zij in enumerate(CT[n],1):
                for src in COLORS[j]:
                    factor = project(zij*UNITS[src],c)
                    if not factor:
                        continue
                    if src not in bare:
                        raise ValueError((c,'missing bare color',src))
                    pole = s.degree(factor.subs(ep,1/ep),ep)
                    depth = min(depth,depths[src]-pole)
                    counter += factor*bare[src]
            if depth < 0:
                raise ValueError((c,'insufficient epsilon depth'))
            depths[c] = int(depth)
            total = s.expand(v+counter)
            if not total.is_polynomial(ep):
                raise ValueError((c,'uncancelled poles',sum(total.coeff(ep,-j)/ep**j for j in range(1,n+1))))
            ren[c] = sum(total.coeff(ep,j)*ep**j for j in range(depth+1))
            ct = s.expand(counter)
            out[c] = dict(order=n, through=int(depth),
                          counterterm=str(sum(ct.coeff(ep,j)*ep**j for j in range(-n,depth+1))),
                          B=str(ren[c]))
    a = s.Symbol('a')
    star = -b0*a-b1*a**2-b2*a**3
    for c,row in out.items():
        n = row['order']
        rho = s.S.Zero
        for j in range(1,n+1):
            for src in COLORS[j]:
                for k in range(n-j+1):
                    mult = project(UNITS[src]*s.expand(star**k).coeff(a,n-j),c)
                    if not mult:
                        continue
                    if depths.get(src,-1) < k:
                        raise ValueError((c,'missing fixed-point input',src,k))
                    rho += mult*s.expand((3-2*ep)*ren[src]).coeff(ep,k)
        row['rho'] = str(s.expand(rho))
    return out


def su3_check(out,ref):
    """Test only complete coefficients of nf^j in B at epsilon zero, alpha_s/pi."""
    N = s.Symbol('nf')
    su3 = {F:s.Rational(4,3), A:3, f:N/2, QFA:s.Rational(5,2), QFF:5*N/36}
    zetas = {s.Symbol(f'z{k}'):s.zeta(k) for k in range(2,8)}
    checks = {}
    fixed = {}
    for n in range(1,5):
        weights = {c:s.expand(UNITS[c].subs(su3)/4**n) for c in COLORS[n]}
        for k,benchmark in enumerate(ref['su3_B'][n]):
            terms = {c:w.coeff(N,k) for c,w in weights.items() if w.coeff(N,k)}
            if terms.keys() - out.keys():
                continue
            v = s.expand(sum(w*parse(out[c]['B']).subs(ep,0) for c,w in terms.items()))
            num = s.N(v.subs(zetas),16)
            tol = s.Rational(1,2*10**len(benchmark.split('.')[1]))
            agrees = bool(abs(num-s.Rational(benchmark)) <= tol)
            # Eq. (6.14) differs for this power. Test both full nf substitutions below.
            if not agrees and (n,k)!=(4,2):
                raise ValueError(('SU3 B mismatch',n,k,num,benchmark))
            checks[f'a{n}_nf{k}'] = dict(exact=str(v), decimal=str(num), published=benchmark,agrees=agrees)
        if n==4 and weights.keys()<=out.keys():
            full = sum(w*parse(out[c]['B']).subs(ep,0) for c,w in weights.items())
            for nf,target in ref['su3_B4_at_nf'].items():
                val = s.N(full.subs(N,int(nf)).subs(zetas),16)
                if abs(val-s.Rational(target)) > s.Rational(1,2*10**len(target.split('.')[1])):
                    raise ValueError(('SU3 B at fixed nf',nf,val,target))
                fixed[nf] = dict(decimal=str(val),published=target,agrees=True)
    return checks,fixed


def match(raw, reference):
    out = critical({c:parse(t) for c,t in raw.items()})
    data = reference['detector']
    x11, x12 = (F*parse(data[key]) for key in ('x11','x12'))
    x21 = sum(UNITS[c]*parse(v) for c,v in data['x21'].items())
    cuts = json.loads((Path(__file__).parent/'even_x22/even_x22.json').read_bytes())['colors']
    for c in COLORS[2]:
        assert parse(cuts[c]['X']['1']) == project(x21,c)
    assert parse(cuts['Ff']['X']['2']) == parse(data['x22'])
    x13 = F*parse(data['x13'])
    x22 = sum(UNITS[c]*parse(cuts[c]['X']['2']) for c in COLORS[2])
    missing = {c:s.Symbol('x31'+c) for c in COLORS[3] if c!='Fff'}
    x31 = F*f**2*parse(data['x31']) + sum(UNITS[c]*v for c,v in missing.items())
    shift = (0,0,b0*x11,b0*x21+b1*x11-b0**2*x12,
             b0*x31+b1*x21+b2*x11-b0**2*x22-2*b0*b1*x12+b0**3*x13)
    projected = 0
    for c,row in out.items():
        n = row['order']
        delta = s.expand(project(shift[n],c))
        x = s.expand(parse(row['rho'])+delta)
        row['physical_shift'] = str(delta)
        if n == 4:
            projected += x*UNITS[c]
        if x.has(*missing.values()):
            row.update(X_formula=str(x),aQ_formula=str(s.expand(-3*x/2)))
        else:
            row.update(X=str(x),aQ=str(s.expand(-3*x/2)))
    # The historical soft answers are benchmarks only. Never use them to close an input gap.
    compared = []
    targets = {**reference['comparison'],**reference['chain_comparison']}
    for c,row in out.items():
        if row['order'] <= 3 or c == 'Ffff':
            for key in ('rho','X','aQ'):
                if parse(row[key]) != parse(targets[c][key]):
                    raise ValueError((c,'charge comparison failed',key,row[key]))
            compared.append(c)
        if c in reference['large_nf_B']:
            if parse(row['B']).subs(ep,0) != parse(reference['large_nf_B'][c]):
                raise ValueError((c,'large-nf Bjorken comparison failed'))
    combos = {}
    if set(COLORS[4]) <= out.keys():
        v = s.expand(projected.subs(f,11*A/4))
        assert not v.has(*missing.values())
        combos = {c:str(project(v,c)) for c in ('FFFA','FFAA','FAAA')}
    checks,fixed = su3_check(out,reference)
    return dict(physical_beta0_zero=combos, poles_cancelled=True, compared=compared, detector=out,
                su3_B_alpha_s_over_pi=checks,su3_B4_at_nf=fixed)


if __name__ == '__main__':
    path, *ref = map(Path,sys.argv[1:])
    refpath, = ref or [Path(__file__).with_name('even_reference.json')]
    print(json.dumps(match(json.loads(path.read_bytes()),json.loads(refpath.read_bytes())),indent=1))

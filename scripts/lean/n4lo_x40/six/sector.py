"""Compute one signed sector of the six-body transfer with two spectators."""
import gzip
from hashlib import sha256
import json
from pathlib import Path
import re
import sys

from flint import fmpz_poly
import mpmath as mp
import sympy as sp

from spectrum import square

src = Path(__file__).resolve().parents[4]/'results/lean/n4lo_x40/six'
d, M = sp.symbols('d M')
h = d/2 - 1


def select(path):
    meta = json.loads((src/'top.json').read_text())
    data = gzip.decompress(path.read_bytes())
    assert sha256(data).hexdigest() == meta['transfer_sha256']
    tr = json.loads(data)
    assert tr['basis'] == meta['basis']
    den = fmpz_poly(tr['denominator'])
    weights = {}
    supports = set()
    for powers, coeff in tr['terms']:
        assert len(powers) == len(tr['basis']) and max(powers) == 1
        support = tuple(k for k,p in zip(tr['basis'],powers) if p>0)
        supports.add(support)
        if support == ('x1','s23','s24','s35','s45'):
            num = tuple(k for k,p in zip(tr['basis'],powers) for _ in range(-p))
            q,rem = divmod(fmpz_poly(coeff),den)
            assert not rem and num not in weights
            weights[num] = sum(int(v)*d**j for j,v in enumerate(q.coeffs()))
    assert len(supports) == meta["supports"] == 392
    return weights


def moments():
    # Only two masters in the Kira result, normalized to unit phase volume.
    rules = (src/'square.m').read_text().strip()[1:-1]
    table = {}
    for row in re.split(r',\s*(?=square\[)',rules):
        target,rhs = row.split('->')
        rhs = rhs.replace('square[1,1,1,1,0,0,0,0,0]', '1').replace('square[1,1,1,1,1,1,1,1,0]', 'M')
        assert re.fullmatch(r'[0-9dM+*/()\s-]+',rhs)
        table[target.strip()] = sp.factor(sp.sympify(''.join(rhs.split())))
    B,C,E,G = (table['square[1,1,1,1,'+t+']'] for t in (
        '1,1,1,1,-1','1,1,1,1,-2','0,1,1,1,-1','0,1,1,1,0'))
    assert sp.cancel(B+2*G-M/2) == 0
    assert C.subs({d:5,M:2100*sp.pi**2}) == 700*sp.pi**2-5250
    # Independent Laplace integrals of the three-edge path and its diagonal.
    a = 2*h-1
    path = sp.prod((3*h-j)*(4*h-j) for j in (1,2))
    assert sp.cancel(G-path*(3*h-3)*(4*h-3)/(4*a*(h-1)**5)) == 0
    assert sp.cancel(E-path*(1-1/a**2)/(4*(h-1)**4)) == 0
    return B,C,E


def assemble(weights):
    B,C,E = moments()
    AB = B-C-4*E
    t2 = (6*h-1)*(6*h-2)/((4*h-1)*(4*h-2))
    r2 = (5*h-1)*(5*h-2)/((3*h-1)*(3*h-2))
    H1 = t2*(6*h-3)/(4*h-3)*r2*((5*h-3)/(3*h-3)+1)/4
    H2 = t2*(6*h-3)/(2*h-1)*r2
    triple = H1*B+H2*E
    values = {('s123','s25'):triple, ('s124','s25'):triple,
              ('s12','s25'):H1*(2*E+C), ('s15','s25'):H1*(2*E+C),
              ('s12','s34'):H1*(2*E+AB), ('s25','s34'):H2*AB, ('s34','s34'):H2*C}
    assert values.keys() == weights.keys()
    total = sum(weights[n]*v for n,v in values.items())
    a,b = sp.factor(total.diff(M)),sp.factor(total.subs(M,0))
    assert sp.cancel(total-a*M-b) == 0
    return a,b


def laurent(a,b):
    # Shift the trace once. P is T_0(2-2 eps), needed only through first order.
    x = sp.Symbol('eps')
    H,z = 1-x,1-2*x
    P = sp.zeta(3) - 6*x*(sp.zeta(3)-5*sp.zeta(4)/4)
    S = (z-1)**2*(10*z**3-(z-1)**3*P)/(3*z**4*(3*z-5))
    prod = sp.prod((3*H-j)*(4*H-j) for j in range(1,5))

    def truncate(expr):
        num,den = map(sp.expand,sp.cancel(expr).as_numer_denom())
        assert den.coeff(x,0) != 0
        out = 0
        for j in range(5):
            out += (num-out*den).expand().coeff(x,j)*x**j/den.coeff(x,0)
        return out.expand()

    scaled = truncate(prod*S/(16*x**4))
    # Log Gamma(1-k eps), with the Euler constants canceled by the MS factor.
    logg = sum((5+2**j-5**j-6**j)*sp.zeta(j)*x**j/j for j in range(2,5))
    pref = (1-2*x)/(2*H*sp.prod(j-k*x for k in (5,6) for j in range(1,k)))
    norm = truncate(truncate(pref)*(1+logg+logg**2/2))
    regular = truncate(a.subs(d,4-2*x))*scaled + truncate(x**4*b.subs(d,4-2*x))
    return [[expr.expand().coeff(x,j) for j in range(5)] for expr in (scaled,norm*regular)]


def samples():
    # Raw Wolfram Put, rows [volume, square]. Keep imaginary parts in the test.
    raw = (src/'square.wl').read_text().replace(chr(92)+chr(10),'')
    raw = re.sub(r'[\s{}]', '', raw).replace('`90.*^','e')
    nodes = [mp.mpf(-2)/5,mp.mpf(-3)/7]+[mp.mpf(j)/10000 for j in range(-6,7) if j]
    entries = raw.split(',')
    vol,vals = entries[:len(nodes)],entries[len(nodes):]
    for x,w,v in zip(nodes,vol,vals,strict=True):
        re_part,im_part = re.fullmatch(r'(.+e[+-]?\d+)([+-].+)\*I',v).groups()
        yield x,mp.mpc(re_part,im_part)/mp.mpf(w)


def validate(a,b,exact):
    # Independent numerical extraction from AMFlow, using the same Kira moments.
    coeff = sp.lambdify(d,(a,b),'mpmath')
    residuals = []
    nodes,rows = [],[]
    for eps,val in samples():
        H = 1-eps
        residuals.append(abs(val/square(H)-1))
        if abs(eps)>mp.mpf('0.001'):
            continue
        norm = mp.exp(4*mp.euler*eps)*mp.gamma(H)**5*mp.gamma(2*H)/(2*H*mp.gamma(5*H)*mp.gamma(6*H))
        A,B = coeff(4-2*eps)
        nodes.append(eps)
        rows.append([eps**4*val, eps**4*norm*(A*val+B)])
    assert len(nodes)==12
    matrix = mp.matrix([[v**j for j in range(len(nodes))] for v in nodes])
    fit = matrix**-1*mp.matrix(rows)
    err = [[abs(fit[j,i]-mp.mpf(str(term.evalf(80)))) for j,term in enumerate(part)]
           for i,part in enumerate(exact)]
    assert max(residuals) < mp.mpf('1e-35')
    assert max(err[0]) < mp.mpf('1e-20') and max(err[1]) < mp.mpf('1e-16')
    return {'max_relative_error_samples':mp.nstr(max(residuals),4),
            'absolute_error_eps_minus4_to_0':[[mp.nstr(e,4) for e in row] for row in err]}


if __name__ == '__main__':
    assert __debug__
    mp.mp.dps = 95
    weights = select(Path(sys.argv[1]))
    a,b = assemble(weights)
    parts = laurent(a,b)
    checks = validate(a,b,parts)
    print(json.dumps(dict(weights={'*'.join(k):str(v) for k,v in weights.items()},
                          M_coefficient=str(a),constant=str(b),
                          square_eps_minus4_to_0=list(map(str,parts[0])),
                          bare_sector_eps_minus4_to_0=list(map(str,parts[1])),
                          finite=str(parts[1][-1].evalf(30)),AMFlow=checks),indent=2))

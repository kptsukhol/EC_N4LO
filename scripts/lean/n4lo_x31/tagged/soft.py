"""Leading x^(-m eps) coefficients for the three dotted triangle moments."""
from functools import cache
import sympy as sp
from .moments import endpoint

e = sp.Symbol('e')
G = sp.Function('G')


def B(x,y):
    return G(x)*G(y)/G(x+y)


def zeta(n):
    if n%2:
        return sp.Symbol('z'+str(n))
    return sp.zeta(n).subs(sp.pi**2,6*sp.Symbol('z2'))


def gamma_series(term):
    """Expand a product of gamma functions of linear arguments through ε⁶."""
    powers = term.as_powers_dict()
    rat = term
    slopes = []
    for arg in term.atoms(G):
        x, = arg.args
        k,s = map(int,(x.subs(e,0),x.coeff(e)))
        assert x==k+s*e
        n = powers[arg]
        rat *= (sp.rf(1+s*e,k-1)/arg)**n
        slopes.append((s,n))
    assert not rat.has(G) and sum(s*n for s,n in slopes)==0
    r = sp.cancel(rat).series(e,0,7).removeO().expand()
    assert (r*e**3).expand().is_polynomial(e)
    log_deriv = {k:zeta(k)*sum(n*(-s)**k for s,n in slopes) for k in range(2,10)}
    g = [sp.Integer(1)]
    for k in range(1,10):
        g.append((sum((g[k-j]*log_deriv[j] for j in range(2,k+1)),sp.S.Zero)/k).expand())
    return [sum(g[j-i]*r.coeff(e,i) for i in range(-3,j+1)) for j in range(-3,7)]


@cache
def hyper(L):
    """3F2(1,-L e,-e;1-(L+1)e,1-2e;1), coefficients 0..9."""
    # D=1-(L+3)z+2(L+1)z². A=L z²/D, R=1+(2z-(L+2)z²)/D.
    inv=[1,L+3]
    while len(inv)<10:
        inv.append((L+3)*inv[-1]-2*(L+1)*inv[-2])
    result=[sp.Integer(1)]+[sp.S.Zero]*9
    def visit(word,c):
        for n in range(1 if word else 2,10-len(word)):
            a = 2*inv[n-1]-(L+2)*(inv[n-2] if n>1 else 0) if word else L*inv[n-2]
            if not a:
                continue
            w = word+'c'*(n-1)+'d'
            t = -a*c
            for factors,value in endpoint(w):
                result[len(w)] += t*sp.Rational(str(value))*sp.prod(map(sp.Symbol,factors))
            visit(w,t)
    visit('',1)
    return [v.expand() for v in result]


@cache
def soft(i,m):
    """Coefficient dictionary of the pure power x^(-m eps), m=3 or 4."""
    assert i in (102,106,157) and m in (3,4)
    c = 1-e
    norm = G(3*c)*G(4*c)/(G(c)*G(2*c)**3*B(c,c)**3)
    scale = norm*B(-(m-1)*e,c)
    if i==102:
        scale *= B(c,2-c)
        if m==3:
            scale *= B(-e,c)
            a = gamma_series(scale*B(-e,1-2*e))
            b = gamma_series(scale*B(-e,c))
            return {j:(u-v).expand() for j,(u,v) in enumerate(zip(a,b),-3) if (u-v).expand()}
        scale *= B(1-2*e,c)*B(c,c)*(1-3*e)*(1-2*e)/(2*e**2)
        f = [0]+hyper(2)[1:]
    else:
        L = 6-m
        scale *= (B(-e,c) if m==3 else B(c,e))*e*B(-L*e,c)*B(-e,c)
        f = hyper(L)
        if i==106:
            f = [-sp.Rational(L,2)*x for x in f]
            f[0] += 1+L
    coeff = gamma_series(scale)
    return {j-3:sum(f[k]*coeff[j-k] for k in range(j+1)).expand() for j in range(10)}


def check_modes(i,fac):
    """Compare the two soft coefficients separately to the full available order."""
    from collections import defaultdict
    from .moments import parse, prefactor, reduce_terms, residues
    raw = defaultdict(int)
    for line in fac:
        if line.startswith('@'):
            p = prefactor(line[2:].strip())
            continue
        j,c,x,w,z = parse(line,-1,0)
        for side in (0,1):
            m,log = p[side]
            for (a,b,g),v in residues(x,w,side,p[1-side]):
                if j+a<=5:
                    raw[side,m,j+a,b+log,z,g] += c*v
    actual = defaultdict(int)
    for (side,m,j,log,z),c in reduce_terms(raw).items():
        assert side==0 and log==0 and m in (3,4)
        basis = sp.prod(sp.Symbol(s) for s in z.split('*') if s!='1')
        actual[m,j] += sp.Rational(str(c))*basis
    expected = {(m,j):v for m in (3,4) for j,v in soft(i,m).items() if j<=5 and v}
    assert actual==expected,(i,actual,expected)

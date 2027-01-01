"""Lift large CRT numerators by interpolation of a homogeneous binary form."""
from fractions import Fraction
from functools import lru_cache
from math import comb, gcd, lcm


# Primitive directions in x = d-4, including infinity. They are evaluated
# algebraically on CRT residues. No additional integral data are used.
POINTS = ((0, 1), (-1, 1), (1, 0), (-2, 1), (-2, 3), (1, 1), (-1, 2),
          (-4, 1), (-1, 3), (2, 1), (-3, 1), (-3, 2), (-4, 3), (2, 3), (4, 3))
MULTIPLIERS = tuple(i for i in range(1, 513) if (2*3*5*7)**9 % i == 0)


@lru_cache(maxsize=8192)
def weights(n, a, b, j):
    """Coefficient of z^j on (a+z,1) or (a,b+z), including (1,z)."""
    if b == 1:
        return (0,)*j + tuple(comb(i,j)*a**(i-j) for i in range(j,n+1))
    return tuple(comb(n-i,j)*a**i*b**(n-i-j) for i in range(n+1-j)) + (0,)*j


def jet(f, a, b, j):
    return sum(x*y for x,y in zip(f,weights(len(f)-1,a,b,j),strict=True))


@lru_cache(maxsize=2048)
def unit(n, a, b):
    """A degree-n integral form equal to 1 at (a,b)."""
    assert gcd(a,b) == 1
    if b == 0:
        u,v = 1,0
    else:
        u = pow(a,-1,b)
        v = (1-u*a)//b
    assert u*a+v*b == 1
    return tuple(comb(n,i)*u**i*v**(n-i) for i in range(n+1))


def coefficient(q, residue, base, t, twos):
    # y = residue mod q and y = base mod |t|. The spacing is q*|t|.
    # Optionally impose y = 0 mod 2^k. Each compatible additional bit
    # doubles the spacing and selects one of the two closest lifts.
    t = abs(t)
    spacing = q*t
    y = base + t*((residue-base)*pow(t,-1,q) % q)
    y = (y + spacing//2) % spacing - spacing//2
    best, period = y, spacing
    bit = t & -t
    if base % bit == 0:
        while bit < twos:
            if y & bit:
                y += spacing if y < 0 else -spacing
            spacing *= 2
            bit *= 2
            if abs(y)*period < abs(best)*spacing:
                best, period = y, spacing
    return best, period


def interpolate(values, q, m):
    """Try an integer lift of m*values, with 12 spare bits at every step."""
    assert gcd(m,q) == 1 and q % 2
    n = len(values)-1
    f, g = [0]*(n+1), [1]
    orders = dict.fromkeys(POINTS,0)
    for k in range(n+1):
        choices = []
        for (a,b),j in orders.items():
            # Any other integral solution of the existing jets differs
            # from f by g times an integral form (Gauss's lemma).
            t = jet(g,a,b,j)
            base = jet(f,a,b,j)
            residue = jet(values,a,b,j)*m % q
            twos = 1
            if a % 2 == 0:
                twos = 1 << max(0, 55-2*j if a == 0 else 63-3*j)
            y,period = coefficient(q,residue,base,t,twos)
            if (abs(y) << 12) <= period:
                choices.append((Fraction(abs(y),period),a,b,j,t,base,y))
        if not choices:
            return
        _,a,b,j,t,base,y = min(choices)
        delta, remainder = divmod(y-base,t)
        assert not remainder and (y-m*jet(values,a,b,j)) % q == 0
        # Add delta*g*unit, then require one more zero at this point.
        for i,c in enumerate(unit(n-k,a,b)):
            if c:
                for h,x in enumerate(g):
                    f[i+h] += delta*c*x
        assert jet(f,a,b,j) == y
        g = [b*x-a*z for x,z in zip([0]+g,g+[0])]
        orders[a,b] += 1
    assert all((x-m*z) % q == 0 for x,z in zip(f,values,strict=True))
    return [Fraction(c,m) for c in f]


def lift(values, q, recover, shift):
    # Infer a trial common denominator from small end coefficients.
    # A sporadic large factor in a scalar reconstruction can be spurious.
    den = 1
    for t in (values,shift(values,-1,q),shift(values[::-1],-1,q)):
        for x in t:
            try:
                c = recover(x,q)
            except ArithmeticError:
                continue
            if (abs(c.numerator)*c.denominator << 16) < q:
                den = lcm(den,gcd(c.denominator, (2*3*5*7)**32))
    for factor in MULTIPLIERS:
        result = interpolate(values,q,den*factor)
        if result:
            return result

"""Laurent moments of Magerya–Fekésházy, Zenodo 15079434.

Compute the constant term at both cutoffs from the expanded solution, and
restore every logarithmic residue using the factored solution at finite eps.
Letter codes a,b,c,d,e denote -2,-1,0,1,2 respectively.
"""
import bz2
import collections
import hashlib
import functools
import itertools
import math
from pathlib import Path
import re

try:
    from flint import fmpq as Q
except ImportError:
    from fractions import Fraction as Q

cache = functools.cache
letters = (0, 1, -1, 2, -2)


def compact(terms):
    d = collections.defaultdict(int)
    for k, c in terms:
        d[k] += c
    return tuple((k, c) for k, c in d.items() if c)


@cache
def series(w, side, n):
    """Coefficient of t^n, keyed by (log power, regularized GPL at one).

    t=x at side 0 or 1-x at side 1. Differentiate the GPL, expand the first
    kernel, then integrate t^(n-1) log^j(t) using the factorial recursion.
    """
    if n == 0:
        k = len(w)-len(w.lstrip('cd'[side]))
        end = k if side else len(w)
        return tuple(((j, w[j:]), Q(1, math.factorial(j))) for j in range(k+1)
                     if side or j == end)
    if not w:
        return ()
    a = ord(w[0])-ord('c')
    if side:
        a = 1-a
    terms = []
    for m in (range(n) if a else (n,)):
        h = Q(-1, a**(n-m)) if a else 1
        for (j, g), c in series(w[1:], side, m):
            c *= h*Q(1, n)
            for l in range(j, -1, -1):
                terms.append(((l, g), c))
                c *= Q(-l, n)
    return compact(terms)


@cache
def fractions(p):
    """Partial fractions of prod (x-a)^p. Return ((a,k),c) for c (x-a)^k."""
    nz = [i for i, n in enumerate(p) if n]
    if not nz:
        return (((0, 0), 1),)
    if len(nz) == 1:
        i = nz[0]
        return (((letters[i], p[i]), 1),)
    i, j = sorted(nz, key=lambda i: p[i])[:2]
    if p[i] > 0:
        j = next(k for k in nz if k)
        i = 0
    if p[j] > 0:
        # (x-b)=(x-a)+(a-b)
        q = list(p)
        q[j] -= 1
        r = q.copy()
        r[i] += 1
        return compact(fractions(tuple(r))+tuple((k, c*(letters[i]-letters[j]))
                                                 for k, c in fractions(tuple(q))))
    # 1 = [(x-a)-(x-b)]/(b-a)
    q = list(p)
    q[i] += 1
    r = list(p)
    r[j] += 1
    h = Q(1, letters[j]-letters[i])
    return compact((k, c*s) for pp, s in [(q,h),(r,-h)] for k,c in fractions(tuple(pp)))


@cache
def primitive(a, k, w):
    """Finite part at the two endpoints of the integrated (x-a)^k G[w,x]."""
    if k == -1:
        return ((chr(ord('c')+a)+w, 1),)
    n = k+1
    terms = []
    for side in (0,1):
        sign = 2*side-1
        if side == a:
            if n < 0:
                terms += [(g, sign*((-sign)**(-n))*c) for (j,g),c in series(w, side, -n) if j == 0]
        elif side or not w:
            terms.append((w, sign*(Q(side-a)**n)))
    if w:
        p = [0]*5
        p[letters.index(a)] = n
        p[letters.index(ord(w[0])-ord('c'))] -= 1
        terms += [(g, -v*c) for (b,j),v in fractions(tuple(p))
                  for g,c in primitive(b,j,w[1:])]
    return compact((g, c*Q(1,n)) for g,c in terms)


@cache
def prefactor(s):
    # Powers of t^(-a eps), with or without eps log t.
    x = re.search(r'x\^\(-?(\d+)\*ep\)', s)
    y = re.search(r'\(1 - x\)\^\(-?(\d+)\*ep\)', s)
    b = int(y[1]) if y else int('(1 - x)^ep' in s)
    if b and '/x^' in s:
        b = -b
    if s == '(1 - x)^ep':
        b = -1
    return ((int(x[1]) if x else 0, int('G[0, x]' in s)), (b, int('G[1, x]' in s)))


@cache
def binomial(b, log, n):
    """[t^n] (1-t)^(-b eps) (eps log(1-t))^log as a polynomial in eps."""
    a = [Q(1)]
    for k in range(n):
        a = [(k*u+v)/Q(k+1) for u,v in zip(a+[0], [0]+a)]
    return tuple((i, -i*v*b**(i-1) if log else v*b**i)
                 for i,v in enumerate(a) if v and (i or not log))


@cache
def residues(p, w, side, opposite):
    """Coefficients of t^-1 before the local t^(-a eps) and log factors."""
    depth = -1-p[side]
    if depth < 0:
        return ()
    if not side and len(w)-w.count('c') > depth:
        return ()
    terms = []
    for (a,k), v in fractions(p):
        if a != side or k >= 0:
            continue
        if side and k % 2:
            v = -v
        for u in range(-k):
            for l,h in binomial(*opposite,u):
                for (j,g), c in series(w, side, -k-1-u):
                    terms.append(((l,j,g), c*v*h))
    return compact(terms)


def read(path):
    with open(path) as f:
        for header, lines in itertools.groupby(f, lambda s:s.startswith('#')):
            if header:
                for l in lines:
                    _,row,n,den = l.rstrip().split(' ',3)
                    if int(n) >= 3:
                        yield (int(row), int(n), den)
            else:
                yield lines


def parse(line, power, shift):
    j,c,x,y,u,v,t,g,z = line.split()
    return int(j), (-1)**shift*Q(c), (int(x)+power,int(y)+shift,int(u),int(v),int(t)), g.strip('_'), z.strip('_')


def integrate(bare, fac, end, power, shift=0):
    terms = collections.defaultdict(int)
    for line in bare:
        j,c,p,w,z = parse(line,power,shift)
        if j > end:
            continue
        for (a,k), v in fractions(p):
            for g,h in primitive(a,k,w):
                terms[j,z,g] += c*v*h
    # Allow for higher rational poles. The local log^j coefficients from
    # subleading GPLs are collected by their actual exponent, prior to use.
    poles = collections.defaultdict(int)
    for line in fac:
        if line.startswith('@'):
            pref = prefactor(line[2:].strip())
            continue
        m,c,p,w,z = parse(line,power,shift)
        for side in (0,1):
            if p[side] >= 0:
                continue
            a,log = pref[side]
            for (l,j,g), v in residues(p,w,side,pref[1-side]):
                assert j == 0, "unresummed endpoint logarithm"
                if m+l <= end+1:
                    poles[m+l-j-1,side,a,j+log,z,g] += c*v
    bad = collections.defaultdict(int)
    for (j,side,a,l,z,g),c in poles.items():
        if not c:
            continue
        if not a:
            bad[j,side,l,z,g] += c
        else:
            terms[j,z,g] -= c*Q(math.factorial(l), a**(l+1))
    return terms, bad


def safety(lines):
    """A subleading G(...,1,...;x) can contain (1−x) log(1−x).

    Suppress all such terms in a residue. Refuse a literal zero exponent
    at x=0 with constant term in a 1/x moment.
    """
    shift = 0
    for line in lines:
        if line.startswith('@'):
            a = prefactor(line[2:].strip())[0][0]
            continue
        _,_,x,y,_,_,_,w,_ = line.split()
        if not a and int(x)<=0 and w == '_':
            return None
        if 'd' in w:
            shift = max(shift, -1-int(y))
    return shift


def product(a,b):
    return compact((tuple(sorted(x+y)),u*v) for x,u in a for y,v in b)


def checked(path,digest):
    data=path.read_bytes()
    if hashlib.sha256(data).hexdigest()!=digest:
        raise ValueError(path)
    return data


@cache
def euler():
    """Nikhef Data Mine stores HPL H(w;1) = (-1)^#1 G(w;1)."""
    low=checked(source/'altlow.h','a8a0cb414435beab093d70599370a30ff422adc64c76d5504cee31d12d23f340')
    high=checked(source/'alt7.prc.bz2','550dca9c0ba5eaceb4bea4cf47201de120a457ca6cb832c03846beee4ab0b0d8')
    higher=checked(source/'alt8.prc.bz2','7340a639ac8cb8b63dee0ab9c08095dda5ae55bed6923e0303877aa938f3680b')
    ninth=checked(source/'alt9.prc.bz2','9c9427108c82144637e712dcdfebb92e0b5751de24c7e800fd8d082920a2df8f')
    text=''.join((low+bz2.decompress(high)+bz2.decompress(higher)+bz2.decompress(ninth)).decode('ascii').split())
    table={}
    for indices,rhs in re.findall(r'Fillalt[1-9]\(([^)]+)\)=([^;]+);',text):
        w=''.join(chr(ord('c')+int(t)) for t in indices.split(','))
        if w=='d':
            continue
        terms=[]
        for signed in rhs.replace('-','+-').split('+'):
            if not signed:
                continue
            k=Q((-1)**w.count('d')*(-1 if signed.startswith('-') else 1))
            z=[]
            for f in signed.lstrip('-').split('*'):
                if f[0].isdigit():
                    k*=Q(f)
                    continue
                var,_,power=f.partition('^')
                degree=int(power or 1)
                if var.startswith('e'):
                    k*=(1-Q(1,2**(int(var[1:])-1)))**degree
                    var='z'+var[1:]
                z.extend([var]*degree)
            terms.append((tuple(sorted(z)),k))
        table[w]=compact(terms)
    assert len(table)==1+sum(4*3**(w-2) for w in range(2,10))
    return table


source=Path('/tmp/x31-tagged')


@cache
def endpoint(w):
    if not w:
        return (((),Q(1)),)
    if w.startswith('d') or w.endswith('c'):
        a,rest = ('d',w[1:]) if w[0]=='d' else ('c',w[:-1])
        terms = collections.Counter(rest[:i]+a+rest[i:] for i in range(len(rest)+1))
        m = terms.pop(w)
        return compact((k,-v*Q(t,m)) for r,t in terms.items() for k,v in endpoint(r))
    if 'e' in w:
        dual=''.join(chr(199-ord(a)) for a in w[::-1])
        if 'b' not in w or dual<w:
            return tuple((k,(-1)**len(w)*c) for k,c in endpoint(dual))
    return euler().get(w, ((('g'+w,),Q(1)),))


@cache
def constants(z,w):
    t=endpoint(w)
    for part in re.findall('g[a-e]+|zm?[0-9]+',z):
        if part[0]=='g':
            t=product(t,endpoint(part[1:]))
        elif part=='z53':
            t=product(t,endpoint('ccccdccd'))
        elif part.startswith('zm'):
            h=part[2:]
            t=product(t,((('h'+h,),Q((-1)**len(h))),))
        else:
            t=product(t,(((part,),Q(1)),))
    return t


def reduce_terms(terms):
    out = collections.defaultdict(int)
    for (*key,z,w),c in terms.items():
        if c:
            for a,v in constants(z,w):
                out[tuple(key)+('*'.join(a) or '1',)] += c*v
    return {k:v for k,v in out.items() if v}


def project_zero(bare,fac,end,shift,power=-1):
    """Remove the entire exponent-zero sector before endpoint integration.

    For the selected rows the rejected solution is a single power of 1-x
    times a constant Laurent series. Correct both representations together.
    """
    kept=[]
    powers=set()
    correction=collections.defaultdict(int)
    for line in fac:
        if line.startswith('@'):
            (a,l0),(b,l1)=prefactor(line[2:].strip())
        if a:
            kept.append(line)
        elif not line.startswith('@'):
            j,c,p,w,z=parse(line,power,shift)
            assert not (l0 or l1 or w) and p[0]==power and p[2:]==(0,0,0)
            powers.add((b,p[1]-shift))
            for r in range(end+1-j):
                for (s,k),u in fractions(p):
                    for g,h in primitive(s,k,'d'*r):
                        correction[j+r,z,g]-=c*(-b)**r*u*h
    assert powers in ({(2,-1)},{(4,-2)}) and safety(kept)<=shift
    terms,bad=integrate(bare,kept,end,power,shift)
    for k,c in correction.items():
        terms[k]+=c
    return terms,bad

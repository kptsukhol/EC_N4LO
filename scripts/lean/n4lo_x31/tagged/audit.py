"""Independent numerical inspection of the projected small-x sectors."""
from collections import defaultdict
from functools import cache
import re
import sympy as sp

from flint import arb, ctx
from tagged.moments import parse, prefactor, project_zero, reduce_terms


# Deconcatenate the path [0,1] at 1/2. Compute the two halves by absolutely
# convergent power series, removing trailing zeroes by shuffle.
@cache
def series(w):
    if not w:
        return (arb(1),)+(arb(0),)*220
    assert w[-1]!='c'
    a=ord(w[0])-ord('c')
    vals=series(w[1:])
    out=[arb(0)]
    q=arb(0)
    for n in range(1,len(vals)):
        q=(q-vals[n-1])/(2*a) if a else vals[n]
        out.append(q/n)
    return tuple(out)


@cache
def half(w):
    if not w:
        return arb(1)
    if w[-1]!='c':
        return sum(series(w))
    k=len(w)-len(w.rstrip('c'))
    return (-arb(2).log()*half(w[:-1])-
            sum(half(w[:i]+'c'+w[i:-1]) for i in range(len(w)-k)))/k


@cache
def g(w):
    return sum((-1)**i*half(''.join(chr(199-ord(c)) for c in w[:i][::-1]))*half(w[i:])
               for i in range(len(w)+1))


@cache
def zeta(z):
    v=arb(1)
    for m in re.findall(r'g[a-f]+|zm?[0-9]+',z):
        if m[0]=='g':
            v*=g(m[1:])
        elif m[1]=='m':
            v*=(-1)**(len(m)-2)*g('c'*(int(m[2])-1)+'b'*(len(m)-2))
        elif m=='z53':
            v*=g('ccccdccd')
        else:
            v*=arb(int(m[1])).zeta()
    return v


def check(row,bare,fac,end,reference,x1=None):
    ctx.prec=240
    refs=[]
    if x1 is not None:
        refs.append((1,{j:reference.get(j,0)-x1.get(j,0) for j in reference.keys() | x1.keys()}))
    if row in (383,386,653):
        refs.append((0,reference))
    for k,ref in refs:
        terms,bad=project_zero(bare,fac,end,k,power=0)
        assert not reduce_terms(bad)
        y=defaultdict(int)
        for (j,z,w),c in terms.items():
            y[j]+=arb(c)*g(w)*zeta(z)
        for j,v in ref.items():
            y[j]-=arb(str(v.evalf(60,subs={s:sp.zeta(int(str(s)[1:]))
                                          for s in v.free_symbols})))
        error=max(abs(v) for v in y.values())
        assert error<1e-43, (row,error)
        print(row,'ordinary moment with (1-x) power',k,float(error))
    if row in (398,408):
        leading=defaultdict(int)
        for line in fac:
            if line.startswith('@'):
                (a,_),(b,log)=prefactor(line[2:].strip())
                continue
            j,c,p,w,z=parse(line,0,0)
            if p[1]!=-2:
                continue
            leading[bool(a),b,j,log]+=arb(c)*arb(2)**p[2]*(-1)**abs(p[3])*arb(3)**p[4]*g(w)*zeta(z)
        error=max(abs(v) for (kept,*_),v in leading.items() if kept)
        dropped=leading[False,4,0,0]
        assert error<1e-43 and abs(dropped-96*g('ccbb'))<1e-43
        print(row,'double pole kept',float(error),'dropped',float(dropped))

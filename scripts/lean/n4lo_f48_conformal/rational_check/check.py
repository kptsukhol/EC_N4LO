"""Run with Python 3.9+ in a directory with f48.cpp. C++17 is required.

Reconstruct bare effective J coefficients at four primes, 27 modular
samples each. Independently verify them with a fifth prime, new t=d/2
and one higher total seed degree. Each test uses an ordinary momentum
IBP system, with no LP input or fitted external constraints. Generic-d
rational functions here are empirical reconstructions checked modulo
primes, not symbolic rank certificates.

The two arguments in the output basis labels J[S] are implicit: all
ordinary active lines have exponent one and (r4^2) has exponent 2-t.
Slots for ordinary dot numbers use 1-based input ordering 1..7,9.
The master coefficient reported in column J[217] is the image on this
specific cut. It excludes the other master placements and all sums across
the source, and does not include Gamma or source prefactors.
"""
from pathlib import Path
from subprocess import run, PIPE, DEVNULL
from tempfile import TemporaryDirectory
from math import isqrt,lcm,prod
from fractions import Fraction as Q
def null(p,data,k):
    piv={}
    for t,y in data:
       v=[pow(t,j,p)*(-y if i else 1)%p for j in range(k//2+1) for i in range(2)][:k]
       for i in range(k):
          if v[i]:
             if i not in piv:
                inv=pow(v[i],-1,p)
                piv[i]=[a*inv%p for a in v]
                break
             v=[(a-b*v[i])%p for a,b in zip(v,piv[i])]
       if len(piv)==k:return None
    assert len(piv)==k-1
    w=[0]*k
    for i in reversed(range(k)):
        if i not in piv:w[i]=1
        else:w[i]=-sum(a*b for a,b in zip(w,piv[i]))%p
    return w
def rational(v,q,skew=False):
    # With a monic denominator in d-4 the numerator coefficients are much larger.
    # Asymmetric Wang bounds still require 2*N*D < q.
    s=isqrt(q//2)
    if skew:s=isqrt(s)
    limit=(q-1)//(2*s) if skew else s
    a,b,c,d=q,v,0,1
    while b>limit:
        n=a//b
        a,b,c,d=b,a-n*b,d,c-n*d
    z=Q(b,d);assert abs(d)<=s and (v*z.denominator-z.numerator)%q==0
    return z
def join(col,ps,skew=False):
    n,x=1,0
    for y,p in zip(col,ps):
       x+=n*((y-x)*pow(n,-1,p)%p);n*=p
    return rational(x,n,skew)
def fac(arr):
    r=arr[:]
    while len(r)>1 and r[-1]==0:r.pop()
    fs=[]
    if r==[0]:return '0'
    for t in sorted({Q(a,b) for b in range(1,13) for a in range(-20,60)}):
        while sum(c*t**i for i,c in enumerate(r))==0:
            y=[r[-1]]
            for i in range(len(r)-2,0,-1):y.append(r[i]+y[-1]*t)
            r=[c/t.denominator for c in y[::-1]]
            fs.append((t.denominator,-t.numerator))
    return ''.join(('(%dt%+d)'%(a,b)) for a,b in fs)+str([str(c) for c in r])
def coeffs(data,primes):
    for k in range(2,23):
        q=null(primes[0],data[0],k)
        if q is not None:break
    arr=[null(p,r,k) for p,r in zip(primes,data)]
    ans=[join(col,primes) for col in zip(*arr)]
    coeff=[w*lcm(*(x.denominator for x in ans)) for w in ans]
    for p,R in zip(primes,data):
       for t,y in R:
           assert sum(a*t**(j//2)*(-y if j%2 else 1) for j,a in enumerate(coeff))%p==0
    return [int(x) for x in coeff]

tags = ['217 dot1','249','221 dot1','253','223 dot5'] + [
    '255 dot%d'%i for i in [1,2,3,4,5,6,7,9]] + ['255 cubed1']
cores = [217, 219, 221, 255]
def probe(exe, degree, p, t):
    proc = run([str(exe),str(degree),str(t),str(p)],check=True,stdout=PIPE,stderr=PIPE,text=True)
    v = list(map(int,proc.stdout.split()))
    assert len(v)==4*len(tags)
    return v

def report(c):
    def poly(v):
        ans = ''
        for i, a in enumerate(v):
            if a:
                ans += f'{a:+d}'+('' if not i else '*t' if i==1 else f'*t^{i}')
        return ans.lstrip('+') or '0'
    return '(' + poly(c[::2]) + ') / (' + poly(c[1::2]) + ')'

if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Run without -O')
    primes=[1000000007,1000000009,998244353,1000003]
    samples=range(13,40)
    with TemporaryDirectory() as tmp:
        exe=Path(tmp)/'probe'
        run(['c++','-O3','-std=c++17',str(Path(__file__).with_name('f48.cpp')),'-o',str(exe)],check=True)
        data={p:{t:probe(exe,2,p,t) for t in samples} for p in primes}
        q=10000019
        assert all(q%i for i in range(2,isqrt(q)+1))
        t0=104729
        extra=probe(exe,3,q,t0)
        for i,name in enumerate(tags):
            print(name)
            for j,s in enumerate(cores):
                c=coeffs([[(t,data[p][t][i*4+j]) for t in samples] for p in primes],primes)
                num=sum(a*t0**k for k,a in enumerate(c[::2]))
                den=sum(a*t0**k for k,a in enumerate(c[1::2]))
                assert den%q and (num-extra[4*i+j]*den)%q==0
                print(f'  J[{s}]   {report(c)}')
        print('All 56 functions pass the additional prime, dimension and higher seed degree.')

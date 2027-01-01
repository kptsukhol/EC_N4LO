"""Numerically extract the last small-x residue from the unreduced Euler integrals."""
from math import comb
import mpmath as mp

from constants import numeric
from tagged.soft import soft


def J(lam,c,p,q):
    # Integrate (1-u t)^-1 against two beta densities. Continue the sum at 1
    # by expanding its tail / term_n = sum_j b_j n^(1-j).
    n=192
    term=mp.mpf(1)
    total=0
    for j in range(n):
        total+=term
        term*=(lam+j)*(p+j)/((lam+c+j)*(p+q+j))
    den=[1,lam+c+p+q,(lam+c)*(p+q)]
    num=[1,lam+p,lam*p]
    b=[]
    for j in range(40):
        r=den[j] if j<3 else 0
        if j: r-=b[j-1]*den[2]
        for k in range(j):
            for h,v in enumerate(num):
                t=j-k+1-h
                coeff=int(t==0) if k==1 else int(t<=1) if k==0 else (-1)**t*comb(k+t-2,t)
                r+=b[k]*v*coeff
        b.append(r/(c+q+j-1))
    total+=term*n*mp.polyval(b[::-1],mp.mpf(1)/n)
    return mp.beta(lam,c)*mp.beta(p,q)*total


def modes(e):
    a=-e
    c=1+a
    B=mp.beta
    G=mp.gamma
    norm=G(3*c)*G(4*c)/(G(c)*G(2*c)**3*B(c,c)**3)
    r={(102,3):norm*B(2*a,c)*B(c,1-a)*B(a,c)*(B(a,1+2*a)-B(a,c)),
       (102,4):norm*B(3*a,c)*B(c,1-a)*J(1+2*a,c,c,c)}
    for m,t in [(3,B(a,c)),(4,B(c,-a))]:
        for i,p,q in [(106,c,a),(157,a,c)]:
            r[i,m]=-a*norm*B((m-1)*a,c)*t*J((6-m)*a,c,p,q)
    return r


if __name__=='__main__':
    mp.mp.dps=75
    # Reflection gives the lower half circle. Avoid the pole at e=0.
    count=64
    sums={}
    for j in range(count//2):
        e=mp.expjpi(mp.mpf(2*j+1)/count)/32
        for key,v in modes(e).items():
            sums[key]=sums.get(key,0)+2*(v/e**6).real/count
    for key,v in sums.items():
        delta=abs(v-numeric(soft(*key)[6],70))
        print(key,mp.nstr(v,24),mp.nstr(delta,5))
        assert delta<mp.mpf('1e-38')

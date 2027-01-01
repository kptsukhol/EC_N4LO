"""Integrate the six residual crossings from the tagged internal moments."""
from collections import defaultdict
from functools import cache
from pathlib import Path
import json
import math
import sys

import mpmath as mp
import numpy as np
import sympy as sp

src=Path(__file__).resolve().parents[5]/'results/lean/n4lo_x40/six/near'
u,v,k,t,j,d,e=sp.symbols('u v k t j d e')
real=np.longdouble


@cache
def project():
    # A has 5-n daughters including the tag, B is null, C has n daughters.
    rows=json.loads((src/'central.json').read_text())
    groups=defaultdict(dict)
    a,b,c,h,x,y,z=sp.symbols('a b c h x y z')
    angles=[]
    for key,row in sorted(rows.items()):
        first,second=[s[1:] for s in key.split(',')[1:] if key.split(',').count(s)==1]
        A,B,C=[sum(1<<(int(i)-1) for i in ss) for ss in
               (set(first)-set(second),set(first)&set(second),set(second)-set(first))]
        n=C.bit_count()
        assert A&1 and B.bit_count()==1 and A.bit_count()==5-n
        for name,letter in [(f'm[{A}]','a'),(f'm[{C}]','c'),(f's[1, {B}]','x'),(f's[1, {C}]','y'),
                            (f's[{A}, {B}]','b'),(f's[{A}, {C}]','h'),(f's[{B}, {C}]','z')]:
            row=row.replace(name,letter)
        poly=sp.sympify(row.replace('^','**'))
        # Normalize to the coefficient of a*x*y, common to all orientations.
        fac=sp.cancel(-sp.expand(poly*a**(4-n)*c**(n-1)).coeff(x,1).coeff(y,1).coeff(a,1)/4)
        groups[n][key]=fac
        kernel=sp.cancel(poly*a**(4-n)*c**(n-1)/fac)
        angles.append((n,kernel))
    assert sorted(map(len,groups.values()))==[1,2,3]
    N=next(f for n,f in angles if n==2)
    assert all(sp.expand(f-(N.subs(c,0) if n==1 else N))==0 for n,f in angles)

    # Average x=2 n_tag.B at fixed 2 n_tag.q, then use the two independent polar angles.
    r=(1-u)*(1-v)
    beta=k*(v*(1-u)+(u-v)*t)
    E=sp.cancel(((u+v)*beta-2*u*v*(beta+k*r))/(u-v))
    mean=beta/2+(j-sp.S.Half)*E
    var=j*(1-j)*(beta**2-E**2)/(d-2)
    N=sp.Poly(N.subs({y:v+(u-v)*j-u*v-x,a:u*v,b:beta,c:(1-k)*r,
                      h:1-u*v-r-beta,z:k*r}),x)
    assert N.degree()==2
    F=sp.cancel((N.eval(mean)+N.nth(2)*var)/(u*v))
    assert sp.expand(F.subs(u,1)-4*j*(1-j)*(1-v)**2*(1-k*t))==0
    poly=sp.Poly(F.subs(d,4-2*e),j,t,e)
    assert poly.degree_list()==(2,2,1)
    indices,cs=zip(*poly.terms())
    return groups,indices,sp.lambdify((u,v,k),cs,'numpy',cse=True)


def rule(n,power):
    # Integrate in cells dense at both ends. The map is a normalized beta CDF.
    a,b=np.polynomial.legendre.leggauss(n)
    x=(a.astype(real)+1)/2
    norm=sp.factorial(2*power-1)/sp.factorial(power-1)**2
    phi=sp.integrate(norm*(u*(1-u))**(power-1),u)
    val=sp.lambdify(u,phi,'numpy')
    nodes=np.where(x<0.5,val(x),1-val(1-x))
    assert np.all((nodes>0)&(nodes<1)) and abs(b.sum()-2)<1e-12
    return nodes,b.astype(real)/2*int(norm)*(x*(1-x))**(power-1)


def endpoint(x,wt,n,depth=4):
    # Taylor coefficients of eps*(1-x)^(-1-n*eps), with the last node at x=1.
    if n==0:
        return np.eye(depth,1,dtype=real)
    q=np.zeros((depth,len(x)+1),dtype=real)
    q[0,-1]=-real(1)/n
    q[1,:-1]=wt/(1-x)
    for i in range(2,depth):
        q[i,:-1]=q[i-1,:-1]*(-n*np.log1p(-x))/(i-1)
    q[1:,-1]=-q[1:,:-1].sum(axis=1)
    return q


def norm(n,eps):
    h=1-eps
    p=4-n
    g=mp.gamma
    scale=g(5*h)*g(6*h)*g(h)/(g(p*h)*g(n*h)*g((p+1)*h)*g((n+1)*h)*g(2*h))
    if n>1:
        scale/=mp.beta(2*h,(n-1)*h)
    return scale/mp.beta(h,h)**2


def phase(n,coeff,depth=4):
    # Combine the Born divisor and V6 with the regularized prefactor.
    f=sp.lambdify(e,sp.cancel(coeff.subs(d,4-2*e)*e**(2 if n==1 else 1)),'mpmath')
    def fn(x):
        h=1-x
        vol=mp.exp(4*mp.euler*x)*mp.gamma(h)**5*mp.gamma(2*h)/(mp.gamma(5*h)*mp.gamma(6*h))
        return f(x)*norm(n,x)*vol/(2*h)
    return np.array([real(str(t)) for t in mp.taylor(fn,0,depth-1)])


def moments(x,wt,A,B,eps=None,depth=4):
    # Integrate one quadratic numerator against the linear angle denominator.
    weight=np.stack([wt,wt*x,wt*x*x])
    log=-np.log(x*(1-x))
    if eps is not None:
        weight=weight*np.exp(eps*log)
    else:
        weight=np.vstack([weight*log**i/math.factorial(i) for i in range(depth)])
    A,B=np.broadcast_arrays(A,B)
    flat=A.size
    out=np.empty((weight.shape[0],flat),dtype=real)
    for start in range(0,flat,4096):
        idx=slice(start,start+4096)
        out[:,idx]=weight@(1/(A.ravel()[idx]+x[:,None]*B.ravel()[idx]))
    return out.reshape((-1,3)+A.shape)


def grid(order,power,eps=None,depth=4,unit=False):
    groups,indices,coeff=project()
    x,wt=rule(order,power)
    nodes=np.append(x,real(1))
    U,W,K=(nodes if eps is None else x)[:,None,None],x[None,:,None],nodes[None,None,:]
    if unit:
        # The unit n=1 kernel has only the u endpoint pole.
        groups={1:{"unit":1/e**2}}
        K=K[:,:,-1:]
    V=U*W
    L=moments(x,wt,W,1-W,eps,depth)
    T=moments(x,wt,W*(U+K*(1-U)),K*(1-W),eps,depth)
    polys=coeff(U,V,K)
    angular=np.zeros((len(L),len(U),order,K.size),dtype=real)
    for (i,l,q),p in zip(indices,polys,strict=True):
        if eps is not None:
            angular[0]+=eps**q*p*L[0,i]*T[0,l]
        else:
            for h in range(depth-q):
                angular[h+q]+=p*sum(L[o,i]*T[h-o,l] for o in range(h+1))
    angular*=U*(1-W)**2*K/(1-V)*wt[None,:,None]
    result={}
    for n,group in groups.items():
        p=4-n
        log=-2*(p+1)*np.log(U)-p*np.log(W)-2*np.log1p(-W)-n*np.log1p(-V)-2*np.log(K)
        if eps is not None:
            vals=angular[0]*np.exp(eps*log)*(wt/(1-x)**(1+n*eps))[:,None,None]
            if n==1:
                value=vals[:,:,-1].sum()
            else:
                value=np.sum(vals[:,:,:-1]*(wt/(1-x)**(1+(n-1)*eps))[None,None,:])
            for key,c in group.items():
                result[key]=float(c.subs(d,4-2*eps))*float(norm(n,eps))*float(value)
            continue
        left=endpoint(x,wt,n,depth)
        right=endpoint(x,wt,n-1,depth)
        regular=angular.copy()
        power_log=1
        for h in range(1,depth):
            power_log=power_log*log/h
            for i in range(h,depth):
                regular[i]+=angular[i-h]*power_log
        vals=regular.sum(axis=2)
        if n==1:
            vals=vals[:,:,-1:]
        raw=np.zeros(depth,dtype=real)
        for i in range(depth):
            for l in range(depth-i):
                for q in range(depth-i-l):
                    raw[i+l+q]+=left[i]@vals[l]@right[q]
        for key,c in group.items():
            result[key]=np.convolve(raw,phase(n,c,depth))[:depth].astype(float).tolist()
    return result


if __name__=='__main__':
    assert __debug__
    mp.mp.dps=40
    order,power=map(int,sys.argv[1:3])
    data=grid(order,power)
    print(json.dumps(data,indent=2))
    print(np.sum(list(data.values()),axis=0),file=sys.stderr)

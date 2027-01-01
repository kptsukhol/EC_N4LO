"""One angular pair, with all endpoint poles integrated before quadrature."""
import json
import sys
import numpy as np
import sympy as sp
from scipy.special import gamma
from gaussian import data,rule

groups={105:(2,4,56),180:(6,8,48),144:(28,32,2)}


def keys():
    rows=json.loads((data/'m6/four/central.json').read_text())
    t,x,r,u,w,z,y,d,g=sp.symbols('t x r u w z y d g')
    a,b,c=t*x,t*(1-x),1-t
    H=u+(1-x)*z
    result={}
    for i,(A,B,C) in groups.items():
        def legs(mask):
            return 's'+''.join(str(k+1) for k in range(6) if mask&(1<<k))
        ds=[legs(q) for q in (1+A,1+A+B,1+C,A+B)]
        for q in (A,C):
            if q.bit_count()>1:
                ds.extend([legs(q)]*2)
            if q.bit_count()==3:
                ds.extend([legs(q)[:-1]]*2)
        key='x1,'+','.join(sorted(ds))
        dot={(1,A):a*r,(1,B):b*r,(1,C):c*r,tuple(sorted((A,B))):t*z+b*u,
             tuple(sorted((A,C))):a*w+c*u+x*y+c*(1-x)*z+g,
             tuple(sorted((B,C))):b*w+(1-x)*y+c*x*z-g}
        f=eval(rows[key].replace('^','**'),{'__builtins__':{}},dict(d=d,s=dot,m={A:a*u,C:c*w}))
        f=sp.cancel(f*(a*u)**(A.bit_count()-1)*(c*w)**(C.bit_count()-1))
        assert sp.degree(f,g)<=1
        K=(d-2)**3*(4 if i==180 else 16*(d-3)/(d-4))
        target=K*r**2*t**2*c*(c*H*(r+H)+x*(1-x)*y*z)
        assert sp.cancel((f-target).subs({g:0,u:u if A!=2 else 0,w:w if C!=2 else 0}))==0
        result[i]=key
    return result


def integral(a,e,nodes,wt,bare=True):
    b=2-a
    h,d=1-e,4-2*e
    def beta(p,q):
        return gamma(p)*gamma(q)/gamma(p+q)
    T,F,G=1-(a+2)*e,-(a+1)*e,1-(b+1)*e
    pref=beta(T,G)/beta((a+2)*h,(b+1)*h)*beta(F,h)/beta((a+1)*h,h)
    pref*=gamma(6*h)/gamma(6*h-2)
    for i in [a,b]:
        if i:
            pref*=gamma(-i*e)/gamma(i*h)
    pref*=(d-2)**3*(4 if a==1 else 16*(d-3)/(d-4))
    if bare:
        pref*=e**3*np.exp(4*np.euler_gamma*e)*gamma(h)**5*gamma(2*h)/(2*h*gamma(5*h)*gamma(6*h))
    X=F/(F+h)
    X2=X*(1+F)/(F+h+1)
    Tbar=G/(T+G)
    D=3*h-a*e
    M=D-b*e
    inv=(M+h-1)/(M-1)
    tail=inv*h/(M-2)
    t=nodes
    l=t[:,None]
    # Average (1-l)^j t/(t+(1-t)l), subtract the exact value at l=0.
    den=t+(1-t)*l
    def angular(i,q,j):
        if not i:
            return 1
        weight=wt*nodes**(-i*e)*(1-nodes)**(q-1)
        delta=-(1-t)-t*sum((1-l)**k for k in range(j))
        return 1+weight@(delta/den)/beta(-i*e,q)
    I,J,L=[angular(a,h,i) for i in range(3)]
    k=angular(b,D,0)
    k1=angular(b,D-1,0)*(M-1)/(D-1)
    first=(I-(2-t)*X*J+(1-t)*X2*L)*Tbar*inv*k
    second=(X-X2)*J*tail*k1
    return pref*np.sum(wt*t**(2*h-2)*(1-t)**(h-a*e-1)*(first+second))/beta(2*h,h-a*e)


def evaluate(n,p,radius,count):
    x,w=map(lambda i:i.astype(float),rule(n,p))
    assert x.max()<1
    circle=radius*np.exp(2j*np.pi*np.arange(count)/count)
    rows={}
    for a,i in enumerate(groups):
        vals=np.array([integral(a,e,x,w) for e in circle])
        coeff=np.fft.fft(vals)[:4]/count/radius**np.arange(4)
        assert np.max(abs(coeff.imag))<2e-6
        rows[i]=dict(B4=coeff.real.tolist(),average12=float(integral(a,-4.,x,w,False)))
    return rows


if __name__=='__main__':
    assert __debug__
    samples=json.loads((data/'m6/four/sample.json').read_text())['groups']
    coarse=evaluate(132,4,0.027,24)
    fine=evaluate(180,4,0.04,32)
    result={}
    for i,key in keys().items():
        print(i,fine[i],coarse[i],samples[key])
        assert abs(fine[i]['average12']/samples[key]['projected']-1)<.035
        assert np.allclose(fine[i]['B4'],coarse[i]['B4'],rtol=1e-8,atol=5e-7)
        result[key]=dict(index=i,**fine[i],control=coarse[i]['B4'])
    with open(sys.argv[1],'w') as out:
        json.dump(result,out,indent=2)
        out.write('\n')

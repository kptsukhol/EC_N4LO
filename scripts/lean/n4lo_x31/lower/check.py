"""Independent numerical checks from Euler/Feynman parameter representations."""
from pathlib import Path
import json, os, sys
from math import factorial
import mpmath as mp
import numpy as np
import sympy as s
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'nnlo_detector_rr_analytic'))
from master_hypergeom import masters

tmp=Path(os.environ['X31_TMP'])
data=json.loads((tmp/'B2.json').read_text())
mp.mp.dps=55
subs={f'Z{i}':mp.zeta(i) for i in range(2,6)}
def exact(coeff):
    p=s.sympify(coeff)
    return s.lambdify(list(subs),p,'mpmath')(*subs.values())


def rr_numeric(e):
    E,C=masters(e,55)
    phase=mp.exp(2*mp.euler*e)/mp.gamma(1-e)**2
    return {key:(phase*value-sum(e**int(k)*exact(c) for k,c in data['RR_masters'][key].items()))/e**n
            for key,value,n in [('E',E,2),('C',C,1)]}


def rv_numeric(step):
    # Tanh-sinh quadrature with both u and (1-u) kept explicitly near endpoints.
    a=np.arange(-int(3.6/step),int(3.6/step)+1,dtype=np.longdouble)*step
    pi=np.longdouble(str(mp.pi))
    t=pi*np.sinh(a)
    u=1/(1+np.exp(-t))
    w=step*pi*np.cosh(a)*u*u[::-1]
    r=u[:,None]
    x=u[::-1,None]
    y=r*u
    z=r*u[::-1]
    ell=np.log(x*y*z)
    # Independent one-dimensional Feynman integral, already divided by x.
    box=[np.zeros_like(y) for _ in range(3)]
    for ti,wi in zip(u,w):
        A=np.log(y*ti)
        B=np.log(z+(x+y)*ti)
        for j in range(3):
            box[j]+=wi*(-1)**j*(A**(j+1)-B**(j+1))/((z+x*ti)*factorial(j+1))
    out={}
    for col,terms in json.loads((tmp/'rv.json').read_text()).items():
        val=0
        for name,cs in terms.items():
            isbox=name=='Box6YZ'
            log=ell+np.log(x) if name=='BubX' else ell
            for j,c in enumerate(cs,0 if isbox else -2):
                R,T,X,Y=s.symbols('r t x y')
                # Factor after substituting y=r*t. Reflect the far corner separately.
                f=s.sympify(c)
                def jac(a,b):
                    return s.lambdify((R,T),s.factor((1-a)*f.subs({X:a,Y:(1-a)*(1-b)})),'numpy')
                q=np.where(x>0.5,jac(1-R,T)(np.minimum(r,0.5),u[::-1]),jac(R,T)(np.minimum(x,0.5),u[::-1]))
                for k,p in enumerate([1,0,-4*subs['Z2'],-8*subs['Z3']/3,9*subs['Z4']]):
                    for b in range(3 if isbox else 1):
                        n=2-j-b-k
                        if n>=0 and p:
                            val+=q*np.longdouble(str(p))*(x*box[b] if isbox else 1)*(-log)**n/factorial(n)
        out[col]=float(4*np.sum(val*w[:,None]*w)-np.longdouble(str(exact(data['RV'][col]['2']))))
    return out

if __name__=='__main__':
    e=mp.mpf('1e-9')
    plus,minus=rr_numeric(e),rr_numeric(-e)
    rr={k:float((plus[k]+minus[k])/2) for k in plus}
    print('RR master central residuals',rr)
    assert all(abs(v)<2e-14 for v in rr.values())
    for h in [0.08,0.04,0.03]:
        rv=rv_numeric(h)
        print('RV residuals',h,rv)
    assert all(abs(v)<1e-7 for v in rv.values())

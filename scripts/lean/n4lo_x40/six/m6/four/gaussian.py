"""Two coupled transverse velocities. Extract the Laurent series on a tensor grid."""
from pathlib import Path
import json
import math
import sys
import mpmath as mp
import numpy as np
import sympy as sp

sys.path.insert(0,str(Path(__file__).resolve().parents[2]))
from cross.roots import rule,endpoint
from m6.source import data

# B is selected by the fourth denominator. A=2, C is the remaining cluster.
cases={98:('3','456'),99:('456','3'),126:('34','56')}


def keys():
    rows=json.loads((data/'m6/four/central.json').read_text())
    d,x,y,z,p,q,l,m,n=sp.symbols('d x y z p q l m n')
    result={}
    for i,(B,C) in cases.items():
        a,b=len(B)-1,len(C)-1
        P,Q='12'+B,'12'+C
        def mask(t):
            return sum(1<<(int(c)-1) for c in t)
        M,N=mask(B),mask(C)
        env=dict(d=d,m={M:m,N:n},s={(1,2):x,(1,M):y,(1,N):z,(2,M):p,(2,N):q,tuple(sorted((M,N))):l})
        for typ in (1,2):
            j=i if typ==1 else (127 if i==126 else i+2)
            ds=['12',P,Q,str(typ)+B]
            for t in (B,C):
                if len(t)>1:
                    ds.extend([t]*2)
                if len(t)==3:
                    ds.extend([t[:2]]*2)
            key='x1,'+','.join('s'+v for v in sorted(ds))
            f=eval(rows[key].replace('^','**'),{'__builtins__':{}},env)
            factor=-(d-2)**2 if i==126 else -4*(d-3)*(d-2)**2/(d-4)
            poly=sp.cancel(f*m**a*n**b/(factor*(-z*p-y*q+x*l)))
            result[j]=key
            if typ==1:
                expected=2*(d-4)*x*x-(d-4)**2*x*y-4*x*z-2*(d-2)*y*z
            else:
                expected=(d-4)**2*x*x+(20-10*d+d*d)*x*y-2*(d-4)*x*z-2*(d-2)*y*z
            assert sp.expand(poly-expected)==0
    # Index 107 shares the same Gaussian determinant after cancelling s23.
    key='x1,s12,s123,s23,s3456,s45,s45,s456,s456'
    A,B,C,U,V,W,J=sp.symbols('A B C U V W J')
    P,Q=A+B,A+C
    dot={(1,2):B,(1,4):A,(1,56):C,(2,4):P*V,(4,56):A*U+Q*W,
         (2,56):B*U+(C*P*V+B*Q*W-2*J)/A}
    f=eval(rows[key].replace('^','**'),{'__builtins__':{}},dict(d=d,m={56:C*U},s=dot))
    f=sp.cancel(f*(C*U)**2/(P*V*8*(d-3)*(d-2)**2/(d-4)))
    assert sp.expand(f+2*(2*B*C*Q*W+((d-4)*A-2*C)*J))==0
    result[107]=key
    return result


def pref(a,reg,bare):
    h=1-reg
    d=4-2*reg
    g=mp.gamma
    # In the Taylor branch two poles are removed here. The third is the X endpoint.
    v=-2*h*g(6*h)/g(6*h-3)*g(5*h)/(g(h)*g((1+a)*h)*g((3-a)*h))
    v*=-(d-2)**2
    if a==1:
        v*=(g(1-reg)/g(h))**2
    else:
        v*=(d-3)*g(1-2*reg)/g(2*h)
    if not bare:
        return v/reg**2
    return v*mp.exp(4*mp.euler*reg)*g(h)**5*g(2*h)/(2*h*g(5*h)*g(6*h))


def powers(v):
    return np.array([np.ones_like(v),v,v**2/2,v**3/6])


def product(u,v):
    return np.array([sum(u[k]*v[i-k] for k in range(i+1)) for i in range(len(u))])


def integrate(order,power,reg=None):
    pts,wt=rule(order,power)
    # Coordinates are evaluated before rounding at the endpoints.
    Xnodes=pts**(-1/reg) if reg is not None and -1<reg<0 else pts
    X,Y=np.meshgrid(np.append(Xnodes,0),pts,indexing='ij')
    B,C=(1-X)*Y,(1-X)*(1-Y)
    P,Q=X+B,X+C
    delta=(X/(P*Q)).ravel().astype(float)
    w,v=np.meshgrid(pts,pts,indexing='ij')
    M=((1-w)**2*v*(1-v)/w).ravel().astype(float)
    L,R=w+(1-w)*v,w+(1-w)*(1-v)
    wv=w*(1-w)*np.outer(wt,wt)
    tlog=np.log(pts)
    # After integrating the extra propagator parameter in type 1.
    depth=4 if reg is None else 1
    channels=[]
    for a in range(3):
        hlog=-5*np.log(w)+(2-a)*np.log(R)
        angle=-2*tlog[:,None]+a*(np.log1p(-(1-L.ravel()[None,:])*pts[:,None])-tlog[:,None])
        weight=wt*pts
        if reg is None:
            inner=np.array([weight@(angle**k)/math.factorial(k) for k in range(depth)]).reshape((depth,order,order))
            inner[1:]-=inner[:-1].copy()
            first=2*product(powers(hlog),inner)
            second=powers(hlog+a*np.log(L)+2*np.log(R))/R**2-powers(hlog+a*np.log(L))
        else:
            first=2*(1-reg)*np.exp(reg*hlog)*(weight@np.exp(reg*angle)).reshape(w.shape)
            second=np.exp(reg*(hlog+a*np.log(L)))*(R**(-2+2*reg)-1)
        channels.extend([(wv*q).reshape(depth,-1) for q in [first,second]])
    extra=-5*np.log(w)+2*np.log(L*R)
    base=wv/L**2*(powers(extra) if reg is None else np.exp(reg*extra))
    channels.extend([base.reshape(depth,-1),(base*(1-w)*v/w).reshape(depth,-1)])
    weights=np.array(channels,dtype=float)
    kernels=np.empty((8,depth,delta.size))
    for start in range(0,len(delta),128):
        sl=slice(start,start+128)
        D=1+delta[sl,None]*M
        if reg is not None:
            kernels[:,0,sl]=(D**(reg-2)@weights[:,0].T).T
        else:
            log=np.log(D)
            part=D**(-2)
            for k in range(4):
                add=(part@weights[:,:4-k].reshape(-1,M.size).T).T.reshape((8,4-k,-1))
                if k==0:
                    kernels[:,:,sl]=add
                else:
                    kernels[:,k:,sl]+=add
                part*=log/(k+1)
    kernels=kernels.reshape((8,depth)+X.shape)
    rows={}
    if reg is None:
        # epsilon X^(-1-epsilon), reversing the symmetric grid for the lower endpoint.
        wx=endpoint(1-pts,wt,1)
    else:
        wx=np.append(wt/(-reg) if -1<reg<0 else wt*pts**(-1-reg),0)[None,:]
    for i,(group,_) in cases.items():
        a=len(group)-1
        b=2-a
        log=-(1+a)*np.log(B)-(1+b)*np.log(C)
        for mode in (0,1):
            j=i if mode==0 else (127 if i==126 else i+2)
            if mode==0:
                poly=[-4*(X+B)*C,4*B*C-4*X*X,-4*X*B]
            else:
                poly=[-4*(X+C)*B,4*B*C+4*X*(B+C),4*X*(X+B)]
            factor=(1-X)*C/(P*Q)*wt[None,:]
            if mode:
                factor*=B/P
            kernel=kernels[2*a+mode]
            if reg is not None:
                raw=kernel[0]*factor*np.exp(reg*log)*sum(v*reg**k for k,v in enumerate(poly))
                rows[j]=float(pref(a,mp.mpf(str(reg)),False))*float(wx[0]@raw.sum(axis=1))
                continue
            moments=product(powers(log),kernel)
            sums=product(moments,np.array(poly+[np.zeros_like(X)]))*factor
            vals=product(wx,sums.sum(axis=2)).sum(axis=1)
            normalization=[float(x) for x in mp.taylor(lambda e:pref(a,e,True),0,3)]
            rows[j]=np.convolve(normalization,vals)[:4].astype(float).tolist()
    # 107 has the weight X^(-epsilon) and only two poles.
    factor=-4*X*X*(1-X)*C/(P*Q)*wt[None,:]
    kernel=kernels[6]+kernels[7]/P
    log=-np.log(B)-3*np.log(C)
    if reg is None:
        kernel[1:]-=kernels[6,:-1]
        vals=product(wx,(product(powers(log),kernel)*factor).sum(axis=2)).sum(axis=1)
        assert not vals[0]
        rows[107]=np.convolve([float(x) for x in mp.taylor(lambda e:pref(0,e,True),0,3)],vals)[:4].astype(float).tolist()
    else:
        raw=(kernel[0]-reg*kernels[6,0])*factor*np.exp(reg*log)
        rows[107]=float(pref(0,mp.mpf(str(reg)),False))*float(wx[0]@raw.sum(axis=1))
    return rows


if __name__=='__main__':
    assert __debug__
    mp.mp.dps=36
    keys()
    order,power=map(int,sys.argv[1:3])
    reg=float(sys.argv[3]) if len(sys.argv)>3 else None
    result=integrate(order,power,reg)
    print(json.dumps(result,indent=2))
    print(np.sum(list(result.values()),axis=0),file=sys.stderr)

"""Independent d=12 controls for the three nontrivial five-cut masters."""
import json
from pathlib import Path
import sys
import mpmath as mp
import numpy as np

sys.path.insert(0,str(Path(__file__).resolve().parents[2]))
from spectrum import square


def angular(order,levels):
    t,w=np.polynomial.legendre.leggauss(order)
    t=(t+1)/2
    u,y=t[:,None,None],t[None,:,None]
    v=u*y
    a,r=u*v,(1-u)*(1-v)
    weight=w[:,None,None]*w[None,:,None]*w*u*(a*r*t*(1-t))**4*(u-v)**10
    A=v+(u-v)*t
    B=u-(u-v)*t
    # Relative direction of the two singleton legs in the 45 rest frame.
    X=1-2*a*r/((A-a)*(B-a))
    assert np.max(np.abs(X))<=1+1e-9
    P,Q,total,ratio=1.,X,1.,1.
    for i in range(1,levels):
        ratio*=i/(8+i)
        total=total+(1+2*i/9)*ratio*Q
        P,Q=Q,((2*i+9)*X*Q-i*P)/(i+9)
    spectator=(24*23)/(14*13)
    fourth=spectator*(22*21)/(12*11)
    anti=weight/(A*B)
    return {'RRRR[2]':float(square(mp.mpf(5))*fourth),
            'RRRR[7]':float(anti.sum()/weight.sum()*spectator),
            'RRRR[8]':float(np.sum(anti*total/((A-a)*(B-a)))/weight.sum()*(9/4)**2*fourth)}


if __name__=='__main__':
    assert __debug__
    mp.mp.dps=50
    m=json.loads((Path(sys.argv[1])/'sample.json').read_text())['masters']
    base=angular(32,60)
    for name,value in angular(48,96).items():
        print(name,value,abs(base[name]-value),abs(value-m[name]['value'])/m[name]['se'])
        assert abs(base[name]-value)<1e-9*value
        assert abs(value-m[name]['value'])<5*m[name]['se']

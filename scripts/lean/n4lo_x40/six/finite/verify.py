"""Match the signed source to the angular average. Compare pre- and post-IBP sums."""
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path
import sys

import numpy as np
import sympy as sp

from check import select

src=Path(__file__).resolve().parents[5]/'results/lean/n4lo_x40/six'


def verify(path):
    # Restore scale Q for the frame (p1+p2+p5+p6)^2=1 and average the 56 pair.
    Q,a,c,U,J,C,D,Y,W,V,x=sp.symbols('Q a c U J C D Y W V x')
    values=dict(s12=a,s34=c,s123=U,s124=J,s356=C,s456=D,x1=x,
                s23=(Y+W)/2,s24=(Y-W)/2,s25=(2*V-a-Y-x)/2,s26=(2*V-a-Y-x)/2)
    total=plain=0
    terms=select(path)
    for n,indices in terms:
        term=n*Q**(2-len(indices))*sp.prod(values[i] for i in indices)
        total+=term
        if 'x1' in indices:
            plain+=term
    S=U+J
    expected=16*(16*V*S+10*a*a-17*a*S-38*a*c-7*a*(C+D)-6*a*Q-7*S*S
                 -4*(U-J)*W+Y**2+(-14*V+7*a+6*S)*Y+x*(3*Y+12*V+10*a-11*S+2*x))
    assert sp.expand(total-expected)==0
    K=sp.Symbol('K')
    assert sp.expand((plain/x).expand().subs({Y:K,x:V,J:2*(a+K)-U})-(224*V-160*K+64*a))==0
    assert sum(n!=0 for n,_ in terms)==33


def stats(v):
    return [float(np.mean(v)),float(np.std(v,ddof=1)/np.sqrt(len(v)))]


def check(v,expected):
    mean,error=stats(v)
    assert abs(mean-expected)<5*error, (mean,error,expected)


def report(rows,start,stop,power,weights):
    assert [r[:2] for r in rows]==[[i,power] for i in range(start,stop)]
    z=np.array(rows)[:,2:]
    assert z.shape==(stop-start,15) and np.all(np.isfinite(z))
    direct,plain=z[:,:2].T
    masters=z[:,2:]
    via=masters@weights
    check(masters[:,0],1)
    check(masters[:,1],240*(np.pi**2/6-1))
    check(masters[:,2],240*(2-np.pi**2/6))
    check(masters[:,10]-masters[:,11],0)
    check(via-direct,0)
    return dict(seeds=[start,stop-1],power=power,direct=stats(direct),
                untagged=stats(plain),masters=list(map(stats,masters.T)),kira=stats(via),
                paired_difference=stats(via-direct),bare=stats(direct/5760),
                cancellation=float(np.abs(masters.mean(0)*weights).sum()/direct.mean()))


if __name__=='__main__':
    assert __debug__
    verify(Path(sys.argv[1]))
    raw=(src/'five_loop/d4.json').read_bytes()
    data=json.loads(raw)
    weights=np.array([float(Fraction(c)) for c in data['weights_d4']])
    assert len(weights)==13
    def load(prefix):
        return sorted(json.loads(l) for p in Path(sys.argv[2]).glob(prefix+'[0-9]') for l in p.read_text().splitlines())
    low=report(load('full'),30,54,24,weights)
    high=report(load('large'),70,86,26,weights)
    other=json.loads((src/'finite/check.json').read_text())['unit_volume_sum']
    assert abs(high['direct'][0]-other['mean'])<5*other['batch_standard_error']
    assert abs(high['direct'][0]-low['direct'][0])<5*np.hypot(high['direct'][1],low['direct'][1])
    print(json.dumps(dict(kira_sha256=sha256(raw).hexdigest(),coarse=low,fine=high),indent=2))

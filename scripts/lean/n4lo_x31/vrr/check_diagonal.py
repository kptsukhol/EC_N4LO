"""Numerical check of the two slopes in diagonal.wls, exchanging angular and mass integrals."""
from mpmath import mp
from pathlib import Path
import sys

mp.dps = 44

def phase(e, a, b):
    # Integrate y, omega=s12/x1, v=s34/(y*(1-omega)) independently.
    # The Dirichlet normalizer comes directly from the three light-cone fractions.
    normal = mp.beta(2-2*e,2-2*e)*mp.gamma(1-e)**3/mp.gamma(3-3*e)
    mass = mp.quad(lambda y: y**(-2*e-b)*(1-y)**(1-2*e-a), [0,1])
    angle = mp.quad(lambda w: w**(-e-a)*(1-w)**(1-2*e-b), [0,1])
    pair = -1/(e+b)+mp.quad(lambda v: v**(-1-e-b)*mp.expm1(-e*mp.log1p(-v)), [0,1])
    return mass*angle*pair/normal

def slope(n):
    # Fourier projection of ε^1 on a small circle around zero.
    total = [mp.mpc(0),mp.mpc(0)]
    for k in range(n//2):
        e = mp.exp(mp.j*mp.pi*(2*k+1)/n)/64
        gamma = mp.gamma
        vol = gamma(1-e)**3*gamma(2-2*e)/(gamma(4-4*e)*gamma(3-3*e))
        loop = mp.cos(mp.pi*e)*gamma(e)*mp.beta(1-e,1-e)
        factor = -2*(2-2*e)**2*mp.exp(3*mp.euler*e)*vol*loop/e
        for i,(a,b) in enumerate(((e,0),(0,e))): total[i] += factor*phase(e,a,b)
    return [2*x.real/n for x in total]

if __name__=='__main__':
    expected = [mp.mpf(x) for x in (Path(sys.argv[1])/'slopes.txt').read_text().split()]
    result = slope(32)
    assert len(expected)==2
    for x,y in zip(expected,result):
        print('quadrature slope',mp.nstr(y,32),'difference',mp.nstr(abs(x-y),4))
        assert abs(x-y)<mp.mpf('1e-28')

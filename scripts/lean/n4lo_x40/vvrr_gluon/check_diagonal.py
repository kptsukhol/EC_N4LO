"""Alternate phase-space integration on a regulator circle for the split insertion."""
from pathlib import Path
import json,sys
from mpmath import mp

sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'n4lo_x31/vrr'))
import importlib.util
spec=importlib.util.spec_from_file_location('vrr_phase',Path(sys.path[0])/'check_diagonal.py')
vrr=importlib.util.module_from_spec(spec)
spec.loader.exec_module(vrr)


def split(e):
    h=1-e
    vol=mp.exp(2*mp.euler*e)*mp.gamma(h)**3*mp.gamma(2*h)/(mp.gamma(4*h)*mp.gamma(3*h))
    bub=mp.exp(mp.euler*e)*mp.gamma(e)*mp.beta(h,h)
    # Integrate r at fixed y=1-T first. The remaining Gauss kernel is integrable.
    def angle(y):
        return y**(2*h)*(1-y)**(-4*e)*mp.hyp2f1(1,h,2*h+1,y)
    ang=mp.quad(angle,[0,.5,1])/(2*mp.beta(2*h,2*h))
    # Dirichlet S=s13/T, W=s34/T. At fixed S, the mean W is (1-S)/2.
    rest=mp.quad(lambda s:s**(-2*e)*(1-s)**(2*h-1),[0,1])
    pole=-1/(2*e)+mp.quad(lambda s:s**(-1-2*e)*mp.expm1(2*h*mp.log1p(-s)),[0,1])
    dalitz=(rest+pole/2)/mp.beta(h,2*h)
    return vol*mp.cos(2*mp.pi*e)*(h*bub)**2*8*h*(vrr.phase(e,e,e)+2*ang*dalitz)


if __name__=='__main__':
    mp.dps=39
    n=20
    vals=[split(mp.exp(mp.j*mp.pi*(2*i+1)/n)/128) for i in range(n//2)]
    result=2*mp.fsum(v.real for v in vals)/n
    target=-mp.mpf(4149)/2+419*mp.pi**2/3+512*mp.zeta(3)/3
    assert abs(result-target)<mp.mpf('1e-20'),(result,target)
    print(json.dumps(dict(finite=mp.nstr(result,29),absolute_difference=mp.nstr(abs(result-target),5))))
